"""KinCROSS server v3: Explore (atlas + evidence checklist) and Predict (live scorer proxy)."""
import os, json, zipfile, gzip, time, urllib.request
for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "2")
from pathlib import Path
import numpy as np, pandas as pd, httpx
from fastapi import FastAPI, HTTPException, Query, Request
from fastapi.responses import FileResponse, JSONResponse
from starlette.concurrency import run_in_threadpool
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel

ROOT = Path(os.environ.get("KINCROSS_HOME") or Path(__file__).resolve().parent.parent)
import sys as _sys0
_sys0.path.insert(0, str(Path(__file__).resolve().parent))   # lets us import the helper modules next to this file
from kinmeta import normalise_kinase_table
ATL = ROOT / "data/atlas_rc2/candidate"
EVD = ROOT / "data/atlas_rc2/evidence_v1"
F = ROOT / "data/factors"
WEB = ROOT / "app/web"
SCORER = os.environ.get("KINCROSS_SCORER_URL", "http://127.0.0.1:8072")

kin = normalise_kinase_table(pd.read_csv(ATL / "kinases.tsv", sep="\t"))   # missing family/group -> "Unassigned"
sites = pd.read_csv(ATL / "sites.tsv", sep="\t", usecols=["accession", "position_1based", "site", "gene", "sequence"])
S = np.load(ATL / "scores.npy", mmap_mode="r")          # (kinases, sites)
KM = np.load(ATL / "kinase_mean.npy")
CONF = np.load(EVD / "structure_confidence.npy", mmap_mode="r")   # (2, sites): site pLDDT, local median
RELEASE = json.loads((ATL / "release.json").read_text())
RELEASE_NAME = "KinCROSS 2026.11 (three-model ensemble)"  # public name; internal id stays in release.json
SITE_IDX = {(a, int(p)): i for i, (a, p) in enumerate(zip(sites.accession, sites.position_1based))}
KIN_IDX = {a: i for i, a in enumerate(kin.accession)}
GENE2ACC = {}
for _a, _g in sites[["accession", "gene"]].drop_duplicates().itertuples(index=False):
    GENE2ACC.setdefault(str(_g).upper(), _a)
ACC_SET = set(sites.accession)


def resolve_protein(q):
    q = (q or "").strip()
    if q in ACC_SET:
        return q
    return GENE2ACC.get(q.upper())
assert S.shape == (len(kin), len(sites))

# ---- factor tables
loc = pd.read_csv(zipfile.ZipFile(F / "subcellular_location.tsv.zip").open("subcellular_location.tsv"), sep="\t")
LOCS = {}
for _, r in loc.iterrows():
    s = set()
    for c in ("Main location", "Additional location"):
        if isinstance(r.get(c), str):
            s |= {x.strip() for x in r[c].split(";")}
    LOCS[r["Gene name"]] = s
ex = pd.read_csv(zipfile.ZipFile(F / "rna_tissue_consensus.tsv.zip").open("rna_tissue_consensus.tsv"), sep="\t")
E = ex.pivot_table(index="Gene name", columns="Tissue", values="nTPM", aggfunc="max").fillna(0)
GE = {g: i for i, g in enumerate(E.index)}
EV = E.values
TISSUES = list(E.columns)
al = pd.read_csv(F / "9606.protein.aliases.v12.0.txt.gz", sep="\t")
al = al[al.source.str.contains("UniProt_AC", na=False)]
ACC2P = dict(zip(al.alias, al["#string_protein_id"]))
kin_p = {ACC2P[a] for a in kin.accession if a in ACC2P}
STRING = {}
for ch in pd.read_csv(F / "9606.protein.links.detailed.v12.0.txt.gz", sep=" ",
                      usecols=["protein1", "protein2", "experimental"], chunksize=2_000_000):
    ch = ch[(ch.experimental > 0) & (ch.protein1.isin(kin_p) | ch.protein2.isin(kin_p))]
    for a, b, v in zip(ch.protein1, ch.protein2, ch.experimental):
        STRING[(a, b)] = v / 1000.0
op = pd.read_csv(F / "omnipath_enzsub.tsv", sep="\t")
op = op[op.modification == "phosphorylation"]
KNOWN = {}
KNOWN_SRC = {}
for e, s, p, src in zip(op.enzyme, op.substrate, op.residue_offset, op.sources):
    KNOWN[(e, s, int(p))] = len(str(src).split(";"))
    KNOWN_SRC[(e, s, int(p))] = str(src)
KNOWN_REF = {}
for e, s_, p, rf in zip(op.enzyme, op.substrate, op.residue_offset, op.references):
    KNOWN_REF[(e, s_, int(p))] = str(rf) if rf==rf else ""
KNOWN_SUBS = set(k[1] for k in KNOWN)
VALID = json.loads((ROOT / "analysis/factor_test_results_pair.json").read_text())
VALID_EXP = json.loads((ROOT / "analysis/factor_test_results_pairexperimental.json").read_text())
VALID_CTRL = json.loads((ROOT / "analysis/factor_test_results_pairexperimental_ctrl.json").read_text())
OBS = json.loads((ROOT / "app/web/structures/observed.json").read_text())["entries"] if (ROOT / "app/web/structures/observed.json").exists() else []


# ---- full-proteome matrix (383 catalytic-domain kinases x 1,865,995 scored S/T/Y sites, 20,360 proteins); scores for the paper atlas sites are identical
import h5py, threading
FULL_OK = False
_FLOCK = threading.Lock()
try:
    _FD = ROOT / "data/full_proteome"
    _fh = h5py.File(_FD / "RC2_383_full_canonical_proteome_v1.h5", "r")
    F_ACC = _fh["protein_accessions"][:].astype(str)
    F_START = _fh["protein_site_start_index"][:]; F_STOP = _fh["protein_site_stop_index"][:]
    F_POS = _fh["position_1based"][:]; F_RES = _fh["residue"][:].astype(str); F_VALID = _fh["valid_site"][:]
    F_E = _fh["ensemble_logits"]
    F_KACC = _fh["kinase_accessions"][:].astype(str)
    FIDX = {a: i for i, a in enumerate(F_ACC)}
    F_K2P = np.array([KIN_IDX.get(a, -1) for a in F_KACC])          # h5 kinase row -> paper kinase index
    P2F = {int(pk): j for j, pk in enumerate(F_K2P) if pk >= 0}      # paper kinase index -> h5 row
    FSEQ = {}
    _cur = None
    for _ln in open(_FD / "canonical_20431.fasta"):
        _ln = _ln.strip()
        if _ln.startswith(">"):
            _cur = _ln[1:].split()[0]; FSEQ[_cur] = []
        elif _cur:
            FSEQ[_cur].append(_ln)
    FSEQ = {k: "".join(v) for k, v in FSEQ.items()}
    _cov = pd.read_csv(_FD / "VERIFIED_PROTEIN_COVERAGE.csv", usecols=["accession", "gene", "score_status", "verified_scored_STY_sites"])
    _cov = _cov[_cov.verified_scored_STY_sites > 0]
    FACC_SET = set(_cov.accession)
    import re as _re
    _tok = {a: ([t for t in _re.split(r"[\s;,]+", str(g)) if t] if isinstance(g, str) else []) for a, g in zip(_cov.accession, _cov.gene)}
    FACC2GENE = {a: (t[0] if t else a) for a, t in _tok.items()}      # primary gene symbol, else the accession
    FGENE2ACC = {}
    for _a, _t in _tok.items():                                        # primary symbols first so they win over synonyms
        if _t:
            FGENE2ACC.setdefault(_t[0].upper(), _a)
    for _a, _t in _tok.items():
        for _x in _t[1:]:
            FGENE2ACC.setdefault(_x.upper(), _a)
    FULL_OK = True
    print("full-proteome matrix loaded:", len(FACC_SET), "proteins,", int(F_VALID.sum()), "valid sites,", len(F_KACC), "kinases", flush=True)
except Exception as _e:
    print("full-proteome matrix NOT loaded:", repr(_e), flush=True)


def full_resolve(q):
    if not FULL_OK:
        return None
    q = (q or "").strip()
    if q in FACC_SET:
        return q
    return FGENE2ACC.get(q.upper())


def full_window(acc, pos, w=7):
    sq = FSEQ.get(acc, ""); i = pos - 1
    left = sq[max(0, i - w):i]; right = sq[i + 1:i + 1 + w]
    return "-" * (w - len(left)) + left + (sq[i] if 0 <= i < len(sq) else "?") + right + "-" * (w - len(right))


def full_site_index(acc, pos):
    a = FIDX.get(acc)
    if a is None:
        return None
    st, sp = int(F_START[a]), int(F_STOP[a])
    m = np.nonzero((F_POS[st:sp] == pos) & (F_VALID[st:sp] == 1))[0]
    return st + int(m[0]) if len(m) else None


FULL_NOTE = ("Predictions come from the same trained models as the manuscript atlas (identical scores on the sites they share). This extended matrix covers more proteins and is not described in the manuscript. "
             "It covers 383 of the 397 kinases. "
             "Scores represent predicted molecular compatibility, not experimentally confirmed phosphorylation.")


def full_site_response(acc, pos, res, limit):
    fi = full_site_index(acc, pos)
    if fi is None:
        return None
    if str(F_RES[fi]).upper() != res:
        raise HTTPException(400, f"residue at {acc}:{pos} is {F_RES[fi]}, not {res}")
    with _FLOCK:
        col = np.asarray(F_E[:, fi], dtype=np.float32)
    raw = np.full(len(kin), np.nan, dtype=np.float32)
    ok = F_K2P >= 0
    raw[F_K2P[ok]] = col[ok]
    centred = raw - KM
    mu, sd = np.nanmean(centred), np.nanstd(centred)
    z = (centred - mu) / (sd + 1e-9)
    order = np.argsort(-np.where(np.isnan(centred), -np.inf, centred))[:limit]
    rows = []
    for rank, ki in enumerate(order, 1):
        ki = int(ki)
        pct = float((np.asarray(S[ki, :]) < raw[ki]).mean() * 100)
        rows.append({"rank": rank, "kinase": str(kin.accession.iloc[ki]), "gene": str(kin.gene.iloc[ki]), "family": str(kin.family.iloc[ki]),
                     "score": float(raw[ki]), "z_across_kinases": float(z[ki]), "percentile_among_kinase_sites": pct, "factors": None,
                     "supporting": 0, "evaluated": 0,
                     "refcov": acc in KNOWN_SUBS, "reported": KNOWN.get((str(kin.accession.iloc[ki]), acc, int(pos)), 0), "sources": KNOWN_SRC.get((str(kin.accession.iloc[ki]), acc, int(pos)), ""), "refs": KNOWN_REF.get((str(kin.accession.iloc[ki]), acc, int(pos)), "")})
    return {"source": "fullproteome", "site": {"accession": acc, "gene": FACC2GENE.get(acc, acc), "site": f"{res}{pos}", "window": full_window(acc, pos),
                                               "plddt_site": None, "plddt_local_median": None},
            "ranking": rows, "structures": [], "notes": [], "model": RELEASE_NAME, "live_note": FULL_NOTE}


app = FastAPI(title="KinCROSS server", version="3.0", docs_url=None, redoc_url=None, openapi_url=None)   # no public API schema pages
app.mount("/static", StaticFiles(directory=WEB), name="static")


# ---- v1.4.0: public-facing hardening (headers + a light per-address request limit in front of the scorer's own limits) ----
import collections as _col
_RLQ = {}
_RL_ALL, _RL_HEAVY = 400, 60          # requests per minute per visitor address: any /api call, and the scoring calls
_CSP = ("default-src 'self'; script-src 'self' 'unsafe-inline'; style-src 'self' 'unsafe-inline'; img-src 'self' data: blob:; "
        "font-src 'self' data:; connect-src 'self'; worker-src 'self' blob:; object-src 'none'; base-uri 'self'; form-action 'self'; frame-ancestors 'none'")


@app.middleware("http")
async def _guard(request: Request, call_next):
    path = request.url.path
    if path.startswith("/api/"):
        peer = request.client.host if request.client else ""
        ip = (request.headers.get("x-forwarded-for", "").split(",")[0].strip() or peer) if peer in ("127.0.0.1", "::1") else peer
        now = time.time()
        if len(_RLQ) > 5000:
            _RLQ.clear()
        heavy = path in ("/api/predict", "/api/live_site", "/api/live_kinase_sites")
        for key, lim in ((("all", ip), _RL_ALL),) + (((("heavy", ip), _RL_HEAVY),) if heavy else ()):
            q = _RLQ.setdefault(key, _col.deque())
            while q and now - q[0] > 60:
                q.popleft()
            if len(q) >= lim:
                return JSONResponse({"detail": "Too many requests from your address. Please wait a minute and try again."}, status_code=429, headers={"Retry-After": "30"})
            q.append(now)
    resp = await call_next(request)
    resp.headers["Content-Security-Policy"] = _CSP
    resp.headers["X-Content-Type-Options"] = "nosniff"
    resp.headers["X-Frame-Options"] = "DENY"
    resp.headers["Referrer-Policy"] = "no-referrer"
    resp.headers["Permissions-Policy"] = "camera=(), microphone=(), geolocation=()"
    return resp


@app.get("/", include_in_schema=False)
def index():
    return FileResponse(WEB / "index.html", headers={"Cache-Control": "no-cache, must-revalidate"})


@app.get("/evaluation", include_in_schema=False)
def evaluation_page():
    return FileResponse(WEB / "evaluation.html", headers={"Cache-Control": "no-cache, must-revalidate"})


@app.get("/api/release")
def release():
    return {"name": RELEASE_NAME, "atlas": RELEASE.get("release_id"), "status": RELEASE.get("status"), "kinases": len(kin), "sites": len(sites),
            "score_semantics": RELEASE.get("score_semantics"), "coordinates": "UniProt accession, 1-based",
            "full_proteome": ({"proteins": len(FACC_SET), "sites": int(F_VALID.sum()), "kinases": int(len(F_KACC))} if FULL_OK else None)}


# ---- offline biological evidence resource (evidence_20261214_v1, built independently and checksum-verified)
import sys as _sys
_sys.path.insert(0, str(ROOT / "app/evidence"))
from lookup_evidence import EvidenceLookup
_sys.path.insert(0, str(ROOT / "app"))
import isomap
_EVT = threading.local()


def _ev():
    e = getattr(_EVT, "e", None)
    if e is None:
        e = EvidenceLookup(str(ROOT / "app/evidence/evidence.sqlite"))
        _EVT.e = e
    return e


_EVM = {"support_found": "supports", "no_support_found": "none", "evidence_unavailable": "unknown", "lookup_failure": "failure"}
_PHM = {"previously_reported": "supports", "unreported_prediction": "none", "reference_unavailable": "unknown", "lookup_failure": "failure"}


def attach_evidence(rows, acc, res, pos):
    """Adds compact evidence statuses to ranking rows. Never changes scores or order; failures stay explicit, never negative."""
    try:
        ev = _ev()
    except Exception:
        for r in rows:
            r["factors"] = None; r["refstatus"] = "lookup_failure"
        return rows
    for r in rows:
        try:
            L = ev.lookup(r["kinase"], acc, res, int(pos))["external_biological_evidence"]
        except Exception:
            r["factors"] = None; r["refstatus"] = "lookup_failure"; continue
        ph = L["phosphorylation"]
        recs = ph["records"]
        srcs = sorted({x for rec in recs for x in rec["sources"]})
        pm = sorted({str(x) for rec in recs for x in rec["pmids"]})
        r["factors"] = {
            "known_annotation": {"status": _PHM[ph["status"]], "sources": len(srcs)},
            "interaction": {"status": _EVM[L["interaction"]["status"]], "experimental_score": L["interaction"].get("experimental_score")},
            "localization": {"status": _EVM[L["localization"]["status"]], "shared": L["localization"].get("shared", [])},
            "expression": {"status": _EVM[L["expression"]["status"]], "shared_tissues": len(L["expression"].get("shared_tissues", []))},
        }
        r["refstatus"] = ph["status"]; r["refcov"] = bool(ph["reference_substrate_covered"])
        r["reported"] = len(srcs); r["sources"] = ";".join(srcs); r["refs"] = ";".join(pm[:12])
        r["supporting"] = sum(r["factors"][k]["status"] == "supports" for k in ("localization", "expression", "interaction"))
        r["evaluated"] = sum(r["factors"][k]["status"] in ("supports", "none") for k in ("localization", "expression", "interaction"))
    return rows


# ---- structures actually read by the model (AlphaFold DB models), proxied and cached
import re as _re, hashlib as _hl
from fastapi.responses import Response as _Resp
AFC = ROOT / "data/af_cache"
AFC.mkdir(exist_ok=True)
_STRUC_SHA = pd.read_csv(ATL / "structure_sources.tsv", sep="\t").set_index("accession")["pdb_sha256"].to_dict()
_AFLOCK = threading.Lock()
_UA = {"User-Agent": "Mozilla/5.0 (KinCROSS structure viewer)"}


def _af_file(acc):
    """AlphaFold DB model file AF-<acc>-F1 for a canonical accession or a UniProt isoform (ACC-n); cached on disk."""
    mm = _re.fullmatch(r"([A-Z][A-Z0-9]{5,9})(?:-(\d{1,3}))?", acc or "")
    if not mm:
        raise HTTPException(400, "not a UniProt accession")
    base, isoform = mm.group(1), mm.group(2) is not None
    p, m = AFC / f"AF-{acc}-F1.pdb", AFC / f"AF-{acc}-F1.json"
    if p.exists() and m.exists():
        return p, json.loads(m.read_text())
    with _AFLOCK:
        if p.exists() and m.exists():
            return p, json.loads(m.read_text())
        try:
            with httpx.Client(timeout=40, headers=_UA, follow_redirects=True) as c:
                r = c.get(f"https://alphafold.ebi.ac.uk/api/prediction/{base}")
                if r.status_code == 404:
                    raise HTTPException(404, "AlphaFold DB has no model of this isoform" if isoform else "no AlphaFold model for this accession")
                r.raise_for_status()
                ent = next((e for e in r.json() if e.get("entryId") == f"AF-{acc}-F1"), None)
                if ent is None:
                    raise HTTPException(404, ("AlphaFold DB has no model of this isoform" if isoform else "no single-file AlphaFold model for this protein"))
                raw = c.get(ent["pdbUrl"]).content
        except HTTPException:
            raise
        except Exception as e:
            raise HTTPException(502, f"could not reach the AlphaFold database ({type(e).__name__})")
        meta = {"entry": ent["entryId"], "version": ent.get("latestVersion"), "created": ent.get("modelCreatedDate"),
                "sha256": _hl.sha256(raw).hexdigest(), "bytes": len(raw)}
        p.write_bytes(raw)
        m.write_text(json.dumps(meta))
        return p, meta


def _plddt(p):
    out = {}
    for ln in p.read_text().splitlines():
        if ln.startswith("ATOM") and ln[12:16].strip() == "CA":
            out[int(ln[22:26])] = float(ln[60:66])
    return out


def _iso_provenance(acc, seq_ok, sha):
    """How strongly the displayed isoform model is tied to what the scorer used (never uses a canonical model for an isoform)."""
    if not seq_ok:
        return "mismatch"
    try:
        info = iso_resolve(acc)
    except Exception:
        info = None
    if info and info.get("kind") == "iso1" and info.get("pdb") and _hl.sha256(info["pdb"].encode()).hexdigest() == sha:
        return "exact_scorer_input"       # KinCROSS itself sent this very file to the scorer
    return "sequence_verified"             # same AlphaFold DB entry the scorer retrieves for this accession; sequence identical to UniProt isoform


@app.get("/api/structure")
def structure_info(accession: str, position: int = 0, kinase: int = 0, residue: str = ""):
    accession = accession.strip().upper()
    p, meta = _af_file(accession)
    pl = _plddt(p)
    out = dict(meta)
    out.update({"accession": accession.strip().upper(), "n_residues": len(pl), "mean_plddt": float(np.mean(list(pl.values()))) if pl else None,
                "pdb_url": f"/api/af_pdb/{accession.strip().upper()}", "atlas_sha256": _STRUC_SHA.get(accession.strip().upper())})
    out["matches_atlas_input"] = (out["sha256"] == out["atlas_sha256"]) if out["atlas_sha256"] else None
    seqm = _pdb_seq(p.read_text())
    out["is_isoform"] = bool(_re.fullmatch(r"[A-Z][A-Z0-9]{5,9}-\d+", accession))
    ref = isomap.fetch_isoform_fasta(accession, _ISO_DIR) if out["is_isoform"] else None
    out["sequence_matches_uniprot"] = (seqm == ref) if ref else None
    if out["is_isoform"]:
        out["provenance"] = _iso_provenance(accession, bool(ref) and seqm == ref, out["sha256"])
    else:
        out["provenance"] = "atlas_input" if out["matches_atlas_input"] else ("atlas_mismatch" if out["matches_atlas_input"] is False else "reference_only")
    if position:
        out["residue_at_position"] = seqm[position - 1] if 0 < position <= len(seqm) else None
        out["residue_matches"] = (out["residue_at_position"] == residue.upper()) if residue and out["residue_at_position"] else None
    if position and position in pl:
        lo, hi = max(1, position - 50), min(len(pl), position + 50)
        win = [pl[i] for i in range(lo, hi + 1) if i in pl]
        out.update({"plddt_site": pl[position], "window": [lo, hi], "window_mean_plddt": float(np.mean(win)),
                    "window_masked": int(sum(v < 70 for v in win)), "window_n": len(win)})
    if kinase:
        k = kin[kin.accession == accession.strip().upper()]
        if len(k):
            r = k.iloc[0]
            out["domain"] = {"input": str(r["input"]), "start": int(r["start_1based"]), "end": int(r["used_end_1based"]), "boundary_source": str(r["boundary_source"]),
                             "input_kind": "catalytic_domain" if str(r["input"]) == "domain" else "n_terminal_256"}
            seg = [pl[i] for i in range(int(r["start_1based"]), int(r["used_end_1based"]) + 1) if i in pl]
            out["domain_masked"] = int(sum(v < 70 for v in seg)); out["domain_n"] = len(seg)
            out["input_masked"], out["input_n"] = out["domain_masked"], out["domain_n"]
    return out


@app.get("/api/af_pdb/{acc}")
def af_pdb(acc: str):
    p, meta = _af_file(acc.strip().upper())
    return _Resp(content=p.read_bytes(), media_type="chemical/x-pdb",
                 headers={"Content-Disposition": f'inline; filename="{meta["entry"]}.pdb"', "Cache-Control": "public, max-age=86400"})


_SUG = None
@app.get("/api/suggest")
def suggest(q: str = Query(..., min_length=1, max_length=40)):
    global _SUG
    if _SUG is None:
        kset = set(str(g).upper() for g in kin.gene)
        items = {}
        for acc, g in FACC2GENE.items():
            items[str(g).upper()] = (str(g), acc)
        for g, acc in zip(kin.gene, kin.accession):
            items[str(g).upper()] = (str(g), str(acc))
        _SUG = (sorted(items.items()), kset)
    lst, kset = _SUG
    u = q.strip().upper()
    if not u:
        return []
    out = [{"gene": g, "accession": a, "kinase": k in kset} for k, (g, a) in lst if k.startswith(u)]
    out.sort(key=lambda x: (len(x["gene"]), x["gene"]))
    if len(out) < 8 and u[:1] in "OPQ" and len(u) >= 3:
        pass
    return out[:8]


@app.get("/api/kinases")
def kinases():
    return [{"accession": a, "gene": g, "family": f, "group": gr} for a, g, f, gr in zip(kin.accession, kin.gene, kin.family, kin.group)]


def factors(ki, si):
    kacc, kg = kin.accession.iloc[ki], str(kin.gene.iloc[ki])
    sacc, sg, sp = sites.accession.iloc[si], str(sites.gene.iloc[si]), int(sites.position_1based.iloc[si])
    out = {}
    kl, sl = LOCS.get(kg), LOCS.get(sg)
    if kl is None or sl is None:
        out["localization"] = {"status": "unknown", "detail": "no Human Protein Atlas localization for one of the proteins"}
    else:
        sh = sorted(kl & sl)
        out["localization"] = {"status": "supports" if sh else "against", "shared": sh, "kinase": sorted(kl), "substrate": sorted(sl)}
    if kg in GE and sg in GE:
        kv, sv = EV[GE[kg]], EV[GE[sg]]
        both = int(((kv >= 1) & (sv >= 1)).sum()); sub_t = int((sv >= 1).sum())
        out["expression"] = {"status": "supports" if sub_t and both / sub_t >= 0.5 else "against", "shared_tissues": both,
                             "substrate_tissues": sub_t, "of": len(TISSUES)}
    else:
        out["expression"] = {"status": "unknown", "detail": "gene missing from tissue expression table"}
    pk, ps = ACC2P.get(kacc), ACC2P.get(sacc)
    sc = max(STRING.get((pk, ps), 0), STRING.get((ps, pk), 0)) if pk and ps else None
    out["interaction"] = {"status": "unknown" if sc is None else ("supports" if sc >= 0.15 else "none"), "experimental_score": sc}
    k = KNOWN.get((kacc, sacc, sp))
    out["known_annotation"] = {"status": "supports" if k else "none", "sources": k or 0}
    return out


def _site_raw(accession, site, limit=20):
    _r = resolve_protein(accession)
    _f = None
    if _r is None:
        _f = full_resolve(accession)
        if _f is None:
            raise HTTPException(404, f"protein '{accession}' not found in the atlas (use a human gene symbol such as GSK3B or a UniProt ID such as P49841)")
    try:
        pos = int(site[1:]); res = site[0].upper()
    except Exception:
        raise HTTPException(400, "site must look like T161")
    si = SITE_IDX.get((_r, pos)) if _r else None
    if si is None:
        _f = _f or full_resolve(_r)
        fs = full_site_response(_f, pos, res, limit) if _f else None
        if fs is None:
            raise HTTPException(404, "site not in atlas (reviewed human S/T/Y sites only)")
        return fs
    accession = _r
    if sites.site.iloc[si][0] != res:
        raise HTTPException(400, f"residue at {accession}:{pos} is {sites.site.iloc[si][0]}, not {res}")
    col = np.asarray(S[:, si], dtype=np.float32)
    centred = col - KM
    z = (centred - centred.mean()) / (centred.std() + 1e-9)
    order = np.argsort(-centred)[:limit]
    rows = []
    for rank, ki in enumerate(order, 1):
        row = np.asarray(S[ki, :])
        pct = float((row < col[ki]).mean() * 100)
        f = factors(ki, si)
        counted = [f[k]["status"] for k in ("localization", "expression", "interaction")]
        rows.append({"rank": rank, "kinase": kin.accession.iloc[ki], "gene": kin.gene.iloc[ki], "family": kin.family.iloc[ki],
                     "score": float(col[ki]), "z_across_kinases": float(z[ki]), "percentile_among_kinase_sites": pct,
                     "factors": f, "supporting": sum(s == "supports" for s in counted), "evaluated": sum(s != "unknown" for s in counted),
                     "refcov": str(sites.accession.iloc[si]) in KNOWN_SUBS, "reported": f["known_annotation"]["sources"] if f["known_annotation"]["status"] == "supports" else 0,
                     "sources": KNOWN_SRC.get((kin.accession.iloc[ki], sites.accession.iloc[si], int(sites.position_1based.iloc[si])), ""), "refs": KNOWN_REF.get((kin.accession.iloc[ki], sites.accession.iloc[si], int(sites.position_1based.iloc[si])), "")})
    obs = [o for o in OBS if o["substrate"] == accession and o["site"] == site.upper()]
    return {"site": {"accession": accession, "gene": str(sites.gene.iloc[si]), "site": site.upper(), "window": str(sites.sequence.iloc[si]),
                     "plddt_site": float(CONF[0, si]), "plddt_local_median": float(CONF[1, si])},
            "ranking": rows, "structures": [{k: o[k] for k in ("pdb", "enzyme", "kinase", "state", "note", "resolution_angstrom", "contacts")} for o in obs],
            "model": RELEASE_NAME, "validation_note": "see /api/validation"}



import math as _math
def _clean(o):
    if isinstance(o, float):
        return o if _math.isfinite(o) else None
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    return o


@app.get("/api/site")
def site(accession: str, site: str, limit: int = Query(20, ge=1, le=400)):
    out = _site_raw(accession, site, limit)
    st_ = out.get("site", {})
    m_ = _re.fullmatch(r"([STY])(\d+)", str(st_.get("site", "")))
    if m_ and st_.get("accession"):
        attach_evidence(out["ranking"], st_["accession"], m_.group(1), int(m_.group(2)))
    return _clean(out)


@app.get("/api/protein")
def protein(q: str):
    acc = resolve_protein(q)
    _f = full_resolve(acc or q)
    if _f is not None:
        a = FIDX[_f]; st, sp = int(F_START[a]), int(F_STOP[a])
        ii = np.nonzero(F_VALID[st:sp] == 1)[0] + st
        g = FACC2GENE.get(_f, _f)
        return {"accession": _f, "gene": g, "n_sites": int(len(ii)), "source": "atlas" if acc else "fullproteome",
                "sites": [{"site": f"{F_RES[i]}{int(F_POS[i])}", "position": int(F_POS[i])} for i in sorted(ii, key=lambda k: int(F_POS[k]))]}
    if acc is None:
        raise HTTPException(404, f"protein '{q}' not found in the atlas (reviewed human proteins with S/T/Y sites)")
    m = sites[sites.accession == acc]
    return {"accession": acc, "gene": str(m.gene.iloc[0]), "n_sites": int(len(m)),
            "sites": [{"site": str(r.site), "position": int(r.position_1based)} for r in m.sort_values("position_1based").itertuples()]}


def resolve_kinase(q):
    q = (q or "").strip()
    if q in KIN_IDX:
        return KIN_IDX[q]
    m = kin.index[kin.gene.astype(str).str.upper() == q.upper()]
    return int(m[0]) if len(m) else None


@app.get("/api/protein_info")
def protein_info(accession: str):
    """Full protein name from the offline evidence resource (no outside request)."""
    a = accession.strip()
    if not _re.fullmatch(r"[A-Z][A-Z0-9]{5,9}(-\d{1,3})?", a):
        raise HTTPException(400, "not a UniProt accession")
    return {"accession": a, "name": _pname(a), "isoform_of": a.rsplit("-", 1)[0] if "-" in a else None}


@app.get("/api/kinase")
def kinase(q: str):
    ki = resolve_kinase(q)
    if ki is None:
        raise HTTPException(404, f"kinase '{q}' is not one of the {len(kin)} kinases in the atlas (use a gene symbol such as CDK2 or a UniProt ID such as P24941)")
    return {"accession": str(kin.accession.iloc[ki]), "gene": str(kin.gene.iloc[ki]), "family": str(kin.family.iloc[ki]), "group": str(kin.group.iloc[ki])}


@app.get("/api/kinase_sites")
def kinase_sites(kinase: str, protein: str):
    """All scored S/T/Y sites of one protein, ranked for one kinase."""
    ki = resolve_kinase(kinase)
    if ki is None:
        raise HTTPException(404, f"kinase '{kinase}' is not one of the {len(kin)} kinases in the atlas")
    acc = resolve_protein(protein)
    _f = full_resolve(acc or protein)
    if _f is not None:
        if ki not in P2F:
            raise HTTPException(404, f"{kinase} is not in the extended precomputed matrix, so it was not precomputed for this protein")
        a = FIDX[_f]; st, sp = int(F_START[a]), int(F_STOP[a])
        with _FLOCK:
            seg = np.asarray(F_E[P2F[ki], st:sp], dtype=np.float32)
        okm = (F_VALID[st:sp] == 1) & ~np.isnan(seg)
        idx = np.nonzero(okm)[0]
        row = np.asarray(S[ki, :], dtype=np.float32)
        kacc = str(kin.accession.iloc[ki])
        order = idx[np.argsort(-seg[idx])]
        out = []
        for rank, o in enumerate(order, 1):
            sp_ = int(F_POS[st + o])
            out.append({"rank": rank, "site": f"{F_RES[st + o]}{sp_}", "position": sp_, "window": full_window(_f, sp_), "score": float(seg[o]),
                        "percentile_among_kinase_sites": float((row < seg[o]).mean() * 100), "known": bool(KNOWN.get((kacc, _f, sp_))),
                        **live_reference(kacc, _f, str(F_RES[st + o]), sp_, "")})
        return {"source": "atlas" if acc else "fullproteome",
                "kinase": {"accession": kacc, "gene": str(kin.gene.iloc[ki]), "family": str(kin.family.iloc[ki])},
                "protein": {"accession": _f, "gene": FACC2GENE.get(_f, _f), "n_sites": int(len(idx)), "name": _pname(_f)}, "sites": out,
                "note": "Sites on this protein are ranked by the model's score for this kinase. For seven well-studied kinases (CDK2, MAPK1, AKT1, PRKACA, CSNK2A1, GSK3B, SRC) the median previously reported substrate site ranks at the 94th-98th percentile of its own protein's sites; reported substrates may overlap the training data."}
    if acc is None:
        raise HTTPException(404, f"protein '{protein}' not found in the atlas (use a human gene symbol such as GSK3B or a UniProt ID)")
    ii = np.where(sites.accession.values == acc)[0]
    row = np.asarray(S[ki, :], dtype=np.float32)
    sc = row[ii]
    order = np.argsort(-sc)
    kacc = str(kin.accession.iloc[ki])
    out = []
    for rank, o in enumerate(order, 1):
        si = int(ii[o]); sp = int(sites.position_1based.iloc[si])
        out.append({"rank": rank, "site": str(sites.site.iloc[si]), "position": sp, "window": str(sites.sequence.iloc[si]), "score": float(row[si]),
                    "percentile_among_kinase_sites": float((row < row[si]).mean() * 100), "known": bool(KNOWN.get((kacc, acc, sp))),
                    **live_reference(kacc, acc, str(sites.site.iloc[si])[0], sp, "")})
    return {"kinase": {"accession": kacc, "gene": str(kin.gene.iloc[ki]), "family": str(kin.family.iloc[ki])},
            "protein": {"accession": acc, "gene": str(sites.gene.iloc[ii[0]]), "n_sites": int(len(ii)), "name": _pname(acc)}, "sites": out,
            "note": "Sites on this protein are ranked by the model's score for this kinase. For seven well-studied kinases (CDK2, MAPK1, AKT1, PRKACA, CSNK2A1, GSK3B, SRC) the median previously reported substrate site ranks at the 94th-98th percentile of its own protein's sites; reported substrates may overlap the training data."}


@app.get("/api/validation")
def validation():
    """Contextual-evidence evaluation (presentation only; numbers come unchanged from the stored test results)."""
    lab = {"factors_only_noSTRING": "Localisation and expression without the KinCROSS score",
           "kincross+localization": "KinCROSS + subcellular localisation",
           "kincross+expression": "KinCROSS + tissue expression",
           "kincross+all_noSTRING": "KinCROSS + localisation + expression",
           "kincross+STRING(circularity risk)": "KinCROSS + protein interaction (STRING, experimental evidence)",
           "kincross+all_withSTRING": "KinCROSS + localisation + expression + interaction"}
    ctl = {"CONTROL kincross+kinase_fame": "KinCROSS + kinase annotation count and STRING degree (control)",
           "kincross+kinase_fame+STRING": "KinCROSS + control + STRING interaction evidence"}
    def row(label, v):
        return {"label": label, "delta_auroc": round(v["delta_vs_kincross"], 3), "ci95": [round(x, 3) for x in v["ci95"]], "auroc": round(v["auc"], 3)}
    rows = [row(lab[k], v) for k, v in VALID_EXP["models"].items() if k in lab]
    rows += [row(ctl[k], v) for k, v in VALID_CTRL["models"].items() if k in ctl]
    return {"design": f"Post-hoc analysis (not preregistered and not an independent benchmark). Task: rank the known kinase among the 397 kinases at each site (AUROC per site, averaged). "
                      f"{VALID['n_sites']:,} sites in {VALID['n_proteins']:,} proteins ({VALID['n_pairs']:,} OmniPath kinase-site pairs). None of these pairs is a positive record in any frozen training, validation or test partition. "
                      "However, the proteins are not all unseen: 633 of the 1,987 proteins (1,212 of the 5,495 sites) are absent from the data actually used to train the networks, and 505 are absent from all three frozen partitions; the others appeared in training with other sites or kinases. "
                      "Five-fold cross-validation grouped by substrate protein; 95% intervals by bootstrap over proteins.",
            "n_sites": VALID["n_sites"], "n_proteins": VALID["n_proteins"], "n_pairs": VALID["n_pairs"], "kincross_only_auroc": round(VALID["kincross_only_auc"], 3),
            "rows": rows,
            "estimands": "AUROC column: every site counts equally. Change in AUROC column: every protein counts equally (average over proteins), intervals by resampling proteins. The two weightings give different numbers: for STRING interaction the change is +0.041 averaged over proteins and +0.054 with sites weighted equally (0.842 versus 0.788).",
            "reading": "Localisation and expression add less than 0.01 AUROC. STRING interaction adds +0.04 (protein-weighted; +0.054 site-weighted). A control built from two literature-bias features, the kinase's annotation count and its STRING interaction degree (both log-transformed), adds +0.11 on its own (AUROC 0.903). Adding STRING interaction evidence to that control adds a further +0.014 (protein-weighted, 95% interval 0.012 to 0.017) or +0.017 (site-weighted, 0.015 to 0.020). "
                       "These controls reflect how well studied a kinase is, not biology, so the gains should not be read as evidence of mechanism.",
            "limits": ["Interaction evidence may be inflated: well-studied kinase-substrate pairs are over-represented in interaction assays.",
                       "External evidence is shown as context only. It does not change prediction scores or rankings, is not model attribution, and is not a mechanism for the site.",
                       "The expression feature used in this evaluation differs from the rule behind the expression statement shown on the website."]}


class PredictReq(BaseModel):
    kinase: str
    substrate: str = ""            # UniProt accession (isoforms allowed) or human gene symbol
    sequence: str = ""             # alternative: pasted amino-acid sequence
    structure: str = ""            # alternative: PDB-format text of an uploaded structure
    structure_kind: str = "predicted"
    chain: str = "A"
    mutations: list[str] = []      # e.g. ["R175H"], applied on the substrate
    position: int          # 1-based (for an uploaded structure: residue number in the file)
    residue: str = ""


@app.get("/api/status")
async def status():
    try:
        async with httpx.AsyncClient(timeout=3) as c:
            r = await c.get(SCORER + "/health")
        return {"scorer": "online" if r.status_code == 200 else "error", "detail": r.json() if r.status_code == 200 else None}
    except Exception:
        return {"scorer": "offline"}


@app.post("/api/predict")
async def predict(req: PredictReq, request: Request):
    if req.position < 1:
        raise HTTPException(400, "position is 1-based")
    if req.residue and (len(req.residue) != 1 or req.residue.upper() not in "STY"):
        raise HTTPException(400, "residue must be S, T or Y (or left empty)")
    if len(req.sequence) > 6000:
        raise HTTPException(400, "The pasted sequence is too long: the limit is 6,000 characters including any FASTA header (5,700 residues).")
    if len(req.structure) > 6_000_000 or len(req.sequence) > 10_000 or len(req.substrate) > 200 or len(req.mutations) > 20:
        raise HTTPException(413, "input too large")
    _payload, _iinfo = await _iso_prepare({"kinase": req.kinase, "substrate": req.substrate, "sequence": req.sequence,
                                           "structure": req.structure, "structure_kind": req.structure_kind, "chain": req.chain,
                                           "mutations": req.mutations, "position": req.position, "residue": req.residue.upper()})
    try:
        # forward the visitor address so the scorer rate-limits per user (XFF trusted only from a local reverse proxy)
        peer = request.client.host if request.client else ""
        user_ip = (request.headers.get("x-forwarded-for", "").split(",")[0].strip() or peer) if peer in ("127.0.0.1", "::1") else peer
        async with httpx.AsyncClient(timeout=60) as c:
            r = await c.post(SCORER + "/score", json=_payload, headers={"X-Forwarded-For": user_ip})
    except Exception:
        raise HTTPException(503, "The live prediction service is offline. The Explore atlas is still available.")
    if r.status_code != 200:
        try:
            detail = r.json().get("detail", "scorer error")
        except Exception:
            detail = "scorer error"
        raise HTTPException(r.status_code, detail)
    d = _iso_fix(r.json(), _iinfo)
    ki = KIN_IDX.get(d.get("kinase_accession", req.kinase))
    pct = None
    if ki is not None:
        pct = float((np.asarray(S[ki, :]) < d["logit"]).mean() * 100)
    mode = d.get("embedding_mode", "")
    comparable = mode in ("atlas_store", "alphafold_computed", "alphafold_cached")
    # reference status (OmniPath) only when the substrate was given by name/accession; never touches the score
    sacc = d.get("substrate_accession")
    ref = {"refstatus": "not_checked", "ref_basis": "", "mapped_to": None, "map_method": None}
    sgene = None
    try:
        if sacc and not req.mutations and not req.sequence and not req.structure:
            _ctx = None
            if "-" in sacc:   # isoform: same mapping as Explore (iso_context validates the UniProt isoform sequence against what the scorer scored)
                _ctx = await run_in_threadpool(iso_context, sacc, d.get("substrate_length"),
                                               [{"position": req.position, "residue": d.get("residue", ""), "motif": d.get("motif")}])
            ref = await run_in_threadpool(live_reference, d.get("kinase_accession", ""), sacc, d.get("residue", ""), req.position, d.get("motif") or "", _ctx)
            _bp = _ev().protein(sacc.rsplit("-", 1)[0] if "-" in sacc else sacc)
            sgene = (_bp or {}).get("gene")
    except Exception:
        pass
    return {**ref, "substrate_gene": sgene, "n_reference_sites": int(S.shape[1]), "kinase": req.kinase, "substrate": req.substrate or None, "position": req.position, "residue": d.get("residue", req.residue.upper()),
            "logit": d["logit"], "seed_logits": d["seed_logits"], "percentile_among_kinase_sites": pct,
            "kinase_gene": d.get("kinase_gene"), "kinase_accession": d.get("kinase_accession"), "kinase_input": d.get("kinase_input"),
            "substrate_accession": d.get("substrate_accession"), "substrate_length": d.get("substrate_length"), "motif": d.get("motif"),
            "embedding_mode": mode, "atlas_comparable": comparable, "site_plddt": d.get("site_plddt"), "notes": d.get("notes", []),
            "model_note": "Same three-model ensemble as the atlas. Scores are uncalibrated compatibility scores. "
                          + ("The substrate input was built in the same way as for the atlas (AlphaFold structure and sequence)."
                             if comparable else "The substrate input is not the standard atlas input (see the notes above), so treat the score as an estimate.")}


def explain_text(g, row):
    f = row["factors"]; parts = [f"{row['gene']} ranks #{row['rank']} of {len(kin)} kinases for this site on sequence fit "
                                 f"(top {100 - row['percentile_among_kinase_sites']:.1f}% of its own sites)."]
    if f["known_annotation"]["status"] == "supports":
        parts.append(f"The pair is already annotated in {f['known_annotation']['sources']} curated source(s).")
    loc = f["localization"]
    parts.append({"supports": f"They share a compartment ({', '.join(loc.get('shared', [])[:3])}).",
                  "against": "They have no shared annotated compartment, which does not rule it out.",
                  "unknown": "Localization is unknown for one of them."}[loc["status"]])
    it = f["interaction"]
    if it["status"] == "supports":
        parts.append(f"Interaction assays link the two proteins (score {it['experimental_score']:.2f}).")
    return " ".join(parts)


def explain_text2(L):
    E = L["external_biological_evidence"]; out = []
    ph = E["phosphorylation"]; recs = ph["records"]
    if ph["status"] == "previously_reported":
        srcs = sorted({x for r in recs for x in r["sources"]})
        out.append(f"Reported annotation: this exact kinase and site appear in the reference annotations ({len(srcs)} resource label{'s' if len(srcs) != 1 else ''}: {', '.join(srcs[:6])}{'…' if len(srcs) > 6 else ''}). This is a source annotation, not independent confirmation.")
        pm = sorted({str(x) for r in recs for x in r["pmids"]})
        if pm:
            out.append("PubMed IDs found in the source references: " + ", ".join(pm[:8]) + ("…" if len(pm) > 8 else "") + ".")
    elif ph["status"] == "unreported_prediction":
        out.append("No exact record of this kinase at this site in the reference annotations, although the protein has other recorded sites. That does not mean the pair is new or untested.")
    elif ph["status"] == "reference_unavailable":
        out.append("The reference annotations hold no phosphorylation records for this protein, so they cannot say whether the pair is known.")
    else:
        out.append("The reference check could not be completed: " + ph["detail"] + ".")
    lo = E["localization"]
    out.append({"support_found": f"Shared annotated location: {', '.join(lo.get('shared', [])[:4])} (Human Protein Atlas, gene level).",
                "no_support_found": "No supporting annotation found: no shared annotated location. This does not show they cannot meet.",
                "evidence_unavailable": "Location annotation is unavailable for one of the two proteins.",
                "lookup_failure": "Location could not be checked (identifier mapping problem)."}[lo["status"]])
    it = E["interaction"]
    out.append({"support_found": f"Experimental association in STRING (score {it.get('experimental_score', 0):.2f}). This is a functional association and does not show direct binding.",
                "no_support_found": "No supporting annotation found in STRING's experimental channel.",
                "evidence_unavailable": "STRING information is unavailable for this pair.",
                "lookup_failure": "STRING could not be checked (identifier mapping problem)."}[it["status"]])
    ex = E["expression"]
    if ex["status"] == "support_found":
        out.append(f"Shared tissue expression: both genes are expressed in {len(ex['shared_tissues'])} of the {len(ex['substrate_expressed_tissues'])} tissues where the substrate is expressed (Human Protein Atlas RNA). This is tissue-level overlap, not expression in the same cell or kinase activity.")
    elif ex["status"] == "no_support_found":
        out.append("No supporting annotation found: little overlap in tissue expression.")
    else:
        out.append("Tissue expression is unavailable for one of the two proteins.")
    out.append("These items are background context. They did not change the model's score or ranking.")
    return "\n".join(out)


@app.get("/api/explain")
def explain(accession: str, site: str, kinase: str):
    m = _re.fullmatch(r"([STY])(\d+)", site.strip().upper())
    if not m:
        raise HTTPException(400, "site must look like S9")
    k = kinase.strip()
    if k not in KIN_IDX:
        g = kin[kin.gene.str.upper() == k.upper()]
        if not len(g):
            raise HTTPException(404, "unknown kinase")
        k = str(g.accession.iloc[0])
    L = _ev().lookup(k, accession.strip(), m.group(1), int(m.group(2)))
    return _clean({"text": explain_text2(L), "evidence": L["external_biological_evidence"], "limitations": L["limitations"],
                   "generated_from": "offline evidence resource evidence_20261214_v1 (template, no language model)"})


def site_api(accession, site_):
    return globals()["site"](accession, site_, 100)


# ---------------------------------------------------------------- live fallback for proteins outside the atlas (2026-12-13)
async def _scorer_post(path, body, request):
    body, _iinfo = await _iso_prepare(body, rank=True)
    peer = request.client.host if request.client else ""
    user_ip = (request.headers.get("x-forwarded-for", "").split(",")[0].strip() or peer) if peer in ("127.0.0.1", "::1") else peer
    try:
        async with httpx.AsyncClient(timeout=120) as c:
            r = await c.post(SCORER + path, json=body, headers={"X-Forwarded-For": user_ip})
    except Exception:
        raise HTTPException(503, "The live prediction service is offline. Precomputed results still work for proteins in the atlas.")
    if r.status_code != 200:
        try:
            detail = r.json().get("detail", "scorer error")
        except Exception:
            detail = "scorer error"
        raise HTTPException(r.status_code, detail)
    return _iso_fix(r.json(), _iinfo)


LIVE_NOTE = ("Scored on request by the same model as the atlas. Scores are uncalibrated compatibility scores; they rank molecular fit, not which enzyme acts in a cell. "
             "Reference annotations are shown for canonical proteins; for isoforms only a reference status is shown, and it is a transferred annotation from the canonical protein, never isoform-specific evidence.")


@app.get("/api/live_site")
async def live_site(protein: str, site: str, request: Request, limit: int = Query(20, ge=1, le=400)):
    """One site on any human protein (name or UniProt ID) -> kinases ranked by fit. Same centring as the atlas ranking."""
    try:
        pos = int(site[1:]); res = site[0].upper()
    except Exception:
        raise HTTPException(400, "site must look like T161")
    d = await _scorer_post("/rank-kinases", {"substrate": protein.strip(), "position": pos, "residue": res}, request)
    raw = np.full(len(kin), np.nan, dtype=np.float32)
    seeds = {}
    for k in d["kinases"]:
        ki = KIN_IDX.get(k["kinase_accession"])
        if ki is not None:
            raw[ki] = k["logit"]; seeds[ki] = k["seed_logits"]
    if np.isnan(raw).any():
        raise HTTPException(500, "scorer returned an incomplete kinase list")
    centred = raw - KM
    z = (centred - centred.mean()) / (centred.std() + 1e-9)
    order = np.argsort(-centred)[:limit]
    rows = []
    for rank, ki in enumerate(order, 1):
        ki = int(ki)
        pct = float((np.asarray(S[ki, :]) < raw[ki]).mean() * 100)
        rows.append({"rank": rank, "kinase": str(kin.accession.iloc[ki]), "gene": str(kin.gene.iloc[ki]), "family": str(kin.family.iloc[ki]),
                     "score": float(raw[ki]), "z_across_kinases": float(z[ki]), "percentile_among_kinase_sites": pct, "factors": None,
                     "supporting": 0, "evaluated": 0, "seed_spread": float(max(seeds[ki]) - min(seeds[ki])),
                     "refcov": d.get("substrate_accession") in KNOWN_SUBS, "reported": KNOWN.get((str(kin.accession.iloc[ki]), d.get("substrate_accession"), int(pos)), 0),
                     "sources": KNOWN_SRC.get((str(kin.accession.iloc[ki]), d.get("substrate_accession"), int(pos)), ""), "refs": KNOWN_REF.get((str(kin.accession.iloc[ki]), d.get("substrate_accession"), int(pos)), "")})
    acc = d.get("substrate_accession")
    g = sites.gene[sites.accession == acc]
    mode = d.get("embedding_mode", "")
    _res = {"source": "live", "embedding_mode": mode, "atlas_comparable": mode in ("atlas_store", "alphafold_computed", "alphafold_cached"),
            "site": {"accession": acc, "gene": str(g.iloc[0]) if len(g) else protein.strip().upper(), "site": f"{d['residue']}{pos}", "window": d.get("motif"),
                     "plddt_site": None, "plddt_local_median": None, "length": d.get("substrate_length")},
            "ranking": rows, "structures": [], "notes": d.get("notes", []), "model": RELEASE_NAME, "live_note": LIVE_NOTE}
    _res["site"]["name"] = await run_in_threadpool(_pname, acc)
    _res["site"]["isoform_of"] = acc.rsplit("-", 1)[0] if acc and "-" in acc else None
    if acc and "-" in acc:
        # Isoform: the evidence resource is canonical-only, so no STRING/localisation/expression badges are shown for it (never presented
        # as isoform evidence). Only the reference status is reported, mapped to the canonical protein when the mapping is reliable.
        ctx = await run_in_threadpool(iso_context, acc, d.get("substrate_length"), [{"position": pos, "residue": str(d["residue"]), "motif": d.get("motif")}])
        _res["site"]["map_method"] = ctx.get("method")
        for r in _res["ranking"]:
            r.update(live_reference(r["kinase"], acc, str(d["residue"]), int(pos), d.get("motif"), ctx))
            r["factors"] = None
            r["reported"] = 0; r["sources"] = ""; r["refs"] = ""; r["refcov"] = r["refstatus"] != "reference_unavailable"
    else:
        attach_evidence(_res["ranking"], acc, str(d["residue"]), int(pos))
    return _res



_REFCOV = {}
_ISO_DIR = ROOT / "data/iso_cache"
_ISOCTX = {}
_ISOLOCK = threading.Lock()


_NAMES_F = ROOT / "data/iso_cache/protein_names.json"
_NAMES_LOCK = threading.Lock()
_NAMES = None
_NAME_MISS = {}


def _pname(acc):
    """Full protein name (UniProt recommended name; an isoform gets the name of its canonical protein). The evidence resource holds no
    names, so each accession is fetched ONCE from UniProt by the server (public accession only) and kept in a local cache file;
    this replaces the browser-side UniProt request the page used before. Returns None when unavailable. Never affects scores."""
    global _NAMES
    try:
        base = acc.rsplit("-", 1)[0] if acc and "-" in acc else acc
        if not base or not _re.fullmatch(r"[A-Z][A-Z0-9]{5,9}", base):
            return None
        with _NAMES_LOCK:
            if _NAMES is None:
                try:
                    _NAMES = json.loads(_NAMES_F.read_text())
                except Exception:
                    _NAMES = {}
            if base in _NAMES:
                return _NAMES[base] or None
            if time.time() - _NAME_MISS.get(base, 0) < 300:
                return None
        try:
            req = urllib.request.Request(f"https://rest.uniprot.org/uniprotkb/{base}.json?fields=protein_name", headers={"User-Agent": "kincross-lab-server"})
            j = json.loads(urllib.request.urlopen(req, timeout=6).read().decode())
            pdsc = j.get("proteinDescription", {})
            nm = ((pdsc.get("recommendedName") or {}).get("fullName") or {}).get("value") or (((pdsc.get("submissionNames") or [{}])[0].get("fullName") or {}).get("value")) or ""
        except Exception:
            with _NAMES_LOCK:
                _NAME_MISS[base] = time.time()
            return None
        with _NAMES_LOCK:
            _NAMES[base] = nm
            try:
                _NAMES_F.parent.mkdir(parents=True, exist_ok=True)
                tmp = _NAMES_F.with_suffix(".tmp"); tmp.write_text(json.dumps(_NAMES)); tmp.replace(_NAMES_F)
            except Exception:
                pass
        return nm or None
    except Exception:
        return None


def iso_context(acc, length, sites):
    """Full-length alignment context for an isoform accession (ACC-n). The isoform sequence (UniProt) is used only if it
    reproduces what the scorer returned (same length; every returned site, residue and 7+1+7 window identical); otherwise the
    older exact-15-residue-window rule is the fallback. Never touches scores."""
    ev = _ev()
    base = acc.rsplit("-", 1)[0]
    bp = ev.protein(base)
    csq = bp["sequence"] if bp else None
    ctx = {"base": base, "csq": csq, "map": None, "method": "window_15mer"}
    if not csq:
        return ctx
    with _ISOLOCK:
        hit = _ISOCTX.get(acc)
    if hit is None:
        seq = isomap.fetch_isoform_fasta(acc, _ISO_DIR)
        if seq and isomap.matches_scorer(seq, length, sites):
            hit = isomap.map_positions(csq, seq)
            with _ISOLOCK:
                _ISOCTX[acc] = hit
    if hit is not None:
        ctx.update(map=hit, method="full_length_alignment")
    return ctx


_ISO1MAP = None
_ISORES = {}
_AFLOCK2 = threading.Lock()
_THREE = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V"}


class Iso1Error(Exception):
    def __init__(self, msg, acc, seq):
        self.msg, self.acc, self.seq = msg, acc, seq


@app.exception_handler(Iso1Error)
async def _iso1_handler(request: Request, exc: Iso1Error):
    return JSONResponse({"detail": exc.msg, "code": "iso1_no_model", "accession": exc.acc, "sequence": exc.seq}, status_code=400)


def _iso_canon_map():
    """{ACC: canonical isoform id} for reviewed human entries whose isoform 1 is NOT the canonical (displayed) isoform
    (data/iso_canon_map.json, built from UniProt by tests_local/build_iso_canon_map.py)."""
    global _ISO1MAP
    if _ISO1MAP is None:
        try:
            _ISO1MAP = json.loads((ROOT / "data/iso_canon_map.json").read_text())["canonical_isoform_of_entries_where_isoform1_differs"]
        except Exception:
            _ISO1MAP = {}
    return _ISO1MAP


def _iso_pdb(acc):
    """AlphaFold DB model AF-<acc>-F1 of an isoform, through the same retrieval and cache as the structure viewer; None if unavailable."""
    try:
        return _af_file(acc)[0].read_text()
    except HTTPException:
        return None


def _pdb_seq(pdb):
    seen, out = set(), []
    for ln in pdb.splitlines():
        if ln.startswith("ATOM") and ln[12:16].strip() == "CA" and ln[21] == "A":
            k = ln[22:27]
            if k not in seen:
                seen.add(k); out.append(_THREE.get(ln[17:20], "X"))
    return "".join(out)


def iso_resolve(name):
    """UniProt's canonical sequence is usually, but not always, isoform 1 (365 of 10,683 reviewed human entries with isoforms; 3.4%).
    The scorer treats 'ACC-1' as the canonical sequence, which is wrong for those entries, and an isoform that IS the canonical one
    (e.g. ACC-3) has no AlphaFold entry of its own. Resolution (uses the existing scoring pipeline; changes no score):
      - 'ACC-n' that is the canonical isoform -> scored as the plain accession ('canonical');
      - 'ACC-1' that is not canonical -> its own AlphaFold DB model is sent through the scorer's structure input ('iso1'), which gives
        bit-identical scores to a named accession (checked on P04637-2 and P10636-2); if no verified model exists -> Iso1Error
        (clear message plus the isoform sequence for sequence-only prediction on the Predict page);
      - anything else -> None (normal path)."""
    m = _re.fullmatch(r"([A-Z0-9]{6,10})-(\d+)", (name or "").strip().upper())
    if not m:
        return None
    base, n = m.group(1), m.group(2)
    acc = f"{base}-{n}"
    disp = _iso_canon_map().get(base)
    if not disp:
        return None
    if acc == disp:
        return {"kind": "canonical", "base": base, "acc": acc, "disp": disp}
    if n != "1":
        return None
    if acc in _ISORES:
        hit = _ISORES[acc]
    else:
        seq1 = isomap.fetch_isoform_fasta(acc, _ISO_DIR)
        pdb = _iso_pdb(acc) if seq1 else None
        ok = bool(pdb and seq1 and _pdb_seq(pdb) == seq1)
        hit = {"kind": "iso1", "base": base, "acc": acc, "disp": disp, "pdb": pdb, "seq": seq1} if ok else {"fail": True, "seq": seq1}
        _ISORES[acc] = hit
    if hit.get("fail"):
        raise Iso1Error(f"{acc} is isoform 1 in UniProt but differs from the canonical sequence of {base} (the canonical isoform is {disp}), and no verified AlphaFold "
                        f"model of isoform 1 is available, so it cannot be scored by name. Use {base} for the canonical protein, or run a sequence-only prediction with the isoform 1 sequence.",
                        acc, hit.get("seq"))
    return hit


def _trim_pdb(pdb):
    """Backbone + CB atoms only. Scores are bit-identical to the full file (checked on P34998-1, Q9ULZ0-1, Q9UM54-1); needed because the
    scorer's ranking endpoints accept at most 300,000 bytes."""
    return "\n".join(l for l in pdb.splitlines() if l.startswith("ATOM") and l[12:16].strip() in ("N", "CA", "C", "O", "CB")) + "\nEND\n"


async def _iso_prepare(body, rank=False):
    info = await run_in_threadpool(iso_resolve, body.get("substrate", ""))
    if not info:
        return body, None
    b = dict(body)
    if info["kind"] == "canonical":
        b["substrate"] = info["base"]
    else:
        pdb = _trim_pdb(info["pdb"]) if rank else info["pdb"]
        if rank and len(pdb) > 285_000:
            raise Iso1Error(f"{info['acc']} is isoform 1 in UniProt but differs from the canonical sequence of {info['base']} (the canonical isoform is {info['disp']}). "
                            f"Its model is too large for the whole-protein ranking views, so it cannot be ranked by name. Use {info['base']} for the canonical protein, "
                            "or run a sequence-only prediction with the isoform 1 sequence.", info["acc"], info["seq"])
        b.update(substrate="", sequence="", structure=pdb, structure_kind="predicted", chain="A")
    return b, info


def _iso_fix(d, info):
    if not info:
        return d
    notes = list(d.get("notes") or [])
    if info["kind"] == "canonical":
        notes.append(f"{info['acc']} is the canonical isoform of {info['base']} (UniProt), so it was scored as {info['base']}; its numbering is the canonical numbering.")
    else:
        d["substrate_accession"] = info["acc"]
        d["embedding_mode"] = "alphafold_computed"
        d.setdefault("substrate_length", len(info["seq"]))
        notes.append(f"Isoform 1 of {info['base']} differs from the canonical sequence (the canonical isoform is {info['disp']}). It was scored from its own AlphaFold model AF-{info['acc']}-F1, "
                     f"supplied through the structure input, which gives the same score as a named accession (identical on P04637-2 and P10636-2). Positions are numbered as in isoform 1.")
    d["notes"] = notes
    return d


def live_reference(kacc, acc, residue, pos, motif, ctx=None):
    """Reference status for ONE site (touches no score or ranking). Statuses:
    previously_reported / unreported_prediction / reference_unavailable (substrate has no records in OmniPath)
    lookup_failure (technical: unknown accession, residue/coordinate mismatch, error)  /  not_checked (no reliable mapping, no accession).
    Exact accessions follow the offline evidence resource's rules. Isoforms (ACC-n) are never looked up directly: a site is mapped
    to the canonical protein by full-length alignment (identity blocks, 7 identical residues of context each side; see isomap.py)
    or, if the isoform sequence could not be verified against the scorer, by an exact unique 15-residue window. OmniPath holds no
    isoform-specific records, so a mapped hit is always a transfer from the canonical protein, never direct isoform evidence."""
    out = {"refstatus": "not_checked", "ref_basis": "", "mapped_to": None, "map_method": None}
    try:
        if not acc or not kacc:
            return out
        if residue not in ("S", "T", "Y") or int(pos) < 1:
            out["refstatus"] = "lookup_failure"
            return out
        ev = _ev()
        ref_acc, cpos, basis = acc, int(pos), "exact_accession"
        if "-" in acc:
            if not ctx or not ctx.get("csq"):
                return out
            sq0 = ctx["csq"]; cpos0 = 0
            if ctx.get("map") is not None:
                mp = ctx["map"]
                cpos0 = mp[int(pos)] if int(pos) < len(mp) else 0
            else:
                m = _re.fullmatch(r"([A-Z]{7})\[([STY])\]([A-Z]{7})", motif or "")
                if m and m.group(2) == residue:
                    probe = m.group(1) + m.group(2) + m.group(3)
                    i0 = sq0.find(probe)
                    if i0 >= 0 and sq0.find(probe, i0 + 1) < 0:
                        cpos0 = i0 + 8
            if not cpos0 or sq0[cpos0 - 1] != residue:
                return out
            ref_acc, cpos, basis = ctx["base"], cpos0, "sequence_mapped_to_canonical"
            out["mapped_to"] = {"accession": ref_acc, "position": cpos}
            out["map_method"] = ctx["method"]
        k, sp = ev.protein(kacc), ev.protein(ref_acc)
        if not k or not sp:
            out["refstatus"] = "lookup_failure"
            return out
        sq = sp["sequence"]
        out["ref_basis"] = basis
        if sq is None:
            out["refstatus"] = "reference_unavailable"
            return out
        if cpos > len(sq) or sq[cpos - 1] != residue:
            out["refstatus"] = "lookup_failure"
            return out
        hit = ev.db.execute("SELECT 1 FROM phosphorylation WHERE kinase=? AND substrate=? AND residue=? AND position=?", (kacc, ref_acc, residue, cpos)).fetchone()
        if ref_acc not in _REFCOV:
            _REFCOV[ref_acc] = bool(ev.db.execute("SELECT 1 FROM phosphorylation WHERE substrate=? LIMIT 1", (ref_acc,)).fetchone())
        out["refstatus"] = "previously_reported" if hit else ("unreported_prediction" if _REFCOV[ref_acc] else "reference_unavailable")
        return out
    except Exception:
        return {"refstatus": "lookup_failure", "ref_basis": "", "mapped_to": None, "map_method": None}


def _live_site_refs(kacc, acc, d):
    ctx = iso_context(acc, d.get("substrate_length"), d["sites"]) if acc and "-" in acc else None
    return [live_reference(kacc, acc, r["residue"], r["position"], r["motif"], ctx) for r in d["sites"]], ctx


@app.get("/api/live_kinase_sites")
async def live_kinase_sites(kinase: str, protein: str, request: Request):
    """One kinase + any human protein (name or UniProt ID) -> all its S/T/Y sites ranked by fit."""
    ki = resolve_kinase(kinase)
    if ki is None:
        raise HTTPException(404, f"kinase '{kinase}' is not one of the {len(kin)} kinases in the atlas")
    kacc = str(kin.accession.iloc[ki])
    d = await _scorer_post("/rank-sites", {"kinase": kacc, "substrate": protein.strip()}, request)
    row = np.asarray(S[ki, :], dtype=np.float32)
    acc = d.get("substrate_accession")
    _refs, _ctx = await run_in_threadpool(_live_site_refs, kacc, acc, d)
    _nm = await run_in_threadpool(_pname, acc)
    out = []
    for r in d["sites"]:
        out.append({"rank": r["rank"], "site": f"{r['residue']}{r['position']}", "position": r["position"], "window": r["motif"], "score": r["logit"],
                    "percentile_among_kinase_sites": float((row < r["logit"]).mean() * 100),
                    "known": bool(KNOWN.get((kacc, acc, r["position"]))), "seed_spread": float(max(r["seed_logits"]) - min(r["seed_logits"])),
                    **_refs[len(out)]})
    g = sites.gene[sites.accession == acc]
    mode = d.get("embedding_mode", "")
    return {"source": "live", "embedding_mode": mode, "atlas_comparable": mode in ("atlas_store", "alphafold_computed", "alphafold_cached"),
            "kinase": {"accession": kacc, "gene": str(kin.gene.iloc[ki]), "family": str(kin.family.iloc[ki])},
            "protein": {"accession": acc, "gene": str(g.iloc[0]) if len(g) else protein.strip().upper(), "n_sites": d["n_sites"], "length": d.get("substrate_length"),
                        "name": _nm, "isoform_of": (acc.rsplit("-", 1)[0] if acc and "-" in acc else None), "map_method": (_ctx or {}).get("method")},
            "sites": out, "notes": d.get("notes", []), "note": LIVE_NOTE}
