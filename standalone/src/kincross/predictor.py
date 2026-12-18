"""KinCROSS predictor: released 3-seed ensemble + the released SaProt-650M/Foldseek input pipeline, usable offline.

Score definition (identical to the atlas and the web server):
    seed logit  z_s  = model_s(kinase embedding, substrate window)          (s = 42, 43, 44)
    prob_mean        = mean_s sigmoid(z_s)                                    (float32)
    logit            = log(p/(1-p)) with p = prob_mean clipped to [1e-7, 1-1e-7]   <- THE released score
Positions are 1-based everywhere in this package (the training sources were 0-based; the atlas and web API are 1-based).
"""
import hashlib, json, os, re, time, collections
from dataclasses import dataclass, field
from pathlib import Path
import numpy as np

from . import checkpoints as ck
from . import embed as E
from .cache import DiskCache
from .catalog import Catalog, ACC_RE, GENE_RE
from .errors import KinCROSSError, EmbedError

WINDOW = 50          # substrate window half-width (101 residues) -- model constant
KIN_MAX_LEN = 604    # padded kinase length -- model constant
EMB_DIM = 1280


@dataclass
class Request:
    kinase: str
    position: int                       # 1-based
    substrate: str = ""                 # UniProt accession (incl. isoform, e.g. P04637-2) or human gene symbol
    residue: str = ""                   # optional S/T/Y check
    sequence: str = ""                  # optional pasted sequence (plain or FASTA)
    structure: str = ""                 # optional path to a PDB or mmCIF file
    chain: str = "A"
    structure_kind: str = "predicted"   # 'predicted' (pLDDT<70 masked, like the atlas) or 'experimental' (no masking)
    tag: str = ""                       # free label echoed back (row id in batch mode)


@dataclass
class Substrate:
    acc: object
    seq: str
    pr: np.ndarray
    mode: str
    meta: dict
    notes: list
    resolved_from: str
    resnums: object = None              # residue numbers written in an uploaded structure (None = 1..L)


def _window(pr, i0, w=WINDOW):
    out = np.zeros((2 * w + 1, pr.shape[1]), dtype=np.float32)
    start, end = max(0, i0 - w), min(pr.shape[0], i0 + w + 1)
    out[w - (i0 - start): w - (i0 - start) + (end - start)] = pr[start:end]
    return out


class KinCROSS:
    def __init__(self, checkpoints=None, device="auto", cache_dir="~/.cache/kincross", saprot=None, foldseek=None,
                 kinase_embeddings=None, atlas=None, structure_dir=None, batch_size=None, sequence_only_fallback=False, require_structure=False,
                 offline=False, verbose=False):
        import torch
        self.torch = torch
        if device == "auto":
            device = "cuda:0" if torch.cuda.is_available() else "cpu"
        if str(device).startswith("cuda") and not torch.cuda.is_available():
            raise KinCROSSError("GPU_MEMORY", "--device cuda requested but no CUDA GPU is available; use --device cpu (slower) or fix the CUDA install")
        self.dev = torch.device(device)
        self.batch_size = batch_size or (64 if self.dev.type == "cuda" else 8)
        self.catalog = Catalog()
        self.cache = DiskCache(cache_dir)
        self.saprot, self.foldseek = saprot, foldseek
        self.sequence_only_fallback, self.require_structure, self.offline, self.verbose = sequence_only_fallback, require_structure, offline, verbose
        self._ckdir = checkpoints
        self._models = None
        self._emb = None
        self._kin_h5 = None
        if kinase_embeddings:
            import h5py
            if not Path(kinase_embeddings).is_file():
                raise KinCROSSError("MISSING_DEPENDENCY", f"kinase embedding file not found: {kinase_embeddings}")
            self._kin_h5 = h5py.File(kinase_embeddings, "r")
        self.atlas = Path(atlas).expanduser() if atlas else None
        self.structure_dir = Path(structure_dir or os.environ.get("KINCROSS_STRUCTURE_DIR") or "").expanduser() if (structure_dir or os.environ.get("KINCROSS_STRUCTURE_DIR")) else None
        self._lru = collections.OrderedDict()
        self._kin_t = {}        # accession -> tensors on the compute device
        self._kin = {}          # accession -> (K[604,1280], mask[604], source)
        self.stats = collections.Counter()

    # ------------------------------------------------------------------ lazy heavy parts
    @property
    def models(self):
        if self._models is None:
            self._models = ck.load_models(self._ckdir, self.dev)
        return self._models

    @property
    def embedder(self):
        if self._emb is None:
            self._emb = E.Embedder(self.dev, self.saprot)
        return self._emb

    def _log(self, *a):
        if self.verbose:
            print("[kincross]", *a, flush=True)

    # ------------------------------------------------------------------ protein embeddings (cached per protein)
    def _cached(self, key):
        if key in self._lru:
            self._lru.move_to_end(key); self.stats["emb_mem_hit"] += 1
            return self._lru[key]
        v = self.cache.get(key)
        if v is not None:
            self.stats["emb_disk_hit"] += 1
            self._lru_put(key, v)
        return v

    def _lru_put(self, key, v):
        self._lru[key] = v; self._lru.move_to_end(key)
        while len(self._lru) > 8:
            self._lru.popitem(last=False)

    def _store(self, key, pr, meta, seq, persist=True):
        if persist:
            self.cache.put(key, pr, meta, seq)
        self._lru_put(key, (pr, meta, seq))

    def _http_blocked(self):
        if self.offline:
            raise KinCROSSError("NETWORK_ERROR", "offline mode: this protein is not in the embedding cache and needs an AlphaFold download. "
                                "Run once online (`kincross embed ...`), or give --sequence / --structure")

    def _af_model(self, acc):
        """AlphaFold model text for an accession: local folder first (`<acc>.pdb` or `AF-<acc>-F1-model_v*.pdb`), else AlphaFold DB download."""
        if self.structure_dir is not None:
            for c in [self.structure_dir / f"{acc}.pdb"] + sorted(self.structure_dir.glob(f"AF-{acc}-F1-model_v*.pdb")):
                if c.is_file():
                    txt = c.read_text()
                    return txt, {"alphafold_entry": f"AF-{acc}-F1", "source": "local_structure_dir", "file_sha256": hashlib.sha256(txt.encode()).hexdigest()}
        self._http_blocked()
        return E.fetch_alphafold_pdb(acc)

    def _alphafold(self, acc):
        key = "af_" + acc
        hit = self._cached(key)
        if hit is not None:
            return hit, "alphafold_cached"
        t0 = time.time()
        pdb, meta = self._af_model(acc)
        seq, struc, comb, pl, _ = E.pdb_to_3di(pdb, acc, foldseek=self.foldseek)
        if len(seq) > E.MAX_LEN:
            raise EmbedError(400, f"protein is too long ({len(seq)} aa; maximum {E.MAX_LEN})", "UNSUPPORTED_LENGTH")
        pr = self.embedder.embed_combined(comb)
        meta.update(mode="alphafold_structure", masked_fraction=float((np.array(list(struc)) == "#").mean()),
                    plddt=[round(float(x), 1) for x in pl], seconds=round(time.time() - t0, 1))
        self._store(key, pr, meta, seq)
        return (pr, meta, seq), "alphafold_computed"

    def _uniprot_sequence(self, acc):
        self._http_blocked()
        raw = E._http_get(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", timeout=30).decode()
        return E.clean_sequence(raw)

    def _gene_to_acc(self, sym):
        s = sym.upper()
        gm = self.cache.read_json("gene_map.json", {})
        if s not in gm:
            self._http_blocked()
            url = ("https://rest.uniprot.org/uniprotkb/search?format=tsv&fields=accession,gene_primary&size=5&query="
                   f"(gene_exact:{s})+AND+(organism_id:9606)+AND+(reviewed:true)")
            rows = [l.split("\t") for l in E._http_get(url, timeout=20).decode().strip().splitlines()[1:] if l.strip()]
            gm[s] = next((r[0] for r in rows if len(r) > 1 and r[1].upper() == s), None) or (rows[0][0] if rows else None)
            self.cache.write_json("gene_map.json", gm)
        if gm[s] is None:
            raise EmbedError(404, f"gene symbol '{sym}' was not found as a reviewed human UniProt entry; use a UniProt accession", "STRUCTURE_NOT_FOUND")
        return gm[s]

    def _read_structure(self, path, chain, kind):
        p = Path(path).expanduser()
        if not p.is_file():
            raise EmbedError(400, f"structure file not found: {path}", "STRUCTURE_UNREADABLE")
        text = p.read_text(errors="replace")
        fmt = "PDB"
        if E.is_mmcif(text):
            fmt = "mmCIF"
            text, chain = E.cif_to_pdb(text, chain)
        else:
            chain = chain.upper()
            if len(chain) != 1:
                raise EmbedError(400, "for PDB-format files the chain id must be a single character", "INVALID_INPUT")
            if not any(l.startswith("ATOM") for l in text.splitlines()[:200000]):
                raise EmbedError(422, f"{path} does not look like a PDB or mmCIF structure (no ATOM records / _atom_site table)")
        return text, chain, fmt

    def _from_structure(self, r):
        text, chain, fmt = self._read_structure(r.structure, r.chain, r.structure_kind)
        key = "struct_" + hashlib.sha256((text + "|" + chain + "|" + r.structure_kind).encode()).hexdigest()[:32]
        hit = self._cached(key)
        mode = "uploaded_structure_cached"
        if hit is None:
            t0 = time.time()
            seq, struc, comb, pl, resnums = E.pdb_to_3di(text, "upload", chain=chain, mask=(r.structure_kind == "predicted"), foldseek=self.foldseek)
            if not (E.MIN_LEN <= len(seq) <= E.MAX_LEN):
                raise EmbedError(400, f"chain {chain} has {len(seq)} residues; supported range is {E.MIN_LEN}..{E.MAX_LEN}", "UNSUPPORTED_LENGTH")
            pr = self.embedder.embed_combined(comb)
            meta = {"mode": "uploaded_structure", "kind": r.structure_kind, "chain": chain, "resnums": resnums,
                    "plddt": [round(float(x), 1) for x in pl] if r.structure_kind == "predicted" else None,
                    "masked_fraction": float((np.array(list(struc)) == "#").mean()), "seconds": round(time.time() - t0, 1)}
            self._store(key, pr, meta, seq)
            hit = (pr, meta, seq); mode = "uploaded_structure"
        pr, meta, seq = hit
        notes = [f"UPLOADED STRUCTURE ({fmt}, chain {r.chain}, treated as {r.structure_kind}). "
                 + ("Residues with pLDDT < 70 were masked, as in the atlas." if r.structure_kind == "predicted" else "No confidence masking (experimental structure).")]
        resnums = meta["resnums"]
        if r.sequence.strip():          # sequence + structure: sequence numbering, structure only supplies the 3Di tokens
            want = E.clean_sequence(r.sequence)
            if want != seq:
                i = next((i for i, (a, b) in enumerate(zip(want, seq)) if a != b), min(len(want), len(seq)))
                raise EmbedError(422, f"the given sequence does not match the residues of chain {chain} in the structure "
                                      f"(lengths {len(want)} vs {len(seq)}; first difference at index {i + 1}). Fix the sequence, or omit it and use the file's residue numbers", "STRUCTURE_UNREADABLE")
            resnums = None
            notes.append("position = 1-based index in the given sequence.")
        else:
            notes.append("position = the residue number written in your file (not necessarily the UniProt number).")
        return Substrate(None, seq, pr, mode, meta, notes, "uploaded_structure", resnums)

    def _substrate(self, r):
        sub, raw = r.substrate.strip(), r.sequence.strip()
        if r.structure.strip():
            if sub:
                raise KinCROSSError("INVALID_INPUT", "give a structure file together with an optional sequence, not together with a substrate accession")
            return self._from_structure(r)
        if sub and raw:
            raise KinCROSSError("INVALID_INPUT", "give either a substrate (accession/gene) or a sequence, not both")
        if not sub and not raw:
            raise KinCROSSError("INVALID_INPUT", "give a substrate (UniProt accession or gene symbol), a sequence, or a structure file")
        if raw:
            seq = E.clean_sequence(raw)
            if self.require_structure:
                raise EmbedError(400, "a bare sequence has no structure and --require-structure is set; supply a UniProt accession (AlphaFold) or a structure file", "STRUCTURE_NOT_FOUND")
            key = "seq_" + hashlib.sha256(seq.encode()).hexdigest()[:32]
            hit = self._cached(key); mode = "sequence_only_cached"
            if hit is None:
                t0 = time.time()
                pr = self.embedder.embed_sequence_only(seq)
                hit = (pr, {"mode": "sequence_only", "seconds": round(time.time() - t0, 1)}, seq)
                self._store(key, *hit); mode = "sequence_only_computed"
            return Substrate(None, seq, hit[0], mode, hit[1], [SEQ_ONLY_NOTE], "sequence")
        return self._by_accession(sub)

    def _by_accession(self, sub):
        s, notes = sub.upper(), []
        if ACC_RE.match(s):
            acc, via = s, "accession"
        elif GENE_RE.match(sub):
            acc, via = self._gene_to_acc(sub), "gene_symbol"
            notes.append(f"gene symbol {sub} -> UniProt {acc} (reviewed human entry)")
        else:
            raise KinCROSSError("INVALID_INPUT", f"'{sub[:30]}' is not a valid UniProt accession or gene symbol")
        if "-" in acc:
            base, n = acc.split("-", 1)
            if n == "1":
                acc = base; notes.append(f"isoform 1 of {base} is the canonical sequence")
            else:
                notes.append(f"isoform {acc}: scored with its own AlphaFold model; position numbering is that of the isoform")
        try:
            (pr, meta, seq), mode = self._alphafold(acc)
        except EmbedError as e:
            if e.code == "STRUCTURE_NOT_FOUND" and self.sequence_only_fallback and not self.require_structure and "-" not in acc:
                seq = self._uniprot_sequence(acc)
                key = "seq_" + hashlib.sha256(seq.encode()).hexdigest()[:32]
                hit = self._cached(key)
                if hit is None:
                    hit = (self.embedder.embed_sequence_only(seq), {"mode": "sequence_only"}, seq); self._store(key, *hit)
                return Substrate(acc, seq, hit[0], "sequence_only_fallback", hit[1], notes + [SEQ_ONLY_NOTE, "no AlphaFold model was available for this accession"], via)
            raise
        return Substrate(acc, seq, pr, mode, meta, notes, via)

    # ------------------------------------------------------------------ kinases
    def _kinase_arrays(self, acc):
        if acc in self._kin:
            return self._kin[acc]
        row = self.catalog.by_acc[acc]
        s0, e1 = Catalog.window(row)
        pr, src = None, None
        if self._kin_h5 is not None and acc in self._kin_h5 and "per_residue" in self._kin_h5[acc]:
            pr = self._kin_h5[acc]["per_residue"][:].astype(np.float32)
            pr = pr[-1] if pr.ndim == 3 else pr
            src = "released_kinase_embedding_file"
        else:
            key = "kin_" + acc
            hit = self._cached(key)
            if hit is None:
                t0 = time.time()
                pdb, meta = self._af_model(acc)
                seq, struc, comb, pl, _ = E.pdb_to_3di(pdb, acc, foldseek=self.foldseek)
                pr = self.embedder.embed_combined(comb)
                meta.update(mode="alphafold_structure", seconds=round(time.time() - t0, 1))
                self._store(key, pr, meta, seq); src = "recomputed_from_alphafold"
            else:
                pr = hit[0]; src = "recomputed_from_alphafold_cached"
        region = pr[s0:min(e1, pr.shape[0])]
        L = min(region.shape[0], KIN_MAX_LEN)
        K = np.zeros((KIN_MAX_LEN, EMB_DIM), dtype=np.float32); M = np.zeros(KIN_MAX_LEN, dtype=np.float32)
        K[:L] = region[:L]; M[:L] = 1.0
        self._kin[acc] = (K, M, src)
        return self._kin[acc]

    # ------------------------------------------------------------------ the model
    def _kin_dev(self, acc):
        """Kinase tensors (K[604,1280], mask[604]) kept on the compute device after first use (<= 1.2 GB for all 397 kinases),
        so a GPU run does not re-copy 3 MB per pair from host memory."""
        if acc not in self._kin_t:
            K, M, _ = self._kinase_arrays(acc)
            self._kin_t[acc] = (self.torch.from_numpy(K).to(self.dev), self.torch.from_numpy(M).to(self.dev))
        return self._kin_t[acc]

    def _forward(self, kaccs, windows):
        """windows: list of (per_residue_array, site_index0). -> per-seed logits [3, n] (float32).
        Chunked; windows are built per chunk (not all at once); automatic back-off if the GPU runs out of memory."""
        torch, dev = self.torch, self.dev
        n, out, i, bs = len(kaccs), [], 0, self.batch_size
        models = self.models
        while i < n:
            j = min(n, i + bs)
            try:
                kt = [self._kin_dev(a) for a in kaccs[i:j]]
                K = torch.stack([t[0] for t in kt]); M = torch.stack([t[1] for t in kt])
                S = torch.from_numpy(np.stack([_window(pr, ix) for pr, ix in windows[i:j]])).to(dev)
                with torch.no_grad():
                    out.append(np.stack([m(K, M, S)[0].float().cpu().numpy() for m in models]))
                i = j
            except torch.cuda.OutOfMemoryError:
                torch.cuda.empty_cache()
                if bs == 1:
                    raise KinCROSSError("GPU_MEMORY", "GPU out of memory even with one pair at a time; use a larger GPU or --device cpu")
                bs = max(1, bs // 2); self.stats["oom_backoff"] += 1
                self._log(f"GPU out of memory: batch size reduced to {bs}")
        return np.concatenate(out, axis=1)

    @staticmethod
    def aggregate(per):
        prob = (1 / (1 + np.exp(-per))).mean(0).clip(1e-7, 1 - 1e-7)
        return prob, np.log(prob / (1 - prob))

    # ------------------------------------------------------------------ public API
    def score_many(self, requests, on_error="collect"):
        """Score a list of Request. Returns a list of dicts (same order). Failed rows carry status='error', error_code, error.
        on_error='raise' raises the first KinCROSSError instead."""
        res = [None] * len(requests)
        subs, jobs = {}, []                        # jobs: (idx, kinase_acc, window, info)
        for i, r in enumerate(requests):
            try:
                if not isinstance(r.position, (int, np.integer)) or isinstance(r.position, bool):
                    raise KinCROSSError("INVALID_POSITION", f"position must be an integer (1-based), got {r.position!r}")
                row = self.catalog.resolve(r.kinase)
                k = (r.substrate, r.sequence, r.structure, r.chain, r.structure_kind)
                if k not in subs:
                    try:
                        subs[k] = self._substrate(r)
                    except KinCROSSError as e:
                        subs[k] = e
                sub = subs[k]
                if isinstance(sub, Exception):
                    raise sub
                seq = sub.seq
                if sub.resnums is not None:
                    if str(r.position) not in sub.resnums:
                        raise KinCROSSError("INVALID_POSITION", f"residue number {r.position} not found in the chain of the structure file (file numbering {sub.resnums[0]}..{sub.resnums[-1]})")
                    idx = sub.resnums.index(str(r.position))
                else:
                    idx = r.position - 1
                if not (0 <= idx < len(seq)):
                    raise KinCROSSError("INVALID_POSITION", f"position {r.position} is outside the protein (length {len(seq)}); positions are 1-based")
                obs = seq[idx]
                if obs not in "STY":
                    raise KinCROSSError("NOT_STY", f"residue at position {r.position} is {obs}, not S/T/Y (context ...{seq[max(0, idx - 3):idx]}[{obs}]{seq[idx + 1:idx + 4]}...). Remember positions are 1-based")
                if r.residue and r.residue.strip().upper() != obs:
                    raise KinCROSSError("RESIDUE_MISMATCH", f"residue at position {r.position} is {obs}, not {r.residue.strip().upper()} (context ...{seq[max(0, idx - 3):idx]}[{obs}]{seq[idx + 1:idx + 4]}...). Check 1-based vs 0-based numbering and the isoform")
                kin_note = [] if row["input"] == "domain" else ["this kinase has no annotated catalytic domain; the model used its first 256 residues (one of 14 such kinases, not part of the 383-kinase manuscript atlas)"]
                jobs.append((i, row["accession"], (sub.pr, idx),
                             dict(kinase_accession=row["accession"], kinase_gene=row["gene"], kinase_input=row["input"],
                                  substrate_accession=sub.acc, substrate_length=len(seq), residue=obs,
                                  motif=seq[max(0, idx - 7):idx] + "[" + obs + "]" + seq[idx + 1:idx + 8],
                                  embedding_mode=sub.mode, resolved_from=sub.resolved_from,
                                  site_plddt=(sub.meta.get("plddt") or [None] * len(seq))[idx] if sub.meta.get("plddt") else None,
                                  notes=" | ".join(sub.notes + kin_note))))
            except KinCROSSError as e:
                if on_error == "raise":
                    raise
                res[i] = dict(kinase=r.kinase, substrate=r.substrate or None, position=r.position, tag=r.tag, status="error", error_code=e.code, error=e.msg)
        if jobs:
            # group by kinase so each kinase tensor is built once; results are put back in input order
            order = sorted(range(len(jobs)), key=lambda j: jobs[j][1])
            per = self._forward([jobs[j][1] for j in order], [jobs[j][2] for j in order])
            prob, logit = self.aggregate(per)
            for pos, j in enumerate(order):
                i, kacc, _, info = jobs[j]; r = requests[i]
                res[i] = dict(kinase=r.kinase, substrate=r.substrate or None, position=r.position, tag=r.tag, status="ok", error_code="", error="",
                              logit=float(logit[pos]), prob_mean=float(prob[pos]),
                              seed_logit_42=float(per[0, pos]), seed_logit_43=float(per[1, pos]), seed_logit_44=float(per[2, pos]),
                              kinase_embedding_source=self._kinase_arrays(kacc)[2], **info)
        return res

    def score(self, kinase, substrate="", position=None, residue="", **kw):
        """Single prediction. Raises KinCROSSError on unsupported input."""
        return self.score_many([Request(kinase=kinase, substrate=substrate, position=position, residue=residue, **kw)], on_error="raise")[0]

    def score_all_kinases(self, substrate="", position=None, include_fallback=False, **kw):
        """One site against all supported kinases (383, or 397 with include_fallback)."""
        return self.score_many([Request(kinase=a, substrate=substrate, position=position, **kw)
                                for a in self.catalog.accessions(include_fallback)], on_error="raise")

    def standardise(self, rows):
        """Optional website-style standardised score added in place as 'z_standardised' (None where undefined).
        For each site: c_k = logit_k - mu_k (mu_k = kinase mean over the 464,604 atlas sites), z_k = (c_k - mean c)/SD c (population SD)
        across the kinases scored at that site IN THIS CALL. Needs >= 3 scored kinases with an atlas mean. NOT the manuscript's within-kinase z."""
        groups = collections.defaultdict(list)
        for r in rows:
            r["z_standardised"] = None
            if r.get("status") == "ok" and r["kinase_accession"] in self.catalog.atlas_mean:
                groups[(r["substrate"], r["substrate_accession"], r["position"], r.get("tag"))].append(r)
        for g in groups.values():
            if len(g) < 3:
                continue
            c = np.array([x["logit"] - self.catalog.atlas_mean[x["kinase_accession"]] for x in g])
            sd = c.std()
            if sd > 0:
                for x, z in zip(g, (c - c.mean()) / sd):
                    x["z_standardised"] = float(z)
        return rows

    def atlas_lookup(self, kinase, substrate_acc, position):
        """Released atlas value (383 kinases x 464,604 sites), needs atlas=<folder with scores.npy, kinases.tsv, sites.tsv>."""
        if self.atlas is None:
            raise KinCROSSError("MISSING_DEPENDENCY", "pass atlas=<folder> (the unpacked atlas archive from the dataset record) to use atlas lookups")
        import csv
        row = self.catalog.resolve(kinase)
        if not hasattr(self, "_atlas_idx"):
            self._atlas_kin = {r["accession"]: int(r["score_row"]) for r in csv.DictReader(open(self.atlas / "kinases.tsv"), delimiter="\t")}
            self._atlas_cols = {}
            for r in csv.DictReader(open(self.atlas / "sites.tsv"), delimiter="\t"):
                self._atlas_cols[(r["accession"], int(r["position_1based"]))] = int(r["score_col"])
            self._atlas_scores = np.load(self.atlas / "scores.npy", mmap_mode="r"); self._atlas_idx = True
        if row["accession"] not in self._atlas_kin:
            raise KinCROSSError("UNKNOWN_KINASE", f"{kinase} is not in the 383-kinase atlas (first-256 fallback kinases are web-only)")
        col = self._atlas_cols.get((substrate_acc, int(position)))
        if col is None:
            raise KinCROSSError("INVALID_POSITION", f"{substrate_acc} position {position} (1-based) is not an atlas site")
        return float(self._atlas_scores[self._atlas_kin[row["accession"]], col])

    def embed_only(self, substrates=(), kinases=()):
        """Fill the cache without scoring (e.g. before going offline)."""
        for a in kinases:
            self._kinase_arrays(self.catalog.resolve(a)["accession"])
        for s in substrates:
            self._by_accession(s) if not Path(s).is_file() else None


SEQ_ONLY_NOTE = ("SEQUENCE-ONLY score: no structure was used (all 3Di tokens masked). In the web-server test on 234 atlas pairs the "
                 "sequence-only logit differed from the structure-based one by a median 0.35 logit (90% within 1.1, largest 2.4); not comparable to atlas values.")
