import os
import sys, random, json, time, re, urllib.request
sys.path.insert(0, os.environ.get("KINCROSS_HOME",".")+"/app/evidence")
sys.path.insert(0, os.environ.get("KINCROSS_HOME",".")+"/app")
import isomap
from lookup_evidence import EvidenceLookup
E = EvidenceLookup(os.environ.get("KINCROSS_HOME",".")+"/app/evidence/evidence.sqlite")
db = E.db; random.seed(20261214)
res = {}
AA = "ACDEFGHIKLMNPQRSTVWY"
# ---------- A. synthetic isoforms with exactly known coordinates (independent of the aligner by construction)
prots = [(a, s) for a, s in db.execute("select accession,sequence from proteins where sequence is not null and length(sequence) between 80 and 3000")]
random.shuffle(prots)
wrong = mapped = mappable = nsites = 0; kinds = {}
t0 = time.time()
for a, c in prots[:400]:
    L = len(c); edits = random.sample(["skip", "ins", "nterm", "cterm", "repl", "none"], k=random.randint(1, 3))
    iso = []; truth = []   # truth[i] = canonical 1-based pos for iso residue i, or 0 if inserted/replaced
    cur = 0; segs = []
    # build a list of canonical intervals to keep/replace
    cuts = sorted(random.sample(range(10, L - 10), min(len(edits), max(1, L // 40)))) if L > 60 else []
    pieces = []; prev = 0
    for k, cut in enumerate(cuts):
        pieces.append(("keep", prev, cut)); e = edits[k % len(edits)]
        span = random.randint(5, min(150, max(6, (L - cut) // 2)))
        if e == "skip": prev = min(L, cut + span)
        elif e == "ins": pieces.append(("new", "".join(random.choice(AA) for _ in range(random.randint(3, 40))))); prev = cut
        elif e == "repl": pieces.append(("new", "".join(random.choice(AA) for _ in range(random.randint(3, 40))))); prev = min(L, cut + span)
        else: prev = cut
        kinds[e] = kinds.get(e, 0) + 1
    pieces.append(("keep", prev, L))
    if "nterm" in edits: pieces = [("new", "".join(random.choice(AA) for _ in range(random.randint(3, 30))))] + [(p if p[0] != "keep" else ("keep", max(p[1], 12) if i == 0 else p[1], p[2])) for i, p in enumerate(pieces)]
    if "cterm" in edits: pieces = pieces[:-1] + [("keep", pieces[-1][1], max(pieces[-1][1] + 1, L - random.randint(5, 40))), ("new", "".join(random.choice(AA) for _ in range(random.randint(3, 30))))]
    for p in pieces:
        if p[0] == "keep":
            for q in range(p[1], p[2]): iso.append(c[q]); truth.append(q + 1)
        else:
            for ch in p[1]: iso.append(ch); truth.append(0)
    iso = "".join(iso)
    if len(iso) < 30: continue
    m = isomap.map_positions(c, iso)
    for i, ch in enumerate(iso, 1):
        if ch not in "STY": continue
        nsites += 1
        # truly mappable = identical +-7 context in the canonical at the true position
        t = truth[i - 1]
        ctx_ok = t and all(((i - 1 + d) < 0 or (i - 1 + d) >= len(iso)) or truth[i - 1 + d] == t + d for d in range(-7, 8)) and (i - 1 - 7 >= 0 and i - 1 + 7 < len(iso) or True)
        if m[i]:
            mapped += 1
            if m[i] != t: wrong += 1
        if ctx_ok: mappable += 1
res["A_synthetic"] = {"isoforms": 400, "edit_kinds": kinds, "STY_sites": nsites, "mapped": mapped, "WRONG": wrong, "sites_with_identical_pm7_context": mappable, "secs": round(time.time() - t0, 1)}
# ---------- B. real isoforms: independent truth from UniProt VAR_SEQ features
def jget(u):
    return json.load(urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "kincross-lab-server"}), timeout=30))
subs = [r[0] for r in db.execute("select distinct substrate from phosphorylation")]
random.shuffle(subs)
real = {"proteins": 0, "isoforms_tested": 0, "isoforms_skipped_unreconstructable": 0, "STY_sites": 0, "mapped": 0, "WRONG": 0, "mappable_by_truth": 0, "examples": []}
for acc in subs[:60]:
    try:
        j = jget(f"https://rest.uniprot.org/uniprotkb/{acc}.json?fields=ft_var_seq,cc_alternative_products,sequence")
    except Exception:
        continue
    time.sleep(0.3)
    canon = j.get("sequence", {}).get("value")
    cp = db.execute("select sequence from proteins where accession=?", (acc,)).fetchone()
    if not canon or not cp or cp[0] != canon: continue
    vsp = {f["featureId"]: f for f in j.get("features", []) if f.get("type") == "Alternative sequence"}
    isos = [i for c in j.get("comments", []) if c.get("commentType") == "ALTERNATIVE PRODUCTS" for i in c.get("isoforms", [])]
    real["proteins"] += 1
    for iso in isos:
        ids = iso.get("sequenceIds") or []
        iid = (iso.get("isoformIds") or [None])[0]
        if not ids or not iid or iid.endswith("-1"): continue
        edits = []
        ok = True
        for sid in ids:
            f = vsp.get(sid)
            if not f: ok = False; break
            s, e = f["location"]["start"]["value"], f["location"]["end"]["value"]
            alt = (f.get("alternativeSequence") or {}).get("alternativeSequences") or [""]
            edits.append((s, e, alt[0]))
        if not ok: real["isoforms_skipped_unreconstructable"] += 1; continue
        edits.sort()
        out = []; truth = []; cur = 1
        for s, e, alt in edits:
            for q in range(cur, s): out.append(canon[q - 1]); truth.append(q)
            for ch in alt: out.append(ch); truth.append(0)
            cur = e + 1
        for q in range(cur, len(canon) + 1): out.append(canon[q - 1]); truth.append(q)
        seq = "".join(out)
        try:
            fa = isomap.fetch_isoform_fasta(iid, "/tmp/isocache_validate")
        except Exception:
            fa = None
        time.sleep(0.3)
        if fa is None or fa != seq: real["isoforms_skipped_unreconstructable"] += 1; continue   # truth must reproduce UniProt's own isoform sequence exactly
        m = isomap.map_positions(canon, seq)
        real["isoforms_tested"] += 1
        for i, ch in enumerate(seq, 1):
            if ch not in "STY": continue
            real["STY_sites"] += 1; t = truth[i - 1]
            if t and all(((i - 1 + d) < 0 or (i - 1 + d) >= len(seq)) or truth[i - 1 + d] == t + d for d in range(-7, 8)): real["mappable_by_truth"] += 1
            if m[i]:
                real["mapped"] += 1
                if m[i] != t: real["WRONG"] += 1
        if len(real["examples"]) < 4: real["examples"].append([iid, len(canon), len(seq), sum(1 for x in m if x)])
res["B_real_uniprot_varseq"] = real
print(json.dumps(res, indent=1))
