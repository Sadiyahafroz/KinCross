"""Command line: kincross score | batch | embed | kinases | verify | fetch | doctor | atlas"""
import argparse, csv, os, sys, time
from pathlib import Path

OUT_COLS = ["tag", "status", "error_code", "error", "kinase", "kinase_accession", "kinase_gene", "kinase_input", "substrate", "substrate_accession",
            "position", "residue", "motif", "substrate_length", "logit", "prob_mean", "seed_logit_42", "seed_logit_43", "seed_logit_44",
            "z_standardised", "site_plddt", "embedding_mode", "kinase_embedding_source", "resolved_from", "notes"]


def _common(p):
    g = p.add_argument_group("model and environment")
    g.add_argument("--checkpoints", help="folder with seed42/ seed43/ seed44/ best_model.pt (or its parent holding checkpoints/); env KINCROSS_CHECKPOINTS")
    g.add_argument("--device", default="auto", help="auto | cpu | cuda:0 (default auto: GPU if available, else CPU, which is slow)")
    g.add_argument("--cache", default=os.environ.get("KINCROSS_CACHE", "~/.cache/kincross"), help="embedding cache folder (default ~/.cache/kincross)")
    g.add_argument("--saprot", help="folder with the SaProt_650M_AF2 weights; env KINCROSS_SAPROT_WEIGHTS")
    g.add_argument("--foldseek", help="foldseek executable (default: $KINCROSS_FOLDSEEK or `foldseek` on PATH)")
    g.add_argument("--structure-dir", help="folder of AlphaFold files named <accession>.pdb (or AF-<accession>-F1-model_v*.pdb) used before any download; env KINCROSS_STRUCTURE_DIR")
    g.add_argument("--kinase-embeddings", help="optional released kinase embedding file (h5); otherwise kinase embeddings are computed from AlphaFold and cached")
    g.add_argument("--batch-size", type=int, help="pairs per forward pass (default 64 on GPU, 8 on CPU); reduced automatically if the GPU runs out of memory")
    g.add_argument("--offline", action="store_true", help="never touch the network; everything must already be cached or supplied")
    g.add_argument("--sequence-only-fallback", action="store_true", help="if an accession has no AlphaFold model, score its UniProt sequence without structure (flagged)")
    g.add_argument("--require-structure", action="store_true", help="refuse any score that would not use a structure")
    g.add_argument("-v", "--verbose", action="store_true")


def _make(a):
    from .predictor import KinCROSS
    return KinCROSS(checkpoints=a.checkpoints, device=a.device, cache_dir=a.cache, saprot=a.saprot, foldseek=a.foldseek,
                    kinase_embeddings=a.kinase_embeddings, structure_dir=a.structure_dir, batch_size=a.batch_size, sequence_only_fallback=a.sequence_only_fallback,
                    require_structure=a.require_structure, offline=a.offline, verbose=a.verbose)


def _fmt(v):
    return "" if v is None else (f"{v:.6g}" if isinstance(v, float) else str(v))


def _write(rows, out):
    f = open(out, "w", newline="") if out and out != "-" else sys.stdout
    w = csv.DictWriter(f, fieldnames=OUT_COLS, extrasaction="ignore")
    w.writeheader()
    for r in rows:
        w.writerow({k: _fmt(r.get(k)) if k not in ("logit", "prob_mean", "z_standardised") or r.get(k) is None else repr(float(r[k])) for k in OUT_COLS})
    if f is not sys.stdout:
        f.close()


def cmd_score(a):
    from .predictor import Request
    kc = _make(a)
    pos = a.position + (1 if a.zero_based else 0)
    kin = [k.strip() for k in a.kinase.split(",") if k.strip()] if a.kinase.upper() != "ALL" else kc.catalog.accessions(a.include_fallback)
    reqs = [Request(kinase=k, substrate=a.substrate or "", position=pos, residue=a.residue or "", sequence=a.sequence or "",
                    structure=a.structure or "", chain=a.chain, structure_kind=a.structure_kind) for k in kin]
    rows = kc.score_many(reqs, on_error="raise" if len(reqs) == 1 else "collect")
    if a.standardise:
        kc.standardise(rows)
    if a.format == "csv" or len(rows) > 1:
        _write(rows, a.out)
    else:
        r = rows[0]
        print(f"{r['kinase_gene']} ({r['kinase_accession']}) -> {r['substrate_accession'] or r['substrate']} {r['residue']}{r['position']}  motif {r['motif']}")
        print(f"  logit (released score)      {r['logit']:.5f}")
        print(f"  mean seed probability       {r['prob_mean']:.6f}")
        print(f"  seed logits 42/43/44        {r['seed_logit_42']:.5f} / {r['seed_logit_43']:.5f} / {r['seed_logit_44']:.5f}")
        print(f"  input mode                  {r['embedding_mode']}; kinase embedding: {r['kinase_embedding_source']}")
        if r["notes"]:
            print(f"  notes: {r['notes']}")
    return 0


def cmd_batch(a):
    from .predictor import Request
    kc = _make(a)
    t0 = time.time()
    with open(a.input, newline="", encoding="utf-8-sig") as f:
        rdr = csv.DictReader(f)
        cols = {c.strip().lower(): c for c in (rdr.fieldnames or [])}
        if "position" not in cols or not ({"substrate", "sequence", "structure"} & set(cols)):
            sys.exit("error: the input CSV needs a 'position' column and at least one of 'substrate', 'sequence', 'structure' "
                     "(optional: kinase, residue, chain, structure_kind, tag). See examples/batch_input.csv")
        rows_in = list(rdr)
    g = lambda row, k: (row.get(cols[k], "") or "").strip() if k in cols else ""
    if "kinase" not in cols and not (a.kinases or a.all_kinases):
        sys.exit("error: the CSV has no 'kinase' column; pass --kinases A,B,C or --all-kinases")
    sel = [k.strip() for k in a.kinases.split(",")] if a.kinases else (kc.catalog.accessions(a.include_fallback) if a.all_kinases else None)
    reqs, bad = [], []
    for n, row in enumerate(rows_in, 1):
        ks = [g(row, "kinase")] if "kinase" in cols and g(row, "kinase") and g(row, "kinase").upper() != "ALL" else sel or kc.catalog.accessions(a.include_fallback)
        pos_s = g(row, "position")
        for k in ks:
            try:
                pos = int(pos_s) + (1 if a.zero_based else 0)
            except ValueError:
                pos = pos_s    # becomes a clean INVALID_POSITION row
            reqs.append(Request(kinase=k, substrate=g(row, "substrate"), position=pos, residue=g(row, "residue"), sequence=g(row, "sequence"),
                                structure=g(row, "structure"), chain=g(row, "chain") or "A",
                                structure_kind=g(row, "structure_kind") or "predicted", tag=g(row, "tag") or f"row{n}"))
    print(f"[kincross] {len(rows_in)} input rows -> {len(reqs)} kinase-site pairs", file=sys.stderr)
    rows = kc.score_many(reqs)
    if a.standardise:
        kc.standardise(rows)
    _write(rows, a.out)
    ok = sum(r["status"] == "ok" for r in rows)
    print(f"[kincross] {ok} scored, {len(rows) - ok} failed (see status/error_code/error columns); {time.time() - t0:.1f} s; "
          f"embeddings: {dict(kc.stats)}", file=sys.stderr)
    return 0 if ok else 2


def cmd_embed(a):
    kc = _make(a)
    kc.embed_only(substrates=[s for s in (a.substrates or "").split(",") if s], kinases=kc.catalog.accessions(a.include_fallback) if a.all_kinases else [k for k in (a.kinases or "").split(",") if k])
    print("cache ready:", Path(a.cache).expanduser())
    return 0


def cmd_kinases(a):
    from .catalog import Catalog
    c = Catalog()
    print("accession\tgene\tgroup\tfamily\tinput\tdomain_start\tdomain_end\tin_manuscript_atlas")
    for r in c.by_acc.values():
        print("\t".join([r["accession"], r["gene"], r["group"], r["family"], r["input"], r["start_1based"], r["used_end_1based"], str(r["input"] == "domain")]))
    return 0


def cmd_verify(a):
    from . import checkpoints as ck
    paths = ck.locate(a.checkpoints)
    for s, p in paths.items():
        print(f"seed{s}: {ck.sha256(p)}  {'OK' if ck.sha256(p) == ck.CHECKPOINT_SHA256[s] else 'MISMATCH'}  {p}")
    ck.verify(paths)
    print("all three checkpoints match the released sha256")
    return 0


def cmd_fetch(a):
    from . import checkpoints as ck
    d = ck.fetch(a.what, a.dest, a.url)
    print(f"unpacked into {d}")
    return 0


def cmd_doctor(a):
    import importlib, platform, shutil
    from . import checkpoints as ck, embed as E
    print("python", platform.python_version(), platform.platform())
    for m in ("torch", "transformers", "numpy", "h5py"):
        try:
            print(m, importlib.import_module(m).__version__)
        except Exception as e:
            print(m, "NOT INSTALLED", e)
    try:
        import torch
        print("cuda available:", torch.cuda.is_available(), (torch.cuda.get_device_name(0) + f", {torch.cuda.get_device_properties(0).total_memory / 2**30:.1f} GiB") if torch.cuda.is_available() else "(CPU only: works but is slower; see README for timings)")
    except Exception:
        pass
    f = E.find_foldseek(a.foldseek); print("foldseek:", f or "NOT FOUND (needed for new proteins; see README)")
    try:
        print("saprot weights:", E.find_saprot_weights(a.saprot))
    except Exception as e:
        print("saprot weights: NOT FOUND (needed to embed new proteins):", getattr(e, "msg", e))
    try:
        ck.verify(ck.locate(a.checkpoints)); print("checkpoints: found, sha256 OK")
    except Exception as e:
        print("checkpoints:", getattr(e, "msg", e))
    print("free disk in cache folder (GiB):", round(shutil.disk_usage(Path(a.cache).expanduser().anchor or "/").free / 2**30, 1))
    return 0


def cmd_atlas(a):
    from .predictor import KinCROSS
    kc = KinCROSS.__new__(KinCROSS)
    from .catalog import Catalog
    kc.catalog, kc.atlas = Catalog(), Path(a.atlas).expanduser()
    print(f"{kc.atlas_lookup(a.kinase, a.substrate, a.position + (1 if a.zero_based else 0)):.5f}")
    return 0


def main(argv=None):
    p = argparse.ArgumentParser(prog="kincross", description="KinCROSS kinase-site compatibility scores (released 3-seed model). Positions are 1-based unless --zero-based.")
    sp = p.add_subparsers(dest="cmd", required=True)
    s = sp.add_parser("score", help="one kinase (or several, or ALL) against one site")
    s.add_argument("--kinase", required=True, help="UniProt accession or gene symbol; comma-separated list; or ALL")
    s.add_argument("--substrate", help="UniProt accession (isoforms like P04637-2 ok) or human gene symbol")
    s.add_argument("--sequence", help="substrate sequence (plain or FASTA text); alone = sequence-only score, with --structure = checked against it")
    s.add_argument("--structure", help="PDB or mmCIF file of the substrate")
    s.add_argument("--chain", default="A"); s.add_argument("--structure-kind", choices=["predicted", "experimental"], default="predicted",
                   help="predicted: mask pLDDT<70 like the atlas; experimental: no masking")
    s.add_argument("--position", type=int, required=True); s.add_argument("--residue", help="optional S/T/Y check")
    s.add_argument("--zero-based", action="store_true", help="interpret --position as 0-based")
    s.add_argument("--include-fallback", action="store_true", help="with --kinase ALL: also the 14 first-256 kinases (397 total)")
    s.add_argument("--standardise", action="store_true"); s.add_argument("--format", choices=["text", "csv"], default="text"); s.add_argument("--out")
    _common(s); s.set_defaults(f=cmd_score)
    b = sp.add_parser("batch", help="many sites from a CSV")
    b.add_argument("input"); b.add_argument("out"); b.add_argument("--kinases", help="comma-separated kinases used for every row without a kinase value")
    b.add_argument("--all-kinases", action="store_true"); b.add_argument("--include-fallback", action="store_true")
    b.add_argument("--zero-based", action="store_true"); b.add_argument("--standardise", action="store_true")
    _common(b); b.set_defaults(f=cmd_batch)
    e = sp.add_parser("embed", help="pre-compute the embedding cache (e.g. before going offline)")
    e.add_argument("--substrates", help="comma-separated accessions"); e.add_argument("--kinases"); e.add_argument("--all-kinases", action="store_true")
    e.add_argument("--include-fallback", action="store_true"); _common(e); e.set_defaults(f=cmd_embed)
    k = sp.add_parser("kinases", help="list supported kinases"); k.set_defaults(f=cmd_kinases)
    v = sp.add_parser("verify", help="check checkpoint sha256"); v.add_argument("--checkpoints"); v.set_defaults(f=cmd_verify)
    fe = sp.add_parser("fetch", help="download checkpoints, atlas or kinase embeddings from the dataset record (needs the direct download link, --url)")
    fe.add_argument("what", choices=["checkpoints", "atlas", "kinase-embeddings"]); fe.add_argument("--dest", required=True); fe.add_argument("--url", help="direct download link of the file, from the dataset record page"); fe.set_defaults(f=cmd_fetch)
    d = sp.add_parser("doctor", help="report what is installed / missing"); d.add_argument("--checkpoints"); d.add_argument("--saprot"); d.add_argument("--foldseek")
    d.add_argument("--cache", default="~/.cache/kincross"); d.set_defaults(f=cmd_doctor)
    at = sp.add_parser("atlas", help="look a pair up in the released atlas (no model run)")
    at.add_argument("--atlas", required=True); at.add_argument("--kinase", required=True); at.add_argument("--substrate", required=True)
    at.add_argument("--position", type=int, required=True); at.add_argument("--zero-based", action="store_true"); at.set_defaults(f=cmd_atlas)
    a = p.parse_args(argv)
    from .errors import KinCROSSError
    try:
        return a.f(a)
    except KinCROSSError as err:
        print(f"error [{err.code}]: {err.msg}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
