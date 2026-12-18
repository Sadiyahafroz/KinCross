"""Full end-to-end check (needs SaProt weights, Foldseek, internet; a GPU is strongly recommended).
Scores the cases in reference_cases.csv with the standalone package and compares them with the verified values
(web scorer and/or released atlas). Prints max |difference| and Spearman correlation.

usage: python run_reference_cases.py --checkpoints CK --saprot SAPROT_DIR [--foldseek PATH] [--kinase-embeddings kinase_embeddings.h5] [--device auto]
Expected (from the portable-scorer test): atlas-recipe agreement within ~1e-5 logit when the kinase embeddings are the released ones."""
import argparse, csv, sys
from pathlib import Path
import numpy as np
from kincross import KinCROSS, Request

ap = argparse.ArgumentParser()
ap.add_argument("--checkpoints", required=True); ap.add_argument("--saprot"); ap.add_argument("--foldseek"); ap.add_argument("--kinase-embeddings")
ap.add_argument("--device", default="auto"); ap.add_argument("--cache", default="~/.cache/kincross")
ap.add_argument("--structure-dir", help="folder of AlphaFold files <accession>.pdb to use instead of downloading"); ap.add_argument("--offline", action="store_true")
a = ap.parse_args()
kc = KinCROSS(checkpoints=a.checkpoints, device=a.device, cache_dir=a.cache, saprot=a.saprot, foldseek=a.foldseek, kinase_embeddings=a.kinase_embeddings, structure_dir=a.structure_dir, offline=a.offline)
cases = list(csv.DictReader(open(Path(__file__).with_name("reference_cases.csv"))))
rows = kc.score_many([Request(c["kinase"], int(c["position_1based"]), c["substrate"], c["residue"]) for c in cases])
ref, got = [], []
for c, r in zip(cases, rows):
    if r["status"] != "ok":
        print("FAILED", c["kinase"], c["substrate"], r["error_code"], r["error"]); continue
    d = r["logit"] - float(c["reference_logit"]); ref.append(float(c["reference_logit"])); got.append(r["logit"])
    print(f'{c["kinase"]:6s} {c["substrate"]} {c["residue"]}{c["position_1based"]:>4s} new={r["logit"]:.5f} reference={float(c["reference_logit"]):.5f} diff={d:+.2e} kinase_embedding={r["kinase_embedding_source"]}')
if len(got) > 2:
    rk = lambda v: np.argsort(np.argsort(v))
    print("max |diff|", np.abs(np.array(got) - np.array(ref)).max(), " Spearman", np.corrcoef(rk(got), rk(ref))[0, 1])
