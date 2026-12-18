"""One-off maintainer check (not needed by users): the kinase window table in kincross/data/kinases.tsv must equal the windows the
released scorer derives from the training script + v2 extension.  usage: python validate_catalog_against_training_script.py PORTABLE_SCORER_DIR"""
import os, sys, types
from pathlib import Path
import csv
# the training script imports scikit-learn/scipy for metrics only; stub them so no extra install is needed
for _n in ('sklearn','sklearn.metrics','scipy','scipy.stats'):
    sys.modules.setdefault(_n, types.ModuleType(_n))
for _f in ('average_precision_score','roc_auc_score'):
    setattr(sys.modules['sklearn.metrics'], _f, None)
sys.modules['scipy.stats'].spearmanr = None
AM = Path(sys.argv[1]) / "atlas_model"
os.environ["KINCROSS_DOMAINS"] = str(AM / "kinase_domain_boundaries.tsv")
mod = types.ModuleType("m12"); mod.__file__ = str(AM / "train_M12_domaincomplete.py"); sys.modules["m12"] = mod
exec(compile((AM / "train_M12_domaincomplete.py").read_text(), mod.__file__, "exec"), mod.__dict__)
excluded = set((AM / "v2_excluded_kinases.txt").read_text().split())
for line in (AM / "domain_boundaries_v2_extension.tsv").read_text().splitlines()[1:]:
    u, s, e = line.split("\t")
    if u not in excluded:
        mod.DOMAIN_BOUNDARIES[u] = (int(s), int(e))
cat = list(csv.DictReader(open(Path(__file__).parents[1] / "src/kincross/data/kinases.tsv"), delimiter="\t"))
bad = 0
for r in cat:
    d = mod.DOMAIN_BOUNDARIES.get(r["accession"])
    want = (int(r["start_1based"]), int(r["used_end_1based"])) if r["input"] == "domain" else None
    req = (int(r["start_1based"]), int(r["requested_end_1based"])) if r["input"] == "domain" else None
    if (d is None) != (want is None) or (d is not None and tuple(d) != req):
        bad += 1; print("MISMATCH", r["accession"], r["gene"], d, req)
print(f"{len(cat)} kinases checked, {sum(r['input']=='domain' for r in cat)} domain / {sum(r['input']!='domain' for r in cat)} first-256; mismatches: {bad}")
print("KIN_MAX_LEN", mod.KIN_MAX_LEN, "WINDOW", mod.WINDOW, "fallback", mod.DOMAIN_FALLBACK_WINDOW)
print("rows where used_end != requested_end:", sum(r['used_end_1based'] != r['requested_end_1based'] for r in cat))
