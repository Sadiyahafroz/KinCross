"""Isolated regression check (no server, no data needed): kinases without a family/group label
must be returned as 'Unassigned', and the kinase list must be valid strict JSON.
Run:  python3 tests/check_kinase_metadata.py"""
import json, sys
from pathlib import Path
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "app"))
from kinmeta import normalise_kinase_table  # noqa: E402

raw = pd.DataFrame({
    "accession": ["P0C264", "Q9BVS4", "O00141"],
    "gene": ["SBK3", "RIOK2", "SGK1"],
    "group": [float("nan"), float("nan"), "AGC"],     # SBK3 and RIOK2 have no group/family in the atlas table
    "family": [float("nan"), float("nan"), "SGK"],
})
# before: the raw table cannot be serialised under strict JSON (the original /api/kinases failure)
try:
    json.dumps(raw.to_dict("records"), allow_nan=False)
    raise SystemExit("FAIL: expected the raw table to be invalid strict JSON")
except ValueError:
    pass
fixed = normalise_kinase_table(raw)
out = json.dumps(fixed.to_dict("records"), allow_nan=False)      # must not raise
rec = {r["gene"]: r for r in json.loads(out)}
assert rec["SBK3"]["family"] == rec["SBK3"]["group"] == "Unassigned"
assert rec["RIOK2"]["family"] == rec["RIOK2"]["group"] == "Unassigned"
assert rec["SGK1"]["family"] == "SGK" and rec["SGK1"]["group"] == "AGC"
assert raw.family.isna().sum() == 2, "input table must not be modified"
print("PASS: missing family/group -> 'Unassigned'; other kinases unchanged; strict JSON valid")
