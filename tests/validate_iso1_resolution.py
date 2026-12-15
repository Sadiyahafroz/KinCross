import os
import json, urllib.request, urllib.error, time, random, sys
B = "http://localhost:8062"; UA = {"User-Agent": "Mozilla/5.0 kincross-lab-check"}
M = json.load(open(os.environ.get("KINCROSS_HOME",".")+"/data/iso_canon_map.json"))["canonical_isoform_of_entries_where_isoform1_differs"]
AV = json.load(open("/tmp/afavail.json"))
def fasta(a):
    t = urllib.request.urlopen(urllib.request.Request(f"https://rest.uniprot.org/uniprotkb/{a}.fasta", headers=UA), timeout=30).read().decode()
    return "".join(t.split("\n")[1:])
def post(b):
    r = urllib.request.Request(B + "/api/predict", data=json.dumps(b).encode(), headers={"Content-Type": "application/json"})
    try: return 200, json.loads(urllib.request.urlopen(r, timeout=180).read())
    except urllib.error.HTTPError as e: return e.code, json.loads(e.read() or b"{}")
def site(seq):
    for i in range(30, len(seq)):
        if seq[i] == "S": return i + 1
    return 30
random.seed(5)
known = ["P34998", "Q9UM54", "Q14157", "O14522", "Q9Y233", "O94880"]
have = [a for a in AV["have"] if a not in known]
sample = known + random.sample(have, 4)
out = {"iso1": [], "missing_model": [], "canonical_isoform": [], "regression": []}
for acc in sample:
    time.sleep(11)
    s1 = fasta(acc + "-1"); sc = fasta(acc); pos = site(s1)
    code, d = post({"kinase": "CDK2", "substrate": acc + "-1", "position": pos})
    row = {"acc": acc + "-1", "len_iso1": len(s1), "len_canon": len(sc), "pos": pos, "status": code}
    if code == 200:
        w = s1[max(0, pos - 8):pos - 1] + "[" + s1[pos - 1] + "]" + s1[pos:pos + 7]
        row.update(returned_acc=d["substrate_accession"], residue_ok=(d["residue"] == s1[pos - 1]), motif_ok=(d["motif"] == w), length_ok=(d.get("substrate_length") == len(s1)),
                   logit=round(d["logit"], 3), ref=d["refstatus"], mapped=d.get("mapped_to"), method=d.get("map_method"), same_seq_as_canon=(s1 == sc))
        mt = d.get("mapped_to")
        if mt: row["mapped_residue_ok"] = (sc[mt["position"] - 1] == s1[pos - 1])
        c2, dc = post({"kinase": "CDK2", "substrate": acc, "position": pos})
        row["canonical_logit_same_position"] = round(dc["logit"], 3) if c2 == 200 else dc.get("detail")
    else: row["detail"] = d.get("detail")
    out["iso1"].append(row)
for acc in AV["miss"][:3]:
    s1 = fasta(acc + "-1")
    code, d = post({"kinase": "CDK2", "substrate": acc + "-1", "position": site(s1)})
    out["missing_model"].append({"acc": acc + "-1", "status": code, "code": d.get("code"), "seq_returned_equals_isoform1": d.get("sequence") == s1, "detail": (d.get("detail") or "")[:110]})
for acc in ["P34998", "Q14157"]:
    time.sleep(11); disp = M[acc]; s = fasta(acc); pos = site(s)
    c1, a = post({"kinase": "CDK2", "substrate": disp, "position": pos}); c2, b = post({"kinase": "CDK2", "substrate": acc, "position": pos})
    out["canonical_isoform"].append({"asked": disp, "status": c1, "returned_acc": a.get("substrate_accession"), "logit_equals_plain_accession": (a.get("logit") == b.get("logit")), "note": (a.get("notes") or [""])[-1][:90]})
for name, pos in (("P04637-1", 315), ("P04637-2", 315), ("P10636-1", 315)):
    c, d = post({"kinase": "CDK2", "substrate": name, "position": pos}); out["regression"].append({"asked": name, "status": c, "acc": d.get("substrate_accession"), "logit": d.get("logit"), "detail": d.get("detail")})
print(json.dumps(out, indent=1))
