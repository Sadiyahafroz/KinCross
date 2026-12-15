import os
import json, urllib.request, time
D=os.environ.get("KINCROSS_HOME",".")+"/data/iso_cache/"
def trim(p): return "\n".join(l for l in p.splitlines() if l.startswith("ATOM") and l[12:16].strip() in ("N","CA","C","O","CB")) + "\nEND\n"
def score(pdb,pos):
    r=urllib.request.Request(os.environ.get("KINCROSS_SCORER_URL","http://127.0.0.1:8072")+"/score",data=json.dumps({"kinase":"CDK2","structure":pdb,"structure_kind":"predicted","chain":"A","position":pos}).encode(),headers={"Content-Type":"application/json"})
    return json.loads(urllib.request.urlopen(r,timeout=180).read())
for acc,pos in (("P34998-1",32),("Q9ULZ0-1",41),("Q9UM54-1",55)):
    full=open(D+f"AF-{acc}-F1.pdb").read(); t=trim(full)
    a=score(full,pos); time.sleep(12); b=score(t,pos); time.sleep(12)
    print(acc,len(full),len(t),a["logit"],b["logit"],a["logit"]==b["logit"],a.get("seed_logits")==b.get("seed_logits"),a.get("site_plddt"),b.get("site_plddt"))
