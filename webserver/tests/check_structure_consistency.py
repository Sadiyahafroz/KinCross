import os, json, urllib.request, urllib.error, time
B=os.environ.get("KINCROSS_URL","http://localhost:8062"); UA={"User-Agent":"Mozilla/5.0 kincross-lab-check"}
def post(b):
    r=urllib.request.Request(B+"/api/predict",data=json.dumps(b).encode(),headers={"Content-Type":"application/json"})
    try: x=urllib.request.urlopen(r,timeout=180); return x.status,json.loads(x.read())
    except urllib.error.HTTPError as e: return e.code,json.loads(e.read() or b"{}")
def get(u): return urllib.request.urlopen(urllib.request.Request(u,headers=UA),timeout=60).read().decode()
def jget(u): return json.loads(get(u))
out={}
# 1 canonical: accession vs upload of the displayed file
for acc,pos,res in (("P04637",315,"S"),("P49841",9,"S")):
    ref=post({"kinase":"CDK2","substrate":acc,"position":pos,"residue":res})[1]
    pdb=get(B+"/api/af_pdb/"+acc)
    up=post({"kinase":"CDK2","structure":pdb,"structure_kind":"predicted","chain":"A","position":pos,"residue":res})[1]
    out[f"{acc} accession vs displayed file"]={"acc":ref["logit"],"upload":up.get("logit"),"equal":ref["logit"]==up.get("logit")}
    time.sleep(11)
# 2 isoforms: accession vs displayed file
for acc,pos in (("P34998-1",32),("P04637-2",33)):
    ref=post({"kinase":"CDK2","substrate":acc,"position":pos})[1]
    pdb=get(B+"/api/af_pdb/"+acc); st=jget(B+f"/api/structure?accession={acc}&position={pos}&residue=S")
    up=post({"kinase":"CDK2","structure":pdb,"structure_kind":"predicted","chain":"A","position":pos,"residue":"S"})[1]
    out[f"{acc} accession vs displayed file"]={"acc":ref["logit"],"upload":up.get("logit"),"equal":ref["logit"]==up.get("logit"),
        "scorer_site_plddt":ref.get("site_plddt"),"viewer_site_plddt":st.get("plddt_site"),"provenance":st["provenance"],"residue_ok":st["residue_matches"],"scorer_residue":ref.get("residue"),"motif":ref.get("motif")}
    time.sleep(11)
# 3 ATR (first-256) and a domain kinase on the same site: accession path + upload path
for kin in ("ATR","CDK2"):
    r=post({"kinase":kin,"substrate":"TP53","position":15,"residue":"S"})[1]
    out[f"{kin}->TP53 S15"]={"logit":r.get("logit"),"kinase_accession":r.get("kinase_accession"),"refstatus":r.get("refstatus"),"pct":r.get("percentile_among_kinase_sites")}
    time.sleep(2)
# 4 sequence only
seq="".join(get("https://rest.uniprot.org/uniprotkb/P04637.fasta").split("\n")[1:])
so=post({"kinase":"CDK2","sequence":seq,"position":315,"residue":"S"})[1]
out["sequence-only TP53 S315"]={"logit":so.get("logit"),"mode":so.get("embedding_mode"),"std":so.get("atlas_comparable"),"ref":so.get("refstatus"),"note":[n[:90] for n in so.get("notes",[])][:1]}
# 5 ranking vs predict (isoform) via live_site
ls=jget(B+"/api/live_site?protein=P34998-1&site=S32&limit=400")
cd=[k for k in ls["ranking"] if k["gene"]=="CDK2"][0]
out["P34998-1 S32 ranking CDK2 vs predict"]={"ranking":cd["score"],"predict":out["P34998-1 accession vs displayed file"]["acc"],"diff":abs(cd["score"]-out["P34998-1 accession vs displayed file"]["acc"])}
print(json.dumps(out,indent=1))
