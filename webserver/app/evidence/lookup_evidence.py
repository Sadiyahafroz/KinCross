"""Read-only offline context lookup; no prediction, network or server dependencies."""
import sqlite3,json,argparse
from pathlib import Path

class EvidenceLookup:
 def __init__(self,path=None):
  path=Path(path or Path(__file__).with_name('evidence.sqlite')).resolve()
  self.db=sqlite3.connect(path.as_uri()+'?mode=ro',uri=True)
  self.db.row_factory=sqlite3.Row
  self.tissues=json.loads(self.db.execute("SELECT value FROM metadata WHERE key='tissues'").fetchone()[0])
  self.shared_nodes=json.loads(self.db.execute("SELECT value FROM metadata WHERE key='ambiguous_string_entities'").fetchone()[0])
  self.proteins={};self.locs={};self.expr={};self.ids={}
 def close(self):self.db.close()
 def protein(self,a):
  if a not in self.proteins:
   r=self.db.execute('SELECT * FROM proteins WHERE accession=?',(a,)).fetchone();self.proteins[a]=dict(r) if r else None
  return self.proteins[a]
 def stringids(self,a):
  if a not in self.ids:self.ids[a]=[r[0] for r in self.db.execute('SELECT string_id FROM accession_string WHERE accession=? ORDER BY string_id',(a,))]
  return self.ids[a]
 def hpa(self,p,table):
  if p is None:return None,'lookup_failure'
  if not p['hpa_gene']:return None,'lookup_failure' if p['hpa_mapping'].startswith('ambiguous') else 'evidence_unavailable'
  cache=self.locs if table=='localization' else self.expr;g=p['hpa_gene']
  if g not in cache:
   r=self.db.execute('SELECT * FROM '+table+' WHERE ensembl_gene=?',(g,)).fetchone();cache[g]=dict(r) if r else None
  return cache[g],None if cache[g] else 'evidence_unavailable'
 def pair(self,kinase,substrate):
  k=self.protein(kinase);s=self.protein(substrate)
  out={}
  kl,ke=self.hpa(k,'localization');sl,se=self.hpa(s,'localization')
  if ke or se:out['localization']={'status':'lookup_failure' if 'lookup_failure' in (ke,se) else 'evidence_unavailable','detail':'missing or ambiguous HPA accession mapping/annotation'}
  else:
   a=set(json.loads(kl['locations_json']));b=set(json.loads(sl['locations_json']));sh=sorted(a&b)
   out['localization']={'status':'support_found' if sh else 'no_support_found','shared':sh,'kinase':sorted(a),'substrate':sorted(b),'source':'HPA Main + Additional location, exact terms','ensembl_genes':[kl['ensembl_gene'],sl['ensembl_gene']]}
   if not a or not b:out['localization']['status']='evidence_unavailable'
  ke_,ke=self.hpa(k,'expression');se_,se=self.hpa(s,'expression')
  if ke or se:out['expression']={'status':'lookup_failure' if 'lookup_failure' in (ke,se) else 'evidence_unavailable','detail':'missing or ambiguous HPA accession mapping/annotation'}
  else:
   kv=json.loads(ke_['values_json']);sv=json.loads(se_['values_json']);shared=[];st=[]
   for t,a,b in zip(self.tissues,kv,sv):
    if b is not None and b>=1:st.append(t)
    if a is not None and b is not None and a>=1 and b>=1:shared.append({'tissue':t,'kinase_nTPM':a,'substrate_nTPM':b})
   complete=all(x is not None for x in kv+sv);ratio=len(shared)/len(st) if st else None
   status='evidence_unavailable' if not complete else 'support_found' if ratio is not None and ratio>=.5 else 'no_support_found'
   out['expression']={'status':status,'shared_tissues':shared,'substrate_expressed_tissues':st,'fraction_substrate_tissues':ratio,'tissue_count':len(self.tissues),'kinase_observed_tissues':ke_['observed_tissues'],'substrate_observed_tissues':se_['observed_tissues'],'threshold_nTPM':1,'support_fraction_threshold':.5,'definition':'Both genes >=1 nTPM in at least half of substrate-expressed tissues','source':'HPA tissue consensus snapshot','limitations':'Tissue overlap; does not establish same-cell expression, correlation, protein abundance or activity'}
  ki=self.stringids(kinase);si=self.stringids(substrate)
  if not k or not s:inter={'status':'lookup_failure','detail':'accession absent from identifier resource'}
  elif len(ki)>1 or len(si)>1:inter={'status':'lookup_failure','detail':'ambiguous UniProt to STRING mapping','kinase_candidates':ki,'substrate_candidates':si}
  elif any(p['hpa_mapping']=='ambiguous_source_identifier_conflict' for p in (k,s)):inter={'status':'lookup_failure','detail':'primary gene and STRING-derived Ensembl gene conflict; source identity needs adjudication','kinase_candidates':ki,'substrate_candidates':si}
  elif any(p in self.shared_nodes for p in ki+si):inter={'status':'lookup_failure','detail':'STRING entity represents multiple canonical accessions; accession-specific association cannot be assigned reliably','shared_entities':{p:self.shared_nodes[p] for p in ki+si if p in self.shared_nodes}}
  elif not ki or not si:inter={'status':'evidence_unavailable','detail':'UniProt to STRING mapping absent'}
  elif not self.db.execute('SELECT 1 FROM kinases WHERE accession IN (?,?)',(kinase,substrate)).fetchone():inter={'status':'evidence_unavailable','detail':'STRING subset requires at least one supported kinase'}
  else:
   a,b=sorted([ki[0],si[0]]);r=self.db.execute('SELECT * FROM string_edges WHERE protein1=? AND protein2=?',(a,b)).fetchone()
   score=r['experimental']/1000 if r else 0.
   inter={'status':'support_found' if score>=.15 else 'no_support_found','experimental_score':score,'badge_threshold':.15,'string_ids':[ki[0],si[0]],'channels':dict(r) if r else None,'source':'STRING v12.0 detailed functional association network','evidence_category':'experimentally supported association' if score>0 else 'no experimental-channel support in supplied network','direct_physical_binding_established':False,'detection_method':None,'publication_references':None,'limitations':'Experimental-channel association does not by itself establish direct physical contact; no edge is not biological impossibility'}
  out['interaction']=inter
  return out
 def lookup(self,kinase,substrate,residue,position):
  residue=str(residue).upper();validpos=isinstance(position,int) and not isinstance(position,bool) and position>0
  k=self.protein(kinase);s=self.protein(substrate);out=self.pair(kinase,substrate)
  sq=s['sequence'] if s else None
  siteok=validpos and residue in ('S','T','Y') and sq is not None and position<=len(sq) and sq[position-1]==residue
  refs=[]
  if validpos:
   for r in self.db.execute('SELECT * FROM phosphorylation WHERE kinase=? AND substrate=? AND residue=? AND position=?',(kinase,substrate,residue,position)):
    d=dict(r)
    for field in ['sources','references','pmids','source_rows']:
     d[field]=json.loads(d.pop(field+'_json'))
    refs.append(d)
  refcov=bool(self.db.execute('SELECT 1 FROM phosphorylation WHERE substrate=? LIMIT 1',(substrate,)).fetchone())
  if not k or not s:status='lookup_failure';detail='unknown accession; do not collapse isoforms or resolve symbols implicitly'
  elif not validpos or residue not in ('S','T','Y'):status='lookup_failure';detail='require a positive integer position and S/T/Y residue'
  elif sq is None:status='reference_unavailable';detail='canonical sequence coordinates unavailable for this exact accession'
  elif not siteok:status='lookup_failure';detail='queried residue/position does not match supplied canonical sequence'
  elif refs:status='previously_reported';detail='exact accession/residue/position source annotation; experimental validity is not independently established'
  elif refcov:status='unreported_prediction';detail='no exact record in frozen reference; policy requires substrate present in reference and validated sequence'
  else:status='reference_unavailable';detail='substrate absent from frozen phosphorylation reference; coverage cannot be assumed'
  out['phosphorylation']={'status':status,'detail':detail,'records':refs,'reference_substrate_covered':refcov,'absence_implies_novelty':False}
  window=None
  if siteok:window=sq[max(0,position-8):min(len(sq),position+7)]
  kinrow=self.db.execute('SELECT model_input_json FROM kinases WHERE accession=?',(kinase,)).fetchone()
  return {'resource_version':'evidence_20261214_v1','query':{'kinase':kinase,'substrate':substrate,'residue':residue,'position':position},'external_biological_evidence':out,
   'identifiers':{'kinase_gene':k['gene'] if k else None,'substrate_gene':s['gene'] if s else None,'kinase_hpa_mapping':k['hpa_mapping'] if k else None,'substrate_hpa_mapping':s['hpa_mapping'] if s else None},
   'sequence_context':{'source':'supplied canonical FASTA; not asserted to be a live model input','sequence_sha256':s['sequence_sha256'] if s else None,'window_pm7_unpadded':window,'center_index_0based':min(7,position-1) if siteok else None,'coordinate_validated':bool(siteok)},
   'model_derived_information':{'kinase_atlas_input':json.loads(kinrow[0]) if kinrow else None,'actual_prediction_input_and_structure':None,'detail':'Caller must attach exact prediction request/producer provenance. Seed spread, structure features, geometry and model attribution are not inferred from external annotations.'},
   'limitations':['External evidence provides biological context, not a neural-network mechanism or calibrated probability.','Source annotations may be inferred, text-extracted, indirect or training-overlapping; inspect per-record sources.','Source release numbers for HPA/OmniPath were not recorded; use source_manifest.json hashes.']}

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--db',default=None);p.add_argument('kinase');p.add_argument('substrate');p.add_argument('site');a=p.parse_args()
 q=EvidenceLookup(a.db)
 try:print(json.dumps(q.lookup(a.kinase,a.substrate,a.site[0],int(a.site[1:])),indent=2,allow_nan=False))
 finally:q.close()
