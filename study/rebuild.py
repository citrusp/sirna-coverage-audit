"""Reconstruct just the columns queried by the evaluation, from two local public snapshots."""
from pathlib import Path
import sqlite3, hashlib, csv, re, json, argparse, openpyxl
def js(x):return json.dumps(x,ensure_ascii=False,sort_keys=True,separators=(',',':'))
def token(name,obj):return name+'_'+hashlib.sha256(js(obj).encode()).hexdigest()[:24]
def clean(x):
 s=re.sub(r'\s+','',x or '').upper()
 return s if re.fullmatch('[ACGUTN]+',s) else None
def duplex(s,a):return token('duplex',[s,a]) if s and a else None
def value(s):
 try:return float(s)
 except ValueError:return None
def qty(s,units):
 t=re.fullmatch(r'\s*([0-9.]+)\s*([a-zA-Zμµ]+)\s*',s)
 if t and t[2] in units:return float(t[1])*units[t[2]]
def checked(p,h):
 with p.open('rb') as f:
  if hashlib.file_digest(f,'sha256').hexdigest()!=h:raise ValueError('Unexpected source digest: '+p.name)
def rebuild(cm,en,out):
 checked(cm,'dfddf5c7829a036029a59e822dc4faa73cded9c8ec6aafe1a74361c43831722b')
 checked(en,'63af86b268a0727ee73405e54c128c51b7d09544a72be440d304578e52dedd1c')
 if out.exists():raise FileExistsError(out)
 db=sqlite3.connect(out)
 db.executescript("""
 CREATE TABLE raw_records(record_id TEXT PRIMARY KEY,dataset_id TEXT,payload_json TEXT);
 CREATE TABLE constructs(record_id TEXT,construct_id TEXT PRIMARY KEY,target_normalized TEXT,bare_duplex_key TEXT,sense_sequence TEXT,antisense_sequence TEXT);
 CREATE TABLE observations(record_id TEXT,construct_id TEXT,silencing_pct REAL,silencing_comparator TEXT,concentration_nM REAL,time_h REAL,cell_raw TEXT);
 CREATE TABLE construct_reported_forms(construct_id TEXT PRIMARY KEY,form_id TEXT);
 CREATE TABLE record_patents(record_id TEXT,patent_id TEXT);
 CREATE TABLE patents(patent_id TEXT PRIMARY KEY,publication_number TEXT);
 CREATE TABLE strands(strand_id TEXT PRIMARY KEY,role TEXT);
 CREATE TABLE modification_annotations(construct_id TEXT,strand_id TEXT,position_1based INTEGER,canonical_sugar TEXT,explicit_linkage TEXT);
 """)
 book=openpyxl.load_workbook(en,read_only=True,data_only=True);rows=book.active.iter_rows(values_only=True)
 fields=next(rows)
 for j,row in enumerate(rows):
  d={k:'' if v is None else str(v) for k,v in zip(fields,row)}
  rid='EN'+str(j)
  db.execute('insert into raw_records values (?,?,?)',(rid,'sirnamod_snapshot',js({'Seq::'+k:d[k] for k in ['SMDBid','Reference']})))
  db.execute('insert into constructs values (?,?,?,?,?,?)',(rid,rid,None,duplex(clean(d['siRNA sense']),clean(d['siRNA antisense'])),None,None))
 assert j==4893
 book.close()
 aid=token('asset','round2/raw/cmsirnadb_full_raw_mirror.tsv')
 form_fields='Sense_seqence Antisense_seqence Modifications_sense_strand Modifications_AntiSense_strand Modification_Types_Sense_strand Modification_Types_Antisense_strand'.split()
 with cm.open(encoding='utf-8-sig',newline='') as f:
  for i,d in enumerate(csv.DictReader(f,delimiter='\t'),2):
   rid=token('row',[aid,i]);cid=token('construct',rid)
   s,a=clean(d['Sense_seqence']),clean(d['Antisense_seqence'])
   target=d['Target_Gene']
   db.execute('insert into raw_records values (?,?,?)',(rid,'cm_original_full','{}'))
   db.execute('insert into constructs values (?,?,?,?,?,?)',(rid,cid,target,duplex(s,a),s,a))
   dose=qty(d['Concentration'],{'pM':.001,'nM':1,'uM':1000,'µM':1000,'μM':1000,'mM':1e6})
   tm=qty(d['Time_of_administration'].lower(),{'h':1,'hr':1,'hours':1,'hour':1,'d':24,'day':24,'days':24})
   y=value(d['Inhibition'])
   db.execute('insert into observations values (?,?,?,?,?,?,?)',(rid,cid,y,'=' if y is not None else None,dose,tm,d['Cell_Type']))
   parts={k:d[k] for k in form_fields}
   if any(parts.values()):
    fid='reported_form_'+hashlib.sha256(('CMsiRNAdb_original_notation'+js(parts)).encode()).hexdigest()[:24]
    db.execute('insert into construct_reported_forms values (?,?)',(cid,fid))
   for pub in sorted(set(re.sub(r'\s+','',x) for x in re.findall(r'\b(?:US|EP|WO|CN|JP|KR|CA|AU|TW)\s*\d[\d\s]*[ABC]\s*\d?\b',d['patent_ID']))):
    db.execute('insert or ignore into patents values (?,?)',(pub,pub))
    db.execute('insert into record_patents values (?,?)',(rid,pub))
   for role,seq in [('sense',s),('antisense',a)]:
    if not seq:continue
    sid=str(i)+role
    db.execute('insert into strands values (?,?)',(sid,role))
    annotations=[]
    for term in d['Modification_Types_'+role.capitalize()+'_strand'].split(' || '):
     match=re.match(r'^(\d+)\*(.*)$',term)
     if not match:continue
     desc=match[2]
     sugar=next((v for k,v in [("2'-O-Methyl","2-O-methylribose"),("2'-Fluoro","2-fluororibose"),("2'-Deoxy","2-deoxyribose")] if k in desc),None)
     link='phosphorothioate_3prime' if "3'-Phosphorothioate" in desc else None
     annotations.append((cid,sid,int(match[1]),sugar,link))
    db.executemany('insert into modification_annotations values (?,?,?,?,?)',annotations)
 assert i==43154
 db.commit();db.close()
 print('Evaluation projection created from 4,894 metadata rows and 43,153 patent rows.')
if __name__=='__main__':
 p=argparse.ArgumentParser()
 for k in ('cm','en','out'):p.add_argument('--'+k,type=Path,required=True)
 rebuild(**vars(p.parse_args()))
