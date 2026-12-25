"""Audit source metadata only, using a read-only database or a verified projection."""
from pathlib import Path
import sqlite3,sys,csv,json,hashlib,re
from collections import Counter
import openpyxl
if not __debug__:raise RuntimeError('Enable assertions')
db,work,folder=map(Path,sys.argv[1:])
folder.mkdir(exist_ok=True)
con=sqlite3.connect(db.resolve().as_uri()+'?mode=ro',uri=True)
code=Path(__file__).resolve().parent
hashes=json.loads((code/'input_sha256.json').read_text())
def ids(name):
 p=work/(name+'.xlsx')
 assert hashlib.sha256(p.read_bytes()).hexdigest()==hashes[p.name]
 w=openpyxl.load_workbook(p,read_only=True,data_only=True)
 rows=w.worksheets[0].values;j=next(rows).index('ID')
 x=[str(row[j]).strip() for row in rows];w.close()
 return Counter(x)
lookup=dict(con.execute("""SELECT json_extract(payload_json,'$."Seq::SMDBid"'),json_extract(payload_json,'$."Seq::Reference"') FROM raw_records WHERE dataset_id='sirnamod_snapshot'"""))
assert len(lookup)==4894
def write(name,rows):
 with (folder/(name+'.csv')).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
test=ids('test_88');rows=[];integrity=[]
for j in range(1,6):
 tr=ids('train_88_'+str(j));va=ids('valid_88_'+str(j));dev=tr+va
 assert len(test)==sum(test.values())==352 and not test&dev and len(dev)==3158 and sum(dev.values())==3160
 duplicates={k for k,n in dev.items() if n>1}
 assert len(duplicates)==2 and all(not lookup.get(k) for k in duplicates)
 assert not {k for k in tr&va if lookup.get(k)}
 integrity.append(dict(fold=j,development_rows=sum(dev.values()),distinct=len(dev),duplicate_keys=len(duplicates),duplicate_linked=0,train_validation_shared=len(tr&va),development_test_shared=len(dev&test)))
 if j==1:master=dev
 assert dev==master
 refs=lambda ix:Counter(lookup.get(k) for k in ix if lookup.get(k))
 for r,n in sorted(refs(test|dev).items()):
  rows.append(dict(fold=j,source=r,kind='numeric' if r.isdigit() else 'joint_patent',total=n,test=refs(test)[r],train=refs(tr)[r],validation=refs(va)[r]))
assert len(rows)==220
write('en_provenance',rows)
write('id_integrity',integrity)
q="""WITH origins AS (SELECT record_id,min(publication_number) AS pub FROM record_patents JOIN patents USING(patent_id)
 GROUP BY record_id HAVING count(DISTINCT publication_number)=1)
 SELECT pub,target_normalized,count(*) FROM raw_records r JOIN constructs co USING(record_id)
 JOIN observations USING(record_id,construct_id) JOIN construct_reported_forms USING(construct_id) JOIN origins USING(record_id)
 WHERE dataset_id='cm_original_full' AND target_normalized IN
 (SELECT target_normalized FROM raw_records JOIN constructs USING(record_id) WHERE dataset_id='cm_original_full' GROUP BY target_normalized ORDER BY count(*) DESC LIMIT 11)
 AND silencing_pct BETWEEN 0 AND 100 AND silencing_comparator='=' AND bare_duplex_key<>'' AND form_id<>'' AND pub<>'' AND concentration_nM>0 AND trim(cell_raw)<>''
 GROUP BY pub,target_normalized"""
cm=Counter();targets=set()
for pub,target,n in con.execute(q):
 cm[pub]+=n;targets.add(target)
link=code/'metadata/matched_clauses.tsv'
assert hashlib.sha256(link.read_bytes()).hexdigest()==hashes[link.name]
edges={r['incorporating_candidate']:r['referenced_candidate'] for r in csv.DictReader(link.open(),delimiter='\t') if r['scope']=='explicit_whole_text'}
assert len(edges)==2 and len(cm)==55 and len(targets)==11 and sum(cm.values())==32315
assert len({edges.get(k,k) for k in cm})==53
normalize=lambda k:re.sub('[^A-Z0-9]','',k.upper())
joint=[r['source'] for r in rows[:44] if r['kind']=='joint_patent']
assert len(joint)==1
enpat={normalize(k) for k in joint[0].split(',')}
write('cm_provenance',[dict(publication=k,disclosure=edges.get(k,k),records=cm[k],same_normalized_number=normalize(k) in enpat) for k in sorted(cm)])
for kind in ['numeric','joint_patent']:
 rr=[r for r in rows[:44] if r['kind']==kind]
 print(kind,len(rr),sum(r['total'] for r in rr),sum(r['test'] for r in rr))
print('CM publications, disclosures, targets, matched publication numbers',len(cm),53,len(targets),len(enpat&set(map(normalize,cm))))
con.close()
