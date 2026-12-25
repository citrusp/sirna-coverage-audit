"""Reconstruct held-out means independently, without importing the evaluator."""
import hashlib,json,csv,sqlite3,sys
from pathlib import Path
from statistics import mean,correlation
from collections import defaultdict
import numpy as np,openpyxl
if not __debug__:raise RuntimeError('Enable assertions')
db,work,folder=map(Path,sys.argv[1:])
con=sqlite3.connect(db.resolve().as_uri()+'?mode=ro',uri=True)
look=dict(con.execute("""select json_extract(payload_json,'$."Seq::SMDBid"'),json_extract(payload_json,'$."Seq::Reference"') from raw_records where dataset_id='sirnamod_snapshot'"""))
con.close()
code=Path(__file__).resolve().parent
hashes=json.loads((code/'input_sha256.json').read_text())
x={}
for k in ['train_88_1','valid_88_1','test_88']:
 f=work/(k+'.xlsx')
 assert hashlib.sha256(f.read_bytes()).hexdigest()==hashes[f.name]
 w=openpyxl.load_workbook(f,read_only=True,data_only=True)
 rows=w.worksheets[0].values;h=next(rows);i,j=h.index('ID'),h.index('PCT')
 for row in rows:
  key=str(row[i]).strip()
  if look.get(key):
   assert key not in x
   x[key]=float(row[j])
 w.close()
assert len(x)==3272
ref=defaultdict(list)
for k in x:ref[look[k]].append(k)
runs={(row['source'],int(row['seed'])):row for row in csv.DictReader((folder/'components.csv').open()) if row['cohort']=='mapped' and row['split'] in ('id','balanced') and row['model']=='Source_Mean'}
for seed in [20261215,*range(20261217,20261222)]:
 rng=np.random.default_rng(seed)
 if seed==20261215:
  fids={key:i%5 for i,key in enumerate(rng.permutation(sorted(x)))}
 else:
  fids=dict(zip(rng.permutation(list(x)),np.repeat(np.arange(5),[655,655,654,654,654])))
 for lo,hi in [(2,3),(4,9)]:
  scores=[];nf=0
  for source,keys in ref.items():
   if not lo<=len(keys)<=hi:continue
   test=runs[source,seed]
   y=[x[k] for k in keys]
   pred=[]
   for k in keys:
    train=[x[j] for j in keys if fids[j]!=fids[k]]
    if not train:break
    pred.append(mean(train))
   nf+=1
   manual=sum(fids[k]!=fids[j] for i,k in enumerate(keys) for j in keys[:i])
   assert int(test['cross'])==manual
   if len(pred)<len(y) or max(pred)-min(pred)<1e-12 or max(y)==min(y):
    assert not test['r'];continue
   r=correlation(y,pred)
   assert r<=1e-10 and abs(r-float(test['r']))<1e-8
   scores.append(r)
  print(seed,lo,hi,'eligible',len(scores),'of',nf,'mean',round(mean(scores),6))
