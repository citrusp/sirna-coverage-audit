"""Portable scientific signatures. No input data, identifiers or weights exported."""
import csv,hashlib,json,math,re
from pathlib import Path

ROOT=Path(__file__).resolve().parent
EXACT={'layers.csv','pair_membership.csv','pair_blocks.csv','clusters.csv',
       'id_integrity.csv','en_provenance.csv','cm_provenance.csv','moves.csv','overlap.csv'}
FLOAT=re.compile(r'[+-]?(?:\d+\.\d*|\.\d+|\d+[eE][+-]?\d+)(?:[eE][+-]?\d+)?')
def digest(path):
 return hashlib.sha256(path.read_bytes()).hexdigest()

def signature(path):
 """Preserve ordered rows, categorical values, integers and missing positions."""
 if path.name in EXACT:return digest(path)
 digits=6 if path.parent.name in ('data','results') and path.parent.parent.name=='fit' else 8
 def scalar(x):
  if isinstance(x,float) or (isinstance(x,str) and FLOAT.fullmatch(x)):
   f=float(x)
   if not math.isfinite(f):return str(f)
   # Fixed bins, not a pairwise tolerance. Avoid signed zero.
   return format(round(f,digits),'.8f') if round(f,digits) else '0'
  if isinstance(x,dict):return {k:scalar(v) for k,v in x.items()}
  if isinstance(x,list):return [scalar(v) for v in x]
  return x
 h=hashlib.sha256()
 def add(row):
  h.update((json.dumps(scalar(row),sort_keys=True,separators=(',',':'))+'\n').encode())
 if path.suffix=='.json':
  add(json.loads(path.read_text()))
 else:
  with path.open(newline='') as f:
   rows=csv.reader(f);header=next(rows);add(header)
   # Nonunique LP optimizers are checked in verify.py and bounded.py.
   omit={'frontier.csv':{'weights'},'witness.csv':{'weights'},
         'pg_bounded_wins.csv':{'weights','min_ratio','max_ratio'},
         'pg_bounded_cells.csv':{'middle_witness'}}.get(path.name,set())
   keep=[i for i,k in enumerate(header) if k not in omit]
   for r in rows:
    if len(r)!=len(header):raise ValueError('Ragged table '+path.name)
    add([r[i] for i in keep])
 return h.hexdigest()

def compare(path,key,expected,strict=False):
 if digest(path)==expected:return 'exact'
 if strict:raise ValueError('Byte mismatch: '+key)
 saved=json.loads((ROOT/'portable.json').read_text())
 if signature(path)!=saved[key]:raise ValueError('Scientific signature mismatch: '+key)
 return 'portable'

def ledger(path):
 rows=[json.loads(x) for x in path.read_text().splitlines()]
 assert len(rows)==202
 # Exact split membership and tuning choices. Aggregate errors are
 # independently checked against the public panels and private metric tables.
 for r in rows:
  for k in ('prediction_sha256','abs_error'):del r[k]
 return hashlib.sha256(json.dumps(rows,sort_keys=True).encode()).hexdigest()

def confirm_ledger(run):
 if ledger(run/'data/fold_ledger.jsonl')!=json.loads((ROOT/'portable.json').read_text())['folds']:
  raise ValueError('Fold identity or hyperparameter mismatch')
