"""Independent readback of a verified private run. No optimizer or refitting."""
import sys,json,hashlib
from portable import compare,confirm_ledger
from reproduce import numeric,manifest
from bridge import reconcile
from pathlib import Path
import numpy as np
import pandas as pd
if not __debug__:raise RuntimeError('Use assertions')
root=Path(__file__).resolve().parent
out=Path(sys.argv[1])
def digest(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def verify(file,base):
 entries=file.read_text().splitlines()
 for line in entries:
  h,k=line.split(maxsplit=1)
  assert digest(base/k)==h,k
 print(file.relative_to(root),len(entries),'exact')
verify(root/'SHA256SUMS.txt',root)
report=json.loads((out/'verification.json').read_text())
strict=report['mode']=='exact'
assert strict or report['mode']=='portable'
for k,h in report['output_sha256'].items():assert digest(out/k)==h,k
confirm_ledger(out/'fit')
reconcile(out/'fit',write=False)
for base,prefix,table in [('fit','study/','study/expected.sha256'),('audit','','expected.sha256')]:
 entries=manifest(root/table)
 assert len(entries)==(49 if base=='fit' else 21)
 for k,h in entries.items():compare(out/base/k,prefix+k,h,strict)
 print(base,len(entries),'verified')
for k,h in manifest(root/'v10/inputs.sha256').items():
 p=out/'audit/v10'/k
 if digest(p)!=h:
  assert not strict and p.name in ('components.csv','sign_repeats.csv','paired_runs.csv')
  numeric(p,root/'v10'/k)
verify(root/'v10/local_inputs.sha256',out/'audit/v10')
for p in (root/'panels').glob('*.csv'):
 if p.read_bytes()!=(out/'panels'/p.name).read_bytes():
  assert not strict,p.name
  numeric(out/'panels'/p.name,p)
assert digest(root/'precision.csv')==digest(out/'precision.csv')
# Derive Fig. 2D from fold sums, without the fitted metrics or size-controls tables.
folds=[json.loads(line) for line in (out/'fit/data/fold_ledger.jsonl').read_text().splitlines()]
assert len(folds)==202
size=pd.read_csv(root/'panels/size.csv')
n=0
for co,name in [('mapped','EN'),('without19282453','Reduced'),('main_proxy','CM')]:
 held=[x for x in folds if x['cohort']==co and x['protected']=='ref']
 assert len(held)==5
 matched=[x for x in folds if x['cohort']==co and x['split']=='matched']
 for m,code in [('Ridge','Ridge_SeqMod'),('KRR','RBF_KRR_SeqMod'),('kNN','Sim_kNN_SeqMod')]:
  def mae(rows):return sum(x['abs_error'][code] for x in rows)/sum(x['test'] for x in rows)
  dif=[]
  for seed in sorted({x['seed'] for x in matched}):
   rows=[x for x in matched if x['seed']==seed]
   assert [x['test'] for x in rows]==[x['test'] for x in held]
   dif.append(mae(held)-mae(rows))
  assert min(dif)>0
  n+=len(dif)
  ref=size[(size.cohort==name)&(size.model==m)].iloc[0]
  np.testing.assert_allclose([min(dif),np.mean(dif),max(dif)],ref[['min','mean','max']].to_numpy(float),atol=1e-8,rtol=0)
assert n==39
print('Fig. 2D, all 39 contrasts verified against fold sums')
for i in ['1','2','3','4','S1','S2']:
 for ext,magic in [('svg',b'<?xml'),('png',b'\x89PNG'),('pdf',b'%PDF')]:
  assert (out/'figures'/('Fig'+i+'.'+ext)).read_bytes().startswith(magic)
print('PASS:',report['mode'],'private replay')
