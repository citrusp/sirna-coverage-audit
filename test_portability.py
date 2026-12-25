"""Offline regression checks, using synthetic arrays and one shipped aggregate."""
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from study.evaluate_v9 import scale_distance, neighbors
from portable import compare, signature, digest
from reproduce import manifest
if not __debug__:raise RuntimeError('Enable assertions')
X=np.array([[1e9,1.],[1e9,1.],[1e9,1.000001],[1e9+2,1.]])
dist=[sum((x-y)**2) for x in X for y in X if not np.array_equal(x,y)]
assert scale_distance(X)==np.median(dist)
assert scale_distance(X[:2])==2
assert scale_distance(X[:3])==dist[0]
rng=np.random.default_rng(12)
a=np.round(rng.normal(size=(40,64)),1)
a[0]=.5
a[1,:3]=[.6,.6+1e-12,.6-1e-12]
for k in (1,3,5,20,64):
 expected=np.argsort(-np.round(a,9),axis=1,kind='stable')[:,:k]
 np.testing.assert_array_equal(neighbors(a.copy(),k),expected)
root=Path(__file__).resolve().parent
with TemporaryDirectory() as tmp:
 p=Path(tmp)/'layers.csv'
 ref=root/'v10/data/layers.csv'
 p.write_bytes(ref.read_bytes())
 assert signature(p)==digest(ref)
 rows=p.read_text().splitlines()
 first=rows[1].rsplit(',',1)
 rows[1]=first[0]+','+str(float(first[1])+0.5)
 p.write_text('\n'.join(rows)+'\n')
 try:compare(p,'study/data/layers.csv',digest(ref))
 except ValueError:pass
 else:raise AssertionError('Missed half-credit edit')
 key='v10/results/frontier.csv'
 p=Path(tmp)/'frontier.csv'
 p.write_bytes((root/key).read_bytes().replace(b'\n',b'\r\n'))
 expected=manifest(root/'expected.sha256')[key]
 assert compare(p,key,expected)=='portable'
 try:compare(p,key,expected,True)
 except ValueError:pass
 else:raise AssertionError('Strict mode ignored changed bytes')
print('PASS: direct distances, tied neighbours, half-credit rejection and strict mode')
# A changed decision in a withheld table must be visible even for tiny margins.
with TemporaryDirectory() as tmp:
 p=Path(tmp)/'pg_bounded_wins.csv'
 def trial(margin,strict):
  p.write_text('domain,model,margin,dual_bound,strict,min_ratio,max_ratio,weights\n'
               f'example,M00,{margin},0.123,{strict},0.95,1.05,[]\n')
  return signature(p)
 assert trial(.123,True)==trial(.123000000000001,True)
 assert trial(.123,True)!=trial(.123,False)
 assert trial(.123,True)!=trial(.1231,True)
print('PASS: bounded decision and margin edits detected')
