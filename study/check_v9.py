"""Independent scalar checks of weighting and covariance summaries."""
from pathlib import Path
from collections import Counter,defaultdict
from statistics import mean
from math import isclose,isfinite
import csv
if not __debug__:raise RuntimeError('Enable assertions')
root=Path(__file__).resolve().parents[1]
def read(p):
 with (root/(p+'.csv')).open(newline='') as f:return list(csv.DictReader(f))
def ok(x,y):assert isclose(float(x),float(y),abs_tol=1e-8),(x,y)
def checkrow(t,**kw):
 v=[p for p in t if all(p[k]==str(x) for k,x in kw.items())]
 assert len(v)==1,kw
 return v[0]
q=read('data/layers')
w=read('results/weights')
shares=read('results/group_shares')
cod={'EN':'mapped','Reduced':'without19282453','CM':'main_proxy'}
models=['Ridge','KRR','kNN']
assert len(w)==80
for row in w:
 co,h,ax,rule=map(row.get,['cohort','split','axis','rule'])
 cells=defaultdict(Counter);ns=Counter();nd=Counter()
 for x in q:
  if x['cohort']!=cod[co] or x['split'].split('_')[0]!=h:continue
  if ax=='numeric_only' and not x['source'].isdigit():continue
  g=x['cluster' if ax=='target' else 'source'];d=x['block']
  for m in models+['pairs']:cells[g,d][m]+=float(x[m])
  ns[g]+=int(x['pairs']);nd[d]+=int(x['pairs'])
 assert len(ns)==int(row['groups']) and len(nd)==int(row['blocks'])
 ks=Counter(g for g,d in cells)
 wg=Counter();wd=Counter();points=Counter()
 for (g,d),r in cells.items():
  n=r['pairs']
  wt={'P':n/sum(ns.values()),'D':n/nd[d]/len(nd),'GP':n/ns[g]/len(ns),'GD':1/ks[g]/len(ns)}[rule]
  wg[g]+=wt;wd[d]+=wt
  for m in models:points[m]+=wt*r[m]/n*100
 for m in models:ok(points[m],row[m])
 for k,weights in [('group_eq',wg),('block_eq',wd)]:
  ok(sum(weights.values()),1);ok(1/sum(t*t for t in weights.values()),row[k])
 sl={x['group']:x for x in shares if (x['cohort'],x['split'],x['axis'])==(co,h,ax)}
 for g,val in wg.items():ok(sl[g][rule],val)
for r in read('results/gap_parts'):ok(r['total'],float(r['mix'])+float(r['within']))
print('Four scores, every upper weight and both concentrations verified for 80 rows')
parts=read('data/components')
for r in parts:
 if not r['r']:continue
 ok(float(r['within'])+float(r['between']),r['r'])
 if r['split']=='ref' or int(r['folds'])==1:ok(r['between'],0)
 if r['model']=='Source_Mean':
  ok(r['within'],0);assert float(r['r'])<=1e-9
base=read('results/components_by_size')
for r in base:
 if r['band']!='4-9' or r['cohort']!='EN' or r['model']=='Base':continue
 assert int(r['sources'])==11 and int(r['cross'])==189 and int(r['all_pairs'])==235
 ok(float(r['within'])+float(r['between']),r['id_r'])
print('Pearson components checked across',len(parts),'source-model rows')
code={'Ridge':'Ridge_SeqMod','KRR':'RBF_KRR_SeqMod','kNN':'Sim_kNN_SeqMod'}
for m,raw in code.items():
 z=[x for x in parts if x['cohort']=='mapped' and x['model']==raw and x['r']]
 by={(r['source'],r['split'],r['seed']):float(r['r']) for r in z}
 n={r['source']:int(r['n']) for r in z}
 keys=set.intersection(*[{x['source'] for x in z if x['split']==sp and x['seed']==str(seed)} for sp,seed in [('id',20261215),('ref',20261215)]+[('balanced',i) for i in range(20261217,20261222)]])
 assert len(keys)==35 and sum(n[k] for k in keys)==3262
 for r in read('results/sign_repeats'):
  if r['model']!=m:continue
  t={k:by[k,'ref','20261215']-by[k,r['scheme'],r['seed']] for k in keys if r['scope']=='complete' or k.isdigit()}
  ok(mean(t.values()),r['full']);ok(mean(v for k,v in t.items() if n[k]>=4),r['after'])
 for r in read('results/paired_runs'):
  if r['model']!=m:continue
  lo,hi=map(int,r['band'].split('-'))
  keep=[k for k in keys if lo<=n[k]<=hi and all((k,sp,str(i)) in by for i in range(20261217,20261222) for sp in ['balanced','same_fold'])]
  ok(mean(by[k,'same_fold',r['seed']]-by[k,'balanced',r['seed']] for k in keep),r['delta'])
print('Source-eligible subsets, five paired refits per stratum, and sign checks verified')
keys=read('results/source_keys')
assert sum(int(x['n']) for x in keys if x['kind']=='joint_patent')==595
for z in read('data/en_provenance'):assert int(z['total'])==int(z['test'])+int(z['train'])+int(z['validation'])
assert len(read('data/cm_provenance'))==55
print('Reference counts and disclosure inventory checked')
