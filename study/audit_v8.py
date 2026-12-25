"""Independent standard-library reconstruction of manuscript checks from aggregate data."""
import csv,math,itertools
from pathlib import Path
from collections import defaultdict
from statistics import mean
if not __debug__:raise RuntimeError('Enable assertions')
root=Path(__file__).resolve().parents[1]
def read(path):
 with (root/(path+'.csv')).open(newline='') as f:return list(csv.DictReader(f))
def ok(a,b):assert math.isclose(float(a),float(b),abs_tol=1e-9),(a,b)
def pick(table,**kw):
 rows=[r for r in table if all(r[k]==str(v) for k,v in kw.items())]
 assert len(rows)==1
 return rows[0]
g=read('data/ensirna_by_group')
s=read('results/summaries');om=read('results/omit_five')
models=['Ridge','KRR','kNN']
changes=[];n0=None
for label,model in zip(models,['Ridge_SeqMod','RBF_KRR_SeqMod','Sim_kNN_SeqMod']):
 d={(r['group'],r['split']):(int(r['n']),float(r['r'])) for r in g if r['cohort']=='mapped' and r['model']==model and r['r']}
 a,b='Random_ID_5fold','Reference_Grouped_5fold'
 keys=sorted({k for k,h in d if (k,a) in d and (k,b) in d})
 n={k:d[k,a][0] for k in keys}
 if n0 is None:n0=n
 assert n==n0 and sum(n.values())==3262 and len(n)==35 and sorted(n.values())[:5]==[2,3,3,3,3]
 v=[d[k,b][1]-d[k,a][1] for k in keys]
 changes.append(v)
 for title,x in [('equal',mean(v)),('four',mean(y for k,y in zip(keys,v) if n[k]>=4)),('by_n',sum(y*n[k] for k,y in zip(keys,v))/3262)]:
  ok(x,pick(s,cohort='EN',model=label,method=title)['delta'])
 assert mean(v)>0 and mean(y for k,y in zip(keys,v) if n[k]>=4)<0
totals=list(map(sum,changes));counts=[0,0,0];joint=0
for ix in itertools.combinations(range(35),5):
 masks=[(t-sum(v[i] for i in ix))/30 < -1e-10 for t,v in zip(totals,changes)]
 for j,q in enumerate(masks):counts[j]+=int(q)
 joint+=all(masks)
for j,m in enumerate(models):ok(counts[j]/324632,pick(om,cohort='EN',model=m)['negative'])
print('Five-reference omissions with negative changes by model',counts,'joint',joint,'of',math.comb(35,5))
cuts=read('results/trim');con=read('results/concentration');cluster=read('data/clusters');drop=read('results/cluster_omit')
def score(rows):
 sums=defaultdict(lambda:[0.,0.,0.,0.])
 for r in rows:
  a=sums[int(r['block'])]
  for j,k in enumerate(['pairs']+models):a[j]+=float(r[k])
 return sorted(sums.values(),key=lambda r:-r[0])
def check(rows,expected):
 total=sum(r[0] for r in rows);ok(total,expected['pairs']);ok(len(rows),expected['blocks'])
 for i,m in enumerate(models,1):
  ok(sum(r[i] for r in rows)*100/total,expected['P_'+m])
  ok(mean(r[i]/r[0] for r in rows)*100,expected['D_'+m])
for r in con:
 c,h=r['cohort'],r['split'];long={'EN':'mapped','CM':'main_proxy','Reduced':'without19282453'}[c]
 rows=[x for x in cluster if x['cohort']==long and x['split'].split('_')[0]==h]
 rows.sort(key=lambda x:int(x['block']))
 agg=score(rows);check(agg,r)
 n=[x[0] for x in agg];ok(sum(n)**2/sum(i*i for i in n),r['effective'])
 for i in [1,5,10]:ok(sum(n[:i])/sum(n),r['top'+str(i)])
 for k in range(11):check(agg[k:],pick(cuts,cohort=c,split=h,removed=k))
 for g0 in {x['cluster'] for x in rows}:
  check(score(x for x in rows if x['cluster']!=g0),pick(drop,cohort=c,split=h,cluster=g0))
assert len(cuts)==110 and len(con)==10 and len(read('results/shift'))==30
print('Reconstructed all 110 cumulative cuts and',len(drop),'group omissions from cluster scores')
