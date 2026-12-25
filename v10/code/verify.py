"""Check cut and primal witnesses without rerunning an optimizer."""
from audit import get,out,save
import pandas as pd,numpy as np,json
def read(s):return pd.read_csv(out/(s+'.csv'))
s=read('summary').set_index('case');r=read('ranges');w=read('wins')
pg='PG' in s.index
assert len(r)==20*9+3*4560*int(pg)
for key in ['D_max','D_HHI','D_group']:
 assert s.loc['toy0',key]==s.loc['toy1',key]
assert s.loc['toy0','delta']==0 and abs(s.loc['toy1','delta']-1/6)<1e-9
a=get('layers');m=['Ridge','KRR','kNN']
for name,left,right,b,g in [('EN_Duplex_ref',188,3,219,32),('CM_Target_target',299,4,432,9),('CM_Target_disclosure',324,9,432,26),('PG',126,2,186,5)]:
 if name=='PG' and not pg:continue
 row=s.loc[name];delta=left/b-right/g
 assert abs(row.delta-delta)<1e-9
 if name=='PG':
  x=get('external')
 else:
  en=name.startswith('EN')
  x=a[(a.cohort==('mapped' if en else 'main_proxy'))&(a.split==('Duplex_Grouped_5fold' if en else 'Target_LOTO'))].copy()
  x['upper']=x.cluster if name.endswith('_target') else x.source
  x=x.groupby(['block','upper'],as_index=False)[['pairs']+m].sum()
  if en:
   assert sorted(zip(x.upper,x.pairs))==sorted(zip(get('original').upper,get('original').pairs))
 c=read('cert').set_index('case').loc[name]
 blocks=set(map(int,c.blocks.split('|')));groups=set(c.groups.split('|'))
 assert len(blocks)==left and len(groups)==right and set(x[x.block.isin(blocks)].upper.astype(str))==groups
 if name=='PG':continue
 def check(z,f):
  assert min(z)>-1e-8 and abs(sum(z)-1)<1e-8
  for key,n,target in [('block',b,f),('upper',g,delta-f)]:
   mass=x.assign(z=z).groupby(key).z.sum()
   assert abs(abs(mass-1/n).sum()/2-target)<1e-8
  return dict(zip(m,np.array(z)@(x[m].values/x.pairs.values[:,None]*100)))
 for y in read('witness').query('case==@name').itertuples():
  d=y.domain;value=check(json.loads(y.weights),{'lower':0,'upper':delta,'middle':delta/2}[d])
  if y.tag in m:
   best=w[(w.case==name)&(w.domain==d)&(w.model==y.tag)].margin.item()
   assert abs(value[y.tag]-max(value[k] for k in m if k!=y.tag)-best)<1e-7
  else:
   pair,side=y.tag.split();l,h=pair.split('-')
   z=r[(r.case==name)&(r.domain==d)&(r.left==l)&(r.right==h)].iloc[0]
   assert abs(value[l]-value[h]-(z.lo if side=='min' else z.hi))<1e-7
 for y in read('frontier').query('case==@name').itertuples():
  q=check(json.loads(y.weights),y.lower_tv)
  assert abs(q['KRR']-q[y.challenger])<1e-7
# independent check external scores (GD and D)
if pg:
 x=get('external');models=list(x.columns[:-2])
 for rule,k in [('GD','upper'),('D','block')]:
  y=x.groupby(['upper','block'])[models].mean().groupby(level=0).mean().mean() if rule=='GD' else x.groupby('block')[models].mean().mean()
  z=read('scores').query("case=='PG' and rule==@rule").set_index('model')
  assert np.allclose(y,z.loc[models].score,atol=1e-10,rtol=0)
rows=[]
for (case,domain),y in r.groupby(['case','domain']):
 z=w[(w.case==case)&(w.domain==domain)]
 rows.append(dict(case=case,domain=domain,pairs=len(y),reversible=y.both.sum(),P_vs_D=((y.P*y.D<0)&(abs(y.P)>1e-7)&(abs(y.D)>1e-7)).sum(),D_vs_GD=((y.D*y.GD<0)&(abs(y.D)>1e-7)&(abs(y.GD)>1e-7)).sum(),possible=z.possible.sum(),strict=z.strict.sum()))
save('counts',rows)
print('PASS: cut certificates, all primary primal solutions, threshold ties, matched concentration controls')
print(pd.DataFrame(rows).query("case=='PG'"))

if pg:
 err=(get('published').set_index('model').published-read('scores').query("case=='PG' and rule=='GD'").set_index('model').score).abs()
 assert err.count()==96 and err.max()<=.000501
 print('Published GD match 96/96, max absolute error:',err.max())
rows=[]
for (case,domain),y in r.groupby(['case','domain']):
 for eps in ([1e-7,.001,.005,.01] if case=='PG' else [1e-7,.5,1,2]):
  rows.append(dict(case=case,domain=domain,threshold=eps,opposite=((y.lo< -eps)&(y.hi>eps)).sum(),P_D=((y.P*y.D<0)&(abs(y.P)>eps)&(abs(y.D)>eps)).sum(),D_GD=((y.D*y.GD<0)&(abs(y.D)>eps)&(abs(y.GD)>eps)).sum()))
save('thresholds',rows)
