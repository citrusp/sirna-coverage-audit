"""Post hoc checks on anonymous aggregate scores. Run with assertions enabled."""
from pathlib import Path
import itertools,math
import numpy as np
import pandas as pd
if not __debug__:raise RuntimeError('Assertions are required')
root=Path(__file__).resolve().parents[1]
data=root/'data'
out=root/'results'
out.mkdir(exist_ok=True)
def read(name):return pd.read_csv(data/(name+'.csv'))
def save(name,rows):
 df=pd.DataFrame(rows)
 df.to_csv(out/(name+'.csv'),index=False,float_format='%.12g')
 return df
cohorts={'mapped':'EN','without19282453':'Reduced','main_proxy':'CM'}
models={'Ridge_SeqMod':'Ridge','RBF_KRR_SeqMod':'KRR','Sim_kNN_SeqMod':'kNN'}
names=list(models.values())
g=read('ensirna_by_group')
layers=[];methods=[];deletions=[]
for c in ['mapped','without19282453']:
 for code,name in models.items():
  d=g[(g.cohort==c)&(g.model==code)]
  def sub(split):return d[d.split==split].set_index('group').sort_index()
  a,b=sub('Random_ID_5fold'),sub('Reference_Grouped_5fold')
  assert a.index.is_unique and a.n.equals(b.n)
  q=pd.DataFrame(dict(n=a.n,x=a.r,y=b.r,u=a.rho,v=b.rho)).dropna(subset=['x','y'])
  key=dict(cohort=cohorts[c],model=name)
  n=q.n.to_numpy();x=q.x.to_numpy();y=q.y.to_numpy();delta=y-x
  assert n.min()>=2 and len(n)==(35 if c=='mapped' else 34)
  small=n<4
  assert small.sum()==5 and n[small].sum()==14
  for title,t in [('2-3',small),('4-9',(n>=4)&(n<10)),('10+',n>=10)]:
   layers.append(dict(**key,stratum=title,studies=t.sum(),records=n[t].sum(),mean=delta[t].mean(),contribution=delta[t].sum()/len(n),positive=(delta[t]>1e-10).sum(),negative=(delta[t]<-1e-10).sum()))
  def add(title,t,w=1,fish=False,rank=False):
   w=np.broadcast_to(w,n.shape)[t]
   def mean(z):return np.tanh(np.average(np.arctanh(z[t]),weights=w)) if fish else np.average(z[t],weights=w)
   left,right=(mean(q.u.to_numpy()),mean(q.v.to_numpy())) if rank else (mean(x),mean(y))
   methods.append(dict(**key,method=title,studies=t.sum(),records=n[t].sum(),base=left,held=right,delta=right-left))
  alln=n>=2
  good=(n>=4)&(abs(x)<1)&(abs(y)<1)
  add('equal',alln);add('by_n',alln,n);add('four',~small);add('ten',n>=10)
  add('common',good);add('Fisher_equal',good,fish=True);add('Fisher_n3',good,n-3,fish=True)
  add('rank',np.isfinite(q.u.to_numpy()+q.v.to_numpy()),rank=True)
  ix=np.array(list(itertools.combinations(range(len(n)),5)),dtype=np.int16)
  vals=(delta.sum()-delta[ix].sum(1))/(len(n)-5)
  assert len(vals)==math.comb(len(n),5)
  deletions.append(dict(**key,subsets=len(vals),full=delta.mean(),after=delta[~small].mean(),lower=vals.min(),upper=vals.max(),negative=(vals< -1e-10).mean(),opposite=(vals*np.sign(delta.mean())< -1e-10).mean()))
save('strata',layers);est=save('summaries',methods);save('omit_five',deletions)
print(est[est.cohort=='EN'].round(4).to_string(index=False))
pairs=read('pair_blocks')
clusters=read('clusters')
cols=['pairs','cross']+names
keys=['cohort','split','block']
assert not clusters.duplicated(keys+['cluster']).any()
pd.testing.assert_frame_equal(clusters.groupby(keys)[cols].sum(),pairs.set_index(keys)[cols].sort_index(),check_exact=True)
def score(t):
 n=t.pairs.to_numpy()
 v=t[names].to_numpy()
 assert (n>0).all() and (v>=0).all() and (v<=n[:,None]).all()
 return np.array([v.sum(0)/n.sum(),(v/n[:,None]).mean(0)])*100
def winners(s):return [names[np.argmax(r)] if np.diff(sorted(r)[-2:])[0]>1e-10 else 'tie' for r in s]
def row(t):
 s=score(t);i,j=winners(s)
 return dict(blocks=len(t),pairs=t.pairs.sum(),P=i,D=j,**{label+'_'+model:v for label,r in zip(['P','D'],s) for model,v in zip(names,r)})
summary=[];curve=[];drops=[];intervals=[];omits=[];diagnostics=[]
for (c,h),t in pairs.groupby(['cohort','split'],sort=False):
 key=dict(cohort=cohorts[c],split=h.split('_')[0])
 t=t.sort_values(['pairs','block'],ascending=[False,True])
 n=t.pairs.to_numpy();w=n/n.sum()
 assert abs(w.sum()-1)<1e-12
 totals=score(t);orig=winners(totals)
 if key['split']!='Random':assert t.cross.sum()==0
 b=clusters[(clusters.cohort==c)&(clusters.split==h)]
 summary.append(dict(**key,**row(t),clusters=b.cluster.nunique(),effective=1/(w@w),top1=w[0],top5=sum(w[:5]),top10=sum(w[:10]),half=np.searchsorted(np.cumsum(w),.5)+1))
 for k,(v,r) in enumerate(zip(n,np.cumsum(w)),1):
  curve.append(dict(**key,position=k,count=v,cumulative=r))
 for k in range(11):
  drops.append(dict(**key,removed=k,tied_cut=bool(k and n[k]==n[k-1]),remaining=w[k:].sum(),**row(t.iloc[k:])))
 for g0 in sorted(b.cluster.unique()):
  r=b[b.cluster!=g0].groupby('block')[cols].sum()
  assert r.pairs.sum()==n.sum()-b[b.cluster==g0].pairs.sum()
  omits.append(dict(**key,cluster=g0,retained=winners(score(r))==orig,**row(r)))
 for k in range(len(t)):
  if winners(score(t.drop(t.index[k])))!=orig:
   diagnostics.append(dict(**key,position=k+1,share=w[k],**row(t.drop(t.index[k]))))
 rng=np.random.default_rng(818)
 v=t[names].to_numpy()
 samples=[]
 for _ in range(20):
  ix=rng.integers(0,len(t),(500,len(t)))
  samples.append(100*(v[ix].sum(1)/n[ix].sum(1)[:,None]-(v/n[:,None])[ix].mean(1)))
 res=np.concatenate(samples)
 for i,j in itertools.combinations(range(3),2):
  a,z=totals[:,i]-totals[:,j]
  diff=res[:,i]-res[:,j]
  lo,hi=np.quantile(diff,[.025,.975])
  intervals.append(dict(**key,left=names[i],right=names[j],pair=a,duplex=z,shift=a-z,low=lo,high=hi))
s=save('concentration',summary);save('profile',curve);save('trim',drops);save('shift',intervals)
save('cluster_omit',omits);save('changed_omissions',diagnostics)
print(s[['cohort','split','clusters','effective','top1','top5','top10','half']].round(4).to_string(index=False))
