"""Regenerate manuscript-level sensitivity analyses from de-identified summaries."""
import numpy as np,pandas as pd,itertools,json
from pathlib import Path
home=Path(__file__).resolve().parents[1];d=home/'data';out=home/'results';out.mkdir(exist_ok=True)
def read(n):return pd.read_csv(d/(n+'.csv'))
def save(name,t):
 z=pd.DataFrame(t);z.to_csv(out/(name+'.csv'),index=False,float_format='%.12g');return z
co={'mapped':'EN','without19282453':'Reduced','main_proxy':'CM'}
mods={'Ridge_SeqMod':'Ridge','RBF_KRR_SeqMod':'KRR','Sim_kNN_SeqMod':'kNN'}
m=pd.concat([read(t+'_metrics') for t in ['ensirna','cm']])
g=read('ensirna_by_group')
m=m[m.cohort.isin(co)]
def lab(h):return h.split('_')[0]
s=read('size_controls');rows=[]
for (c,k),a in s.groupby(['cohort','model'],sort=False):
 b=m[(m.cohort==c)&(m.model==k)&m.split.str.startswith(('Reference','Disclosure'))].iloc[0]
 z=a.pivot(index='seed',columns='allocation',values='MAE')
 assert len(z)==(3 if c=='main_proxy' else 5)
 folds=json.loads((d/('cm_summary.json' if c=='main_proxy' else 'ensirna_summary.json')).read_text())['folds']
 sizes=[str(f['test']) for f in folds if f['cohort']==c and f['split']==b.split]
 assert (a[a.allocation=='matched'].sizes=='/'.join(sizes)).all()
 dif=b.record_MAE-z.matched
 rows.append([co[c],mods.get(k,k),len(z),z.balanced.mean() if 'balanced' in z else np.nan,z.matched.mean(),b.record_MAE,dif.mean(),dif.min(),dif.max(),int((dif>0).sum())])
size=save('size',pd.DataFrame(rows,columns='cohort model draws balanced matched source mean min max positive'.split()))
print(size[size.model.isin(mods.values())].round(3).to_string(index=False))
rows=[];threshold=[]
for c in ['mapped','without19282453']:
 for k,name in mods.items():
  a=g[(g.cohort==c)&(g.model==k)]
  z=a.pivot(index='group',columns='split',values='r')[['Random_ID_5fold','Reference_Grouped_5fold']].dropna()
  z.columns=['base','held'];z['n']=a[a.split=='Random_ID_5fold'].set_index('group').n
  z['delta']=z.held-z.base
  for n in range(1,31):
   t=z[z.n>=n]
   threshold.append(dict(cohort=co[c],model=name,minimum=n,groups=len(t),records=t.n.sum(),change=t.delta.mean(),id_r=t.base.mean(),held_r=t.held.mean()))
  assert np.isclose(sum(z[z.n<10].delta)/len(z)+sum(z[z.n>=10].delta)/len(z),z.delta.mean())
  for label,t in [('all',z),('small',z[z.n<10]),('large',z[z.n>=10])]:
   diff=t.delta.to_numpy();idx=np.random.default_rng(716).integers(0,len(t),(10000,len(t)))
   lo,hi=np.quantile(diff[idx].mean(axis=1),[.025,.975])
   loo=(sum(diff)-diff)/(len(diff)-1)
   rows.append(dict(cohort=co[c],model=name,stratum=label,groups=len(t),records=t.n.sum(),record_share=t.n.sum()/z.n.sum(),group_share=len(t)/len(z),base=t.base.mean(),held=t.held.mean(),delta=diff.mean(),contribution=sum(diff)/len(z),lower=lo,upper=hi,omit_min=min(loo),omit_max=max(loo),n_declined=sum(diff< -1e-10)))
save('thresholds',threshold)
a=save('influence',rows);print(a[a.cohort=='EN'].round(3).to_string(index=False))
p=read('pair_blocks');check=read('pair_membership')
assert len(check)==10 and (check.groupby('cohort').digest.nunique()==1).all()
def leader(y):return np.argmax(y,axis=-1)
def gap(y):return np.sort(y)[-1]-np.sort(y)[-2]
def unique(y):return np.diff(np.sort(y,axis=1)[:,-2:],axis=1).ravel()>1e-12
rows=[];sensitivity=[];allpairs=[]
for (c,h),t in p.groupby(['cohort','split'],sort=False):
 names=list(mods.values());a=t[names].to_numpy();n=t.pairs.to_numpy();x=a/n[:,None]
 y=a.sum(0)/sum(n);z=x.mean(0);i,j=leader(y),leader(z)
 v=m[(m.cohort==c)&(m.split==h)].set_index('model').loc[list(mods)]
 assert np.allclose(y,v.fixed_pair_eq,atol=1e-10,rtol=0) and np.allclose(z,v.fixed_duplex_eq,atol=1e-10,rtol=0)
 assert (v.fixed_pairs==sum(n)).all() and (v.fixed_duplexes==len(t)).all()
 rng=np.random.default_rng(717)
 samples=[]
 for _ in range(20):
  idx=rng.integers(0,len(t),(500,len(t)))
  samples.append((a[idx].sum(1)/n[idx].sum(1)[:,None],x[idx].mean(1)))
 P,D=[np.vstack(vv) for vv in zip(*samples)]
 lp=(a.sum(0)-a)/(sum(n)-n[:,None]);ld=(x.sum(0)-x)/(len(t)-1)
 def stable(u,v):return (unique(u)&unique(v)&(leader(u)==i)&(leader(v)==j))
 row=dict(cohort=co[c],split=lab(h),blocks=len(t),pairs=sum(n),cross=sum(t.cross),pair_lead=names[i],duplex_lead=names[j],pair_gap=100*gap(y),duplex_gap=100*gap(z),changed=i!=j,lead_recurrence=stable(P,D).mean(),omit_count=stable(lp,ld).sum(),any_change=(unique(P)&unique(D)&(leader(P)!=leader(D))).mean(),largest_share=max(n)/sum(n))
 rows.append(row)
 for l,r in itertools.combinations(range(3),2):
  for weight,val,b in [('pair',y,P),('duplex',z,D)]:
   lo,hi=np.quantile((b[:,l]-b[:,r])*100,[.025,.975])
   allpairs.append(dict(cohort=co[c],split=lab(h),contrast=names[l]+' minus '+names[r],weight=weight,delta=100*(val[l]-val[r]),lo=lo,hi=hi))
 for tol in [0,.25,.5,1,2]:
  sensitivity.append(dict(cohort=co[c],split=lab(h),margin=tol,change=i!=j and min(row['pair_gap'],row['duplex_gap'])>tol))
rank=save('ranking',rows);save('contrasts',allpairs);save('margins',sensitivity)
print(rank.round(3).to_string(index=False))
ov=read('overlap')
assert ov.id_shared.sum()==0
z=ov.groupby(['cohort','split'],sort=False).sum(numeric_only=True).drop(columns=['fold','train']).reset_index()
print(save('overlap_counts',z).to_string(index=False))
print(read('challenge').round(4).to_string(index=False))
