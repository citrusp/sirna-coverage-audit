"""Retrospective composition diagnostics. No individual predictions or sequences."""
from pathlib import Path
import itertools
import pandas as pd
import numpy as np
if not __debug__:raise RuntimeError('Enable assertions')
root=Path(__file__).resolve().parents[1];out=root/'results';out.mkdir(exist_ok=True)
def read(k):return pd.read_csv(root/'data'/(k+'.csv'))
def save(k,r):pd.DataFrame(r).to_csv(out/(k+'.csv'),index=False,float_format='%.12g')
a=read('layers');v=read('clusters')
cols=['Ridge','KRR','kNN'];fields=['pairs','cross']+cols
ix=['cohort','split','cluster','block']
pd.testing.assert_frame_equal(a.groupby(ix)[fields].sum(),v.set_index(ix)[fields].sort_index(),check_exact=True)
scopes={'mapped':'EN','without19282453':'Reduced','main_proxy':'CM'}
rules=['P','D','GP','GD']
portfolio=[];shares=[];contrasts=[];omitted=[];twopart=[];mass=[];leaders=[]
def rank(x):
 s=np.sort(x,axis=-1)
 return np.where(s[...,-1]-s[...,-2]>1e-10,np.argmax(x,axis=-1),3)
def sums(ix,y):return np.bincount(ix,weights=y)
def analyze(t,key):
 # Collapse by the actual upper unit before giving each duplex equal weight within it.
 t=t.groupby(['upper','block'],as_index=False,sort=True)[fields].sum()
 if key['split']!='Random':assert t.cross.sum()==0
 labels,g=np.unique(t.upper,return_inverse=True)
 _,d=np.unique(t.block,return_inverse=True)
 n=t.pairs.to_numpy(float);p=t[cols].to_numpy()/n[:,None]*100
 G=len(labels);D=d.max()+1
 N=sums(g,n);k=np.bincount(g);M=sums(d,n)
 weights=np.array([n/n.sum(),n/M[d]/D,n/N[g]/G,1/k[g]/G])
 assert np.allclose(weights.sum(1),1)
 sw=np.array([sums(g,u) for u in weights])
 dw=np.array([sums(d,u) for u in weights])
 assert np.allclose(sw[2:],1/G) and np.allclose(dw[1],1/D)
 point=weights@p
 for j,r in enumerate(rules):
  lead=rank(point[j]).item()
  portfolio.append(dict(**key,rule=r,groups=G,blocks=D,pairs=int(n.sum()),group_eq=1/(sw[j]@sw[j]),block_eq=1/(dw[j]@dw[j]),max_group=sw[j].max(),max_block=dw[j].max(),leader=(cols+['tie'])[lead],**dict(zip(cols,point[j]))))
 for i,label in enumerate(labels):
  shares.append(dict(**key,group=label,pairs=int(N[i]),blocks=int(k[i]),**dict(zip(rules,sw[:,i]))))
 # Symmetric decomposition of P minus D for every contrast.
 for l,r in [(0,1),(2,1),(0,2)]:
  gap=p[:,l]-p[:,r]
  w,u=sw[:2];x,y=[sums(g,gap*z)/sums(g,z) for z in weights[:2]]
  composition=(w-u)*(x+y)*.5;conditional=(w+u)*(x-y)*.5
  total=(weights[0]-weights[1])@gap
  assert np.isclose(composition.sum()+conditional.sum(),total)
  twopart.append(dict(**key,left=cols[l],right=cols[r],total=total,mix=composition.sum(),within=conditional.sum()))
  for i,label in enumerate(labels):
   mass.append(dict(**key,left=cols[l],right=cols[r],group=label,mix=composition[i],within=conditional[i],net=composition[i]+conditional[i]))
 # Bootstrap whole groups. Repeated groups replicate their pairs under P and D.
 # GD and GP first average inside each copy, then across copies.
 A=np.zeros((G,D));A[g,d]=n
 B=np.zeros((G,D,3));B[g,d]=n[:,None]*p
 avg=np.stack([np.column_stack([sums(g,p[:,i]*z)*G for i in range(3)]) for z in weights[2:]])
 def evaluate(C):
  num=C@B.reshape(G,-1);num=num.reshape(len(C),D,3)
  den=C@A
  P=num.sum(1)/den.sum(1)[:,None]
  Dscore=(num/np.where(den>0,den,1)[:,:,None]).sum(1)/(den>0).sum(1)[:,None]
  return np.stack([P,Dscore,*[C@h/C.sum(1)[:,None] for h in avg]],axis=1)
 assert np.allclose(evaluate(np.ones((1,G)))[0],point)
 loo=evaluate(1-np.eye(G))
 for i,label in enumerate(labels):
  for j,r in enumerate(rules):
   omitted.append(dict(**key,group=label,rule=r,leader=(cols+['tie'])[rank(loo[i,j]).item()],**dict(zip(cols,loo[i,j]))))
 if key['split']=='Random':return
 rng=np.random.default_rng(909)
 bs=np.concatenate([evaluate(rng.multinomial(G,np.ones(G)/G,size=250)) for _ in range(40)])
 for j,r in enumerate(rules):
  win=rank(bs[:,j]);leader=rank(point[j])
  leaders.append(dict(**key,rule=r,stay=np.mean(win==leader),loo_keep=int(sum(rank(loo[:,j])==leader)),groups=G,**dict(zip(cols+['ties'],np.bincount(win,minlength=4)/len(win)))))
 for l,r in [(0,1),(2,1),(0,2)]:
  v=point[:,l]-point[:,r];b=bs[:,:,l]-bs[:,:,r];o=loo[:,:,l]-loo[:,:,r]
  for tag,x in zip(rules+['P-D','GP-GD','attenuation'],np.vstack([np.eye(4),[1,-1,0,0],[0,0,1,-1],[1,-1,-1,1]])):
   limits=np.quantile(b@x,[.025,.975])
   contrasts.append(dict(**key,left=cols[l],right=cols[r],rule=tag,gap=v@x,low=limits[0],high=limits[1],loo_min=(o@x).min(),loo_max=(o@x).max()))
for (co,h),t in a.groupby(['cohort','split'],sort=False):
 if co=='main_proxy':
  cases=[('target','cluster',t),('disclosure','source',t)]
 else:
  cases=[('ref','source',t),('numeric_only','source',t[t.source.str.fullmatch('[0-9]+')])]
 for level,field,sub in cases:
  analyze(sub.assign(upper=sub[field].astype(str)),dict(cohort=scopes[co],split=h.split('_')[0],axis=level))
for k,r in [('weights',portfolio),('group_shares',shares),('group_intervals',contrasts),('group_deletions',omitted),('gap_parts',twopart),('group_parts',mass),('leader_checks',leaders)]:save(k,r)
print(pd.DataFrame(portfolio).query("split=='Target' or (cohort=='EN' and split=='Duplex')").round(4).to_string(index=False))
# Unified signs across legacy tables and group resampling.
old=pd.read_csv(out/'contrasts.csv');prior=pd.read_csv(out/'shift.csv')
common=[]
for co,split,axis,left in [('EN','Duplex','ref','Ridge'),('CM','Target','target','kNN')]:
 rev=left=='kNN'
 for r,lab in [('P','pair'),('D','duplex'),('P-D','change')]:
  if r=='P-D':
   t=prior[(prior.cohort==co)&(prior.split==split)&(prior.left==('KRR' if rev else left))&(prior.right==(left if rev else 'KRR'))].iloc[0]
   v,lo,hi=t['shift'],t.low,t.high
  else:
   label='KRR minus kNN' if rev else 'Ridge minus KRR'
   t=old[(old.cohort==co)&(old.split==split)&(old.contrast==label)&(old.weight==lab)].iloc[0]
   v,lo,hi=t.delta,t.lo,t.hi
  if rev:v,lo,hi=-v,-hi,-lo
  common.append(dict(cohort=co,split=split,left=left,right='KRR',rule=r,unit='duplex',gap=v,low=lo,high=hi))
  chk=next(x['gap'] for x in contrasts if x['cohort']==co and x['axis']==axis and x['split']==split and x['left']==left and x['right']=='KRR' and x['rule']==r)
  assert abs(chk-v)<1e-8
 for x in contrasts:
  if x['cohort']==co and x['axis']==axis and x['split']==split and x['left']==left and x['right']=='KRR':
   common.append(dict(unit=axis,**{k:x[k] for k in ['cohort','split','left','right','rule','gap','low','high']}))
save('common_gaps',common)
