"""T-004. Run with assertions enabled. Read only archived PG data and tables."""
from pathlib import Path
import hashlib, json, platform
import numpy as np
import pandas as pd
import scipy
from scipy.optimize import linprog
if not __debug__: raise RuntimeError('Enable assertions')
root=Path(__file__).resolve().parent
v=root.parent/'v10'
out=root/'results'
out.mkdir(exist_ok=True)
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def save(k,rows):
 pd.DataFrame(rows).to_csv(out/('pg_bounded_'+k+'.csv'),index=False,float_format=None)
def archived(k):return pd.read_csv(v/'results'/(k+'.csv')).query("case=='PG'")
files=['inputs.sha256','outputs.sha256','data/external.csv']+['results/'+k+'.csv' for k in ['scores','cert','summary','counts','thresholds','ranges']]
before={p:sha(v/p) for p in files}
for f in files[:2]:
 for line in (v/f).read_text().splitlines():
  h,p=line.split()
  if p in before:assert before[p]==h
assert before[files[2]]=='cb4768fc9dae64275341cd83b41df609d61b9ebdbd9b75adc454801f4b040802'
x=pd.read_csv(v/files[2]);models=list(x.columns[:-2])
assert x.shape==(217,98) and models==['M%02d'%i for i in range(96)]
assert x.notna().all().all()
g=x.groupby(['block','upper'],sort=True)
y=g[models].mean()
Z=y.to_numpy()
n,m=Z.shape
idx,j=y.index.get_level_values(0).to_numpy(),y.index.get_level_values(1).to_numpy()
U=(idx==np.arange(186)[:,None]).astype(float)
V=(j==np.arange(5)[:,None]).astype(float)
assert n==200 and np.all(U.sum(1)>0) and np.all(V.sum(1)>0)
k=g.size().to_numpy()
d=k/(U@k)[idx]/186
assert np.all(d>0) and np.max(abs(U@d-1/186))<1e-15
scores=archived('scores').query("rule=='D'").set_index('model').loc[models].score.to_numpy()
err=np.max(abs(d@Z-scores))
assert err<1e-12
assert np.max(abs(x.groupby('block')[models].mean().mean().to_numpy()-d@Z))<1e-14
print('D max error',err)
opts={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10}
# The cut proves that mass entering T from outside S is forced to zero.
cut=archived('cert').iloc[0]
S=set(map(int,cut.blocks.split('|')));T=set(map(int,cut.groups.split('|')))
assert len(S)==126 and len(T)==2 and set(j[np.isin(idx,list(S))])==T
delta=len(S)/186-len(T)/5
assert abs(delta-archived('summary').delta.item())<1e-12
forced=~np.isin(idx,list(S))&np.isin(j,list(T))
assert forced.sum()==4 and d[forced].sum()>0
# LP variables: masses, excess lower and upper marginals, alpha.
A=np.zeros((191+2+n,n+192));rhs=np.r_[np.full(186,1/186),np.full(5,1/5),delta/2,delta/2,np.zeros(n)]
A[:191,:n]=np.vstack([U,V]);A[:191,n:-1]=-np.eye(191)
A[191,n:n+186]=1;A[192,n+186:-1]=1
A[193:,:n]=-np.eye(n);A[193:,-1]=d
def frontier(floor):
 return linprog(np.r_[np.zeros(n+191),-1],A,rhs,[np.r_[np.ones(n),np.zeros(192)]],[1],bounds=[(0,None)]*(n+191)+[(floor,1)],options=opts)
q=frontier(0)
assert q.success and abs(q.fun)<1e-10 and max(abs(q.x[:n][forced]))<1e-10
assert max(A@q.x-rhs)<1e-9 and abs(q.x[:n].sum()-1)<1e-10
for floor in [.10,.25]:assert frontier(floor).status==2
print('alpha_max',abs(q.x[-1]),'forced D mass',d[forced].sum())
save('cells',dict(block=idx,upper=j,assays=k,D=d,forced_zero=forced,middle_witness=q.x[:n]))
eps=[1e-7,.001,.005,.010]
names=['reversible','gt_001','gt_005','gt_010']
summary=[];wins=[];pairs=[]
for dom in ['lower','middle','upper']:
 ref=archived('thresholds').query('domain==@dom')
 row=dict(domain='v10_'+dom,status='archived',strict=int(archived('counts').query('domain==@dom').strict.item()))
 row.update({name:int(ref.loc[ref.threshold==e,'opposite'].item()) for name,e in zip(names,eps)})
 summary.append(row)
for floor in [.10,.25]:summary.append(dict(domain='middle_floor_'+str(floor),status='infeasible',lower=floor,alpha_max=0))
left,right=np.triu_indices(m,1)
H=(Z[:,left]-Z[:,right]).T.copy()
assert H.shape==(4560,200)
prev=None
for domain,L,R in [('local05',.95,1.05),('local20',.80,1.20),('local50_200',.50,2.)]:
 lo,hi=L*d,R*d
 # Continuous knapsack. Fill from the floor in decreasing gap order.
 # Dual certificate at the last filled cell proves optimality for every pair.
 def maximize(h):
  perm=np.argsort(-h,axis=1,kind='stable')
  cap=(hi-lo)[perm]
  room=1-lo.sum()
  before_fill=np.cumsum(cap,axis=1)-cap
  added=np.minimum(cap,np.maximum(0,room-before_fill))
  mass=np.zeros_like(h)
  np.put_along_axis(mass,perm,added,axis=1)
  mass=np.clip(mass+lo,lo,hi)
  assert (mass>=lo).all() and (mass<=hi).all() and (mass>0).all()
  assert np.max(abs(mass.sum(1)-1))<1e-12
  lam=h[np.arange(len(h)),perm[np.arange(len(h)),(before_fill<room).sum(1)-1]]
  dual=lam+np.sum(np.maximum((h-lam[:,None])*lo,(h-lam[:,None])*hi),axis=1)
  val=np.sum(h*mass,axis=1)
  assert np.max(abs(val-dual))<1e-12
  return val
 low=-maximize(-H);high=maximize(H)
 assert (low<=H@d+1e-12).all() and (high>=H@d-1e-12).all()
 # Cross-check closest decisions at each threshold with a generic LP.
 for h,val in [(H,high),(-H,-low)]:
  for e in eps:
   a=np.argmin(abs(val-e))
   check=linprog(-h[a],A_eq=[np.ones(n)],b_eq=[1],bounds=list(zip(lo,hi)),options=opts)
   assert check.success and abs(-check.fun-val[a])<1e-10
 hit=np.array([(low< -e)&(high>e) for e in eps])
 assert np.all(hit[1:]<=hit[:-1])
 pairs.append(pd.DataFrame(dict(domain=domain,left=np.array(models)[left],right=np.array(models)[right],minimum=low,maximum=high,**dict(zip(names,hit)))))
 margins=[]
 for a,model in enumerate(models):
  # Maximize minimum margin against all 95 rivals under ONE common weight vector.
  diff=(Z[:,[a]]-np.delete(Z,a,axis=1)).T
  res=linprog(np.r_[np.zeros(n),-1],np.c_[-diff,np.ones(m-1)],np.zeros(m-1),
    [np.r_[np.ones(n),0]],[1],bounds=list(zip(lo,hi))+[(None,None)],options=opts)
  assert res.success
  w=np.clip(res.x[:-1],lo,hi)
  assert abs(w.sum()-1)<1e-10 and (w>=lo).all() and (w<=hi).all() and min(w)>0
  margin=min(diff@w)
  assert abs(margin+res.fun)<1e-9
  # Any convex mixture of rival gaps bounds the maximin objective from above.
  mix=np.maximum(-res.ineqlin.marginals,0)
  assert abs(mix.sum()-1)<1e-8
  upper=maximize((mix/mix.sum()@diff)[None,:])[0]
  assert abs(upper-margin)<1e-9 and (margin>eps[0])==(upper>eps[0])
  margins.append(margin)
  wins.append(dict(domain=domain,model=model,margin=margin,dual_bound=upper,strict=margin>eps[0],min_ratio=min(w/d),max_ratio=max(w/d),weights=json.dumps(w.tolist(),separators=(',',':'))))
 margins=np.array(margins)
 if prev is not None:
  pl,ph,pw,pt=prev
  assert (low<=pl+1e-11).all() and (high>=ph-1e-11).all() and (margins>=pw-1e-9).all()
  assert np.all(hit>=pt) and np.all((margins>eps[0])>=(pw>eps[0]))
 prev=low,high,margins,hit
 summary.append(dict(domain=domain,status='feasible',lower=L,upper=R,strict=int((margins>eps[0]).sum()),**dict(zip(names,map(int,hit.sum(1))))))
 print(summary[-1],flush=True)
# Intersection, not a ratio of counts from two non-nested feasible sets.
orig=archived('ranges').query("domain=='upper'").set_index(['left','right'])
old=orig[(orig.lo<-.005)&(orig.hi>.005)].index
assert len(old)==2925 and len(orig)==4560 and orig.index.is_unique
for frame,row in zip(pairs,summary[-3:]):
 z=frame.set_index(['left','right'])
 assert z.index.equals(orig.index)
 row['also_v10_upper_005']=int(z.loc[old,'gt_005'].sum())
 print(row['domain'],'overlap with v10 upper at .005',row['also_v10_upper_005'])
save('summary',summary);save('wins',wins);save('pairs',pd.concat(pairs))
assert all(sha(v/p)==h for p,h in before.items())
print('PASS: hashes, dimensions, scores, feasibility, primal/dual, nested sets')
print(platform.python_version(),np.__version__,pd.__version__,scipy.__version__)
