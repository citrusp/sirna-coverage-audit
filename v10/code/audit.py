"""Finite-support evaluation only. Scores remain fixed within each observed cell."""
from pathlib import Path
import sys, itertools, json, hashlib, platform
import pandas as pd, numpy as np, scipy
from scipy import sparse as sp
from scipy.optimize import linprog
from scipy.sparse.csgraph import maximum_flow,breadth_first_order
if not __debug__:raise RuntimeError("Assertions required")
root=Path(__file__).resolve().parents[1]
out=root/'results';out.mkdir(exist_ok=True)
def get(s):return pd.read_csv(root/'data'/(s+'.csv'))
def save(s,x):pd.DataFrame(x).to_csv(out/(s+'.csv'),index=False,float_format='%.12g')
def tv(a,b):return abs(a-b).sum()/2
def solve(c,A,b,E,f,optional=False):
 r=linprog(c,A,b,E,f,method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
 if optional and r.status==2:return None
 assert r.success,r.message
 assert max(A@r.x-b)<1e-8 and max(abs(E@r.x-f))<1e-8 and min(r.x)>-1e-8
 assert abs(r.fun-(b@r.ineqlin.marginals+f@r.eqlin.marginals))<1e-7
 return r
def flow(i,j,B,G):
 # source -> blocks -> groups -> sink. Integer capacities.
 n=B+G+2
 p=np.r_[np.zeros(B,int),i+1,np.arange(G)+B+1]
 q=np.r_[np.arange(B)+1,j+B+1,np.full(G,n-1)]
 c=np.r_[np.full(B,G),np.full(len(i),B*G+1),np.full(G,B)]
 a=sp.csr_matrix((c,(p,q)),shape=(n,n),dtype=np.int32)
 m=maximum_flow(a,0,n-1)
 r=a-m.flow;r.eliminate_zeros()
 cut=set(breadth_first_order(r,0,return_predecessors=False))
 S=np.array([b+1 in cut for b in range(B)])
 T=np.array([g+B+1 in cut for g in range(G)])
 assert n-1 not in cut and set(j[S[i]])==set(np.where(T)[0])
 assert S.sum()*G-T.sum()*B==B*G-m.flow_value
 return 1-m.flow_value/(B*G),S,T
class Domain:
 # slack variables bound the positive parts of excess marginal masses
 def __init__(self,U,V,a,b):
  B,n=U.shape;G=V.shape[0]
  M=sp.vstack([U,V]); eye=sp.eye(B+G)
  self.A=sp.vstack([sp.hstack([M,-eye]),sp.hstack([sp.csr_matrix((2,n)),sp.block_diag([sp.csr_matrix(np.ones((1,B))),np.ones((1,G))])])]).tocsr()
  self.b=np.r_[np.full(B,1/B),np.full(G,1/G),a,b]
  self.E=sp.csr_matrix([np.r_[np.ones(n),np.zeros(B+G)]])
  self.n=n;self.h=B+G
 def opt(self,c):
  r=solve(np.r_[c,np.zeros(self.h)],self.A,self.b,self.E,np.ones(1))
  return r.fun,r.x[:self.n]
 def win(self,d):
  # common witness against all competitors. Shift margin by 300 to allow negative optima.
  A=sp.vstack([sp.hstack([self.A,np.zeros((len(self.b),1))]),sp.hstack([sp.csr_matrix(-d),np.zeros((len(d),self.h)),np.ones((len(d),1))])])
  r=solve(np.r_[np.zeros(self.n+self.h),-1],A,np.r_[self.b,np.full(len(d),300)],sp.hstack([self.E,sp.csr_matrix((1,1))],format='csr'),np.ones(1))
  assert abs(min(d@r.x[:self.n])+r.fun+300)<1e-7
  return -r.fun-300,r.x[:self.n]
def radius(w,g):
 # transport from highest to lowest gap cells until tie
 if w@g<0:g=-g
 if g.min()>1e-10:return np.nan
 a=w.copy();t=np.argmin(g)
 for k in np.argsort(-g):
  if a@g<1e-10:break
  u=min(a[k],a@g/(g[k]-g[t]));a[k]-=u;a[t]+=u
 assert abs(a@g)<1e-7
 n=len(g)
 A=sp.vstack([sp.hstack([sp.eye(n),-sp.eye(n)]),sp.csr_matrix([np.r_[g,np.zeros(n)]])])
 r=solve(np.r_[np.zeros(n),np.ones(n)],A,np.r_[w,0],sp.csr_matrix([np.r_[np.ones(n),np.zeros(n)]]),np.ones(1))
 assert abs(tv(w,a)-r.fun)<1e-8
 return r.fun
def bound(U,V):
 B,n=U.shape;G=V.shape[0]
 A=sp.hstack([V,-sp.eye(G)]);E=sp.hstack([U,sp.csr_matrix((B,G))])
 return solve(np.r_[np.zeros(n),np.ones(G)],A,np.full(G,1/G),E,np.full(B,1/B)).fun
summary=[];ranges=[];wins=[];cert=[];witness=[];scores=[];deletions=[]
def audit(name,x,models=(),primary=False):
 x=x.groupby(['block','upper'],as_index=False,sort=True)[['pairs',*models]].sum()
 i,bl=pd.factorize(x.block);j,gr=pd.factorize(x.upper)
 B,G,n=len(bl),len(gr),len(x)
 U=sp.csr_matrix((np.ones(n),(i,np.arange(n))),shape=(B,n));V=sp.csr_matrix((np.ones(n),(j,np.arange(n))),shape=(G,n))
 delta,S,T=flow(i,j,B,G)
 assert max(abs(bound(U,V)-delta),abs(bound(V,U)-delta))<1e-8
 p=x.pairs.to_numpy(float)
 W={'P':p/p.sum(),'D':p/(U@p)[i]/B,'GP':p/(V@p)[j]/G,'GD':1/np.bincount(j)[j]/G}
 rec=dict(case=name,B=B,G=G,cells=n,pairs=p.sum(),exclusive=S.sum(),neighbors=T.sum(),delta=delta)
 for rule,w in W.items():
  assert abs(w.sum()-1)<1e-9
  rec[rule+'_block']=tv(U@w,1/B);rec[rule+'_group']=tv(V@w,1/G)
  assert rec[rule+'_block']+rec[rule+'_group']>=delta-1e-9
 rec['D_max']=max(V@W['D']);rec['D_HHI']=sum((V@W['D'])**2)
 summary.append(rec)
 cert.append(dict(case=name,blocks='|'.join(map(str,bl[S])),groups='|'.join(map(str,gr[T]))))
 if primary:
  for h in gr:
   y=x[x.upper!=h];u,b=pd.factorize(y.block);v,g=pd.factorize(y.upper)
   deletions.append(dict(case=name,removed=h,B=len(b),G=len(g),delta=flow(u,v,len(b),len(g))[0]))
 if not models:return
 ext=name=='PG'
 Z=x[list(models)].to_numpy()/p[:,None]*(1 if ext else 100)
 assert np.isfinite(Z).all()
 for rule,w in W.items():
  for model,val in zip(models,w@Z):scores.append(dict(case=name,rule=rule,model=model,score=val))
 for kind,a,b in [('lower',0,delta),('middle',delta/2,delta/2),('upper',delta,0)]:
  domain=Domain(U,V,a,b)
  def record(tag,w):
   assert abs(tv(U@w,1/B)-a)<1e-8 and abs(tv(V@w,1/G)-b)<1e-8
   if primary:witness.append(dict(case=name,domain=kind,tag=tag,weights=json.dumps(w.tolist())))
  for k,m in enumerate(models):
   gap,w=domain.win((Z[:,[k]]-np.delete(Z,k,axis=1)).T)
   record(m,w)
   wins.append(dict(case=name,domain=kind,model=m,margin=gap,possible=gap>=-1e-7,strict=gap>1e-7))
  for l,r in itertools.combinations(range(len(models)),2):
   g=Z[:,l]-Z[:,r]
   lo,w=domain.opt(g);hi,z=domain.opt(-g);hi=-hi
   record(models[l]+'-'+models[r]+' min',w);record(models[l]+'-'+models[r]+' max',z)
   assert hi>=lo-1e-7
   row=dict(case=name,domain=kind,left=models[l],right=models[r],lo=lo,hi=hi,both=lo< -1e-7 and hi>1e-7)
   row.update({k:v@g for k,v in W.items()})
   if kind=='lower' and not ext:row['free_tv_to_tie']=radius(W['D'],g)
   ranges.append(row)
 print(name,B,G,delta,flush=True)

if __name__=='__main__':
 for line in (root/'inputs.sha256').read_text().splitlines():
  h,f=line.split()
  assert hashlib.sha256((root/f).read_bytes()).hexdigest()==h
 x=get('layers')
 for (co,s),y in x.groupby(['cohort','split']):
  prefix={'mapped':'EN','main_proxy':'CM','without19282453':'Reduced'}[co]+'_'+s.split('_')[0]
  for tag,col in ([('target','cluster'),('disclosure','source')] if co=='main_proxy' else [('ref','source'),('numeric','source')]):
   z=y if tag!='numeric' else y[y.source.str.isnumeric()]
   name=prefix+'_'+tag
   audit(name,z.assign(upper=z[col]),['Ridge','KRR','kNN'],name in ['EN_Duplex_ref','CM_Target_target','CM_Target_disclosure'])
 for f in ['original','alternate']:audit(f,get(f))
 # Identical degrees and uniform-edge upper marginals. First graph has a perfect matching.
 for t,j in enumerate([[0,1,0,1,0,2,1,3,2,4,3,5],[0,1,0,1,0,1,2,3,2,4,3,5]]):
  audit('toy'+str(t),pd.DataFrame(dict(block=np.repeat(np.arange(6),2),upper=j,pairs=1)))
 if (root/'data/external.csv').exists():
  e=get('external')
  audit('PG',e.assign(pairs=1),list(e.columns[:-2]))
 for f in ['summary','ranges','wins','scores','cert','witness','deletions']:save(f,globals()[f])
 print(platform.python_version(),np.__version__,scipy.__version__,pd.__version__)
