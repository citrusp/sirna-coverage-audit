"""Exploratory follow-up after main results. Test first loss along the optimal frontier."""
from audit import *
def result(s):return pd.read_csv(out/(s+'.csv'))
s=result('summary').set_index('case');x=get('layers')
rows=[];caps=[];local=[]
for case,col in [('EN_Duplex_ref','source'),('CM_Target_target','cluster'),('CM_Target_disclosure','source')]:
 en=case.startswith('EN')
 q=x[(x.cohort==('mapped' if en else 'main_proxy'))&(x.split==('Duplex_Grouped_5fold' if en else 'Target_LOTO'))]
 models=['Ridge','KRR','kNN']
 y=q.groupby(['block',col],as_index=False)[['pairs',*models]].sum()
 i,b=pd.factorize(y.block);j,g=pd.factorize(y[col])
 B=len(b);G=len(g);n=len(y);p=y.pairs.values
 U=sp.csr_matrix((np.ones(n),(i,np.arange(n))),shape=(B,n));V=sp.csr_matrix((np.ones(n),(j,np.arange(n))),shape=(G,n))
 D=p/(U@p)[i]/B;GD=1/np.bincount(j)[j]/G
 Z=y[models].values/p[:,None]*100
 delta=flow(i,j,B,G)[0]
 assert abs(delta-s.loc[case,'delta'])<1e-9
 domain=Domain(U,V,delta,delta)
 A=sp.vstack([domain.A[:-2],sp.csr_matrix(domain.A[-2:].sum(axis=0))])
 v=np.r_[domain.b[:-2],delta]
 for k in [0,2]:
  h=Z[:,1]-Z[:,k]
  cost=np.r_[np.zeros(n),np.ones(B),np.zeros(G)]
  r=solve(cost,sp.vstack([A,sp.csr_matrix([np.r_[h,np.zeros(B+G)]])]),np.r_[v,0],domain.E,np.ones(1))
  w=r.x[:n];t=tv(U@w,1/B)
  assert abs(t-r.fun)<1e-8 and abs(t+tv(V@w,1/G)-delta)<1e-8 and abs(w@h)<1e-6
  rows.append(dict(case=case,challenger=models[k],lower_tv=t,fraction=t/delta,upper_tv=delta-t,margin=w@h,weights=json.dumps(w.tolist())))
  for alpha in [0,.5,1]:
   anchor=(1-alpha)*D+alpha*GD
   # Preserve both empirical margins exactly, allowing redistribution within cycles only.
   E=sp.vstack([U,V]);target=E@anchor
   def fixed(cost):
    return solve(cost,sp.csr_matrix((1,n)),np.ones(1),E,target).fun
   # relative changes around positive, conventional anchors; no marginal restriction
   A0=sp.vstack([sp.eye(n),-sp.eye(n)]);E0=sp.csr_matrix(np.ones((1,n)))
   def around(cost,eps):return solve(cost,A0,np.r_[(1+eps)*anchor,(eps-1)*anchor],E0,np.ones(1)).fun
   local.append(dict(case=case,challenger=models[k],alpha=alpha,base=h@anchor,fixed_lo=fixed(h),fixed_hi=-fixed(-h),lo05=around(h,.05),hi05=-around(-h,.05),lo20=around(h,.2),hi20=-around(-h,.2)))
 for a in [0,.5,1]:
  dom=Domain(U,V,a*delta,(1-a)*delta)
  # smallest factor c such that each lower unit receives <= c/B
  mat=sp.vstack([sp.hstack([dom.A,sp.csr_matrix((len(dom.b),1))]),sp.hstack([U,sp.csr_matrix((B,B+G)),-np.ones((B,1))/B])])
  r=solve(np.r_[np.zeros(n+B+G),1],mat,np.r_[dom.b,np.zeros(B)],sp.hstack([dom.E,sp.csr_matrix((1,1))]),np.ones(1))
  dom.A=mat.tocsr()[:,:-1];dom.b=np.r_[dom.b,np.full(B,r.fun/B)]
  for k,m in enumerate(models):
   gap,w=dom.win((Z[:,[k]]-np.delete(Z,k,axis=1)).T)
   caps.append(dict(case=case,alpha=a,model=m,min_cap=r.fun,margin=gap,strict=gap>1e-7))
save('frontier',rows);save('cap',caps);save('local',local)
print(pd.DataFrame(rows).drop(columns='weights').to_string(index=False))
print(pd.DataFrame(caps).query('strict').groupby(['case','alpha','min_cap']).model.agg(list))

