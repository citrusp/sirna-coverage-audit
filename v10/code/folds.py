from audit import *
c=get('components');c=c[c.cohort=='mapped']
assert (c.r-c.within-c.between).abs().max()<1e-9
if (root/'data/small.csv').exists():
 s=get('small');o=get('order').order.to_numpy()
 groups=[(g.row.to_numpy(),g.value.to_numpy(float)) for _,g in s.groupby('src')]
 def statistic(ids):
  out=[]
  for idx,y in groups:
   f=ids[idx];k=np.bincount(f,minlength=5)
   if k.max()==len(y):continue
   h=np.bincount(f,weights=y,minlength=5)
   pred=((sum(y)-h)/(len(y)-k))[f]
   a=y-y.mean();b=pred-pred.mean()
   num=-sum((h-k*y.mean())**2/(len(y)-k))
   assert np.isclose(num,a@b,atol=1e-8)
   if np.ptp(pred)>1e-10:out.append(a@b/np.linalg.norm(a)/np.linalg.norm(b))
  assert max(out)<1e-9
  return np.mean(out),len(out)
 ids=np.zeros(len(o),int);rows=[]
 for seed in [20261215,*range(20261217,20261222)]:
  rng=np.random.default_rng(seed)
  if seed==20261215:ids[o[rng.permutation(len(o))]]=np.arange(len(o))%5
  else:ids[rng.permutation(len(o))]=np.repeat(np.arange(5),[655,655,654,654,654])
  r,n=statistic(ids)
  y=c[(c.seed==seed)&(c.model=='Source_Mean')&c.n.between(4,9)&c.split.isin(['id','balanced'])]
  assert n==y.r.count()==11 and abs(r-y.r.mean())<1e-9
  rows.append(dict(seed=seed,r=r,n=n))
 save('means',rows)
 rng=np.random.default_rng(98311)
 r=pd.DataFrame([statistic(rng.permutation(ids)) for _ in range(2000)],columns=['r','defined'])
 save('reshuffle',r)
 print(r.r.quantile([.025,.5,.975]),r.defined.mean())
rows=[]
for m,name in [('Ridge_SeqMod','Ridge'),('RBF_KRR_SeqMod','KRR'),('Sim_kNN_SeqMod','kNN')]:
 y=c[c.model==m]
 a=y[y.split.isin(['ref','id','balanced'])].pivot(index='source',columns=['split','seed'],values='r').dropna()
 n=y[y.split=='id'].set_index('source').loc[a.index,'n']
 assert len(a)==35
 for (method,seed),v in a.items():
  if method=='ref':continue
  d=a['ref'].iloc[:,0]-v
  rows.append(dict(model=name,seed=seed,full=d.mean(),after=d[n>3].mean(),change=d.mean()-d[n>3].mean(),tiny=d[n<=3].mean()))
z=pd.DataFrame(rows).sort_values(['model','seed'])
prior=get('sign_repeats').query("scope=='complete'").sort_values(['model','seed'])
assert np.allclose(z[['full','after']],prior[['full','after']],atol=1e-10,rtol=0)
save('tiny',z)
t=c[(c.split=='id')&c.n.between(4,9)].groupby('model')[['r','within','between']].mean()
save('parts',t.reset_index())
v=get('paired_runs').query("cohort=='EN' and band=='4-9'")
assert (v.together-v.random-v.delta).abs().max()<1e-9
save('intervention',v.groupby('model').delta.agg(['min','mean','max']).reset_index())
print(t)

