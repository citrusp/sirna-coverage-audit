"""Minimal shareable panel summaries; all source data stay local."""
from pathlib import Path
import json,sys
import pandas as pd,numpy as np

def export(run,case,out):
 out.mkdir(parents=True,exist_ok=True)
 def emit(name,x):x.to_csv(out/(name+'.csv'),index=False,float_format='%.12g',lineterminator='\n')
 def read(f):return pd.read_csv(run/(f+'.csv'))
 x=read('data/en_provenance')
 z=[]
 for i,a in x.groupby('fold'):
  assert a.test.sum()==332
  z.append([i, a.loc[a.train>0,'test'].sum(),a.loc[a.train+a.validation>0,'test'].sum(),a.test.sum()])
 assert [q[1] for q in z]==[330,331,331,331,331] and all(q[2]==331 for q in z)
 ids=read('data/id_integrity')
 assert len(ids)==5 and (ids.development_test_shared==0).all()
 emit('split_overlap',pd.DataFrame(z,columns=['fold','train','development','linked']).assign(test=352,shared_ids=ids.development_test_shared))
 for name,co in [('ensirna','mapped'),('cm','main_proxy')]:
  m=read('data/'+name+'_metrics')
  if name=='ensirna':
   assert m[m.cohort=='mapped_test_only'].seen_ref.eq(331).all()
  emit(name+'_metrics',m[m.cohort==co][['cohort','split','model','n','seen_ref','seen_duplex','record_r','record_MAE','macro_MAE']])
 b=json.loads((run/'data/bootstrap_and_within_group.json').read_text())
 emit('bootstrap',pd.DataFrame(b)[['cohort','model','holdout','obs_rec_dMAE','ci_rec_lo','ci_rec_hi','obs_grp_dMAE','ci_grp_lo','ci_grp_hi']])
 for name in ['strata','size','thresholds']:
  emit(name,read('results/'+name))
 t=read('results/size').query("model in ['Ridge','KRR','kNN']")
 assert len(t)==9 and t.positive.sum()==t.draws.sum()==39
 for co,bounds in [('EN',[7.93,10.91]),('CM',[6.05,8.46])]:
  assert t[t.cohort==co]['mean'].agg(['min','max']).round(2).tolist()==bounds
 a=read('results/group_intervals').query("rule=='P-D' and right=='KRR' and ((cohort=='EN' and split=='Duplex' and axis=='ref' and left=='Ridge') or (cohort=='CM' and split=='Target' and axis=='target' and left=='kNN'))")
 assert len(a)==2 and set(a.right)=={'KRR'}
 emit('upper_bootstrap',a)
 # Orient estimates and interval endpoints exactly as shown in S7 and S10.
 boot=[]
 for co,split,l,r in [('EN','Duplex','Ridge','KRR'),('CM','Target','kNN','KRR')]:
  for table in ['contrasts','shift']:
   df=read('results/'+table)
   for t in df[(df.cohort==co)&(df.split==split)].itertuples():
    i,j=t.contrast.split(' minus ') if table=='contrasts' else (t.left,t.right)
    if {i,j}!={l,r}:continue
    key,x,lo,hi=(t.weight,t.delta,t.lo,t.hi) if table=='contrasts' else ('P-D',t.shift,t.low,t.high)
    if i!=l:x,lo,hi=-x,-hi,-lo
    boot.append(dict(cohort=co,split=split,left=l,right=r,weight=key,gap=x,low=lo,high=hi))
 assert len(boot)==6
 for i in [0,3]:assert abs(boot[i]['gap']-boot[i+1]['gap']-boot[i+2]['gap'])<1e-9
 emit('duplex_bootstrap',pd.DataFrame(boot))
 if case:
  s=pd.read_csv(case/'sirbench/cells.csv')
  assert len(s)==12
  emit('sirbench',s[['model','axis','delta','weight']])
  q=pd.read_csv(case/'davis/comparison.tsv',sep='\t')
  emit('eligibility',q.query("unit=='target' and panel!='S1_Original'")[['panel','N','K','tv','q05','q95','mean_null']])
  q=pd.read_csv(case/'davis/decomposition.csv')
  assert np.allclose(q.loc[q.metric=='gain',['raw','pooled']].values[0],[-12.9532967033,.44150611593])
  emit('agreement',q)
if __name__=='__main__':export(*map(Path,sys.argv[1:]))
