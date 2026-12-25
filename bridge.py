"""Reconcile evaluation, fold-level errors, fixed pair sets and cell credits."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from fit import sha,ROOT

def reconcile(path,ledger=True,write=True):
 def read(name):return pd.read_csv(path/'data'/(name+'.csv'))
 cells,blocks,ids=map(read,['layers','pair_blocks','pair_membership'])
 assert sha(path/'data/layers.csv')==sha(ROOT/'v10/data/layers.csv')
 assert len(ids)==10 and ids.groupby('cohort').digest.nunique().eq(1).all()
 assert not ids.duplicated(['cohort','split']).any()
 keys=['cohort','split','block']
 names=dict(Ridge='Ridge_SeqMod',KRR='RBF_KRR_SeqMod',kNN='Sim_kNN_SeqMod')
 metrics=pd.concat([read(k+'_metrics') for k in ('cm','ensirna')])
 out=[]
 group=cells.groupby(keys)[['pairs','cross',*names]].sum()
 pd.testing.assert_frame_equal(group,blocks.set_index(keys).sort_index(),check_exact=True)
 assert not cells.duplicated(keys+['cluster','source']).any()
 assert cells.pairs.gt(0).all() and (cells.cross<=cells.pairs).all()
 for k,x in group.groupby(level=[0,1]):
  co,s=k
  pairs,n={'main_proxy':(7948,432),'mapped':(245615,219),'without19282453':(8394,197)}[co]
  assert x.pairs.sum()==pairs and len(x)==n
  if not s.startswith('Random'):assert x.cross.sum()==0
  digest=ids[(ids.cohort==co)&(ids.split==s)].digest.item()
  for name,model in names.items():
   q=metrics[(metrics.cohort==co)&(metrics.split==s)&(metrics.model==model)]
   assert q.fixed_pairs.item()==pairs and q.fixed_duplexes.item()==n
   assert x[name].between(0,x.pairs).all() and ((x[name]*2)%1==0).all()
   P=x[name].sum()/pairs;D=(x[name]/x.pairs).mean()
   np.testing.assert_allclose([P,D],[q.fixed_pair_eq.item(),q.fixed_duplex_eq.item()],rtol=0,atol=1e-10)
   out.append(dict(cohort=co,split=s,model=name,pairs=pairs,blocks=n,membership=digest,P=P,D=D))
 assert len(out)==30
 if write:pd.DataFrame(out).to_csv(path/'credit_check.csv',index=False)
 if not ledger:return
 logs=[json.loads(line) for line in (path/'data/fold_ledger.jsonl').read_text().splitlines()]
 assert all(z['passed'] and z['id_intersection']==z['intersection']==0 for z in logs)
 F=pd.DataFrame(logs)
 assert not F.duplicated(['cohort','split','seed','fold']).any()
 assert len(F)==202,len(F)
 for r in read('size_controls').itertuples():
  a=F[(F.cohort==r.cohort)&(F.split==r.allocation)&(F.seed==r.seed)]
  assert list(a.test)==list(map(int,r.sizes.split('/'))) and len(a)==5
  assert abs(sum(y[r.model] for y in a.abs_error)/a.test.sum()-r.MAE)<1e-9
 for r in metrics[metrics.cohort.isin(ids.cohort)].itertuples():
  a=F[(F.cohort==r.cohort)&(F.split==r.split)]
  assert a.test.sum()==r.n and a.test_index_sha256.is_unique
  assert abs(sum(y[r.model] for y in a.abs_error)/r.n-r.record_MAE)<1e-8
 print('PASS',len(logs),'fold fits, 30 pair and duplex score checks, 10 fixed rosters')
