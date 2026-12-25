from pathlib import Path
import zipfile,hashlib,json,collections
import numpy as np,pandas as pd
import sys
b,o=map(Path,sys.argv[1:])
o.mkdir(parents=True,exist_ok=True)
assert hashlib.sha256(b.read_bytes()).hexdigest()=='01b165646275ecc9b81a4680771703132169ac55c2102f3471308a09fe7fc984'
z=zipfile.ZipFile(b);names=[k for k in z.namelist() if k.startswith('siRBench-data/predictions/predictors/') and '/primary/' in k]
assert len(names)==360
def role(tag):
 t=pd.read_csv(z.open('siRBench-data/evaluation/protocol-v1/'+tag+'.csv'),dtype=str,usecols=['record_id','efficiency','source']).set_index('record_id')
 assert t.index.is_unique and not t.isna().any().any()
 return t
h=role('hela_full');sub=role('hela_aligned')
assert set(sub.index)<set(h.index)
assert (sub.sort_index()==h.loc[sub.index].sort_index()).all().all()
out=[]
decomp=[]
man=json.loads(z.read('siRBench-data/evaluation/protocol-v1/manifest.json'))
print(man['hela_policy'])
src=h.source.value_counts();sa=sub.source.value_counts().reindex(src.index)
pd.DataFrame(dict(full=src,aligned=sa,removed=src-sa)).to_csv(o/'source_sizes.csv')

for n in names:
 _,_,_,model,_,axis,fold,seed,part=n.split('/')
 y=pd.read_csv(z.open(n),dtype={'id':str}).set_index('id')
 assert y.index.is_unique and np.isfinite(y.to_numpy()).all()
 r=h if part=='hela.csv' else role(axis+'/'+fold+'/test')
 assert set(r.index)==set(y.index),(model,axis,fold,seed,part,len(y),len(r))
 y=y.loc[r.index]
 diff=abs(y.label-r.efficiency.astype(float)).max()
 assert diff<1e-5,(model,axis,diff)
 err=abs(y.label-y.pred_label);mask=r.index.isin(sub.index)
 if part=='hela.csv':
  w=src/src.sum();a=sa/sa.sum()
  u=err.groupby(h.source).mean().reindex(w.index)
  b0=err[mask].groupby(sub.source).mean().reindex(w.index)
  mix=((a-w)*(u+b0)/2).sum()
  within=((a+w)*(b0-u)/2).sum()
  assert abs(mix+within-(err[mask].mean()-err.mean()))<1e-12
  decomp.append(dict(model=model,axis=axis,fold=fold,seed=seed,mix=mix,within=within))
  x=err[mask].mean();q=err[~mask].mean()
  assert abs(x-err.mean()-(x-q)*(1-mask.mean()))<1e-10
 else:x=q=np.nan
 out.append(dict(model=model,axis=axis,fold=fold,seed=seed,part=part,n=len(y),label_error=diff,mae=err.mean(),source_equal=err.groupby(r.source).mean().mean(),aligned=x,omitted=q))
t=pd.DataFrame(out);print(t.groupby(['axis','part']).agg({'n':['count','sum'],'label_error':'max'}))
t['delta']=t.aligned-t.mae
t['weight']=t.source_equal-t.mae
t.to_csv(o/'paired.csv',index=False)
s=t[t.part=='hela.csv']
print(s[['mae','aligned','delta','weight']].agg(['min','max','mean']),len(s[s.delta<0]))
print(s.groupby(['model','axis']).delta.mean().agg(['min','max','mean']))
print(h.source.value_counts().to_list(),sub.source.value_counts().to_list())
k=s.merge(pd.DataFrame(decomp),on=['model','axis','fold','seed'],validate='1:1')
assert len(k)==180 and k.groupby(['model','axis']).size().eq(15).all()
cols=['mae','aligned','omitted','delta','weight','source_equal','mix','within']
k.groupby(['model','axis'])[cols].mean().to_csv(o/'cells.csv')
k.groupby(['axis'])[cols].mean().to_csv(o/'by_axis.csv')
k[cols].agg(['mean','min','max']).to_csv(o/'summary.csv')
print(k[cols].mean(), (k.weight>0).sum(),(k.within<0).sum())
print(k.groupby(['model','axis']).weight.mean().agg(['min','max']))
