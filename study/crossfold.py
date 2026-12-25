"""Partition within-source correlation by fit, compare prescribed paired refits."""
from pathlib import Path
import numpy as np,pandas as pd
if not __debug__:raise RuntimeError('Enable assertions')
base=Path(__file__).resolve().parents[1];out=base/'results';out.mkdir(exist_ok=True)
def read(k):return pd.read_csv(base/'data'/(k+'.csv'))
def save(k,r):pd.DataFrame(r).to_csv(out/(k+'.csv'),index=False,float_format='%.12g')
mods={'Ridge_SeqMod':'Ridge','RBF_KRR_SeqMod':'KRR','Sim_kNN_SeqMod':'kNN','Source_Mean':'Source','Mean_Null':'Null','Ridge_SeqOnly':'Base'}
records=read('ensirna_by_group')
refs=records.query("cohort=='mapped' and split=='Random_ID_5fold' and model=='Mean_Null'")[['group','n']].copy()
assert len(refs)==44 and refs.n.sum()==3272
refs['kind']=np.select([refs.group.str.fullmatch('[0-9]+'),refs.group.eq('US20120088815A1, EP2415869A1')],['numeric','joint_patent'],default='unknown')
assert not (refs.kind=='unknown').any()
refs['pair_source']=refs.group.isin(read('layers').query("cohort=='mapped'").source)
save('source_keys',refs)
f=read('components')
assert np.allclose(f.r,f.within+f.between,equal_nan=True,atol=1e-9)
assert f[f.split=='ref'].folds.eq(1).all()
assert f.query("split=='same_fold' and n<=9").folds.eq(1).all()
assert f.query("model=='Source_Mean' and folds>1").r.dropna().le(1e-9).all()
original=records.query("cohort=='mapped' and n>=2").copy()
original['split']=original.split.map({'Random_ID_5fold':'id','Reference_Grouped_5fold':'ref','Duplex_Grouped_5fold':'duplex'})
t=f.query("cohort=='mapped' and split in ['id','ref','duplex']").merge(original,left_on=['source','model','split'],right_on=['group','model','split'],validate='1:1')
assert len(t)==len(original)
assert np.allclose(t.r_x,t.r_y,atol=1e-9,equal_nan=True)
mv=read('moves')
assert len(mv)==5 and mv.protected.eq(91).all()
samples=[];compare=[];summ=[];sign=[];checks=[]
for (co,m),tab in f.groupby(['cohort','model'],sort=False):
 tag=dict(cohort='EN' if co=='mapped' else 'Reduced',model=mods[m])
 q=tab[tab.split=='id'].set_index('source');h=tab[tab.split=='ref'].set_index('source')
 assert q.index.equals(h.index)
 common=q.r.notna()&h.r.notna()
 for title,mask in [('2-3',q.n<=3),('4-9',q.n.between(4,9)),('10+',q.n>=10),('all',q.n>=2),('numeric',q.index.str.fullmatch('[0-9]+')),('numeric4',q.index.str.fullmatch('[0-9]+')&(q.n>=4))]:
  ok=mask&common
  if mods[m] in ('Null','Source'):ok=mask&q.r.notna()
  a=q[ok];b=h[ok]
  if a.empty:continue
  key=dict(**tag,band=title)
  pair=(a.n*(a.n-1)/2).sum()
  samples.append(dict(**key,sources=len(a),records=a.n.sum(),all_pairs=int(pair),cross=a.cross.sum(),id_r=a.r.mean(),neg=(a.r<0).sum(),within=a.within.mean(),between=a.between.mean(),ref_r=b.r.mean(),difference=(b.r-a.r).mean()))
  if title in ['all','numeric'] and mods[m] in ('Ridge','KRR','kNN'):
   for lower in [2,4,10]:
    aa=a[a.n>=lower];dd=b.loc[aa.index].r-aa.r
    sign.append(dict(**key,minimum=lower,studies=len(aa),n=aa.n.sum(),equal=dd.mean(),by_n=np.average(dd,weights=aa.n)))
  if co!='mapped' or title not in ('2-3','4-9') or mods[m] in ('Null','Source'):continue
  # Use exactly the same jointly evaluable sources across all five paired runs.
  z=tab[tab.split.isin(['balanced','same_fold'])].pivot(index='source',columns=['split','seed'],values='r')
  support=z.reindex(a.index).dropna().index
  if len(support)==0:continue
  ds=[]
  for seed in sorted(mv.seed):
   x=tab[(tab.seed==seed)&(tab.split=='balanced')].set_index('source').loc[support]
   y=tab[(tab.seed==seed)&(tab.split=='same_fold')].set_index('source').loc[support]
   change=y.r-x.r;ds.append(change)
   assert np.allclose(y.between,0,atol=1e-9)
   compare.append(dict(**key,seed=seed,groups=len(x),records=x.n.sum(),random=x.r.mean(),within=x.within.mean(),between=x.between.mean(),together=y.r.mean(),delta=change.mean(),increases=(change>1e-10).sum(),cross=x.cross.sum()))
  arr=pd.concat(ds,axis=1)
  changes=arr.mean(axis=0);by=arr.mean(axis=1)
  omit=(by.sum()-by)/(len(by)-1) if len(by)>1 else by*np.nan
  summ.append(dict(**key,sources=len(by),records=x.n.sum(),mean=changes.mean(),minimum=changes.min(),maximum=changes.max(),positive_seeds=(changes>1e-10).sum(),positive_groups=(by>1e-10).sum(),omit_min=omit.min(),omit_max=omit.max()))
  for j in by.index:checks.append(dict(**key,source=j,n=x.loc[j,'n'],mean=by[j],positive=(arr.loc[j]>1e-10).sum()))
save('components_by_size',samples);save('paired_runs',compare);save('paired_summary',summ);save('paired_by_source',checks);save('source_filter',sign)
print(pd.DataFrame(samples).query("cohort=='EN' and band=='4-9'").round(5).to_string(index=False))
print(pd.DataFrame(summ).round(5).to_string(index=False))
print(refs.groupby('kind').agg({'n':['count','sum'],'pair_source':'sum'}))
# Hold the original source reference fit fixed. Does the original sign reversal recur?
rows=[];rand=[]
for m,label in list(mods.items())[:3]:
 z=f[(f.cohort=='mapped')&(f.model==m)]
 group=z[z.split=='id'].set_index('source')
 A=z[z.split.isin(['id','ref','balanced'])].pivot(index='source',columns=['split','seed'],values='r')
 aligned=A.dropna()
 assert len(aligned.columns)==7
 for keep,table in [('complete',aligned),('numeric',aligned[aligned.index.str.fullmatch('[0-9]+')])]:
  sizes=group.loc[table.index,'n']
  for (scheme,seed),x in table.items():
   if scheme=='ref':continue
   v=table['ref'].iloc[:,0]-x
   small=sizes<=3
   d0=v.mean();d1=v[~small].mean()
   rows.append(dict(model=label,scope=keep,scheme=scheme,seed=seed,sources=len(v),records=sizes.sum(),tiny=small.sum(),full=d0,after=d1,flip=d0>0>d1))
   s=z[(z.split==scheme)&(z.seed==seed)].set_index('source')
   for title,mask in [('2-3',small),('4-9',sizes.between(4,9)),('10+',sizes>=10)]:
    sub=s.loc[table.index[mask]]
    rand.append(dict(model=label,scope=keep,scheme=scheme,seed=seed,band=title,sources=len(sub),total=sub.r.mean(),within=sub.within.mean(),between=sub.between.mean(),held=(x+v)[mask].mean()))
save('sign_repeats',rows);save('fold_repeats',rand)
print(pd.DataFrame(rows).query("scope=='complete'").round(4).to_string(index=False))
