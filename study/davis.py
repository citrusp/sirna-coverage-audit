"""Anonymous finite-population composition checks on published summaries."""
from pathlib import Path
from collections import Counter
from math import comb
from itertools import combinations
from io import BytesIO
from zipfile import ZipFile
import csv,hashlib,openpyxl

import sys
workbook,out=map(Path,sys.argv[1:])
out.mkdir(parents=True,exist_ok=True)
def emit(name,rows):
    with (out/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter='\t')
        w.writeheader()
        w.writerows(rows)

def null(sizes,k):
    # DP over counts already kept and sum of positive integer deviations.
    n=sum(sizes)
    remain=n
    dp={(0,0):1}
    for m in sizes:
        remain-=m
        opts=[(x,max(n*x-k*m,0),comb(m,x)) for x in range(m+1)]
        nxt=Counter()
        for (used,cost),cnt in dp.items():
            for x,d,weight in opts:
                if used+x<=k<=used+x+remain:
                    nxt[used+x,cost+d]+=cnt*weight
        dp=nxt
    dist={cost:cnt for (used,cost),cnt in dp.items() if used==k}
    assert sum(dist.values())==comb(n,k)
    return dist

def test():
    for groups in [(2,1,2),(4,2,1,1),(3,3),(1,1,1,1)]:
        sample=[i for i,size in enumerate(groups) for _ in range(size)]
        for k in range(1,len(sample)+1):
            freq=Counter()
            for subset in combinations(sample,k):
                value=sum(abs(len(sample)*subset.count(i)-k*m) for i,m in enumerate(groups))
                assert value%2==0
                freq[value//2]+=1
            assert freq==null(groups,k)
test()

def quantile(d,pct):
    mass=0
    for z in sorted(d):
        mass+=d[z]
        if 100*mass>=pct*sum(d.values()):return z

book=workbook.read_bytes()
assert hashlib.sha256(book).hexdigest()=='095130ef5faffe1423d2143372d3e599b85f5b8038d9382d8f4ac442a93e5619'
wb=openpyxl.load_workbook(BytesIO(book),data_only=True,read_only=True)
summary=[]
anon=[]
for panel,num,ref,col,expected in [('S1',1,8,12,(179,129)),('S1_Original',1,8,12,(178,128)),('S6',6,5,7,(50,39)),('S7',7,6,7,(118,91))]:
    rows=[]
    for r in wb['Supplemental Table '+str(num)].iter_rows(min_row=7 if num==1 else 6,values_only=True):
        if not r[0] or not isinstance(r[col],(int,float)):continue
        if num==1 and not r[0].endswith("Asymmetric_2'-OMe/-F"):continue
        if panel=='S1_Original' and r[14]!='Original':continue
        assert r[1] and r[ref]
        rows.append((r[1].strip().casefold().removeprefix('human '),r[ref].strip().split('.')[0],not (35<r[col]<=55)))
    n=len(rows)
    k=sum(r[-1] for r in rows)
    assert (n,k)==expected
    for i,unit in enumerate(['target','reference_root']):
        allgroups=Counter(r[i] for r in rows)
        kept=Counter(r[i] for r in rows if r[-1])
        pairs=sorted([(m,kept[g]) for g,m in allgroups.items()],reverse=True)
        for (m,x),freq in Counter(pairs).items():
            anon.append(dict(panel=panel,unit=unit,before=m,after=x,multiplicity=freq))
        sizes=[m for m,x in pairs]
        shifts=[x*n-k*m for m,x in pairs]
        assert sum(shifts)==0
        tv=sum(max(0,d) for d in shifts)
        den=n*k
        freq=null(sizes,k)
        count=sum(freq.values())
        assert tv in freq
        mu=sum(z*w for z,w in freq.items())/count
        tail=sum(w for z,w in freq.items() if z>=tv)
        # Fraction of the half-L1 sum and fraction of the same-sign mass.
        summary.append(dict(panel=panel,unit=unit,N=n,K=k,groups=len(pairs),tv=tv/den,mean_null=mu/den,q05=quantile(freq,5)/den,q50=quantile(freq,50)/den,q95=quantile(freq,95)/den,tail_ge=tail/count,major_ties=sizes.count(sizes[0]),major_before=pairs[0][0],major_after=pairs[0][1],major_delta=shifts[0]/den,major_half_L1_fraction=abs(shifts[0])/(2*tv) if tv else '',peak_abs_delta=max(map(abs,shifts))/den,tail_count=tail,all_subsets=count))
emit('comparison.tsv',summary)
emit('anonymous_counts.tsv',anon)
print('Workbook SHA-256 matched. All 23 small enumeration checks passed.')

import itertools,numpy as np,pandas as pd
from collections import defaultdict
o=out
# Two pre-specified arms at identical target sites in the original panel.
arms=("Asymmetric_2'-OMe Rich","Asymmetric_2'-OMe/-F")
sites=defaultdict(dict)
for idx,r in enumerate(wb['Supplemental Table 1'].iter_rows(min_row=7,values_only=True),7):
 if not r[0] or r[14]!='Original':continue
 for arm in arms:
  if r[0].endswith(arm):
   key=tuple(r[i] for i in [1,2,3,6,7,8,9])
   assert arm not in sites[key]
   sites[key][arm]=(idx,r)
wb.close()
pairs=[]
def direction(a,b):
 return int(a>b)-int(a<b)
for key,group in sorted(sites.items()):
 if len(group)!=2:continue
 (i,a),(j,b)=[group[k] for k in arms]
 complete=all(isinstance(y[12],(int,float)) for y in (a,b))
 native=direction(a[10],b[10])
 reporter=direction(a[12],b[12]) if complete else None
 pairs.append(dict(gene=key[0],row_a=i,row_b=j,both_contexts=int(complete),native_direction=native,reporter_direction=reporter,source_filter_both=int(a[15]==b[15]=='Yes'),reporter_agrees=int(native==reporter) if complete else None))
x=pd.DataFrame(pairs)
assert len(x)==186 and x.both_contexts.sum()==177 and x.gene.nunique()==4
assert len(set(x.row_a)|set(x.row_b))==372
for gene in x.gene.unique():
 train=x[(x.gene!=gene)&(x.both_contexts==1)]
 assert len(train) and gene not in set(train.gene)
 vote=np.sign(train.native_direction.sum())
 assert vote!=0
 mask=(x.gene==gene)&(x.both_contexts==1)
 x.loc[mask,'held_target_direction']=vote
 x.loc[mask,'baseline_agrees']=(x.loc[mask,'native_direction']==vote).astype(int)
print('Davis pairs',len(x),x.both_contexts.sum())
assert x.held_target_direction.isna().equals(x.both_contexts.eq(0))
frozen=x.groupby('gene').held_target_direction.first();assert frozen.notna().all()
x['base']=(x.native_direction==x.gene.map(frozen)).astype(int)
assert x.base.sum()==114 and x.loc[x.source_filter_both==1,'base'].sum()==78
z=x[x.both_contexts==1]
assert (z.base==z.baseline_agrees).all() and (z.reporter_agrees==(z.native_direction==z.reporter_direction)).all()
assert x.held_target_direction.nunique()==1
def calc(y):
 a=y.groupby(['source_filter_both','gene']).agg(n=('gene','size'),r=('reporter_agrees','sum'),b=('base','sum'))
 t=a.loc[1];u=a.loc[0];assert t.index.equals(u.index)
 w=t.n/t.n.sum();v=u.n/u.n.sum();q=(t.n+u.n)/(t.n+u.n).sum()
 out=[]
 for k in ['r','b','gain']:
  l=(t[k] if k!='gain' else t.r-t.b)/t.n
  h=(u[k] if k!='gain' else u.r-u.b)/u.n
  raw=w@l-v@h
  mix=(w-v)@((l+h)/2)
  within=((w+v)/2)@(l-h)
  assert abs(raw-mix-within)<1e-10
  out.append(dict(metric=k,retained=100*(w@l),excluded=100*(v@h),raw=100*raw,mix=100*mix,within=100*within,pooled=100*(q@(l-h)),equal=100*(l-h).mean(),standard_retained=100*(w@(l-h)),standard_excluded=100*(v@(l-h))))
 return pd.DataFrame(out).set_index('metric')
b=calc(z);print(b.round(3));b.to_csv(o/'decomposition.csv')
assert abs(b.loc['gain','raw']-100*(1/112-9/65))<1e-8
assert np.allclose(b.loc['r']-b.loc['b'],b.loc['gain'])
# Frozen scores. No model is fitted after omitting any target.
for what,ds in [('omit_one',[calc(z[z.gene!=g]) for g in z.gene.unique()]),('missing',[])]:
 if what=='missing':
  for bit in itertools.product([0,1],repeat=len(x)-len(z)):
   part=x.copy();part.loc[x.both_contexts==0,'reporter_agrees']=bit;ds.append(calc(part))
 c=pd.concat(ds);g=c.groupby(level=0)
 ranges=pd.concat([g.min().add_suffix('_low'),g.max().add_suffix('_high')],axis=1)
 ranges.to_csv(o/(what+'.csv'));print(what,len(ds),ranges.loc['gain'].round(3).to_dict())
