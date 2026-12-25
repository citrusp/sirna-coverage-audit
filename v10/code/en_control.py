import sys,collections,itertools,openpyxl,numpy as np,pandas as pd
from pathlib import Path
p=Path(sys.argv[1]);dest=Path(__file__).resolve().parents[1]/"data"
def book(path):
 b=openpyxl.load_workbook(path,read_only=True,data_only=True);it=b.worksheets[0].values;key=next(it);res=[dict(zip(key,x)) for x in it];b.close();return res
s=lambda x:str(x or '').strip()
normalize=lambda x:''.join(s(x).upper().split()).replace("T","U")
ref={s(t['SMDBid']):t for t in book(p/'sirnamod_siRNAmod_db_parsed_concs.xlsx')}
data={}
for f in ['train_88_1','valid_88_1','test_88']:
 for t in book(p/(f+'.xlsx')):
  k=s(t['ID']);q=ref.get(k)
  if not q or not q['Reference']:continue
  assert k not in data
  data[k]=dict(src=s(q['Reference']),y=float(t['PCT']),d=(normalize(t['sense raw seq']),normalize(t['anti raw seq'])),a=(normalize(q['siRNA sense']),normalize(q['siRNA antisense'])),f=tuple(s(t[x]) for x in ('sense mod','sense pos','anti mod','anti pos')),cc=s(t['cc']),dose=s(q['Concentration']),orig=s(t['source']))
assert len(data)==3272

groups=collections.defaultdict(list)
for i,k in enumerate(data):groups[data[k]['src']].append(i)
pd.DataFrame([(i,j,data[list(data)[j]]['y']) for i,g in enumerate(groups.values()) if 4<=len(g)<=9 for j in g],columns=['src','row','value']).to_csv(dest/'small.csv',index=False)
pd.DataFrame(dict(order=np.argsort(list(data)))).to_csv(dest/'order.csv',index=False)
# Reconstruct eligible counts independent of v9 cell scores. No sequences exported.
for label,key in [('original','d'),('alternate','a')]:
 cells=collections.defaultdict(list)
 for r in data.values():cells[(r[key],r['src'])].append((r['f'],r['y']))
 lookup={};rows=[]
 for (b,g),vals in cells.items():
  n=sum(a!=c and y!=v for (a,y),(c,v) in itertools.combinations(vals,2))
  if n:rows.append((lookup.setdefault(b,len(lookup)),g,n))
 pd.DataFrame(rows,columns=['block','upper','pairs']).to_csv(dest/(label+'.csv'),index=False)
