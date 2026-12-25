"""Threshold envelope for the fixed ProteinGym score table."""
import sys
from pathlib import Path
import pandas as pd,numpy as np
a,out=map(Path,sys.argv[1:])
z=pd.read_csv(a/'v10/data/external.csv').iloc[:,:96].to_numpy()
assert abs(z*1000-np.rint(z*1000)).max()<1e-9
r=pd.read_csv(a/'v10/results/ranges.csv').query("case=='PG'")[['domain','lo','hi']]
p=pd.read_csv(a/'v10_bounded/results/pg_bounded_pairs.csv').rename(columns={'minimum':'lo','maximum':'hi'})
rows=[]
for domain,x in pd.concat([r,p],ignore_index=True).groupby('domain'):
 assert len(x)==4560
 margin=np.minimum(-x.lo,x.hi)
 # At most .0005 per model under nearest rounding, hence .001 per gap.
 # Treat floating-point ties conservatively at the envelope endpoints.
 rows.append(dict(domain=domain,guaranteed=int((margin>.006+1e-10).sum()),observed=int((margin>.005).sum()),upper_bound=int((margin>=.004-1e-10).sum())))
result=pd.DataFrame(rows)
assert dict(zip(result.domain,result.observed))==dict(lower=0,middle=2055,upper=2925,local05=22,local20=480,local50_200=2196)
print(result.to_string(index=False))
result.to_csv(out,index=False)
