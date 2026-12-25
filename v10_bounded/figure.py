from pathlib import Path
import numpy as np,pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
mpl.rcParams.update({'pdf.fonttype':42,'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'text.color':'#173148','axes.labelcolor':'#173148'})
base=Path(__file__).resolve().parent
folder=base/'figures';folder.mkdir(exist_ok=True)
z=pd.read_csv(base/'results/pg_bounded_summary.csv').set_index('domain').loc[['local05','local20','local50_200','v10_middle','v10_upper']]
labels=['D ±5%','D ±20%','0.5–2.0 × D','Equal TV split','Type exact']
y=[4.5,3.5,2.5,1,0]
colors=['#08786F']*3+['#647790']*2
f,(a,b)=plt.subplots(1,2,figsize=(9.4,4.2),gridspec_kw={'width_ratios':[2.4,1]})
f.subplots_adjust(left=.18,right=.96,top=.73,bottom=.22,wspace=.26)
f.text(.035,.92,'ProteinGym  |  Rank sensitivity under positive cell weights',weight='bold',fontsize=15)
f.text(.035,.85,'Teal: bounded around protein-equal D      •      Slate: archived frontier, zeros allowed',fontsize=10)
for ax,key,cap,title in [(a,'gt_005',4560,'A    Reversible pairs  /  4,560'),(b,'strict',10,'B    Can rank first  /  96')]:
 ax.set_title(title,loc='left',pad=10,fontsize=11,weight='bold')
 ax.barh(y,z[key],color=colors,height=.56)
 ax.set(xlim=(0,cap),ylim=(-.5,5),yticks=y,yticklabels=labels if ax==a else [],xticks=[0,1000,2000,3000,4000] if ax==a else [0,3,6,9])
 ax.tick_params(axis='y',length=0,pad=8)
 ax.axhline(1.75,lw=.8,color='#c3ced8')
 for h,val in zip(y,z[key]):ax.text(val+.014*cap,h,f'{val:,.0f}',va='center',fontsize=10)
f.text(.035,.073,'A   Each ordering must lead by more than 0.005 Spearman.     B   One shared weight vector per candidate, margin > 10⁻⁷.',fontsize=9)
for ext in ['pdf','png']:
 f.savefig(folder/('Fig_PG_bounded.'+ext),dpi=170,metadata={'CreationDate':None,'ModDate':None} if ext=='pdf' else None)
