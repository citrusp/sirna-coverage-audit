from audit import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
mpl.rcParams.update({'font.size':10,'axes.spines.right':False,'axes.spines.top':False,'pdf.fonttype':42,'axes.titleweight':'bold','text.color':'#193047','axes.labelcolor':'#193047'})
figdir=root/'figures';figdir.mkdir(exist_ok=True)
def read(s):return pd.read_csv(out/(s+'.csv'))
def finish(k,title,note):
 f.suptitle(title,x=.035,ha='left',fontsize=15,weight='bold')
 f.text(.035,.03,note,fontsize=9)
 f.tight_layout(rect=(.02,.09,.99,.91),w_pad=3)
 f.savefig(figdir/(k+'.png'),dpi=180)
 f.savefig(figdir/(k+'.pdf'),metadata={'CreationDate':None,'ModDate':None})
 plt.close(f)
keys=['EN_Duplex_ref','CM_Target_target','CM_Target_disclosure','PG']
names=['EN / source','CM / target','CM / disclosure','ProteinGym']
blue='#27558C';green='#008577';red='#C14A25';colors=[blue,green,red]
s=read('summary').set_index('case').loc[keys]
f,(a,b)=plt.subplots(1,2,figsize=(11,4.5))
y=np.arange(4)
for v,label,c in [(s.exclusive/s.B,'Restricted lower units',blue),(s.neighbors/s.G,'Available upper mass',red)]:
 a.scatter(v*100,y,label=label,color=c,s=60,zorder=3)
a.hlines(y,s.neighbors/s.G*100,s.exclusive/s.B*100,color='#7891aa')
a.set(yticks=y,yticklabels=names,xlim=(0,100),ylim=(4.1,-.6),xlabel='Share (%)',title='A   A cut certifying the shortfall')
a.legend(loc='lower left',frameon=False,fontsize=9)
b.barh(y,100*s.delta,color=green,height=.5)
for i,v in enumerate(s.delta):b.text(100*v+1,i,f'{100*v:.2f}%',va='center')
b.set(yticks=y,yticklabels=names,xlim=(0,95),ylim=(4.1,-.6),xlabel='Total variation (%)',title='B   Minimum upper deviation')
finish('Fig1','Coverage prevents simultaneous uniform weighting','Lower units are equally weighted. Each line in A spans the gap plotted in B. CM uses the same observations twice.')
f,(a,b)=plt.subplots(1,2,figsize=(11,5))
x=read('ranges');v=read('frontier')
for i,k in enumerate(keys[:3]):
 for j,d in enumerate(['lower','middle','upper']):
  t=x[(x.case==k)&(x.domain==d)]
  z=t.iloc[0] if i==0 else t.iloc[-1]
  l,h=(-z.hi,-z.lo) if i==0 else (z.lo,z.hi)
  u=i+(j-1)*.2
  a.plot([l,h],[u,u],color=colors[j],lw=2,marker='o',ms=4,label=['Lower exact','Half each','Upper exact'][j] if i==0 else None)
 for j,m in enumerate(['Ridge','kNN']):
  val=100*v[(v.case==k)&(v.challenger==m)].lower_tv.item()
  b.barh(i+(2*j-1)*.13,val,height=.22,color=colors[j],label=m if i==0 else None)
  b.text(val+.03,i+(2*j-1)*.13,f'{val:.3f}',va='center',fontsize=9)
for ax in (a,b):
 ax.set(yticks=range(3),yticklabels=names[:3],ylim=(3.2,-.55));ax.legend(frameon=False,loc='lower left',fontsize=8,ncol=3)
a.axvline(0,ls=':',color='gray');a.set(title='A   KRR minus nearest D rival',xlabel='Feasible gap (percentage points)')
b.set(title='B   First attainable tie with KRR',xlabel='Minimum lower deviation on frontier (%)',xlim=(0,3.35))
finish('Fig2','Equal total deviation allows different leaders','A compares KRR with Ridge in EN and kNN in CM. Lines are optimization bounds for fixed scores, without sampling uncertainty.')
f,(a,b)=plt.subplots(1,2,figsize=(10,4.5))
for i,k in enumerate(keys[:3]):
 t=read('local');z=t[(t.case==k)&(t.alpha==0)&(t.challenger==('Ridge' if i==0 else 'kNN'))].iloc[0]
 for j,h in enumerate(['fixed','05','20']):
  l,r=(z.fixed_lo,z.fixed_hi) if not j else (z['lo'+h],z['hi'+h])
  a.plot([l,r],[i+.2*(j-1)]*2,color=colors[j],lw=2,marker='o',ms=4,label=['Fixed margins','±5%','±20%'][j] if i==0 else None)
a.set(yticks=range(3),yticklabels=names[:3],ylim=(3.1,-.5),title='A   Local changes around D',xlabel='KRR gap (percentage points)')
a.legend(loc='lower left',ncol=3,fontsize=8,frameon=False);a.axvline(0,color='gray',ls=':')
t=read('thresholds').query("case=='PG'")
for j,d in enumerate(['lower','middle','upper']):
 z=t[t.domain==d];b.plot(range(4),z.opposite/45.6,'o-',color=colors[j],label=['Lower exact','Half each','Upper exact'][j])
b.set(xticks=range(4),xticklabels=['~0','.001','.005','.010'],ylabel='Pairs reversible (%)',xlabel='Required gap in each direction',ylim=(-4,82),title='B   ProteinGym, 4,560 pairs')
b.legend(frameon=False,fontsize=8,ncol=3,loc='upper left')
finish('Fig3','Local perturbations and external sensitivity','A uses relative cell limits without marginal constraints or fixes both D margins. B uses Spearman units and frontier constraints.')
f,(a,b)=plt.subplots(1,2,figsize=(10,4.5))
z=read('reshuffle')
a.hist(z.r,bins=34,color=blue);a.axvline(read('means').r.iloc[0],color=red,ls='--',label='Original')
a.legend(frameon=False);a.set(xlabel='Mean source correlation',ylabel='Repartitions',title='A   Source mean, 2,000 partitions')
q=read('parts').set_index('model').loc[['Ridge_SeqMod','RBF_KRR_SeqMod','Sim_kNN_SeqMod']]
for i,col in enumerate(['within','between']):b.barh(np.arange(3)+.28*(i-.5),q[col],height=.24,label=col.capitalize(),color=colors[i])
b.axvline(0,color='gray');b.legend(frameon=False,ncol=2,loc='lower left');b.set(yticks=range(3),yticklabels=['Ridge','KRR','kNN'],ylim=(3.1,-.5),title='B   Original model decomposition',xlabel='Contribution to Pearson r')
finish('Fig4','A negative control does not identify a shared mechanism','Sources of size 4–9. Undefined correlations are omitted. Contributions share the total Pearson denominator.')
print('matplotlib',mpl.__version__)

