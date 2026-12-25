from pathlib import Path
import json
import shutil
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

import sys
ROOT=Path(__file__).resolve().parent
OUT=Path(sys.argv[1])
R15=Path(sys.argv[2]) if len(sys.argv)>2 else ROOT/'panels'
m=Path(sys.argv[3]) if len(sys.argv)>3 else ROOT
mpl.rcParams['svg.hashsalt']='v9'
OUT.mkdir(parents=True, exist_ok=True)

# Unified colorblind-safe publication palette
INK = '#183649'
BLUE = '#17638C'
TEAL = '#007665'
ORANGE = '#B0521D'
PURPLE = '#6D597A'
GOLD = '#B68A1E'
GRAY = '#526976'
LIGHT_GRAY = '#8FA3AE'
PALE = '#E4ECF0'

mpl.rcParams.update({
    'font.family': 'DejaVu Sans',
    'font.size': 8.2,
    'axes.titlesize': 9.2,
    'axes.titleweight': 'bold',
    'axes.labelsize': 8.2,
    'axes.edgecolor': GRAY,
    'axes.linewidth': 0.7,
    'axes.labelcolor': INK,
    'xtick.color': INK,
    'ytick.color': INK,
    'text.color': INK,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'pdf.fonttype': 42,
    'svg.fonttype': 'none',
    'legend.frameon': False,
})

def save_fig(fig, stem):
    for ext in ('png', 'pdf', 'svg'):
        fig.savefig(OUT / f'{stem}.{ext}', dpi=360, bbox_inches='tight', pad_inches=0.08,metadata=({'CreationDate':None,'ModDate':None} if ext=='pdf' else {'Date':None} if ext=='svg' else {}))
    plt.close(fig)

# Load datasets
en_df = pd.read_csv(R15 / 'ensirna_metrics.csv')
en_agg = en_df.groupby(['cohort', 'split', 'model'], sort=False, as_index=False).mean(numeric_only=True)
cm_df = pd.read_csv(R15 / 'cm_metrics.csv')
def make_fig1():
    fig = plt.figure(figsize=(10.6, 6.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.08], width_ratios=[1.05, 1.0],
                          hspace=0.46, wspace=0.52)

    # Panel A: ENsiRNA-mod official split & cross-archive presence
    axA = fig.add_subplot(gs[0, 0])
    s=pd.read_csv(R15/'split_overlap.csv')
    assert len(s)==5 and (s.shared_ids==0).all()
    assert list(s.train)==[330,331,331,331,331] and s.development.eq(331).all()
    assert s.test.eq(352).all() and s.linked.eq(332).all()
    # Cross-archive statistics are reported audit totals, not fresh record linkage.
    arc=pd.read_csv(R15/'archive_counts.csv').iloc[0]
    meg_n,gmm_n=int(arc.meg),int(arc.gmm)
    rows_A = [
        ('Deposited ID\n(development ∩ test)', 0.0, '0 / 352', BLUE),
        ('Source in training\n(training only)', 100*s.train.min()/332, f'{s.train.min()}–{s.train.max()} / 332', BLUE),
        ('Source in development\n(training + validation)', 100*s.development.min()/332, f'{s.development.min()} / 332', BLUE),
        ('Present in\nMEG-mod table', 100 * meg_n / 332, f'{meg_n} / 332', TEAL),
        ('Present in\nGMM table', 100 * gmm_n / 332, f'{gmm_n} / 332', TEAL),
    ]
    yA = np.arange(len(rows_A))
    for i, (lab, val, txt, col) in enumerate(rows_A):
        axA.barh(i, val, height=0.56, color=col, alpha=0.9)
        if val == 0:
            axA.plot(0, i, 'o', color=col, ms=5, clip_on=False)
        axA.text(min(val + 2.2, 102) if val < 78 else val + 2.0, i, txt,
                 va='center', ha='left', fontsize=7.6, weight='bold', color=INK)
    axA.axhline(2.5, color=LIGHT_GRAY, ls='--', lw=0.7)
    axA.set_yticks(yA, [r[0] for r in rows_A], fontsize=7.6)
    axA.invert_yaxis()
    axA.set_xlim(0, 138)
    axA.set_xticks([0, 25, 50, 75, 100], ['0%', '25%', '50%', '75%', '100%'])
    axA.grid(axis='x', color=PALE, lw=0.6)
    axA.set_axisbelow(True)
    axA.set_xlabel('Share within each stated denominator (%)')
    axA.set_title('A  ENsiRNA-mod published split & archive presence', loc='left', pad=7)

    # Panel B: FENNEC vs CMsiRNAdb agreement & cross-disclosure recurrence
    axB = fig.add_subplot(gs[0, 1])
    t=arc
    u_tot = int(t['unique'])
    rows_B = [
        ('Within 0.1 pp', 100 * int(t['within_point_one_inclusive']) / u_tot, f"{int(t['within_point_one_inclusive'])} / {u_tot}", BLUE),
        ('Match (≤1e−8)', 100 * int(t['exact']) / u_tot, f"{int(t['exact'])} / {u_tot}", BLUE),
        ('Strict interior (0,100)', 100 * int(t['exact_interior']) / u_tot, f"{int(t['exact_interior'])} / {u_tot}", BLUE),
    ]
    rec_labels = ['Separate pubs', 'Incorp. + QC', 'Incorp. alone']
    rec_vals = [int(arc[k]) for k in ('separate','qc','incorporated')]
    for lab, nv in zip(rec_labels, rec_vals):
        rows_B.append((lab, 100 * nv / 210.0, f'{nv} / 210 ({100*nv/210:.1f}%)', ORANGE))

    yB = np.arange(len(rows_B))
    for i, (lab, val, txt, col) in enumerate(rows_B):
        axB.barh(i, val, height=0.56, color=col, alpha=0.9)
        axB.text(val + 2.2, i, txt, va='center', ha='left', fontsize=7.5, weight='bold', color=INK)
    axB.axhline(2.5, color=LIGHT_GRAY, ls='--', lw=0.7)
    axB.text(122, 4.0, 'Cross-group\nrecurrence\n(of 210)', fontsize=7.0, color=ORANGE, ha='right', va='center', style='italic')
    axB.set_yticks(yB, [r[0] for r in rows_B], fontsize=7.6)
    axB.invert_yaxis()
    axB.set_xlim(0, 128)
    axB.set_xticks([0, 25, 50, 75, 100], ['0%', '25%', '50%', '75%', '100%'])
    axB.grid(axis='x', color=PALE, lw=0.6)
    axB.set_axisbelow(True)
    axB.set_xlabel('Percentage of denominator (%)')
    axB.set_title('B  FENNEC–CMsiRNAdb linkage (697 keys) & recurrence', loc='left', pad=7)

    # Panel C (bottom spanning full width): Bidirectional residual overlap across controlled splits
    axC = fig.add_subplot(gs[1, :])
    def get_ov(df, cohort, split):
        r = df[(df['cohort'] == cohort) & (df['split'] == split) & (df['model'] == 'RBF_KRR_SeqMod')].iloc[0]
        return 100.0 * r['seen_ref'] / r['n'], 100.0 * r['seen_duplex'] / r['n']

    items_C = [
        ('Random\nID', *get_ov(en_agg, 'mapped', 'Random_ID_5fold')),
        ('Duplex\nholdout', *get_ov(en_agg, 'mapped', 'Duplex_Grouped_5fold')),
        ('Reference\nholdout', *get_ov(en_agg, 'mapped', 'Reference_Grouped_5fold')),
        ('Random\nID', *get_ov(cm_df, 'main_proxy', 'Random_ID_5fold')),
        ('Duplex\nholdout', *get_ov(cm_df, 'main_proxy', 'Duplex_Grouped_5fold')),
        ('Disclosure\nholdout', *get_ov(cm_df, 'main_proxy', 'Disclosure_Grouped_5fold')),
        ('Target\nLOTO', *get_ov(cm_df, 'main_proxy', 'Target_LOTO')),
    ]
    xC = np.arange(len(items_C))
    w = 0.34
    src_vals = [x[1] for x in items_C]
    dup_vals = [x[2] for x in items_C]

    b1 = axC.bar(xC - w/2, src_vals, width=w, color=BLUE, label='Test records sharing source (reference / disclosure) with training')
    b2 = axC.bar(xC + w/2, dup_vals, width=w, color=ORANGE, label='Test records sharing normalized duplex with training')
    for rect, val in zip(b1, src_vals):
        axC.text(rect.get_x() + rect.get_width()/2, val + 1.8, f'{val:.2f}%' if 99.9<val<100 else f'{val:.1f}%' if val > 0 else '0%',
                 ha='center', va='bottom', fontsize=7.2, weight='bold', color=BLUE)
    for rect, val in zip(b2, dup_vals):
        axC.text(rect.get_x() + rect.get_width()/2, val + 1.8, f'{val:.2f}%' if 99.9<val<100 else f'{val:.1f}%' if val > 0 else '0%',
                 ha='center', va='bottom', fontsize=7.2, weight='bold', color=ORANGE)

    axC.axvline(2.5, color=LIGHT_GRAY, ls='--', lw=0.85)
    axC.text(1.0, 114, 'ENsiRNA-mod (n = 3,272, 44 refs)', ha='center', va='top', fontsize=7.8, weight='bold', color=INK)
    axC.text(4.5, 114, 'CMsiRNAdb (n = 32,315, 53 disclosure groups)', ha='center', va='top', fontsize=7.8, weight='bold', color=INK)
    axC.set_xticks(xC, [x[0] for x in items_C], fontsize=7.6)
    axC.set_ylim(0, 122)
    axC.set_yticks([0, 25, 50, 75, 100], ['0%', '25%', '50%', '75%', '100%'])
    axC.grid(axis='y', color=PALE, lw=0.6)
    axC.set_axisbelow(True)
    axC.set_ylabel('Residual train–test overlap (%)')
    axC.legend(loc='upper right', ncol=2, fontsize=7.5, bbox_to_anchor=(1.0, 1.15))
    axC.set_title('C  Bidirectional residual overlap under controlled cross-validation splits', loc='left', pad=18)

    save_fig(fig, 'Fig1')

# ==============================================================================
# FIGURE 2: Multi-model performance decay & paired group-resampled MAE increases
# ==============================================================================
def davis():
    fig = plt.figure(figsize=(10.0, 5.4))
    gs = fig.add_gridspec(2, 2, hspace=0.46, wspace=0.38)

    c = pd.read_csv(R15/'eligibility.csv')
    assert list(c.panel)==['S1','S6','S7']
    names = ['Development', 'External reporter', 'External native']

    # Panel A: Binary eligibility retention
    axA = fig.add_subplot(gs[0, 0])
    yA = np.arange(len(names))
    for i, q in enumerate(c.itertuples()):
        pct = 100.0 * q.K / q.N
        axA.barh(i, pct, height=0.52, color=BLUE, alpha=0.9)
        axA.text(pct + 2.0, i, f'{q.K} / {q.N} ({pct:.1f}%)', va='center', ha='left', fontsize=7.6, weight='bold')
    axA.set_yticks(yA, names, fontsize=7.8)
    axA.invert_yaxis()
    axA.set_xlim(0, 122)
    axA.set_xticks([0, 25, 50, 75, 100], ['0%', '25%', '50%', '75%', '100%'])
    axA.grid(axis='x', color=PALE, lw=0.6)
    axA.set_axisbelow(True)
    axA.set_xlabel('Classifiable observations (%)')
    axA.set_title('A  Records meeting binary eligibility rule', loc='left', pad=6)

    # Panel B: Total variation shift vs exact uniform null
    axB = fig.add_subplot(gs[0, 1])
    for i, q in enumerate(c.itertuples()):
        axB.plot([100*q.q05, 100*q.q95], [i, i], color='#94ACB9', lw=3.8, solid_capstyle='round',
                 label='5th–95th pct (uniform)' if i == 0 else None)
        axB.plot(100*q.mean_null, i, '|', ms=10, mew=1.8, color=INK,
                 label='Uniform mean' if i == 0 else None)
        axB.plot(100*q.tv, i, 'o', ms=6.0, color=ORANGE, zorder=5,
                 label='Observed shift' if i == 0 else None)
        if i == 1:
            axB.text(100*q.tv + 0.55, i, f'{100*q.tv:.2f}%', va='center', ha='left', fontsize=7.6, weight='bold', color=ORANGE)
        else:
            axB.text(100*q.tv, i - 0.18, f'{100*q.tv:.2f}%', va='bottom', ha='center', fontsize=7.5, weight='bold', color=ORANGE)
    axB.set_yticks(yA, names, fontsize=7.8)
    axB.invert_yaxis()
    axB.set_ylim(2.45, -0.55)
    axB.set_xlim(0, 17.5)
    axB.set_xlabel('Total variation in target shares (%)')
    axB.grid(axis='x', color=PALE, lw=0.6)
    axB.set_axisbelow(True)
    axB.legend(loc='lower right', fontsize=7.0)
    axB.set_title('B  Target-composition shift after eligibility filter', loc='left', pad=6)

    # Panels C & D: Davis S1 177-pair agreement & target standardization
    t = pd.read_csv(R15/'agreement.csv').set_index('metric')

    axC = fig.add_subplot(gs[1, 0])
    keys_C = [('Reporter agreement', 'r'), ('Baseline agreement', 'b'), ('Gain over baseline', 'gain')]
    axC.axvline(0, color=GRAY, lw=0.9)
    for i, (lab, k) in enumerate(keys_C):
        val = float(t.loc[k, 'raw'])
        col = BLUE if val >= 0 else ORANGE
        axC.plot([0, val], [i, i], color=col, lw=2.2)
        axC.plot(val, i, 'o', color=col, ms=6.0, zorder=4)
        dx = 1.2 if val >= 0 else -1.2
        ha = 'left' if val >= 0 else 'right'
        axC.text(val + dx, i, f'{val:+.2f}', va='center', ha=ha, fontsize=7.8, weight='bold', color=col)
    axC.set_yticks(range(len(keys_C)), [k[0] for k in keys_C], fontsize=7.8)
    axC.invert_yaxis()
    axC.set_xlim(-22, 30)
    axC.set_xlabel('Retained − excluded (percentage points)')
    axC.grid(axis='x', color=PALE, lw=0.6)
    axC.set_axisbelow(True)
    axC.set_title('C  Unstandardized paired agreement (n = 177 pairs)', loc='left', pad=6)

    axD = fig.add_subplot(gs[1, 1])
    keys_D = [
        ('Retained weights', 'standard_retained'),
        ('Pooled weights', 'pooled'),
        ('Equal target weights', 'equal'),
        ('Excluded weights', 'standard_excluded'),
    ]
    axD.axvline(0, color=GRAY, lw=0.9)
    for i, (lab, k) in enumerate(keys_D):
        val = float(t.loc['gain', k])
        col = BLUE if val >= 0 else ORANGE
        axD.plot([0, val], [i, i], color=col, lw=2.2)
        axD.plot(val, i, 'o', color=col, ms=6.0, zorder=4)
        dx = 1.0 if val >= 0 else -1.0
        ha = 'left' if val >= 0 else 'right'
        axD.text(val + dx, i, f'{val:+.2f}', va='center', ha=ha, fontsize=7.8, weight='bold', color=col)
    axD.text(0.03, 0.48, 'Kitagawa decomposition of −12.95:\n−10.35 target shares\n−2.60 within-target',
             transform=axD.transAxes, ha='left', va='center', fontsize=6.8, color=GRAY,
             bbox=dict(boxstyle='round,pad=0.28', fc='white', ec=PALE, lw=0.7))
    axD.set_yticks(range(len(keys_D)), [k[0] for k in keys_D], fontsize=7.8)
    axD.invert_yaxis()
    axD.set_xlim(-22, 18)
    axD.set_xlabel('Standardized gain contrast (percentage points)')
    axD.grid(axis='x', color=PALE, lw=0.6)
    axD.set_axisbelow(True)
    axD.set_title('D  Gain contrast under common target weights', loc='left', pad=6)

    save_fig(fig, 'FigS2')

# Copy Supplementary Fig S1 verbatim from round14
def sirbench():
    t=pd.read_csv(R15/'sirbench.csv')
    assert len(t)==12
    fig,axes=plt.subplots(2,1,figsize=(7.2,3.7));fig.subplots_adjust(hspace=.82)
    for ax,key,title in zip(axes,['delta','weight'],['A   Secondary subset minus full population','B   Equal source weights minus equal record weights']):
        for i,axis in enumerate(['grouped','random']):
            s=t[t.axis==axis].groupby('model')[key].mean()
            ax.scatter(s,i+np.linspace(-.19,.19,len(s)),color=[BLUE,TEAL][i],s=24)
            ax.text(1.015,i,f'{s.mean():+.5f}',transform=ax.get_yaxis_transform(),va='center',weight='bold')
        ax.set_title(title,loc='left');ax.set_yticks([0,1],['Grouped','Random']);ax.set_ylim(1.4,-.4);ax.set_xlabel('Change in MAE on the published scale');ax.grid(axis='x',color=PALE)
    save_fig(fig,'FigS1')


make_fig1()
sirbench()
davis()
out=OUT
def read(f,v='v10',d='results'):
 if v in ['v8','v9']:return pd.read_csv(R15/(f+'.csv'))
 q=pd.read_csv(m/v/d/(f+'.csv'))
 if f=='summary' and 'PG' not in set(q.case):
  q=pd.concat([q,pd.read_csv(ROOT/'v10/results/summary.csv').query("case=='PG'")])
 return q
blue,teal,rust,ink,gray='#17638C','#007665','#B0521D','#183649','#526976'
colors=[teal,blue,rust];names=['Ridge','KRR','kNN'];marks='so^'
codes=['Ridge_SeqMod','RBF_KRR_SeqMod','Sim_kNN_SeqMod']
mpl.rcParams.update({'font.size':8.1,'axes.titlesize':9.5,'axes.titleweight':'bold','axes.edgecolor':gray,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':ink,'text.color':ink,'xtick.color':ink,'ytick.color':ink,'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'prep','legend.frameon':False,'legend.fontsize':7.2})
def save(n,top=.925):
 f.tight_layout(rect=(0,0,1,top),w_pad=2.1,h_pad=2)
 for fmt in ['png','pdf','svg']:
  meta={'CreationDate':None,'ModDate':None} if fmt=='pdf' else {'Date':None} if fmt=='svg' else {}
  f.savefig(out/f'Fig{n}.{fmt}',dpi=360,metadata=meta)
 plt.close(f)
def axes(height):
 f,ax=plt.subplots(2,2,figsize=(9.65,height))
 for a in ax.flat:a.set_axisbelow(True)
 return f,ax.flatten()
def title(a,s,axis='x'):
 a.set_title(s,loc='left',pad=8);a.grid(axis=axis,color='#E4ECF0',lw=.65)
def zero(a):a.axvline(0,color=gray,lw=.8,ls='--')
en=read('ensirna_metrics','v8','data');cm=read('cm_metrics','v8','data')
def pooled(x,co,s,model):
 return x[(x.cohort==co)&(x.split==s)&(x.model==model)].record_r.mean()
bw={(z['cohort'],z['holdout'],z['model']):z for z in read('bootstrap','v9').to_dict('records')}
I,D,R,C,T='Random_ID_5fold','Duplex_Grouped_5fold','Reference_Grouped_5fold','Disclosure_Grouped_5fold','Target_LOTO'
f,(a,b,c,d)=axes(6.4)
for ax,x,co,seq,labels,heading in [(a,en,'mapped',[I,D,R],['Random ID','Duplex','Source'],'A   ENsiRNA-mod'),(b,cm,'main_proxy',[I,D,C,T],['Random ID','Duplex','Disclosure','Target'],'B   CMsiRNAdb')]:
 for i,code in enumerate(codes+['Ridge_SeqOnly','Source_Mean']):
  vals=[pooled(x,co,s,code) for s in seq]
  ax.plot(range(len(seq)),vals,marker='so^Dv'[i],ms=4.3,lw=1.6,color=(colors+['#805986',gray])[i],ls=['-','-','-','--',':'][i],label=(names+['Ridge, sequence only','Source mean'])[i])
  if i==1:
   for j,y in enumerate(vals):ax.annotate(f'{y:.2f}',(j,y),xytext=(0,9),textcoords='offset points',ha='center',color=blue,weight='bold',fontsize=7.4)
 ax.set(xticks=range(len(seq)),xticklabels=labels,ylim=(-.39,1),ylabel='Pooled Pearson r',xlabel='Held-out unit')
 ax.axhline(0,color=gray,lw=.6);title(ax,heading,'y')
f.legend(*a.get_legend_handles_labels(),loc='upper center',ncol=5,bbox_to_anchor=(.5,1))
for i,(co,s) in enumerate([('mapped',R),('without19282453',R),('main_proxy',C),('main_proxy',T)]):
 for j,model in enumerate(codes):
  row=bw[co,s,model]
  for k,pre in enumerate(['rec','grp']):
   y=i+(j-1)*.251+(k-.5)*.104
   l,h,v=[row[t] for t in [f'ci_{pre}_lo',f'ci_{pre}_hi',f'obs_{pre}_dMAE']]
   c.plot([l,h],[y,y],color=colors[j],lw=1,ls='--' if k else '-')
   c.plot(v,y,marks[j],mfc='white' if k else colors[j],mec=colors[j],ms=4)
c.set(yticks=range(4),yticklabels=['EN source','EN reduced','CM disclosure','CM target'],ylim=(3.5,-.95),xlabel='Holdout − random ID, MAE (points)')
c.legend(handles=[Line2D([],[],marker='o',color=gray,mfc=fc,ls=ls,label=lab,ms=4) for fc,ls,lab in [(gray,'-','Record'),('white','--','Group')]],ncol=2,loc='upper left')
zero(c);title(c,'C   Record and group weights')
size=read('size','v9')
for i,co in enumerate(['EN','Reduced','CM']):
 for j,model in enumerate(names):
  r=size[(size.cohort==co)&(size.model==model)].iloc[0]
  y=i+(j-1)*.24
  d.plot([r['min'],r['max']],[y,y],marker='|',color=colors[j])
  d.plot(r['mean'],y,marks[j],color=colors[j],ms=4)
  d.text(r['max']+.1,y,f"{r['mean']:.2f}",va='center',fontsize=7)
d.set(yticks=range(3),yticklabels=['EN','EN reduced','CM'],ylim=(2.5,-.5),xlim=(5.6,12.2),xlabel='Source − size-matched ID, MAE (points)')
title(d,'D   Fold-size control, mean and permutation range')
# Keep the blueprint's archived estimate distinct from the portable fit.
old=pd.read_csv(ROOT/'tables/size_1.1.0.csv')
def interval(frame,cohort):
 vals=frame.loc[(frame.cohort==cohort)&frame.model.isin(names),'mean']
 assert len(vals)==3
 return f'{vals.min():.2f}–{vals.max():.2f}'
assert interval(old,'EN')=='7.92–10.91' and interval(size,'EN')=='7.93–10.91'
assert interval(old,'CM')==interval(size,'CM')=='6.05–8.46'
d.set_xlabel('Source − size-matched ID, MAE (points)\nEN   '+interval(old,'EN')+' (1.1.0)    /    '+interval(size,'EN')+' (1.2.0, plotted)',linespacing=1.55)
save(2)
f,(a,b,c,d)=axes(6.1)
st=read('strata','v8');tt=read('thresholds','v8');parts=read('parts').set_index('model')
for j,code in enumerate(codes):
 sub=tt[(tt.cohort=='EN')&(tt.model==names[j])].set_index('minimum')
 points=[tuple(pooled(en,'mapped',s,code) for s in [I,R])]+[(sub.loc[i,'id_r'],sub.loc[i,'held_r']) for i in [1,5,10,20]]
 for i,(p,q) in enumerate(points):
  y=i+(j-1)*.23
  a.plot([p,q],[y,y],color=colors[j],lw=1.3)
  for val,fc in [(p,'white'),(q,colors[j])]:a.plot(val,y,marks[j],color=colors[j],mfc=fc,ms=4)
 v=st[(st.cohort=='EN')&(st.model==names[j])]
 c.barh(np.arange(3)+(j-1)*.215,v.contribution,height=.19,color=colors[j])
 v=tt[(tt.cohort=='EN')&(tt.model==names[j])]
 d.plot(v.minimum,v.change,marker=marks[j],color=colors[j],markevery=3,ms=3.5,lw=1.4,label=names[j])
f.legend(*d.get_legend_handles_labels(),loc='upper center',ncol=3)
a.set(yticks=range(5),yticklabels=['Pooled','All 35 sources','≥5  (28)','≥10  (19)','≥20  (13)'],xlabel='Pearson r    ·    open = ID, filled = source holdout')
a.invert_yaxis();title(a,'A   EN pooled and within-source correlations')
for i,key in enumerate(['within','between']):
 v=parts.loc[codes,key]
 b.barh(np.arange(3)+(i-.5)*.29,v,height=.26,color=[gray,'#BD6328'][i],label=key.title()+' folds')
 for j,w in enumerate(v):b.text(w+(.003 if w>0 else -.003),j+(i-.5)*.29,f'{w:+.3f}',ha='left' if w<-.14 else ('left' if w>0 else 'right'),color='white' if w<-.14 else ink,va='center',fontsize=7) if w>=-.14 else b.text(w+.004,j+(i-.5)*.29,f'{w:+.3f}',color='white',va='center',fontsize=7)
b.set(yticks=range(3),yticklabels=names,ylim=(2.5,-.92),xlim=(-.177,.056),xlabel='Contribution to within-source Pearson r')
b.legend(loc='upper left',ncol=2);title(b,'B   Fold decomposition, 11 sources of size 4–9')
c.set(yticks=range(3),yticklabels=['2–3  (5)','4–9  (11)','≥10  (19)'],xlabel='Contribution to mean change in r')
c.invert_yaxis();title(c,'C   Contribution by source size (source count)')
for ax in [a,b,c]:zero(ax)
d.axhline(0,color=gray,lw=.7,ls='--');d.set(xlabel='Minimum records per source',ylabel='Mean change in r',xticks=[2,4,10,15,20,25,30]);title(d,'D   Sensitivity to minimum source size','y')
save(3)

cases=['EN_Duplex_ref','CM_Target_target','CM_Target_disclosure','PG'];labs=['EN · source','CM · target','CM · disclosure','ProteinGym']
s=read('summary').set_index('case').loc[cases]
r=read('ranges');local=read('local')
f,(a,b,c,d)=axes(6.75)
a.barh(range(4),s.delta*100,color=[blue,blue,blue,teal],height=.54)
for i,v in enumerate(s.delta):a.text(v*100+1,i,f'{v:.2%}',va='center',weight='bold')
a.set(yticks=range(4),yticklabels=labs,xlim=(0,95),ylim=(3.6,-.6),xlabel='Minimum upper deviation, TV (%)')
title(a,'A   Coverage shortfall at equal lower weights')
for i,k in enumerate(cases[:3]):
 z=r[(r.case==k)&(r.left==('Ridge' if not i else 'KRR'))&(r.right==('KRR' if not i else 'kNN'))]
 t=local[(local.case==k)&(local.alpha==0)&(local.challenger==('Ridge' if not i else 'kNN'))].iloc[0]
 for j,domain in enumerate(['lower','middle','upper']):
  p=z[z.domain==domain].iloc[0]
  x,y=(p.lo,p.hi) if i==0 else (-p.hi,-p.lo)
  v=i+.24*(j-1);color=[blue,teal,rust][j]
  b.plot([x,y],[v,v],lw=1.6,color=color,marker='o',ms=3.6,label=['Lower exact','Equal split','Upper exact'][j] if not i else None)
  h,l=[('fixed_hi','fixed_lo'),('hi05','lo05'),('hi20','lo20')][j]
  x,y=-t[h],-t[l]  # all local inputs are KRR minus challenger
  c.plot([x,y],[v,v],lw=1.6,color=color,marker='o',ms=3.6,label=['Fixed margins','±5%','±20%'][j] if not i else None)
# Test actual plotted intervals, including reversal of endpoints.
for ix,case in enumerate(cases[:3]):
 model='Ridge' if ix==0 else 'kNN'
 row=local.query('case==@case and alpha==0 and challenger==@model').iloc[0]
 for j,(lo,hi) in enumerate([('fixed_lo','fixed_hi'),('lo05','hi05'),('lo20','hi20')]):
  assert np.allclose(c.lines[3*ix+j].get_xdata(),[-row[hi],-row[lo]])
assert np.allclose(c.lines[4].get_xdata(),[-1.48289824555,.0926730516227])
for ax in [b,c]:
 ax.set(yticks=range(3),yticklabels=labs[:3],ylim=(2.5,-1.06),xlabel='EN: Ridge − KRR    /    CM: kNN − KRR (points)')
 ax.legend(ncol=3,loc='upper center',columnspacing=1.1,handlelength=1.3);zero(ax)
title(b,'B   Attainable gaps on the exact frontier')
title(c,'C   Local perturbations around D')
pg=read('pg_bounded_summary','v10_bounded').query("status!='infeasible'")
for i,z in enumerate(pg.itertuples()):
 y=i+.4*(i>2)
 col=blue if i<3 else teal
 d.barh(y,z.gt_005,height=.58,color=col)
 d.text(z.gt_005+55,y,f'{z.gt_005:,.0f}',va='center',fontsize=7.6,weight='bold')
 d.text(4350,y,str(int(z.strict)),ha='center',va='center',color=col,weight='bold')
d.text(4350,-.67,'First¹',ha='center',weight='bold',fontsize=7.4)
d.axhline(2.7,color=gray,lw=.6,ls=':')
d.set(yticks=[0,1,2,3.4,4.4,5.4],yticklabels=['Protein exact','Equal split','Type exact','D ±5%','D ±20%','0.5–2 × D'],ylim=(6,-1.12),xlim=(0,4750),xticks=[0,1000,2000,3000,4000],xlabel='Reversible pairs (>0.005 each way)    ¹ Models out of 96')
title(d,'D   ProteinGym: frontier and positive bounds')
save(4,.995)
