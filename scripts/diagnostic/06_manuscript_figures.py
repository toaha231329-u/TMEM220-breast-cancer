"""Fig 3A (forest), Fig 4E (methylation cut-off) and S1 Fig (expression per cohort).
Usage: python 06_manuscript_figures.py RESULTS_DIR OUT_DIR"""
import sys,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from os.path import join
D,O=sys.argv[1:3]; plt.rcParams.update({'font.family':['Liberation Serif','DejaVu Serif'],'mathtext.fontset':'stix','font.size':8,'axes.linewidth':.8})
BLUE,OR,B2='#56B4E9','#D55E00','#0072B2'
M=pd.read_csv(join(D,'table_all_cohorts_metrics.csv')); PL=pd.read_csv(join(D,'table_main_pooled_results.csv')).set_index('analysis')
def save(f,n): f.savefig(join(O,n+'.png'),dpi=600,facecolor='w'); plt.close(f)
def bare(ax):
    for s in('top','right'): ax.spines[s].set_visible(False)
# ---- Fig 3A
rows=[]
for t in('Microarray','RNA-seq'):
    rows.append(('h',t+' cohorts'))
    for r in M[M.included&(M.type==t)].sort_values('auc').itertuples(): rows.append(('c',f"{r.cohort}{'†' if r.ffpe else ''} ({r.platform+', ' if t=='Microarray' else ''}T {r.tumour_n}, N {r.normal_n})",r.auc,r.lo,r.hi,''))
rows.append(('h','Random-effects pooled estimates'))
for k,l in(('Main: all eligible cohorts','All eligible cohorts'),('Eligible, microarray','Microarray'),('Eligible, RNA-seq','RNA-seq'),('Eligible, excluding FFPE','Without FFPE cohorts')):
    p=PL.loc[k]; rows.append(('p',f'{l} (k = {int(p.k)})',p.AUC,p.lo,p.hi,f'; I² = {p.I2:.0f}%'))
rows.append(('h','Sensitivity analysis: probe not detected'))
r=M[M.cohort=='GSE70947'].iloc[0]; rows.append(('x',f'GSE70947 ({r.platform}, T {r.tumour_n}, N {r.normal_n})',r.auc,r.lo,r.hi,''))
p=PL.loc['Main plus GSE70947 (disclosed sensitivity analysis)']; rows.append(('p','All eligible cohorts plus GSE70947 (k = 24)',p.AUC,p.lo,p.hi,f'; I² = {p.I2:.0f}%'))
f=plt.figure(figsize=(7.25,5.05)); ax=f.add_axes([.385,.075,.37,.915]); tr=ax.get_yaxis_transform()
for i,r in enumerate(rows):
    b='bold' if r[0] in 'hp' else 'normal'; ax.annotate(r[1],(0,i),xycoords=tr,xytext=(-6,0),textcoords='offset points',ha='right',va='center',weight=b)
    if r[0]=='h': continue
    c={'c':B2,'p':'k','x':'#777777'}[r[0]]; ax.plot([r[3],r[4]],[i,i],color=c,lw=1.1); ax.plot(r[2],i,'D' if r[0]=='p' else 'o',color=c,mfc='w' if r[0]=='x' else c,ms=4.2)
    ax.annotate(f'{r[2]:.3f} ({r[3]:.3f}–{r[4]:.3f}){r[5]}',(1,i),xycoords=tr,xytext=(6,0),textcoords='offset points',ha='left',va='center',weight=b)
ax.axvline(.5,color='#888',ls='--',lw=.8); ax.set_xlim(.45,1.01); ax.set_ylim(len(rows)-.3,-.7); ax.set_yticks([]); ax.set_xlabel('AUC (95% CI)',labelpad=1); bare(ax); ax.spines['left'].set_visible(False); save(f,'Fig3A')
# ---- boxes
rng=np.random.default_rng(1)
def box(ax,x,y,c,wd=.55,s=2.2):
    ax.boxplot([y],positions=[x],widths=wd,showfliers=False,patch_artist=True,boxprops=dict(facecolor=c,lw=.8,alpha=.75),medianprops=dict(color='k',lw=1.4),whiskerprops=dict(lw=.8),capprops=dict(lw=0),zorder=2)
    ax.scatter(x+rng.uniform(-.2,.2,len(y)),y,s=s,color='k',alpha=.35,lw=0,zorder=3)
# ---- Fig 4E
S=pd.read_csv(join(D,'sample_values_methylation.csv')); T=pd.read_csv(join(D,'table_methylation_locked_cutoff.csv')); T=T[T.marker=='cg02025583'].set_index('cohort')
f=plt.figure(figsize=(7.25,2.45)); a=None
g=[('TCGA-BRCA','TCGA-BRCA (training)'),('GSE66695','GSE66695'),('GSE69914','GSE69914'),('GSE101961 (healthy normal only)','GSE101961')]
x0=[.075,.315,.555,.86]; wd=[.2,.2,.265,.12]
for (k,l),x,q in zip(g,x0,wd):
    ax=f.add_axes([x,.17,q,.62],sharey=a); a=a or ax
    if k=='GSE69914':
        h,j=k+' (vs healthy normal)',k+' (vs adjacent normal)'; v=[S[(S.cohort==h)&(S.group=='Normal')],S[(S.cohort==j)&(S.group=='Normal')],S[(S.cohort==h)&(S.group=='Tumour')]]; n=['Healthy\nnormal','Adjacent\nnormal','Tumour']; c=[BLUE,BLUE,OR]
        t=f'Sensitivity {T.sens[h]*100:.1f}%\nSpecificity {T.spec[h]*100:.1f}% / {T.spec[j]*100:.1f}%'
    elif k.startswith('GSE101961'): v=[S[S.cohort==k]]; n=['Healthy\nnormal']; c=[BLUE]; t=f'\nSpecificity {T.spec[k]*100:.1f}%'
    else: v=[S[(S.cohort==k)&(S.group==z)] for z in('Normal','Tumour')]; n=['Normal','Tumour']; c=[BLUE,OR]; t=f'Sensitivity {T.sens[k]*100:.1f}%\nSpecificity {T.spec[k]*100:.1f}%'
    for i,(d,e) in enumerate(zip(v,c)): box(ax,i,d.cg02025583.dropna().values,e)
    ax.axhline(.39315,color='k',ls='--',lw=.8); ax.set_xlim(-.6,len(v)-.4); ax.set_xticks(range(len(v)),[f'{a_}' for a_ in n]); ax.set_ylim(0,1); bare(ax)
    ax.text(.5,1.03,t,transform=ax.transAxes,ha='center',va='bottom',fontsize=7.6,linespacing=1.1); ax.text(.5,1.24,l,transform=ax.transAxes,ha='center',va='bottom',weight='bold',fontsize=8.5)
    if x>.1: ax.tick_params(labelleft=False)
    else: ax.set_ylabel('cg02025583 β')
save(f,'Fig4E')
# ---- S1 Fig
V=pd.concat([pd.read_csv(join(D,'sample_values_8cohorts.csv')).rename(columns={'tmem220':'x'}),pd.read_csv(join(D,'sample_values_added_cohorts.csv'))]); V=V[np.isfinite(V.x)].groupby(['cohort','group','id'],as_index=False).x.mean()
o=[c for t in('Microarray','RNA-seq') for c in M[M.included&(M.type==t)].sort_values('auc').cohort]+['GSE70947']
f,A=plt.subplots(4,6,figsize=(7.25,8)); f.subplots_adjust(left=.065,right=.975,top=.955,bottom=.035,wspace=.42,hspace=.42)
for ax,c in zip(A.flat,o):
    r=M[M.cohort==c].iloc[0]
    for i,(z,q) in enumerate((('Normal',BLUE),('Tumour',OR))):
        y=V[(V.cohort==c)&(V.group==z)].x.values; assert len(y)==(r.normal_n if i==0 else r.tumour_n),(c,z,len(y)); box(ax,i,y,q,s=1.6)
    ax.set_xlim(-.6,1.6); ax.set_xticks([0,1],['Normal','Tumour']); ax.tick_params(labelsize=7,pad=1.5,length=2.5); bare(ax); ax.set_title(f"{c}{'†' if r.ffpe else ''}{'*' if c=='GSE70947' else ''}\n{r.platform}; AUC {r.auc:.3f}",fontsize=7.2,weight='bold',pad=3)
f.text(.004,.5,'TMEM220 (log2, platform scale)',rotation=90,va='center',ha='left',fontsize=8.5); save(f,'S1')
