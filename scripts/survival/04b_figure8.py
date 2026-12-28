"""Fig 8: endpoint-stratified forest plots. Usage: python 04b_figure8.py RESULTS_DIR OUT_PREFIX"""
import sys,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from os.path import join
D,O=sys.argv[1:3]; plt.rcParams.update({'font.family':['Liberation Sans','DejaVu Sans'],'font.size':7.5,'pdf.fonttype':42})
BL,INK='#2a78d6','#1f1f1d'; rd=lambda f: pd.read_csv(join(D,f))
E,EP,S,SP,G=[rd(f) for f in('B_endpoint_percohort.csv','B_endpoint_pooled.csv','B_OS_percohort.csv','B_OS_pooled.csv','D_subgroups_pooled.csv')]
pf=lambda p:'P < 0.001' if p<.001 else f'P = {p:.3f}'
def coh(r): return dict(lab=f'{r.cohort} ({r.n:,}; {r.events})',v=(np.exp(r.b),np.exp(r.b-1.96*r.se),np.exp(r.b+1.96*r.se),r.p))
def pool(q): return dict(lab=f'Pooled, I² = {q.I2:.0f}%',v=(q.HR,q.lo,q.hi,q.p),pool=1)
nm=dict(RFS='Relapse-free survival',DFS='Disease-free survival',DMFS='Distant metastasis-free survival',PFI='Progression-free interval')
def endpoints(s):
    out=[]
    for e,l in nm.items():
        a=E[(E.set==s)&(E.endpoint==e)].sort_values('n',ascending=False); out.append(dict(lab=l,head=1)); out+=[coh(r) for r in a.itertuples()]
        if len(a)>1: out.append(pool(EP[(EP.analysis==s)&(EP.endpoint==e)].iloc[0]))
    return out
def forest(fig,rows,x0,x1,y0,y1,lim,ticks,title,letter,xl,labx=None,W=7.5):
    ax=fig.add_axes([x0/W,y0/H,(x1-x0)/W,(y1-y0)/H]); n=len(rows); ax.set_xscale('log'); ax.set_xlim(lim); ax.set_ylim(n+.0,-.8+.2)
    ax.axvline(1,color='#6b6a65',ls='--',lw=.7)
    tr=ax.get_yaxis_transform()
    for i,r in enumerate(rows):
        bold='bold' if r.get('pool') or r.get('head') else 'normal'
        if labx is not None: ax.annotate(r['lab'],(0,i),xycoords=tr,xytext=(-5,0),textcoords='offset points',ha='right',va='center',weight=bold)
        if r.get('head'): continue
        h,l,u,p=r['v']; k=INK if r.get('pool') else BL
        ax.plot([max(l,lim[0]),min(u,lim[1])],[i,i],color=k,lw=1.8 if r.get('pool') else 1.1,solid_capstyle='butt'); ax.plot(h,i,'D' if r.get('pool') else 's',color=k,ms=4.6 if r.get('pool') else 3.8,mew=0)
        ax.annotate(f'{h:.2f} ({l:.2f}–{u:.2f})  {pf(p)}',(1,i),xycoords=tr,xytext=(5,0),textcoords='offset points',ha='left',va='center',weight=bold,fontsize=7.2)
    ax.set_xticks(ticks); ax.set_xticklabels([f'{t:g}' for t in ticks]); ax.minorticks_off(); ax.set_yticks([])
    for s in('top','left','right'): ax.spines[s].set_visible(False)
    ax.set_xlabel(xl,labelpad=2); lx=x0 if labx is None else labx
    fig.text(lx/W,(y1+.06)/H,letter,weight='bold',fontsize=10,va='bottom'); fig.text((lx+.17)/W,(y1+.06)/H,title,weight='bold',fontsize=8.5,va='bottom')
H=7.0; fig=plt.figure(figsize=(7.5,H)); q=lambda s:EP[EP.analysis==s].Qp.iloc[0]
xl=lambda s:f'HR (95% CI)\nDifference between endpoints: P = {q(s):.2f}'
forest(fig,endpoints('per SD'),1.95,3.05,3.55,6.72,(.35,1.6),[.5,1],'Relapse endpoints, HR per 1 SD higher TMEM220','A',xl('per SD'),labx=.05)
forest(fig,endpoints('lowest quartile'),4.78,5.92,3.55,6.72,(.45,4.2),[.5,1,2,4],'Lowest quartile versus rest','B',xl('lowest quartile'))
o=[coh(r) for r in S[S.set=='lowest quartile'].sort_values('n',ascending=False).itertuples()]+[pool(SP[SP.analysis=='lowest quartile'].iloc[0])]
forest(fig,o,1.35,2.3,.42,2.68,(.45,4.2),[.5,1,2,4],'Overall survival, lowest quartile versus rest','C','HR (95% CI)',labx=.05)
g=[]
for e,l in(('Relapse','Relapse (any endpoint)'),('OS','Overall survival')):
    g.append(dict(lab=l,head=1))
    for k in('Grade 2','Grade 3','ER+/HER2-','HER2+','TNBC'):
        r=G[(G.endpoint==e)&(G.analysis=='lowest quartile')&(G.group==k)].iloc[0]; g.append(dict(lab=f"{k.replace('2-','2−')} (k = {r.k}; {r.n:,}; {r.events})",v=(r.HR,r.lo,r.hi,r.p)))
forest(fig,g,5.25,6.0,.42,2.68,(.45,4.2),[.5,1,2,4],'Grade and subtype, lowest quartile versus rest','D','HR (95% CI)',labx=3.72)
for x in('png','pdf'): fig.savefig(f'{O}.{x}',dpi=600,facecolor='w')
