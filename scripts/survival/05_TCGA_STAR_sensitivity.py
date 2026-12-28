# Sensitivity analysis: repeats the pooled survival models with the TCGA estimates from GDC STAR values.
# Usage: python 05_TCGA_STAR_sensitivity.py <tables folder of scripts/original> <results folder of scripts/survival>
import sys,csv,math
import numpy as np
from scipy.stats import norm
from scipy.optimize import minimize_scalar
T,R=sys.argv[1:3]
def rd(p): return list(csv.DictReader(open(p)))
def reml(b,s):
    b=np.array(b);v=np.array(s)**2
    def nll(t):
        w=1/(v+t);m=(w*b).sum()/w.sum();return .5*(np.log(v+t).sum()+np.log(w.sum())+(w*(b-m)**2).sum())
    t=minimize_scalar(nll,bounds=(0,2),method='bounded',options=dict(xatol=1e-9)).x
    if nll(0)<=nll(t): t=0
    w=1/(v+t);m=(w*b).sum()/w.sum();se=w.sum()**-.5
    return '%.2f (%.2f-%.2f) p=%.2g'%(math.exp(m),math.exp(m-1.96*se),math.exp(m+1.96*se),2*norm.sf(abs(m/se)))
S={}
for r in rd(T+'/16b_prognostic_per_cohort_HR.csv'):
    if r['cohort']=='TCGA': S[r['endpoint'],[v for v in r.values()][3]]=[float(x) for x in list(r.values())[7:9]]
A={(r['endpoint'],r['marker'][:3]):(float(r['logHR']),float(r['se'])) for r in rd(T+'/17a_TMEM220_multivariable_Cox_per_cohort.csv') if r['cohort']=='TCGA' and r['PAM50_in_model']=='FALSE' and r['population']=='All'}
def out(lab,rows,new):
    f=lambda sw:[(new if sw and r['cohort']=='TCGA' else (float(r['b']),float(r['se']))) for r in rows]
    print(lab,'k',len(rows),'| Xena',reml(*zip(*f(0))),'| STAR',reml(*zip(*f(1))),'| TCGA STAR %.2f'%math.exp(new[0]))
K={'per SD':'Per SD, univariable','lowest quartile':'Lowest quartile vs rest, univariable','median high vs low':'High vs low (median), univariable','per SD, proliferation-adjusted':'Per SD, proliferation-adjusted'}
e=rd(R+'/B_endpoint_percohort.csv');o=rd(R+'/B_OS_percohort.csv')
for k,v in K.items():
    out('Relapse '+k,[r for r in e if r['set']==k],S['Relapse',v])
    q=[r for r in o if r['set']==k]
    if q: out('OS '+k,q,S['OS',v])
for ep in('Relapse','OS'):
    for x,m in(('z','Per'),('low','Low')): out('Adjusted %s %s'%(ep,x),rd(R+'/C_full_percohort_%s_%s.csv'%(ep,x)),A[ep,m])
