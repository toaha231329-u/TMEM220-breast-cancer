import gzip,csv,re,io
W='geo/'; O='tidy/'
G=['TMEM220','MKI67','TOP2A','CCNB1','BIRC5','AURKA']
ann={}
for p in ('GPL570','GPL96','GPL97'):
    m={}
    for l in gzip.open(f'ann/{p}.annot.gz','rt',errors='replace'):
        c=l.split('\t')
        if len(c)>2 and c[2] in G: m[c[0]]=c[2]
    ann[p]=m
files={'GSE42568':('GPL570',''),'GSE20711':('GPL570',''),'GSE9195':('GPL570',''),'GSE21653':('GPL570',''),'GSE20685':('GPL570',''),'GSE58812':('GPL570',''),'GSE16446':('GPL570',''),
 'GSE6532_570':('GPL570','GSE6532-GPL570'),'GSE6532_97':('GPL97','GSE6532-GPL97'),'GSE6532_96':('GPL96','GSE6532-GPL96'),'GSE4922_97':('GPL97','GSE4922-GPL97'),'GSE4922_96':('GPL96','GSE4922-GPL96'),'GSE1456_97':('GPL97','GSE1456-GPL97'),'GSE1456_96':('GPL96','GSE1456-GPL96')}
for k,(p,f) in files.items():
    rows=[];title=acc=None;ex={};tab=False;ids=None
    for l in gzip.open(W+(f or k)+'_series_matrix.txt.gz','rt',errors='replace'):
        if not tab:
            v=[x.strip('"\n') for x in l.split('\t')[1:]]
            if l.startswith('!Sample_title'): title=v
            elif l.startswith('!Sample_geo_acc'): acc=v
            elif l.startswith('!Sample_source_name'): src=v
            elif l.startswith('!Sample_characteristics'): rows.append(v)
            elif l.startswith('!series_matrix_table_begin'): tab=True
        else:
            q=l[:40].split('\t')[0].strip('"')
            if q=='ID_REF': ids=[x.strip('"\n') for x in l.split('\t')[1:]]
            elif q in ann[p] or q=='229693_at': ex[q]=[x.strip('"\n') for x in l.split('\t')[1:]]
    assert ids==acc
    recs=[]
    for i,a in enumerate(acc):
        r={'gsm':a,'title':title[i],'source':src[i]}
        for q in rows:
            if ':' in q[i]:
                kk,vv=q[i].rsplit(':',1); r[re.sub(r'\W+','_',kk.strip().lower()).strip('_')[:60]]=vv.strip()
        for q in ex: r[ann[p].get(q,'TMEM220')+'__'+q]=ex[q][i]
        recs.append(r)
    h=[]; [h.append(c) for r in recs for c in r if c not in h]
    with open(O+k+'.csv','w',newline='') as fo:
        w=csv.DictWriter(fo,h); w.writeheader(); w.writerows(recs)
    print(k,len(recs),sorted(c for c in h if '__' in c))
t=gzip.open(W+'GSE6532_LUMINAL_demo.txt.gz','rt').read().replace('\r','\n').strip()
open(O+'GSE6532_demo.tsv','w').write(t+'\n')
# scanb
import itertools
recs=[]
for f in ('GPL11154','GPL18573'):
    rows=[]
    for l in gzip.open(W+f'GSE96058-{f}_series_matrix.txt.gz','rt',errors='replace'):
        v=[x.strip('"\n') for x in l.split('\t')[1:]]
        if l.startswith('!Sample_title'): t=v
        elif l.startswith('!Sample_characteristics'): rows.append(v)
        elif l.startswith('!series_matrix_table_begin'): break
    for i,a in enumerate(t):
        r={'id':a}
        for q in rows:
            kk,vv=q[i].split(':',1); r[re.sub(r'\W+','_',kk.strip().lower())]=vv.strip()
        recs.append(r)
with open(O+'SCANB_clin.csv','w',newline='') as fo:
    w=csv.DictWriter(fo,list(recs[0])); w.writeheader(); w.writerows(recs)
print('scanb',len(recs),sum('repl' in r['id'] for r in recs), [r['id'] for r in recs if 'repl' in r['id']][:2])
