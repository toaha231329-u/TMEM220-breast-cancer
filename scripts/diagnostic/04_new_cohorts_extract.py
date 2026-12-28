# 04_new_cohorts_extract.py  Reads TMEM220 per sample from the candidate GEO cohorts.
# Usage: python3 04_new_cohorts_extract.py <geo_dir> <out_csv>
# pct = percentile of TMEM220 among all probes/genes of the same sample. No tumour/normal comparison is made here.
import gzip,csv,re,sys,tarfile,os,numpy as np,pandas as pd
geo,out=sys.argv[1:3]
def meta(g):
    m={}
    for l in gzip.open(f'{geo}/{g}/{g}_series_matrix.txt.gz','rt',errors='replace'):
        if l.startswith('!series_matrix_table_begin'): break
        if l.startswith('!Sample_'):
            p=next(csv.reader([l.rstrip('\n')],delimiter='\t')); m.setdefault(p[0][8:],[]).append(p[1:])
    t=[' | '.join(x) for x in zip(*(m['title']+m['source_name_ch1']+m.get('characteristics_ch1',[])))]
    return pd.DataFrame(dict(gsm=m['geo_accession'][0],title=m['title'][0],txt=t)).set_index('gsm',drop=False)
def matrix(g):
    with gzip.open(f'{geo}/{g}/{g}_series_matrix.txt.gz','rt',errors='replace') as h:
        for l in h:
            if l.startswith('!series_matrix_table_begin'): break
        d=pd.read_csv(h,sep='\t',index_col=0,comment='!',low_memory=False,na_values=['null'])
    d.index=d.index.astype(str); return d.astype('float32')
R=[]
def add(g,plat,m,tum,nor,x,pct,ident,excl=None):
    d=m.copy(); d['group']=np.where(d.txt.str.contains(tum,regex=True),'Tumour',np.where(d.txt.str.contains(nor,regex=True),'Normal',''))
    if excl: d.loc[d.txt.str.contains(excl,regex=True),'group']=''
    d['x']=x; d['pct']=pct; d['id']=[ident(t) for t in d.title]; d['cohort']=g; d['platform']=plat
    d=d[(d.group!='')&d.x.notna()]; print(g,plat,d.group.value_counts().to_dict(),'unique',d.drop_duplicates(['group','id']).group.value_counts().to_dict(),'median pct in normals',round(d[d.group=='Normal'].pct.median(),1),flush=True)
    R.append(d[['cohort','platform','gsm','id','group','x','pct']])
def arr(g,plat,probe,tum,nor,ident=lambda t:t,excl=None):
    m=meta(g); d=matrix(g)[m.index]; v=d.loc[probe]; add(g,plat,m,tum,nor,v,100*(d.lt(v,axis=1)).mean(),ident,excl)
arr('GSE70905','GPL4133','10433','tissue: tumor','tissue: normal|tissue: reduction')
arr('GSE93601','GPL22920','TC1701033','tissue: breast tumor$|tissue: breast tumor \\|','adjacent normal',lambda t:t.split(' ')[0])
arr('GSE76250','GPL17586','TC17001137.hg.1','breast_TNBC','breast_normal')
arr('GSE86374','GPL6244','8012830','frozen tumor','frozen normal')
arr('GSE134359','GPL17586','TC17001137.hg.1','breast cancer tumor','adjacent normal')
arr('GSE37751','GPL6244','8012830','tissue type: Tumor','tissue type: Non-tumor',excl='neoadjuvant therapy: Yes')
arr('GSE162228','GPL570','229693_at',r'^(?!.*(?:normal[ -]|_\d+N )).*Breast cancer_',r'normal[ -]|_\d+N ',lambda t:re.sub(r'(cancer|camcer)2?( \[.*)?$','cancer',t))
arr('GSE103512','GPL13158','229693_PM_at','cancer type: BC.*normal: no','cancer type: BC.*normal: yes')
arr('GSE10810','GPL570','229693_at',r': T( |$)',r': S( |$)')
arr('GSE24124','GPL887','6899','tumor part_IDC','nontumor part')
# GSE53752 shares 61 of 76 patients' sample numbers with GSE24124 (same hospital); read only so its result can be disclosed
arr('GSE53752','GPL7264','A_23_P4069','tissue type: breast tumor','normal breast')
# RNA-seq: counts -> DESeq-type size factors, log2(normalised count + 1); TPM/FPKM -> log2(x + 1)
def rna(g,m,d,row,tum,nor,ident,counts):
    d=d.astype(float)
    if counts:
        k=d[(d>0).mean(axis=1)>=.9]; k=k[k.mean(axis=1)>10]; l=np.log(k.where(k>0)); d=d/np.exp(l.sub(l.mean(axis=1),axis=0).median())
    v=d.loc[row]; add(g,'RNA-seq',m.loc[d.columns],tum,nor,np.log2(v+1),100*d.lt(v,axis=1).mean(),ident)
def tar(g,pat,read):
    o={}
    with tarfile.open(f'{geo}/{g}/{g}_RAW.tar') as t:
        for x in t:
            if re.search(pat,x.name): z=read(gzip.GzipFile(fileobj=t.extractfile(x))); o[re.match(r'GSM\d+',os.path.basename(x.name)).group(0)]=z[~z.index.duplicated()]
    d=pd.DataFrame(o); return d[~d.index.astype(str).str.match('N_|__')]
def col(i,sep='\t',header=None): return lambda f: pd.read_csv(f,sep=sep,index_col=0,header=header,low_memory=False).iloc[:,i]
t=lambda x:x
d=pd.read_csv(f'{geo}/GSE113184/GSE113184_expression_tpm.txt.gz',sep='\t',index_col=0); m=meta('GSE113184').set_index('title',drop=False)
rna('GSE113184',m,d[~d.index.duplicated()],'TMEM220','Primary Tumor','Adjacent Normal',t,False)
d=pd.read_csv(f'{geo}/GSE225846/GSE225846_RawCountFile_rsemgenes.txt.gz',sep='\t',index_col=0); m=meta('GSE225846'); m.index=[re.sub('^S_','',x) for x in m.title]
rna('GSE225846',m,d,'ENSG00000187824.8_TMEM220','type: tumor','type: normal',t,True)
# Columns SL01..SL86 follow the GEO sample order (checked: FABP4/PLIN1 high in 42 of 43 normal columns, MMP11 high in 41 of 43 tumour columns)
d=pd.read_csv(f'{geo}/GSE233242/GSE233242_Processed_file_tpm.csv.gz',index_col=0).iloc[:,2:]; m=meta('GSE233242'); m.index=[f'SL{i+1:02d}' for i in range(len(m))]
rna('GSE233242',m,d,'ENSG00000187824','Human tumor','Human normal',t,False)
d=pd.read_csv(f'{geo}/GSE183947/GSE183947_fpkm.csv.gz',index_col=0); d=d[~d.index.duplicated()]
rna('GSE183947',pd.DataFrame(dict(title=d.columns,txt=d.columns,gsm=d.columns),index=d.columns),d,'TMEM220',r'^CA\.',r'^CAP\.',t,False)
rna('GSE343732',meta('GSE343732'),tar('GSE343732','ReadsPerGene',col(2)),'TMEM220','Breast tumor tissue','non-tumoral',t,True)
rna('GSE58135',meta('GSE58135'),tar('GSE58135','gene.fpkm',lambda z:pd.read_csv(z,sep='\t',index_col=0,low_memory=False)['FPKM']),'ENSG00000187824.3','^(?!.*(?:Uninvolved|Reduction)).*Primary Tumor','Uninvolved|Reduction',t,False)
rna('GSE103001',meta('GSE103001'),tar('GSE103001','txt',col(0)),'ENSG00000187824','primary invasive','tissue nature: normal',t,True)
rna('GSE227679',meta('GSE227679'),tar('GSE227679','csv',col(0,',',0)),'ENSG00000187824.8','genotype: tumor','genotype: normal',t,True)
rna('GSE306117',meta('GSE306117'),tar('GSE306117','txt',col(0)),'ENSG00000187824','tissue: Breast Tumor','Control Breast|Surrounding|Contralateral',lambda x:x.split('-')[0],True)
pd.concat(R).to_csv(out,index=False)
