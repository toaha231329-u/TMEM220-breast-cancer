## Build one tidy patient-level table (all cohorts). Input: files written by 00_extract.py
suppressMessages({library(data.table);library(survival)})
TD <- Sys.getenv("TIDY","tidy"); num <- function(x) suppressWarnings(as.numeric(x))
rd <- function(f) fread(file.path(TD,f),na.strings=c("NA","","?"),colClasses="character")
z <- function(x) as.numeric(scale(x)); lg <- function(x) if (max(x,na.rm=TRUE)>50) log2(pmax(x,1)) else x
PG <- c("MKI67","TOP2A","CCNB1","BIRC5","AURKA")
prol <- function(d){ # highest-mean probe per gene, mean of z-scores
  s <- sapply(PG,function(g){p <- grep(paste0("^",g,"__"),names(d),value=TRUE); m <- sapply(d[,..p],num); m <- apply(m,2,lg); z(m[,which.max(colMeans(m,na.rm=TRUE))])}); rowMeans(s)}
tm <- function(d) lg(num(d[["TMEM220__229693_at"]]))
mk <- function(cohort,id,...) data.table(cohort=cohort,id=id,...)
L <- list()
d <- rd("GSE42568.csv")[source=="Breast tissue, cancer"]
L$GSE42568 <- mk("GSE42568",d$gsm,expr=tm(d),prolif=prol(d),rel_t=num(d$relapse_free_survival_time_days)/365.25,rel_e=num(d$relapse_free_survival_event),os_t=num(d$overall_survival_time_days)/365.25,os_e=num(d$overall_survival_event),age=num(d$age),size=num(d$size),node=num(d$lymph_node_status),grade=num(d$grade),er=num(d$er_status))
d <- rd("GSE20711.csv")[source=="Breast tumor"]
L$GSE20711 <- mk("GSE20711",d$gsm,expr=tm(d),prolif=prol(d),rel_t=num(gsub("[^0-9.]","",d$t_rfs)),rel_e=num(d$e_rfs),os_t=num(gsub("[^0-9.]","",d$t_os)),os_e=num(d$e_os),age=num(d$age_bin),size=num(d$size_bin),node=num(d$node),grade=num(d$grade),er=num(d$er_status),her2=num(d$her2_status))
d <- rd("GSE9195.csv")
L$GSE9195 <- mk("GSE9195",d$gsm,expr=tm(d),prolif=prol(d),rel_t=num(d$t_rfs)/365.25,rel_e=num(d$e_rfs),dm_t=num(d$t_dmfs)/365.25,dm_e=num(d$e_dmfs),age=num(d$age),size=num(d$size),node=num(d$node),grade=num(d$grade),er=num(d$er))
mrg <- function(a,b,ka=a$title,kb=b$title){ key <- function(x) sub(" *\\(HG.*","",sub("^[AB] ","",x)); i <- match(key(ka),key(kb)); cat("  B/A arrays matched:",sum(!is.na(i)),"/",length(i),"\n")
  p <- grep("__",names(b),value=TRUE); p <- setdiff(p,names(a)); cbind(a,b[i,..p])}
d <- mrg(rd("GSE1456_97.csv"),rd("GSE1456_96.csv"))
L$GSE1456 <- mk("GSE1456",d$gsm,expr=tm(d),prolif=prol(d),rel_t=num(d$surv_relapse),rel_e=num(d$relapse),os_t=num(d$surv_death),os_e=num(d$death),grade=num(d$elston))
dm <- fread(file.path(TD,"GSE6532_demo.tsv"),na.strings=c("NA",""))
a <- rd("GSE6532_570.csv"); b <- mrg(rd("GSE6532_97.csv"),rd("GSE6532_96.csv"))
f6 <- function(d,pl) {c <- dm[match(d$samplename,samplename)]; stopifnot(!anyNA(c$samplename)); mk("GSE6532",d$gsm,sample=d$samplename,sub=c$series,plat=pl,expr=tm(d),prolif=prol(d),rel_t=c$t.rfs/365.25,rel_e=c$e.rfs,dm_t=c$t.dmfs/365.25,dm_e=c$e.dmfs,age=c$age,size=c$size,node=c$node,grade=c$grade,er=c$er)}
A <- f6(a,"GPL570"); B <- f6(b,"GPL97"); L$GSE6532 <- rbind(A,B)
d <- rd("GSE21653.csv")
L$GSE21653 <- mk("GSE21653",d$gsm,expr=tm(d),prolif=prol(d),rel_t=num(d$dfs_time_months)/12,rel_e=num(d$dfs_evt),age=num(d$age_at_diagnosis),size=num(sub("pT","",d$pt)),node=num(d$pn),grade=num(d$sbr_grade),er=num(d$er_ihc),pr=num(d$pr_ihc),her2=num(d$erbb2))
d <- rd("GSE4922_97.csv"); d <- mrg(d,rd("GSE4922_96.csv")); d <- d[!is.na(index_id)]
ev <- grep("^dfs_event",names(d),value=TRUE)
L$GSE4922 <- mk("GSE4922",d$gsm,sample=d$index_id,expr=tm(d),prolif=prol(d),rel_t=num(d$dfs_time_yrs),rel_e=num(d[[ev]]),age=num(d$age_at_diagnosis),size=num(d$tumor_size_mm),node=c("LN-"=0,"LN+"=1)[d$lymph_node_status],grade=num(d$elston_ngs_histologic_grade),er=c("ER-"=0,"ER+"=1)[d$er_status])
d <- rd("GSE20685.csv")
fu <- num(d$follow_up_duration_years); tmx <- num(d$time_to_metastasis_years); me <- num(d$event_metastasis)
L$GSE20685 <- mk("GSE20685",d$gsm,expr=tm(d),prolif=prol(d),rel_t=ifelse(me==1&!is.na(tmx),tmx,fu),rel_e=me,os_t=fu,os_e=num(d$event_death),age=num(d$age_at_diagnosis),size=num(d$t_stage),node=num(d$n_stage),subtype=d$subtype)
d <- rd("GSE58812.csv")
L$GSE58812 <- mk("GSE58812",d$gsm,expr=tm(d),prolif=prol(d),rel_t=num(d$mfs_days)/365.25,rel_e=num(d$meta),os_t=num(d$os_days)/365.25,os_e=num(d$death),age=num(d$age_at_diag),er=0,pr=0,her2=0)
d <- rd("GSE16446.csv")
L$GSE16446 <- mk("GSE16446",d$gsm,expr=tm(d),prolif=prol(d),rel_t=num(d$dmfs_time)/365.25,rel_e=num(d$dmfs_event),os_t=num(d$os_time)/365.25,os_e=num(d$os_event),age=num(d$agebin),size=num(sub("T","",d$t)),node=num(sub("N","",d$n)),grade=num(d$grade),er=num(d$esr1bimod),her2=num(d$her2fishbin),her2x=num(d$erbb2bimod))
## TCGA
e <- fread(file.path(TD,"tcga_expr.tsv")); m <- as.matrix(e[,-1]); rownames(m) <- e[[1]]
s <- fread(file.path(TD,"../geo/BRCA_survival.txt")); c <- fread(file.path(TD,"../geo/BRCA_clinicalMatrix"),na.strings=c("NA","","[Not Available]","[Not Evaluated]"))
id <- grep("-01$",colnames(m),value=TRUE); c <- c[match(id,sampleID)]; s <- s[match(id,sample)]
ps <- fread(file.path(TD,"prolif_sets.csv")); sc <- function(M) rowMeans(sapply(unique(ps$gs_name),function(g){k <- intersect(rownames(M),ps[gs_name==g,gene_symbol]); x <- M[k,]; x <- x[apply(x,1,sd)>0,]; rowMeans(scale(t(x)))}))
pn <- function(x) c(Negative=0,Positive=1)[x]
her <- fifelse(!is.na(pn(c$lab_procedure_her2_neu_in_situ_hybrid_outcome_type)),pn(c$lab_procedure_her2_neu_in_situ_hybrid_outcome_type),pn(c$lab_proc_her2_neu_immunohistochemistry_receptor_status))
st <- c$pathologic_stage; stg <- fcase(grepl("^Stage IV",st),4,grepl("^Stage III",st),3,grepl("^Stage II",st),2,grepl("^Stage I",st),1)
tc <- mk("TCGA",id,expr=m["TMEM220",id],prolif=sc(m[,id]),rel_t=s$PFI.time/365.25,rel_e=s$PFI,os_t=s$OS.time/365.25,os_e=s$OS,age=c$age_at_initial_pathologic_diagnosis,stage=stg,node=num(substr(c$pathologic_N,2,2)),er=pn(c$breast_carcinoma_estrogen_receptor_status),pr=pn(c$breast_carcinoma_progesterone_receptor_status),her2=her,gender=c$gender)
L$TCGA <- tc[is.na(gender)|gender!="MALE"][,gender:=NULL]
## SCAN-B
e <- fread(file.path(TD,"scanb_expr.csv"),header=TRUE); m <- as.matrix(e[,-1]); rownames(m) <- e[[1]]
c <- rd("SCANB_clin.csv")[!grepl("repl",id)]; m <- m[,c$id]
L$SCANB <- mk("SCAN-B",c$id,expr=m["TMEM220",],prolif=sc(m),os_t=num(c$overall_survival_days)/365.25,os_e=num(c$overall_survival_event),age=num(c$age_at_diagnosis),size=num(c$tumor_size),node=c(NodeNegative=0,NodePositive=1)[c$lymph_node_status],grade=num(sub("G","",c$nhg)),er=num(c$er_status),pr=num(c$pgr_status),her2=num(c$her2_status),endo=num(c$endocrine_treated),chemo=num(c$chemo_treated))
D <- rbindlist(L,fill=TRUE,use.names=TRUE)
saveRDS(D,"out/raw.rds")
print(D[,.(N=.N,rel=sum(!is.na(rel_t)&!is.na(rel_e)),rel_pos=sum(rel_t>0&!is.na(rel_e),na.rm=TRUE),ev=sum(rel_e[rel_t>0],na.rm=TRUE),os=sum(os_t>0&!is.na(os_e),na.rm=TRUE),osev=sum(os_e[os_t>0],na.rm=TRUE),min=round(min(expr),2),max=round(max(expr),2),mxt=round(max(rel_t,os_t,na.rm=TRUE),1)),by=cohort])
print(D[cohort=="GSE6532"&rel_t>0&!is.na(rel_e),.(.N,sum(rel_e)),by=.(sub,plat)])
