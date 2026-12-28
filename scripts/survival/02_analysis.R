## Endpoint-stratified prognosis, Grade 2 / subtype, incremental value
suppressMessages({library(data.table);library(survival);library(metafor)}); set.seed(220)
O <- Sys.getenv("OUT","out"); D <- readRDS(file.path(O,"raw.rds"))
D[cohort=="GSE20685",m1:=rel_e==1&rel_t<=0]           # 8 patients metastatic at diagnosis
k <- sub("^X","",D[cohort=="GSE4922"&rel_t>0&!is.na(rel_e),sample]); D[,dup:=cohort=="GSE6532"&sub(".*_","",sample)%in%k&sub%in%c("KIU","KIT")]
EP <- c(GSE42568="RFS",GSE20711="RFS",GSE9195="RFS",GSE1456="RFS",GSE6532="RFS",GSE21653="DFS",GSE4922="DFS",GSE20685="DMFS",GSE58812="DMFS",GSE16446="DMFS",TCGA="PFI")
## GSE6532 was assembled from hospital series normalised separately (TMEM220 mean 3.9 in OXFT vs 6.5-7.0 in the others),
## so expression is standardised and cut WITHIN series, and Cox models are stratified by series.
D[,batch:=ifelse(is.na(sub),cohort,paste(cohort,sub))]
prep <- function(d,t,e,byv="batch"){ d <- copy(d); d[,`:=`(time=get(t),ev=get(e))]; d <- d[!is.na(time)&time>0&!is.na(ev)&!is.na(expr)]; if(byv=="batch") d <- d[,if(.N>=20) .SD,by=batch]  # 4 unmatched Uppsala patients (series of 2) cannot be standardised
  d[,`:=`(z=as.numeric(scale(expr)),pz=as.numeric(scale(prolif)),low=as.integer(expr<=quantile(expr,.25)),high=as.integer(expr>median(expr)),neg=as.integer(node>0)),by=byv]
  d[,gf:=factor(grade)]; d[]}
base <- D[is.na(sub)|sub!="GUYT"]
MS  <- prep(copy(base)[cohort=="GSE20685",rel_t:=os_t],"rel_t","rel_e","cohort")  # mixed definition, for comparison only (series mixed, 132 patients twice)
MS[,orig:=TRUE]; P   <- prep(base[dup==FALSE],"rel_t","rel_e")                             # primary: each patient once
OS  <- prep(D[cohort%in%c("GSE42568","GSE20711","GSE1456","GSE20685","GSE58812","GSE16446","TCGA","SCAN-B")],"os_t","os_e")
fit <- function(d,x,adj=NULL,minev=10,minn=30){ ns <- !is.null(d$orig); v <- c(x,adj); d <- d[complete.cases(d[,..v])]; setattr(d,"nostrata",ns); if(nrow(d)<minn||sum(d$ev)<minev||uniqueN(d[[x]])<2) return(NULL)
  adj <- adj[vapply(adj,function(a) uniqueN(d[[a]])>1,TRUE)]; m <- coxph(reformulate(c(x,adj,if(uniqueN(d$batch)>1&&!isTRUE(attr(d,"nostrata")))"strata(batch)"),"Surv(time,ev)"),d); s <- summary(m)$coef[1,]
  data.table(cohort=d$cohort[1],n=nrow(d),events=sum(d$ev),b=s[["coef"]],se=s[["se(coef)"]],p=s[["Pr(>|z|)"]],zph=tryCatch(cox.zph(m)$table[1,"p"],error=function(e)NA_real_),adj=paste(adj,collapse="+"))}
percoh <- function(d,x,adj=NULL,...) rbindlist(lapply(split(d,by="cohort"),fit,x=x,adj=adj,...))
pool <- function(r,lab=""){ if(is.null(r)||!nrow(r)) return(NULL); if(nrow(r)==1) return(data.table(analysis=lab,k=1,n=r$n,events=r$events,HR=exp(r$b),lo=exp(r$b-1.96*r$se),hi=exp(r$b+1.96*r$se),p=r$p,I2=NA_real_,b=r$b,se=r$se,hk_lo=NA_real_,hk_hi=NA_real_,hk_p=NA_real_))
  m <- rma(b,sei=se,data=r,method="REML"); h <- rma(b,sei=se,data=r,method="REML",test="knha")
  data.table(analysis=lab,k=nrow(r),n=sum(r$n),events=sum(r$events),HR=exp(m$b[1]),lo=exp(m$ci.lb),hi=exp(m$ci.ub),p=m$pval,I2=m$I2,b=m$b[1],se=m$se,hk_lo=exp(h$ci.lb),hk_hi=exp(h$ci.ub),hk_p=h$pval)}
qb <- function(s) {w <- 1/s$se^2; q <- sum(w*(s$b-sum(w*s$b)/sum(w))^2); c(Q=q,df=nrow(s)-1,p=pchisq(q,nrow(s)-1,lower.tail=FALSE))}
show <- function(x) print(x[,lapply(.SD,function(v) if(is.numeric(v)) signif(v,3) else v),.SDcols=setdiff(names(x),c("b","se"))])
X <- c("per SD"="z","lowest quartile"="low","median high vs low"="high")
cat("dup patients",D[dup==TRUE&rel_t>0&!is.na(rel_e),.N],"events",D[dup==TRUE&rel_t>0&!is.na(rel_e),sum(rel_e)],"\n")
cat("\n## A. mixed definition\n")
a <- rbindlist(lapply(names(X),function(n) rbind(pool(percoh(MS,X[n]),paste("Relapse",n)),pool(percoh(OS,X[n]),paste("OS",n)))))
noB <- c("GSE1456","GSE4922","GSE6532")
a <- rbind(a,pool(percoh(MS[!cohort%in%noB],"z","pz"),"Relapse prolif-adj (8 cohorts)"),pool(percoh(OS[cohort!="GSE1456"],"z","pz"),"OS prolif-adj (7)")); show(a); fwrite(a,file.path(O,"A_reproduction.csv"))
cat("\n## B. endpoint-stratified\n")
strat <- function(d,x,adj=NULL,lab,ep=EP){ r <- percoh(d,x,adj); r[,endpoint:=ep[cohort]]; s <- rbindlist(lapply(c("RFS","DFS","DMFS","PFI"),function(e) {o <- pool(r[endpoint==e],lab); if(!is.null(o)) o[,endpoint:=e]; o})); al <- pool(r,lab)[,endpoint:="All (for reference)"]; q <- qb(s); list(r=r[,set:=lab],s=rbind(s,al)[,`:=`(Qb=q[1],Qdf=q[2],Qp=q[3])])}
B <- list(); for(n in names(X)){B[[n]] <- strat(P,X[n],NULL,n)}
B$prolif <- strat(P,"z","pz","per SD, proliferation-adjusted"); B$prolifQ <- strat(P,"low","pz","lowest quartile, proliferation-adjusted")
B$ms <- strat(MS,"z",NULL,"per SD, mixed definition"); B$msQ <- strat(MS,"low",NULL,"lowest quartile, mixed definition")
alt <- prep(base[!(cohort=="GSE4922"&sub("^X","",sample)%in%sub(".*_","",D[dup==TRUE,sample]))][cohort!="GSE20685"|!(m1%in%TRUE)],"rel_t","rel_e"); B$alt <- strat(alt,"z",NULL,"per SD, duplicates kept in GSE6532 instead")
gu <- D[dup==FALSE]; gu[sub%in%"GUYT",cohort:="GSE6532-GPL570"]; B$altQ <- strat(alt,"low",NULL,"lowest quartile, duplicates kept in GSE6532 instead"); B$guytQ <- strat(prep(gu,"rel_t","rel_e"),"low",NULL,"lowest quartile, adding GSE6532 GPL570 arm",c(EP,"GSE6532-GPL570"="RFS")); B$guyt <- strat(prep(gu,"rel_t","rel_e"),"z",NULL,"per SD, adding GSE6532 GPL570 arm",c(EP,"GSE6532-GPL570"="RFS"))
S <- rbindlist(lapply(B,`[[`,"s")); R <- rbindlist(lapply(B,`[[`,"r")); setcolorder(S,c("analysis","endpoint")); show(S); fwrite(S,file.path(O,"B_endpoint_pooled.csv")); fwrite(R,file.path(O,"B_endpoint_percohort.csv")); show(R[set%in%c("per SD","lowest quartile"),.(set,endpoint,cohort,n,events,HR=exp(b),lo=exp(b-1.96*se),hi=exp(b+1.96*se),p,zph)])
dm <- prep(D[cohort%in%c("GSE6532","GSE9195")&dup==FALSE&(is.na(sub)|sub!="GUYT")][,`:=`(rel_t=dm_t,rel_e=dm_e)],"rel_t","rel_e"); dm <- rbind(P[cohort%in%names(EP)[EP=="DMFS"]],dm,fill=TRUE)
H <- rbind(pool(percoh(dm,"z"),"DMFS harmonised (5 cohorts) per SD"),pool(percoh(dm,"low"),"DMFS harmonised (5 cohorts) lowest quartile")); show(H); fwrite(H,file.path(O,"B_DMFS_harmonised.csv"))
os <- rbindlist(lapply(names(X),function(n) pool(percoh(OS,X[n]),n))); os <- rbind(os,pool(percoh(OS,"z","pz"),"per SD, proliferation-adjusted"),pool(percoh(OS[cohort!="SCAN-B"],"z"),"per SD, without SCAN-B"),pool(percoh(OS[cohort!="SCAN-B"],"low"),"lowest quartile, without SCAN-B")); cat("OS\n"); show(os); fwrite(os,file.path(O,"B_OS_pooled.csv")); ro <- rbindlist(lapply(names(X),function(lab) percoh(OS,X[lab])[,set:=lab])); fwrite(ro,file.path(O,"B_OS_percohort.csv")); show(ro[set!="median high vs low",.(set,cohort,n,events,HR=exp(b),lo=exp(b-1.96*se),hi=exp(b+1.96*se),p,zph)])
cat("\n## C. adjustment for grade + node\n")
gn <- c("gf","neg"); CC <- list()
for(ep in c("Relapse","OS")){ d <- if(ep=="OS") OS else P; d <- d[!is.na(grade)&!is.na(neg)]
 for(n in c("per SD","lowest quartile")){ CC[[paste(ep,n,"u")]] <- pool(percoh(d,X[n]),paste(ep,n,"unadjusted (same patients)")); CC[[paste(ep,n,"g")]] <- pool(percoh(d,X[n],"gf"),paste(ep,n,"+ grade")); CC[[paste(ep,n,"gn")]] <- pool(percoh(d,X[n],gn),paste(ep,n,"+ grade + node")); CC[[paste(ep,n,"gnp")]] <- pool(percoh(d,X[n],c(gn,"pz")),paste(ep,n,"+ grade + node + proliferation"))}}
CC <- rbindlist(CC); show(CC); fwrite(CC,file.path(O,"C_grade_node_adjusted.csv")); r <- rbindlist(lapply(c("z","low"),function(x) rbind(percoh(P[!is.na(grade)&!is.na(neg)],x,gn)[,ep:="Relapse"],percoh(OS[!is.na(grade)&!is.na(neg)],x,gn)[,ep:="OS"])[,x:=x])); show(r[,.(ep,x,cohort,n,events,HR=exp(b),lo=exp(b-1.96*se),hi=exp(b+1.96*se),p)]); fwrite(r,file.path(O,"C_grade_node_percohort.csv"))
## full covariates (as in S5 Fig), de-duplicated cohorts
AV <- list(GSE42568=c("age","size","neg","gf","er"),GSE20711=c("age","size","neg","gf","er","her2"),GSE1456="gf",GSE6532=c("age","size","neg","gf","er"),GSE21653=c("age","size","neg","gf","er","her2"),GSE4922=c("age","size","neg","gf","er"),GSE20685=c("age","size","neg"),GSE16446=c("age","size","neg","gf"),TCGA=c("age","stage"),"SCAN-B"=c("age","size","neg","gf","er","her2"))
fu <- function(d,x) rbindlist(lapply(intersect(names(AV),unique(d$cohort)),function(cc) fit(d[cohort==cc],x,AV[[cc]])))
ffa <- rbindlist(lapply(c("z","low"),function(x){ r <- fu(alt,x); d2 <- alt[!is.na(grade)&!is.na(neg)]; rbind(pool(r,paste("dups kept in GSE6532:",x,"all covariates")),pool(r[grepl("gf",adj)&grepl("neg",adj)],paste("dups kept in GSE6532:",x,"models with grade + node")),pool(percoh(d2,x,c("gf","neg")),paste("dups kept in GSE6532:",x,"grade + node only")))})); cat("ALT\n"); show(ffa); fwrite(ffa,file.path(O,"C_full_pooled_alt.csv"))
ff <- rbindlist(lapply(c("per SD"="z","lowest quartile"="low"),function(x) rbindlist(lapply(c("Relapse","OS"),function(ep){ r <- fu(if(ep=="OS") OS else P,x); g <- r[grepl("gf",adj)&grepl("neg",adj)]; fwrite(r,file.path(O,paste0("C_full_percohort_",ep,"_",x,".csv"))); print(r[,.(ep,x,cohort,n,events,HR=round(exp(b),3),lo=round(exp(b-1.96*se),3),hi=round(exp(b+1.96*se),3),p=signif(p,2),adj)]); rbind(pool(r,paste(ep,x,"all available covariates")),pool(g,paste(ep,x,"models with grade + node"))) }))))
show(ff); fwrite(ff,file.path(O,"C_full_pooled.csv"))
sf <- rbindlist(lapply(c("z","low"),function(x) rbind(fit(OS[cohort=="SCAN-B"],x,c("age","size","neg","gf","er","her2")),fit(OS[cohort=="SCAN-B"],x,c("age","size","neg","gf","er","her2","pz")))[,x:=x])); cat("SCAN-B full\n"); show(sf[,.(x,adj,n,events,HR=exp(b),lo=exp(b-1.96*se),hi=exp(b+1.96*se),p)]); fwrite(sf,file.path(O,"C_SCANB_full.csv"))
cat("\n## D. Grade 2 and subtypes (cohort-wide z and quartile kept)\n")
sg <- function(d){ d[,grp:=fcase(her2==1,"HER2+",er==1&her2==0,"ER+/HER2-",er==0&her2==0&(pr==0|is.na(pr)),"TNBC")]
 d[cohort=="GSE16446",grp:=fcase(her2x==1,"HER2+",er==0&her2x==0,"TNBC")]; d }
P <- sg(P); OS <- sg(OS); DD <- list(); DR <- list()
for(ep in c("Relapse","OS")){ d <- if(ep=="OS") OS else P; sets <- list("Grade 1"=d[grade==1],"Grade 2"=d[grade==2],"Grade 3"=d[grade==3],"ER+/HER2-"=d[grp=="ER+/HER2-"],"HER2+"=d[grp=="HER2+"],"TNBC"=d[grp=="TNBC"],"ER+ (any HER2)"=d[er==1])
 for(g in names(sets)) for(n in c("per SD","lowest quartile")){ q <- percoh(sets[[g]],X[n]); if(nrow(q)){ DR[[length(DR)+1]] <- data.table(endpoint=ep,group=g,exposure=n,q); DD[[length(DD)+1]] <- pool(q,n)[,`:=`(endpoint=ep,group=g,cohorts=paste(q$cohort,collapse="; "))]}}}
DD <- rbindlist(DD); DD[,fdr:=p.adjust(p,"BH")]; setcolorder(DD,c("endpoint","group")); show(DD); fwrite(DD,file.path(O,"D_subgroups_pooled.csv")); fwrite(rbindlist(DR),file.path(O,"D_subgroups_percohort.csv")); show(rbindlist(DR)[group=="Grade 2",.(endpoint,exposure,cohort,n,events,HR=exp(b),lo=exp(b-1.96*se),hi=exp(b+1.96*se),p)])
g2 <- OS[cohort=="SCAN-B"&grade==2]; cat("SCAN-B G2 adjusted\n"); show(rbind(fit(g2,"z",c("neg","age","size")),fit(g2,"low",c("neg","age","size")),fit(g2,"z","pz")))
altg <- alt[grade==2]; G2 <- rbind(pool(percoh(altg,"z"),"Grade 2 relapse per SD, duplicates kept in GSE6532"),pool(percoh(altg,"low"),"Grade 2 relapse lowest quartile, duplicates kept in GSE6532")); show(G2); fwrite(G2,file.path(O,"D_grade2_alt.csv"))
it <- function(d,f1,f0) {a<-anova(coxph(f0,d),coxph(f1,d)); a[2,ncol(a)]}
cat("SCAN-B interaction p: grade",it(OS[cohort=="SCAN-B"&!is.na(gf)],Surv(time,ev)~z*gf,Surv(time,ev)~z+gf)," subtype",it(OS[cohort=="SCAN-B"&!is.na(grp)],Surv(time,ev)~z*grp,Surv(time,ev)~z+grp),"\n")
saveRDS(list(P=P,OS=OS),file.path(O,"sets.rds"))
