## Incremental value (Harrell C, likelihood-ratio test) of TMEM220 over grade + node
suppressMessages({library(data.table);library(survival)})
O <- Sys.getenv("OUT","out"); S <- readRDS(file.path(O,"sets.rds")); P <- S$P; OS <- S$OS; gn <- c("gf","neg")
show <- function(x) print(x[,lapply(.SD,function(v) if(is.numeric(v)) signif(v,3) else v)])
cat("\n## E. incremental value\n")
inc <- function(d,bv,x,lab,B=2000){ v <- c(bv,x); d <- d[complete.cases(d[,..v])]; st <- uniqueN(d$batch)>1
  d <- d[,if(sum(ev)>=10) .SD,by=cohort]; f <- function(t) reformulate(c(t,if(st)"strata(batch)"),"Surv(time,ev)")
  cc <- function(d){m0 <- coxph(f(bv),d);m1 <- coxph(f(v),d); list(m0,m1,m0$concordance[["concordance"]],m1$concordance[["concordance"]])} # C stored by coxph itself (within-cohort when stratified)
  o <- cc(d); ix <- split(seq_len(nrow(d)),d$batch); bs <- replicate(B,{i <- unlist(lapply(ix,function(j) j[sample.int(length(j),replace=TRUE)])); r <- tryCatch(suppressWarnings(cc(d[i])),error=function(e)NULL); if(is.null(r)) NA else r[[4]]-r[[3]]})
  lr <- 2*(o[[2]]$loglik[2]-o[[1]]$loglik[2]); s <- summary(o[[2]])$coef[x,]; q <- quantile(bs,c(.025,.975),na.rm=TRUE)
  data.table(analysis=lab,exposure=x,k=uniqueN(d$cohort),n=nrow(d),events=sum(d$ev),HR=exp(s[[1]]),lo=exp(s[[1]]-1.96*s[[3]]),hi=exp(s[[1]]+1.96*s[[3]]),LRchisq=lr,LRp=pchisq(lr,1,lower.tail=FALSE),C0=o[[3]],C1=o[[4]],dC=o[[4]]-o[[3]],dC_lo=q[[1]],dC_hi=q[[2]])}
sb <- OS[cohort=="SCAN-B"]; geoOS <- OS[!cohort%in%c("SCAN-B","TCGA")]; geoP <- P[cohort!="TCGA"]
jobs <- list(list(sb,gn,"SCAN-B OS: grade + node"),list(sb,c(gn,"age","size","er","her2"),"SCAN-B OS: grade + node + age + size + ER + HER2"),list(sb,c(gn,"pz"),"SCAN-B OS: grade + node + proliferation"),list(sb[grade==2],"neg","SCAN-B OS, Grade 2 only: node"),list(geoP,gn,"GEO relapse: grade + node"),list(geoP,c(gn,"pz"),"GEO relapse: grade + node + proliferation"),list(geoOS,gn,"GEO OS: grade + node"))
E <- rbindlist(parallel::mclapply(rep(jobs,2)|>seq_along(),function(i){set.seed(220+i); j <- rep(jobs,2)[[i]]; inc(j[[1]],j[[2]],if(i<=length(jobs))"z" else "low",j[[3]])},mc.cores=4)); show(E); fwrite(E,file.path(O,"E_incremental.csv"))
