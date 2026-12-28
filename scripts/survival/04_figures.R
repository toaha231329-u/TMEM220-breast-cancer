## Draft of Fig 8 (endpoint-stratified; final version: 04b_figure8.py) and S7 Fig (adjusted models)
suppressMessages({library(data.table);library(ggplot2);library(patchwork)}); O <- "out"; F <- "fig"; dir.create(F,FALSE)
blue <- "#2a78d6"; ink <- "#1f1f1d"; mut <- "#6b6a65"
hr <- function(a,b,c) sprintf("%.2f (%.2f\u2013%.2f)",a,b,c); pf <- function(p) ifelse(p<.001,"<0.001",sprintf("%.3f",p)); cm <- function(x) formatC(x,big.mark=",",format="d")
forest <- function(d,ttl,xl,br,lim){ d[,y:=.N:1]; d[,`:=`(l2=pmax(lo,lim[1]),h2=pmin(hi,lim[2]))]
 w <- log(lim[2]/lim[1]); tx <- exp(log(lim[2])+w*.05); lx <- exp(log(lim[1])-w*.03)
 ggplot(d,aes(y=y))+annotate("segment",x=1,xend=1,y=.4,yend=nrow(d)+.6,colour=mut,linetype=2,linewidth=.35)+
 geom_segment(data=d[!is.na(HR)],aes(x=l2,xend=h2,yend=y,colour=pooled,linewidth=pooled))+geom_point(data=d[!is.na(HR)],aes(x=HR,colour=pooled,shape=pooled,size=pooled))+
 geom_text(aes(x=lx,label=lab,fontface=ifelse(head|pooled,"bold","plain")),hjust=1,size=2.45,colour=ink)+
 geom_text(data=d[!is.na(HR)],aes(x=tx,label=txt,fontface=ifelse(pooled,"bold","plain")),hjust=0,size=2.45,colour=ink)+
 scale_colour_manual(values=c("FALSE"=blue,"TRUE"=ink),guide="none")+scale_linewidth_manual(values=c("FALSE"=.5,"TRUE"=.8),guide="none")+scale_shape_manual(values=c("FALSE"=15,"TRUE"=18),guide="none")+scale_size_manual(values=c("FALSE"=1.6,"TRUE"=3),guide="none")+
 scale_x_log10(breaks=br,labels=br)+scale_y_continuous(expand=expansion(add=.6))+coord_cartesian(xlim=lim,clip="off")+labs(title=ttl,x=xl,y=NULL)+
 theme_classic(base_size=8)+theme(plot.title=element_text(size=8.5,face="bold",colour=ink),plot.title.position="panel",axis.line.y=element_blank(),axis.ticks.y=element_blank(),axis.text.y=element_blank(),axis.text.x=element_text(colour=ink),plot.margin=margin(6,92,4,128)) }
row <- function(lab,HR=NA_real_,lo=NA_real_,hi=NA_real_,p=NA_real_,pooled=FALSE,head=FALSE) data.table(lab,HR,lo,hi,txt=ifelse(is.na(HR),"",paste0(hr(HR,lo,hi),"  P ",ifelse(p<.001,"",  "= "),pf(p))),pooled,head)
R <- fread(file.path(O,"B_endpoint_percohort.csv")); S <- fread(file.path(O,"B_endpoint_pooled.csv"))
nm <- c(RFS="Relapse-free survival (RFS)",DFS="Disease-free survival (DFS)",DMFS="Distant metastasis-free survival (DMFS)",PFI="Progression-free interval (PFI)")
mk <- function(s) {r <- R[set==s]; p <- S[analysis==s]; rbindlist(lapply(names(nm),function(e){ a <- r[endpoint==e][order(-n)]; q <- p[endpoint==e]
 rbind(row(nm[e],head=TRUE),row(sprintf("%s (%s; %s events)",a$cohort,cm(a$n),a$events),exp(a$b),exp(a$b-1.96*a$se),exp(a$b+1.96*a$se),a$p),if(nrow(a)>1) row(sprintf("Pooled, I\u00b2 = %.0f%%",q$I2),q$HR,q$lo,q$hi,q$p,TRUE))}))}
qt <- function(s) S[analysis==s][1,sprintf("test for difference between endpoints: P = %.2f",Qp)]
A <- forest(mk("per SD"),"A   Relapse endpoints: per 1 SD higher TMEM220",paste0("HR (95% CI); ",qt("per SD")),c(.25,.5,1,2),c(.22,2)); B <- forest(mk("lowest quartile"),"B   Relapse endpoints: lowest quartile vs rest",paste0("HR (95% CI); ",qt("lowest quartile")),c(.5,1,2,4),c(.38,4.4))
o <- fread(file.path(O,"B_OS_percohort.csv")); op <- fread(file.path(O,"B_OS_pooled.csv")); osd <- function(s){a <- o[set==s][order(-n)]; q <- op[analysis==s]; rbind(row(sprintf("%s (%s; %s events)",a$cohort,cm(a$n),a$events),exp(a$b),exp(a$b-1.96*a$se),exp(a$b+1.96*a$se),a$p),row(sprintf("Pooled, I\u00b2 = %.0f%%",q$I2),q$HR,q$lo,q$hi,q$p,TRUE))}
C <- forest(osd("lowest quartile"),"C   Overall survival: lowest quartile vs rest","HR (95% CI)",c(.5,1,2,4),c(.38,4.4))
g <- fread(file.path(O,"D_subgroups_pooled.csv"))[analysis=="lowest quartile"&group%in%c("Grade 2","Grade 3","ER+/HER2-","HER2+","TNBC")]
sgd <- rbindlist(lapply(c("Relapse","OS"),function(e){a <- g[endpoint==e]; rbind(row(c(Relapse="Relapse (any endpoint)",OS="Overall survival")[e],head=TRUE),row(sprintf("%s (k = %d; %s; %s events)",sub("HER2-","HER2\u2212",a$group),a$k,cm(a$n),a$events),a$HR,a$lo,a$hi,a$p))}))
G <- forest(sgd,"D   Grade and subtype: lowest quartile vs rest","HR (95% CI)",c(.5,1,2,4),c(.38,4.4))
sv <- function(p,n,w,h){ ggsave(file.path(F,paste0(n,".png")),p,width=w,height=h,dpi=600,bg="white",device=ragg::agg_png); ggsave(file.path(F,paste0(n,".pdf")),p,width=w,height=h,device=cairo_pdf,bg="white")}
sv((A|B)/(C|G)+plot_layout(heights=c(18,11.5))+plot_annotation(),"Fig8_endpoint_stratified_draft",11,7.6)
full <- function(ep){a <- fread(file.path(O,sprintf("C_full_percohort_%s_low.csv",ep)))[order(-n)]; q <- fread(file.path(O,"C_full_pooled.csv")); q <- q[grepl(paste0("^",ep," low"),analysis)]
 ad <- gsub("neg","node",gsub("gf","grade",a$adj)); ad <- gsub("her2","HER2",gsub("\\ber\\b","ER",ad)); ad <- gsub("+",", ",ad,fixed=TRUE)
 rbind(row(sprintf("%s (%s)",a$cohort,cm(a$n)),exp(a$b),exp(a$b-1.96*a$se),exp(a$b+1.96*a$se),a$p)[,lab:=paste0(lab,": ",ad)],row(c("Pooled, all cohorts","Pooled, models with grade and node"),q$HR,q$lo,q$hi,q$p,TRUE))}
w <- theme(plot.margin=margin(6,92,4,190))
P1 <- forest(full("Relapse"),"A   Adjusted models: relapse, lowest quartile vs rest","Adjusted HR (95% CI)",c(.5,1,2,4),c(.38,5))+w; P2 <- forest(full("OS"),"B   Adjusted models: overall survival, lowest quartile vs rest","Adjusted HR (95% CI)",c(.5,1,2,4),c(.38,5))+w
e <- fread(file.path(O,"E_incremental.csv"))[exposure=="z"]; e <- e[c(1,2,3,4,5,6,7)]; e[,y:=.N:1]; e[,lab:=paste0(sub("SCAN-B OS, Grade 2 only: node","SCAN-B OS, Grade 2: node",analysis)," (",cm(n),")")]
P3 <- ggplot(e,aes(y=y))+annotate("segment",x=0,xend=0,y=.4,yend=7.6,colour=mut,linetype=2,linewidth=.35)+geom_segment(aes(x=dC_lo,xend=dC_hi,yend=y),colour=blue,linewidth=.5)+geom_point(aes(x=dC),colour=blue,shape=15,size=1.8)+geom_text(aes(x=-.011,label=lab),hjust=1,size=2.45,colour=ink)+geom_text(aes(x=.092,label=sprintf("%.3f \u2192 %.3f;  LR P = %s",C0,C1,pf(LRp))),hjust=0,size=2.45,colour=ink)+
 scale_x_continuous(breaks=c(0,.04,.08))+scale_y_continuous(expand=expansion(add=.6))+coord_cartesian(xlim=c(-.007,.088),clip="off")+labs(title="C   Gain in C-index when TMEM220 is added",x="\u0394C (bootstrap 95% CI)",y=NULL)+theme_classic(base_size=8)+theme(plot.title=element_text(size=8.5,face="bold"),axis.line.y=element_blank(),axis.ticks.y=element_blank(),axis.text.y=element_blank(),axis.text.x=element_text(colour=ink),plot.margin=margin(6,140,4,235))
sv(P1/P2/P3+plot_layout(heights=c(11,9,7))+plot_annotation(),"S7Fig_adjusted_and_Cindex",7.6,8)
