# Paired patient bootstrap; all mortality predictions and expression references fixed.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
if (.Platform$OS.type=="windows" && Sys.getlocale("LC_CTYPE")=="C") Sys.setlocale("LC_CTYPE","Chinese_China.utf8")
.libPaths(c(file.path(getwd(),"Rlibs"),.libPaths()))
suppressPackageStartupMessages(library(survival))
suppressPackageStartupMessages(library(riskRegression))
x <- read.csv(args[1], check.names = FALSE)
out <- args[2]
write_table <- function(value, name) write.csv(value, file.path(out,name), row.names = FALSE)

calibration <- function(f) {
  ob <- summary(survfit(Surv(os_time_months,os_event)~1,data=f),times=36,extend=TRUE)
  obs <- 1-ob$surv
  model <- coxph(Surv(pmin(os_time_months,36),os_event==1 & os_time_months<=36) ~
                 log(-log1p(-ridge36)), data=f, ties="efron")
  b <- unname(coef(model))
  oe <- obs/mean(f$ridge36)
  se <- sqrt(vcov(model)[1,1])
  data.frame(cohort=f$cohort[1],n=nrow(f),observed=obs,predicted=mean(f$ridge36),oe=oe,
             oe_low=oe*exp(-1.96*ob$std.err/obs),oe_high=oe*exp(1.96*ob$std.err/obs),
             slope=b,slope_low=b-1.96*se,slope_high=b+1.96*se)
}
write_table(do.call(rbind,lapply(split(x,x$cohort),calibration)), "calibration.csv")

# Cumulative/dynamic AUC uses both weighted case and weighted control masses.
# Cases with equal scores to controls receive half credit. The Brier
# denominator includes all eligible patients, including early censorings.
scores <- function(prob,y,w) {
  levels <- sort(unique(prob))
  idx <- match(prob,levels)
  pos <- as.numeric(rowsum(c(w*y,rep(0,length(levels))),c(idx,seq_along(levels)),reorder=TRUE))
  neg <- as.numeric(rowsum(c(w*(1-y),rep(0,length(levels))),c(idx,seq_along(levels)),reorder=TRUE))
  auc <- sum(pos*(cumsum(neg)-neg/2))/(sum(pos)*sum(neg))
  c(brier=sum(w*(y-prob)^2)/length(y),auc=auc)
}

weights_at <- function(f,horizon,conditional=FALSE) {
  t <- f$os_time_months
  e <- f$os_event
  u <- sort(unique(t[t<=horizon]))
  j <- match(t,u)
  positive <- e==1 & t<=horizon
  control <- t>horizon
  w <- numeric(length(t))
  if (!conditional) {
    observed <- tabulate(j,nbins=length(u))
    deaths <- tabulate(j[e==1],nbins=length(u))
    at <- length(t)-c(0,head(cumsum(observed),-1))
    jumps <- ifelse(at-deaths>0,(observed-deaths)/(at-deaths),0)
    g <- c(1,cumprod(1-jumps))
    w[positive] <- 1/g[j[positive]]
    w[control] <- 1/tail(g,1)
  } else {
    # Artificial ordered times preserve deaths-before-censorings in ties.
    # Patients at risk after the horizon leave administratively at a final step.
    f$ct <- ifelse(control,2*length(u)+1,2*j-(e==1))
    f$ce <- as.integer(!control & e==0)
    model <- coxph(Surv(ct,ce)~age+male+stage_ii+molecular,data=f,ties="breslow")
    bh <- basehaz(model,centered=TRUE)
    rel <- exp(predict(model,type="lp",reference="sample"))
    event_haz <- c(0,bh$hazard)[1+findInterval(2*j[positive]-1,bh$time)]
    w[positive] <- exp(event_haz*rel[positive])
    w[control] <- exp(tail(bh$hazard,1)*rel[control])
  }
  stopifnot(all(is.finite(w)),all(w[positive|control]>=1))
  w
}

comparison <- function(f, horizon, include_ordinary) {
  y <- as.integer(f$os_event==1 & f$os_time_months<=horizon)
  w <- weights_at(f,horizon)
  a <- scores(f[[paste0("ridge",horizon)]],y,w)
  c0 <- scores(f[[paste0("clinical",horizon)]],y,w)
  vals <- c(setNames(a-c0, paste0(names(a),"_clinical")))
  if (include_ordinary) {
    u0 <- scores(f[[paste0("ordinary",horizon)]],y,w)
    vals <- c(vals,setNames(a-u0,paste0(names(a),"_ordinary")))
  }
  vals
}
ci_rows <- function(point,boot,label) {
  stopifnot(all(is.finite(boot)), nrow(boot)==length(point))
  ci <- t(apply(boot,1,quantile,probs=c(.025,.975),names=FALSE))
  keys <- strsplit(names(point),"_",fixed=TRUE)
  data.frame(cohort=label,metric=vapply(keys,"[","",1),reference=vapply(keys,"[","",2),
             estimate=unname(point),low=ci[,1],high=ci[,2],se=apply(boot,1,sd),replicates=ncol(boot))
}
set.seed(41729)
B <- 2000
rows <- list()
support <- list()
for (label in c("US","Japan","Canada","Moffitt","TRACERx")) {
  f <- x[x$cohort==label,]
  include_ordinary <- label %in% c("US","Japan","Canada")
  p <- comparison(f,24,include_ordinary)
  boot <- replicate(B,comparison(f[sample.int(nrow(f),replace=TRUE),],24,include_ordinary))
  rows[[label]] <- ci_rows(p,boot,label)
  available <- if(include_ordinary) c("clinical","ordinary","ridge") else c("clinical","ridge")
  risk <- setNames(as.list(f[paste0(available,24)]),available)
  check <- Score(risk,Surv(os_time_months,os_event)~1,data=f,times=24,metrics=c("auc","brier"),
                 contrasts=TRUE,null.model=FALSE,se.fit=TRUE,conf.int=.95,verbose=0)
  for (i in seq_len(nrow(rows[[label]]))) {
    metric <- if(rows[[label]]$metric[i]=="auc") "AUC" else "Brier"
    ref <- rows[[label]]$reference[i]
    contrasts <- as.data.frame(check[[metric]]$contrasts)
    z <- contrasts[contrasts$model=="ridge" & contrasts$reference==ref,]
    stopifnot(nrow(z)==1,abs(rows[[label]]$estimate[i]-z[[paste0("delta.",metric)]])<1e-8)
    rows[[label]]$se_influence[i] <- z$se
  }
  support[[label]] <- data.frame(cohort=label,n=nrow(f),death_by_24=sum(f$os_time_months<=24&f$os_event==1),
                                 censored_by_24=sum(f$os_time_months<=24&f$os_event==0),
                                 beyond_24=sum(f$os_time_months>24))
}
write_table(do.call(rbind,rows),"horizon24.csv")
write_table(do.call(rbind,support),"support24.csv")

f <- x[x$cohort=="Moffitt",]
weight_summary <- function(f,cond) {
  w <- weights_at(f,36,cond)
  pos <- w[w>0]
  data.frame(distribution=if(cond) "Conditional Cox" else "Marginal KM",
             n=nrow(f),zero=sum(w==0),n_positive=length(pos),min_positive=min(pos),
             median_positive=median(pos),p99_positive=quantile(pos,.99,names=FALSE),
             max=max(pos),median_all=median(w),p99_all=quantile(w,.99,names=FALSE))
}
write_table(rbind(weight_summary(f,FALSE),weight_summary(f,TRUE)),"moffitt_weights.csv")
weighted_contrasts <- function(f) {
  y <- as.integer(f$os_event==1 & f$os_time_months<=36)
  results <- c()
  for (method in c("marginal","conditional")) {
    w <- weights_at(f,36,method=="conditional")
    for (cap in c("full","p99")) {
      v <- if (cap=="p99") pmin(w,quantile(w[w>0],.99,names=FALSE)) else w
      d <- scores(f$ridge36,y,v)-scores(f$clinical36,y,v)
      names(d) <- paste(names(d),method,cap,sep="_")
      results <- c(results,d)
    }
  }
  results
}
set.seed(72431)
B <- 10000 # Tail limits for the conditional sensitivity lie close to zero.
point <- weighted_contrasts(f)
boot <- replicate(B,weighted_contrasts(f[sample.int(nrow(f),replace=TRUE),]))
ci <- t(apply(boot,1,quantile,probs=c(.025,.975),names=FALSE))
keys <- do.call(rbind,strsplit(names(point),"_",fixed=TRUE))
stopifnot(all(is.finite(boot)))
write_table(data.frame(metric=keys[,1],method=keys[,2],cap=keys[,3],estimate=unname(point),
                       low=ci[,1],high=ci[,2],se=apply(boot,1,sd),replicates=B),"moffitt_ipcw.csv")
