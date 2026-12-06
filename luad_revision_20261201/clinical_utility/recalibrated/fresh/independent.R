# Verify both pooled offset-Cox baseline multipliers and the ten French decision-curve estimates.
args <- commandArgs(trailingOnly=TRUE)
if (.Platform$OS.type=="windows") Sys.setlocale("LC_CTYPE",".UTF-8")
.libPaths(c(file.path(args[2],"Rlibs"),.libPaths()))
suppressPackageStartupMessages({library(survival);library(dcurves)})
tmp <- args[1]
donors <- read.csv(file.path(tmp,"donors.csv"))
tau <- lapply(c("clinical","ridge"),function(model) {
  donors$logrisk <- log(-log1p(-donors[[model]]))
  donors$tt <- pmin(36,donors$os_time_months)
  donors$event <- as.integer(donors$os_event == 1 & donors$os_time_months <= 36)
  fit <- coxph(Surv(tt,event) ~ offset(logrisk),data=donors,ties="breslow")
  baseline <- survfit(fit,newdata=data.frame(logrisk=0),ctype=1)
  data.frame(model=model,tau=tail(baseline$cumhaz,1)[1])
})
write.csv(do.call(rbind,tau),file.path(tmp,"tau.csv"),row.names=FALSE)
ref <- lapply(c("original","updated"),function(label) {
  target <- read.csv(file.path(tmp,paste0(label,".csv")))
  est <- dca(Surv(os_time_months,os_event) ~ clinical+universal+selective,
             data=target,time=36,thresholds=.20)$dca
  stopifnot(nrow(est)==5L)
  data.frame(baseline=label,strategy=est$variable,r_net_benefit=est$net_benefit)
})
write.csv(do.call(rbind,ref),file.path(tmp,"ref.csv"),row.names=FALSE)
