if (.Platform$OS.type=="windows" && Sys.getlocale("LC_CTYPE")=="C") {
  Sys.setlocale("LC_CTYPE","Chinese_China.utf8")
}
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
.libPaths(c(file.path(getwd(),"Rlibs"), .libPaths()))
suppressPackageStartupMessages({library(survival); library(riskRegression)})
models <- c("clinical","ranked50_ordinary","ranked50_ridge")
comparisons <- list(c(models[3], models[2]), c(models[3],models[1]), c(models[2],models[1]))
cohorts <- c("GSE68465 external","GSE31210","GSE50081","GSE37745")
performance <- list()
contrasts <- list()
for (cohort in cohorts) {
  dat <- read.csv(file.path(args[1],paste0(cohort,".csv")))
  risks <- as.list(dat[models])
  dat$time36 <- pmin(dat$os_time_months,36)
  dat$event36 <- as.integer(dat$os_time_months<=36 & dat$os_event==1L)
  sc <- Score(risks,Surv(os_time_months,os_event)~1,data=dat,times=36,
              metrics=c("auc","brier"),contrasts=TRUE,null.model=TRUE,
              se.fit=TRUE,conf.int=.95,verbose=0)
  observed <- 1-summary(survfit(Surv(os_time_months,os_event)~1,data=dat),times=36)$surv
  for (m in models) {
    risk <- risks[[m]]
    dat$cll <- log(-log(1-pmin(pmax(risk,1e-8),1-1e-8)))
    slope <- c(NA_real_,NA_real_,NA_real_)
    if (sd(dat$cll)>1e-10) {
      fit <- coxph(Surv(time36,event36)~cll,data=dat,ties="efron")
      slope <- unname(coef(fit)[1]) + c(0,-1.96,1.96)*sqrt(vcov(fit)[1,1])
    }
    a <- as.data.frame(sc$AUC$score)
    b <- as.data.frame(sc$Brier$score)
    a <- a[a$model==m,]
    b <- b[b$model==m,]
    performance[[length(performance)+1]] <- data.frame(cohort=cohort,model=m,n=nrow(dat),
        events=sum(dat$event36),auc=a$AUC,auc_low=a$lower,auc_high=a$upper,
        brier=b$Brier,brier_low=b$lower,brier_high=b$upper,slope=slope[1],
        slope_low=slope[2],slope_high=slope[3],mean_predicted_risk=mean(risk),
        observed_risk=observed,oe=observed/mean(risk))
  }
  for (pair in comparisons) {
    for (metric in c("AUC","Brier")) {
      if (identical(risks[[pair[1]]], risks[[pair[2]]])) {
        v <- rep(0,4)
      } else {
        tbl <- as.data.frame(sc[[metric]]$contrasts)
        z <- tbl[tbl$model==pair[1] & tbl$reference==pair[2],]
        direction <- 1
        if (!nrow(z)) {
          z <- tbl[tbl$model==pair[2] & tbl$reference==pair[1],]
          direction <- -1
        }
        stopifnot(nrow(z)==1L)
        v <- c(direction*z[[paste0("delta.",metric)]],z$se,
               sort(direction*c(z$lower,z$upper)))
      }
      stopifnot(all(is.finite(v)))
      contrasts[[length(contrasts)+1]] <- data.frame(cohort=cohort,model=pair[1],
          reference=pair[2],metric=tolower(metric),estimate=v[1],se=v[2],low=v[3],high=v[4])
    }
  }
}
write.csv(do.call(rbind,performance),file.path(args[2],"core_performance.csv"),row.names=FALSE)
write.csv(do.call(rbind,contrasts),file.path(args[2],"contrasts.csv"),row.names=FALSE)
