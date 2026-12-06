if (.Platform$OS.type=="windows" && Sys.getlocale("LC_CTYPE")=="C") {
  Sys.setlocale("LC_CTYPE","Chinese_China.utf8")
}
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
.libPaths(c(file.path(getwd(),"Rlibs"),.libPaths()))
suppressPackageStartupMessages({
  library(survival)
  library(riskRegression)
})

paired <- function(tab, variable, target) {
  row <- tab[tab$model==target & tab$reference=="clinical", ]
  orientation <- 1
  if (!nrow(row)) {
    row <- tab[tab$model=="clinical" & tab$reference==target, ]
    orientation <- -1
  }
  stopifnot(nrow(row)==1)
  c(orientation*row[[variable]], row$se, sort(orientation*c(row$lower,row$upper)))
}
score <- function(csv) {
  z <- read.csv(csv, check.names=FALSE)
  models <- setdiff(names(z),c("os_time_months","os_event"))
  risks <- as.list(z[models])
  sc <- Score(risks, formula=Surv(os_time_months,os_event)~1, data=z, times=36,
              metrics=c("auc","brier"),summary="ipa",contrasts=TRUE,null.model=TRUE,
              se.fit=TRUE,conf.int=.95,verbose=0)
  a <- as.data.frame(sc$AUC$score)
  b <- as.data.frame(sc$Brier$score)
  ac <- as.data.frame(sc$AUC$contrasts)
  bc <- as.data.frame(sc$Brier$contrasts)
  km <- 1-summary(survfit(Surv(os_time_months,os_event)~1,z), times=36)$surv
  do.call(rbind,lapply(models,function(model) {
    ar <- a[a$model==model,]; br <- b[b$model==model,]
    dA <- if (model=="clinical") rep(NA_real_,4L) else paired(ac,"delta.AUC",model)
    dB <- if (model=="clinical") rep(NA_real_,4L) else paired(bc,"delta.Brier",model)
    data.frame(model=model,n=nrow(z),events=sum(z$os_event==1 & z$os_time_months<=36),
               auc=ar$AUC,auc_low=ar$lower,auc_high=ar$upper,
               brier=br$Brier,brier_low=br$lower,brier_high=br$upper,
               delta_auc=dA[1],delta_auc_se=dA[2],delta_auc_low=dA[3],delta_auc_high=dA[4],
               delta_brier=dB[1],delta_brier_se=dB[2],delta_brier_low=dB[3],delta_brier_high=dB[4],
               mean_predicted_risk=mean(risks[[model]]),observed_risk=km,oe=km/mean(risks[[model]]))
  }))
}
old <- score(file.path(args[1],"reference.csv"))
ref <- subset(read.csv(file.path(args[2],"performance_main.csv")),cohort=="GSE50081")
ref <- ref[match(old$model,ref$model),]
stopifnot(identical(old$model,ref$model))
cols <- intersect(names(old),names(ref))
cols <- setdiff(cols,c("model","n"))
checks <- data.frame(metric=cols,max_abs_error=vapply(cols,function(col) {
  stopifnot(identical(is.na(old[[col]]),is.na(ref[[col]])))
  max(abs(old[[col]]-ref[[col]]),na.rm=TRUE)
},numeric(1)))
stopifnot(max(checks$max_abs_error)<1e-8)
write.csv(checks,file.path(args[3],"reference_scoring_checks.csv"),row.names=FALSE)
result <- score(file.path(args[1],"GSE37745.csv"))
write.csv(result,file.path(args[3],"performance.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(args[3],"R_session.txt"))
print(result[,c("model","auc","delta_auc","delta_auc_low","delta_auc_high","brier","delta_brier","delta_brier_low","delta_brier_high")])
