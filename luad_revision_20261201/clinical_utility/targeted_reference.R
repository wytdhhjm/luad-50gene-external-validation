# Compare the three strategies with the published dcurves implementation.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
.libPaths(c(file.path(args[1],"Rlibs"),.libPaths()))
suppressPackageStartupMessages({library(dcurves); library(survival)})
cohorts <- c("GSE68465 external","GSE31210","GSE50081","GSE37745")
rows <- lapply(cohorts,function(cohort) {
  data <- read.csv(file.path(args[2],paste0(cohort,".csv")))
  estimate <- dca(Surv(time,event) ~ clinical+universal+selective,data=data,
                  time=36,thresholds=.20)$dca
  estimate <- subset(estimate,variable %in% c("clinical","universal","selective"))
  stopifnot(nrow(estimate)==3L,all(is.finite(estimate$net_benefit)))
  data.frame(cohort=cohort,strategy=estimate$variable,dcurves_net_benefit=estimate$net_benefit)
})
write.csv(do.call(rbind,rows),file.path(args[2],"dcurves_check.csv"),row.names=FALSE)
