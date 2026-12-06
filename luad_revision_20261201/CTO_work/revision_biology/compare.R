# Fit one Cox slope for the program score, retaining frozen TCGA clinical coefficients.
# Calculate paired three-year prediction-error and AUC contrasts with riskRegression.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
.libPaths(c(file.path(getwd(),"Rlibs"),.libPaths()))
suppressPackageStartupMessages({library(survival);library(riskRegression)})
scratch <- args[1]; out <- args[2]
names_data <- c("TCGA-LUAD","GSE68465","GSE31210","GSE50081","GSE37745","GSE30219","GSE72094","TRACERx","GSE13213")
read_case <- function(name) read.csv(file.path(scratch,paste0(name,".features.csv")),check.names=FALSE)
train <- read_case(names_data[1])
train$time <- pmin(train$os_time_months,36)
train$death <- as.integer(train$os_event==1 & train$os_time_months<=36)
stopifnot(nrow(train)==383L,sum(train$death)==82L)
models <- c("full_hypoxia","full_g2m","full_both","common_hypoxia","common_g2m","common_both")
times <- sort(unique(train$time[train$death==1L]))
params <- do.call(rbind,lapply(models,function(m){
  train$score <- train[[m]]
  stopifnot(all(is.finite(train$score)))
  fit <- coxph(Surv(time,death)~score+offset(clinical_lp),data=train,ties="efron")
  slope <- unname(coef(fit))
  eta <- train$clinical_lp + train$score*slope
  h0 <- sum(vapply(times,function(t){
    sum(train$time==t & train$death==1)/sum(exp(eta[train$time>=t]))
  },numeric(1)))
  data.frame(model=m,score_coefficient=slope,baseline_36=h0,score_sd=sd(train$score))
}))
write.csv(params,file.path(out,"score_parameters.csv"),row.names=FALSE)
comparisons <- list(); performance <- list(); japan <- list()
for (cohort in names_data) {
  d <- read_case(cohort)
  for (i in seq_len(nrow(params))) {
    m <- params$model[i]
    d[[m]] <- -expm1(-params$baseline_36[i]*exp(d$clinical_lp + params$score_coefficient[i]*d[[m]]))
  }
  viable <- models[vapply(d[models],function(s) all(is.finite(s)),logical(1))]
  if (cohort=="GSE13213" && !length(viable)) next
  stopifnot(all(is.finite(d$ridge)), all(is.finite(d$clinical)))
  risks <- as.list(d[c("clinical","ridge",viable)])
  s <- Score(risks,Surv(os_time_months,os_event)~1,data=d,times=36,metrics=c("auc","brier"),
             null.model=FALSE,contrasts=TRUE,conf.int=.95,se.fit=TRUE,verbose=0)
  for (metric in c("AUC","Brier")) {
    a <- as.data.frame(s[[metric]]$score)
    performance[[length(performance)+1L]] <- data.frame(cohort=cohort,n=nrow(d),metric=tolower(metric),
        model=as.character(a$model),estimate=a[[metric]],low=a$lower,high=a$upper)
    w <- as.data.frame(s[[metric]]$contrasts)
    for (m in c("ridge",viable)) {
      refs <- if(m=="ridge") "clinical" else c("clinical","ridge")
      for (ref in refs) {
        z <- w[w$model==m & w$reference==ref,]
        direction <- 1
        if (!nrow(z)) { z <- w[w$model==ref & w$reference==m,]; direction <- -1 }
        stopifnot(nrow(z)==1L)
        interval <- sort(direction*c(z$lower,z$upper))
        comparisons[[length(comparisons)+1L]] <- data.frame(cohort=cohort,n=nrow(d),metric=tolower(metric),
            model=m,reference=ref,estimate=direction*z[[paste0("delta.",metric)]],se=z$se,low=interval[1],high=interval[2])
      }
    }
  }
  if (cohort=="GSE31210"){
    print(table(d$alteration))
    d$egfr <- ifelse(d$alteration=="EGFR mutation +","EGFR-mutant","Other recorded genotype")
    stopifnot(!any(is.na(d$alteration)),length(unique(d$egfr))==2L, sum(d$egfr=="EGFR-mutant")==116L,
              setequal(unique(d$alteration),c("ALK-fusion +","EGFR mutation +","EGFR/KRAS/ALK -","KRAS mutation +")))
    for (g in unique(d$egfr)) {
      sub <- d[d$egfr==g,]
      dead <- as.integer(sub$os_event==1 & sub$os_time_months<=36)
      sg <- Score(as.list(sub[c("clinical","ridge","full_both")]),Surv(os_time_months,os_event)~1,data=sub,
                  times=36,metrics=c("auc","brier"),null.model=FALSE,se.fit=FALSE,conf.int=FALSE,verbose=0)
      nk <- coxph(Surv(pmin(os_time_months,36),dead)~nkx,data=sub,ties="efron")
      ci <- exp(confint(nk))
      for (m in c("clinical","ridge","full_both")){
        auc <- as.data.frame(sg$AUC$score); brier <- as.data.frame(sg$Brier$score)
        japan[[length(japan)+1L]] <- data.frame(genotype=g,n=nrow(sub),deaths=sum(dead),model=m,
              auc=auc$AUC[auc$model==m],brier=brier$Brier[brier$model==m],
              NKX2_1_hazard_ratio=exp(unname(coef(nk))),NKX2_1_low=ci[1],NKX2_1_high=ci[2])
      }
    }
  }
}
write.csv(do.call(rbind,comparisons),file.path(out,"paired_contrasts.csv"),row.names=FALSE)
write.csv(do.call(rbind,performance),file.path(out,"performance.csv"),row.names=FALSE)
write.csv(do.call(rbind,japan),file.path(out,"egfr.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"session_info.txt"))
