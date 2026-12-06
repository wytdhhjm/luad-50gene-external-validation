if (.Platform$OS.type=="windows" && Sys.getlocale("LC_CTYPE")=="C") {
  Sys.setlocale("LC_CTYPE", "Chinese_China.utf8")
}
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
private <- args[1]
.libPaths(c(file.path(getwd(),"Rlibs"), .libPaths()))
suppressPackageStartupMessages({library(survival); library(riskRegression)})
dat <- read.csv(file.path(private,"input.csv"))
train <- subset(dat, cohort=="TCGA-LUAD")
train$time36 <- pmin(train$os_time_months,36)
train$event36 <- as.integer(train$os_event==1L & train$os_time_months<=36)
stopifnot(nrow(train)==377L)
terms_by_model <- list(tn=c("age","male","t2","t3plus","npos"),
                       coarse=c("age","male","stage_ii"))
coefficients <- list()
baselines <- list()
for (family in names(terms_by_model)) {
  variables <- terms_by_model[[family]]
  for (with_genes in c(FALSE,TRUE)) {
    model <- if (with_genes) paste0(family,"_genes") else family
    terms <- if (with_genes) c(variables,"offset(molecular)") else variables
    formula <- reformulate(terms, response="Surv(time36,event36)")
    fit <- coxph(formula, data=train, ties="efron", singular.ok=FALSE)
    beta <- coef(fit)
    eta <- as.vector(as.matrix(dat[,variables]) %*% beta)
    if (with_genes) eta <- eta+dat$molecular
    train_eta <- eta[dat$cohort=="TCGA-LUAD"]
    death_times <- sort(unique(train$time36[train$event36==1]))
    h0 <- sum(vapply(death_times, function(t) {
      sum(train$event36==1 & train$time36==t)/sum(exp(train_eta[train$time36>=t]))
    }, numeric(1)))
    dat[[model]] <- -expm1(-h0*exp(eta))
    stopifnot(all(is.finite(dat[[model]])),all(dat[[model]]>=0 & dat[[model]]<=1))
    coefficients[[model]] <- data.frame(model=model,term=variables,coefficient=unname(beta),
                                        fixed=FALSE)
    if (with_genes) coefficients[[model]] <- rbind(coefficients[[model]],
      data.frame(model=model,term="molecular",coefficient=1,fixed=TRUE))
    baselines[[model]] <- data.frame(model=model,baseline_h36=h0,n=nrow(train),
                                     events=sum(train$event36))
  }
}
write.csv(do.call(rbind,coefficients),file.path(private,"coefficients.csv"),row.names=FALSE)
write.csv(do.call(rbind,baselines),file.path(private,"baseline.csv"),row.names=FALSE)
ext <- subset(dat,cohort!="TCGA-LUAD")
models <- c("tn","tn_genes","coarse","coarse_genes","frozen_clinical","frozen_genes")
write.csv(ext[,c("sample_id","cohort","os_time_months","os_event",models)],
          file.path(private,"predictions.csv"),row.names=FALSE)
point <- list()
for (cohort in unique(ext$cohort)) {
  group <- ext[ext$cohort==cohort,]
  value <- Score(as.list(group[models]),Surv(os_time_months,os_event)~1,data=group,
                 times=36,metrics=c("auc","brier"),null.model=FALSE,
                 se.fit=FALSE,contrasts=FALSE,verbose=0)
  for (metric in c("AUC","Brier")) {
    scores <- as.data.frame(value[[metric]]$score)
    point[[length(point)+1]] <- data.frame(cohort=cohort,model=scores$model,
                                           metric=tolower(metric),estimate=scores[[metric]])
  }
}
write.csv(do.call(rbind,point),file.path(private,"r-point.csv"),row.names=FALSE)
