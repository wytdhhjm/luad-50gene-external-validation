# Independently reconstruct locked probabilities from the selected probe measurements and
# calculate marginal IPCW metrics using riskRegression. Only aggregate checks leave the temporary folder.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 4)
if (.Platform$OS.type == "windows") Sys.setlocale("LC_CTYPE", ".UTF-8")
.libPaths(c(file.path(getwd(),"Rlibs"),.libPaths()))
suppressPackageStartupMessages({library(survival);library(riskRegression)})
d <- read.csv(args[1],check.names=FALSE)
coefs <- read.csv(args[2],check.names=FALSE)
base <- read.csv(args[3],check.names=FALSE)
models <- c("clinical","ranked50_ridge")
clinical <- c("age","male","stage_ii")
genes <- setdiff(coefs$term[coefs$model == models[2]],clinical)
stopifnot(length(genes) == 50, nrow(d) == 321)
design <- cbind(d[,clinical],scale(d[,genes]))
p <- lapply(models,function(model) {
    b <- coefs[coefs$model == model,]
    lin <- as.matrix(design[,b$term]) %*% b$coefficient
    drop(-expm1(-base$cumulative_baseline_hazard[base$model == model]*exp(lin)))
})
names(p) <- models
s <- Score(p, Surv(os_time_months,os_event) ~ 1, data=d, times=36, metrics=c("AUC","Brier"),
           null.model=FALSE, contrasts=FALSE, se.fit=FALSE, verbose=0)
observed <- 1-summary(survfit(Surv(os_time_months,os_event)~1,data=d),times=36)$surv
a <- as.data.frame(s$AUC$score)
b <- as.data.frame(s$Brier$score)
result <- do.call(rbind,lapply(models,function(m) {
    data.frame(model=m,max_probability_discrepancy=max(abs(p[[m]]-d[[m]])),
               auc=a$AUC[a$model==m], brier=b$Brier[b$model==m], km_mortality=observed)
}))
write.csv(result,args[4],row.names=FALSE)
