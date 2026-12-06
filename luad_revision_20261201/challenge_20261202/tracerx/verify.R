# Recompute the UK point estimates from the 50 input genes in R.
# Arguments: local selected.csv, revision directory, numerical contrasts CSV.
args <- commandArgs(trailingOnly=TRUE)
.libPaths(c(file.path(getwd(),"Rlibs"),.libPaths()))
suppressPackageStartupMessages({library(riskRegression);library(survival)})
d <- read.csv(args[1],check.names=FALSE)
r <- args[2]
b <- read.csv(file.path(r,"ablation/results/coefficients.csv"))
h <- read.csv(file.path(r,"ablation/results/baselines.csv"))
bp <- read.csv(file.path(r,"pathology/results/coefficients.csv"))
hp <- read.csv(file.path(r,"pathology/results/baseline.csv"))
genes <- subset(b,model=="ranked50_ridge" & !term %in% c("age","male","stage_ii"))
d$molecular <- as.vector(scale(d[,genes$term]) %*% genes$coefficient)
d$t2 <- as.integer(startsWith(d$pT,"2"))
d$t3plus <- as.integer(grepl("^[34]",d$pT))
d$npos <- as.integer(d$pN>0)
getrisk <- function(baseline,coef) -expm1(-baseline*exp(as.vector(as.matrix(d[,coef$term]) %*% coef$coefficient)))
pred <- list()
for(key in c("clinical","ranked50_ridge")) {
  co <- subset(b,model==key & term %in% c("age","male","stage_ii"))
  if(key=="ranked50_ridge") co <- rbind(co,data.frame(model=key,term="molecular",coefficient=1))
  pred[[if(key=="clinical") "frozen_clinical" else "frozen_genes"]] <- getrisk(h$cumulative_baseline_hazard[h$model==key],co)
}
for(key in c("tn","tn_genes")) pred[[key]] <- getrisk(hp$baseline_h36[hp$model==key],subset(bp,model==key))
sc <- Score(pred,Surv(os_time_months,os_event)~1,data=d,times=36,metrics=c("brier","auc"),
            null.model=FALSE,se.fit=FALSE,contrasts=FALSE,verbose=0)
tab <- read.csv(args[3])
for(i in seq_len(nrow(tab))) {
  slug <- if(tab$metric[i]=="auc") "AUC" else "Brier"
  values <- sc[[slug]]$score
  est <- setNames(values[[slug]],as.character(values$model))
  stopifnot(abs(est[tab$base[i]]-tab$clinical[i])<1e-8,abs(est[tab$added[i]]-tab$with_genes[i])<1e-8)
}
cat("All eight UK point estimates reproduced with independent R scoring.\n")
