# Refit the published panel at the selected penalty, then reconstruct uncentred H0.
# Inputs: corrected public-data run, released revision directory, output CSV.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
.libPaths(c(file.path(args[1], "Rlibs"), .libPaths()))
suppressPackageStartupMessages({library(glmnet); library(survival)})
dat <- file.path(args[1], "\u5206\u6790\u6570\u636e")
patients <- read.csv(file.path(dat, "clinical", "TCGA-LUAD.csv"), fileEncoding="UTF-8-BOM")
grouped_stage <- sub("^STAGE (II|I)[AB]?$", "\\1", toupper(patients$stage))
eligible <- with(patients, include_primary == 1 & grouped_stage %in% c("I","II") &
                 sex %in% c("male","female") & is.finite(age) &
                 is.finite(os_time_months) & !is.na(os_event))
patients <- patients[which(eligible), ]
stage <- grouped_stage[which(eligible)]
patients$os_time_months[patients$os_time_months <= 0] <- 0.01
published <- read.csv(file.path(args[2], "ablation/results/coefficients.csv"))
published <- subset(published, model == "ranked50_ridge")
genes <- setdiff(published$term, c("age","male","stage_ii"))
expr <- read.delim(gzfile(file.path(dat,"expression/TCGA-LUAD.tsv.gz")), check.names=FALSE)
idx <- match(genes, expr[[1]])
stopifnot(!anyNA(idx), !anyDuplicated(patients$sample_id), length(genes)==50)
g <- t(as.matrix(expr[idx, patients$sample_id, drop=FALSE]))
colnames(g) <- genes
x <- cbind(age=patients$age, male=as.integer(patients$sex=="male"),
           stage_ii=as.integer(stage=="II"), scale(g))
tm <- pmin(36, patients$os_time_months)
ev <- as.integer(patients$os_event==1 & patients$os_time_months<=36)
stopifnot(nrow(x)==383, sum(ev)==82, identical(colnames(x),published$term))
model <- glmnet(x, Surv(tm,ev), family="cox", alpha=0, standardize=FALSE,
                penalty.factor=c(rep(0,3),rep(1,50)), cox.ties="efron",
                lambda=c(100,30,10,3,1,.3,.1,.03,.01,.003,.001),
                control=list(thresh=1e-11,maxit=1000000))
beta <- as.numeric(coef(model,s=3))
lp <- drop(x %*% beta)
h0 <- sum(vapply(unique(tm[ev==1]),function(t) sum(tm==t & ev==1)/sum(exp(lp[tm>=t])),numeric(1)))
h <- read.csv(file.path(args[2],"ablation/results/baselines.csv"))
coef_error <- max(abs(beta-published$coefficient))
haz_error <- abs(h0 - subset(h,model=="ranked50_ridge")$cumulative_baseline_hazard)
stopifnot(coef_error<1e-8, haz_error<1e-8)
write.csv(data.frame(n=nrow(x), deaths=sum(ev), coefficients=length(beta),
                     max_beta_error=coef_error, baseline_h36=h0, h36_error=haz_error),
          args[3], row.names=FALSE)
