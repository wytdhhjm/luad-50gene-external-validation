# Independent R/survival check of the four original-sample cross-fitted Brier scores.
# Arguments: cache, pathology.fst, luad_revision_20261201 root, contrasts.csv
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 4L)
library(survival)
library(fst)
library(digest)
df <- read.csv(file.path(args[1], "selected.csv"), check.names=FALSE)
path <- read_fst(args[2])
genes <- read.csv(file.path(args[3], "ablation/results/coefficients.csv"))
genes <- subset(genes, model == "ranked50_ridge" & !term %in% c("age", "male", "stage_ii"))
stopifnot(nrow(genes) == 50L, nrow(df) == 129L)
df$molecular <- as.numeric(scale(as.matrix(df[,genes$term])) %*% genes$coefficient)
df$t2 <- as.integer(grepl("^2", df$pT))
df$t3plus <- as.integer(grepl("^[34]", df$pT))
df$npos <- as.integer(df$pN > 0)
coefs <- read.csv(file.path(args[3], "pathology/results/coefficients.csv"))
for (arm in c("tn", "tn_genes")) {
  b <- coefs[coefs$model == arm,]
  df[[arm]] <- as.numeric(as.matrix(df[,b$term]) %*% b$coefficient)
}
df$pattern <- path$LUAD_pred_subtype_with.IMA_per_tumour[match(df$region, path$sample_name_cruk)]
df <- subset(df, pattern != "invasive_mucinous")
df$high <- as.numeric(df$pattern %in% c("solid", "cribriform", "micropapillary"))
keys <- vapply(paste0("TRACERx-pathology-v1:", df$patient), digest, character(1),
               algo="sha256", serialize=FALSE, USE.NAMES=FALSE)
fold <- integer(nrow(df))
fold[order(keys,method="radix")] <- rep(1:5, length.out=nrow(df))
df$t36 <- pmin(df$os_time_months,36)
df$d36 <- with(df, os_time_months <= 36 & os_event == 1)
stopifnot(nrow(df)==115L, sum(df$d36)==23L)

# Reverse-KM: treat failures at a tied time as leaving before the censoring event.
G <- function(time, left) {
  u <- sort(unique(df$os_time_months[!as.logical(df$os_event)]))
  u <- if (left) u[u < time] else u[u <= time]
  factors <- vapply(u, function(t) {
    at <- df$os_time_months == t
    1 - sum(at & df$os_event == 0)/(sum(df$os_time_months >= t) - sum(at & df$os_event == 1))
  }, numeric(1))
  prod(factors)
}
weight <- numeric(nrow(df))
weight[df$d36] <- 1/vapply(df$os_time_months[df$d36], G, numeric(1), left=TRUE)
weight[df$os_time_months > 36] <- 1/G(36,FALSE)
results <- read.csv(args[4])
largest_error <- 0
for (adjust in c(TRUE, FALSE)) {
  for (arm in c("tn", "tn_genes")) {
    df$fixed_linear <- df[[arm]]
    pred <- numeric(nrow(df))
    for (k in 1:5) {
      tr <- df[fold != k,]
      test <- df[fold == k,]
      beta <- 0
      if (adjust) {
        fit <- coxph(Surv(t36, d36) ~ offset(fixed_linear) + ridge(high, theta=1/1.5^2, scale=FALSE),
                     data=tr, ties="breslow", control=coxph.control(eps=1e-10))
        beta <- as.numeric(coef(fit))
      }
      t_events <- sort(unique(tr$t36[tr$d36]))
      increments <- vapply(t_events, function(t) {
        sum(tr$d36 & tr$t36 == t)/sum(exp(tr$fixed_linear + beta*tr$high)[tr$t36 >= t])
      },numeric(1))
      pred[fold == k] <- 1 - exp(-sum(increments)*exp(test$fixed_linear + beta*test$high))
    }
    brier <- mean(weight * (df$d36 - pred)^2)
    row <- results[results$comparison == if (adjust) "with_pathology" else "without_pathology",]
    expected <- if (arm == "tn") row$clinical_brier else row$molecular_brier
    stopifnot(length(expected)==1L)
    largest_error <- max(largest_error, abs(expected-brier))
    cat(sprintf("pathology=%s arm=%s R_Brier=%.12f absolute_error=%.3g\n",adjust,arm,brier,abs(expected-brier)))
  }
}
stopifnot(largest_error < 1e-8)
