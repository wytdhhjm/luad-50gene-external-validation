# Run after check_three_cohorts.py. Pass the folder containing its output CSVs.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
suppressPackageStartupMessages(library(metafor))
cohorts <- read.csv(file.path(args[1], "cohort_contrasts.csv"))
pooled <- read.csv(file.path(args[1], "pooled_intervals.csv"))
for (i in seq_len(nrow(pooled))) {
    row <- pooled[i, ]
    sample <- subset(cohorts, reference == row$reference & metric == row$metric)
    stopifnot(nrow(sample) == 3L)
    mean_fit <- rma.uni(yi=estimate, sei=se, data=sample, method="DL", test="adhoc")
    pi_fit <- rma.uni(yi=estimate, sei=se, data=sample, method="DL", test="z")
    pi <- predict(pi_fit, pi.type="riley")
    retrieved <- c(coef(mean_fit), mean_fit$ci.lb, mean_fit$ci.ub, mean_fit$tau2,
                   mean_fit$I2, pi$pi.lb, pi$pi.ub)
    compared <- unlist(row[c("estimate", "mkh_low", "mkh_high", "tau2", "i2_percent",
                             "pi_low", "pi_high")], use.names=FALSE)
    stopifnot(all(is.finite(retrieved)), max(abs(retrieved-compared)) < 1e-9)
}
cat(nrow(pooled), "sets of means, confidence limits, heterogeneity estimates and prediction limits checked using metafor",
    as.character(packageVersion("metafor")), "\n")
