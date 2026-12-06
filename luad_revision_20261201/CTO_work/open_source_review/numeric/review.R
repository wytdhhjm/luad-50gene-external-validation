# Usage: Rscript review.R REVISION MOFFITT_INPUT.csv TRACERX_SELECTED.csv OUTPUT_DIR
# Outputs are aggregate only. See the two cohort READMEs for public inputs.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4)
rev <- normalizePath(args[1])
out <- args[4]
.libPaths(c(file.path(dirname(rev), "Rlibs"), .libPaths()))
suppressPackageStartupMessages({library(riskRegression); library(survival); library(metafor)})

results <- function(folder, name) read.csv(file.path(rev, folder, name), check.names = FALSE)
save_table <- function(tab, name) write.csv(tab, file.path(out, name), row.names = FALSE)
original <- results("ablation/results", "contrasts.csv")
pooled <- results("ablation/results", "pooled_contrasts.csv")
pooled_checks <- lapply(seq_len(nrow(pooled)), function(i) {
    match <- pooled[i, ]
    d <- original[original$model == match$model & original$reference == match$reference &
        original$metric == match$metric & original$cohort %in% c("GSE68465 external", "GSE31210", "GSE50081"), ]
    stopifnot(nrow(d) == 3)
    fit <- rma.uni(yi = estimate, sei = se, data = d, method = "DL", test = "adhoc")
    calculated <- c(as.numeric(coef(fit)), fit$ci.lb, fit$ci.ub, fit$tau2)
    frozen <- unlist(match[c("estimate", "mkh_low", "mkh_high", "tau2")], use.names = FALSE)
    data.frame(match[c("model", "reference", "metric")], k = fit$k, difference = calculated[1],
        low = calculated[2], high = calculated[3], tau2 = calculated[4],
        max_discrepancy = max(abs(calculated - frozen)))
})
pooled_checks <- do.call(rbind, pooled_checks)
stopifnot(max(pooled_checks$max_discrepancy) < 1e-10)
save_table(pooled_checks, "pooled.csv")

coef_stage <- results("ablation/results", "coefficients.csv")
hazard_stage <- results("ablation/results", "baselines.csv")
coef_tn <- results("pathology/results", "coefficients.csv")
hazard_tn <- results("pathology/results", "baseline.csv")
genes <- subset(coef_stage, model == "ranked50_ridge" & !term %in% c("age", "male", "stage_ii"))
stopifnot(nrow(genes) == 50)

review_cohort <- function(name, input, with_tn, seed) {
    d <- read.csv(input, check.names = FALSE)
    d$molecular <- drop(scale(d[genes$term]) %*% genes$coefficient)
    getrisk <- function(co, hazard, offset = 0) {
        lp <- drop(as.matrix(d[co$term]) %*% co$coefficient) + offset
        -expm1(-hazard * exp(lp))
    }
    predictions <- list()
    for (model_name in c("clinical", "ranked50_ridge")) {
        co <- subset(coef_stage, model == model_name & term %in% c("age", "male", "stage_ii"))
        h <- hazard_stage$cumulative_baseline_hazard[hazard_stage$model == model_name]
        offset <- if (model_name == "ranked50_ridge") d$molecular else 0
        predictions[[model_name]] <- getrisk(co, h, offset)
    }
    contrasts <- list(c(1, 2))
    if (with_tn) {
        d$t2 <- as.integer(startsWith(d$pT, "2"))
        d$t3plus <- as.integer(grepl("^[34]", d$pT))
        d$npos <- as.integer(d$pN > 0)
        for (model_name in c("tn", "tn_genes")) {
            predictions[[model_name]] <- getrisk(subset(coef_tn, model == model_name),
                hazard_tn$baseline_h36[hazard_tn$model == model_name])
        }
        contrasts[[2]] <- c(3, 4)
    }
    score <- Score(predictions, Surv(os_time_months, os_event) ~ 1, data = d, times = 36,
        metrics = c("auc", "brier"), contrasts = contrasts, null.model = FALSE, se.fit = TRUE,
        conf.int = .95, verbose = 0)
    pairs <- lapply(c("AUC", "Brier"), function(metric) {
        tbl <- score[[metric]]$contrasts
        vals <- score[[metric]]$score
        values <- setNames(vals[[metric]], as.character(vals$model))
        data.frame(cohort = name, n = nrow(d), added = as.character(tbl$model),
            reference = as.character(tbl$reference), metric = tolower(metric),
            clinical = unname(values[as.character(tbl$reference)]),
            with_genes = unname(values[as.character(tbl$model)]),
            difference = tbl[[paste0("delta.", metric)]], low_influence = tbl$lower, high_influence = tbl$upper)
    })
    tab <- do.call(rbind, pairs)
    get_ref <- function(i) {
        metric <- tab$metric[i]
        if (with_tn) {
            package <- results("challenge_20261202/tracerx", "contrasts.csv")
            base <- if (tab$reference[i] == "clinical") "frozen_clinical" else "tn"
            row <- package[package$metric == metric & package$base == base, ]
            stopifnot(nrow(row) == 1)
            return(c(row$clinical, row$with_genes, row$difference, row$lower, row$upper))
        }
        values <- results("challenge_20261202/moffitt", "metrics.csv")
        m <- values[values$metric == metric, ]
        row <- m[m$target == "ridge_minus_clinical", ]
        c(m$estimate[m$target == "clinical"], m$estimate[m$target == "ranked50_ridge"], row$estimate, row$low, row$high)
    }
    frozen <- t(vapply(seq_len(nrow(tab)), get_ref, numeric(5)))
    tab$low_paper <- frozen[,4]
    tab$high_paper <- frozen[,5]
    tab$max_point_discrepancy <- apply(abs(as.matrix(tab[c("clinical", "with_genes", "difference")]) -
        frozen[,1:3,drop = FALSE]), 1, max)
    stopifnot(max(tab$max_point_discrepancy) < 1e-8)
    # Audit-only uncertainty for the published difference between mean risk and KM mortality.
    # Resampling keeps each patient's risk/outcome together, conditional on the original
    # batch preprocessing and frozen model. Kaplan–Meier mortality is re-estimated each time.
    km36 <- function(x) {
        s <- survfit(Surv(os_time_months, os_event) ~ 1, data = x, se.fit = FALSE)
        1 - summary(s, times = 36)$surv
    }
    observed <- km36(d)
    risk <- predictions$ranked50_ridge
    set.seed(seed)
    draws <- replicate(2000, {
        ix <- sample.int(nrow(d), replace = TRUE)
        mean(risk[ix]) - km36(d[ix, ])
    })
    ci <- unname(quantile(draws, c(.025, .975)))
    calibration <- data.frame(cohort = name, model = "ranked50_ridge", n = nrow(d),
        predicted = mean(risk), observed_km = observed, predicted_minus_observed = mean(risk) - observed,
        low_bootstrap = ci[1], high_bootstrap = ci[2], draws = length(draws), seed = seed)
    list(pairs = tab, calibration = calibration)
}
moffitt <- review_cohort("Moffitt", args[2], FALSE, 720941L)
uk <- review_cohort("TRACERx", args[3], TRUE, 4211L)
save_table(rbind(moffitt$pairs, uk$pairs), "paired_metrics.csv")
save_table(rbind(moffitt$calibration, uk$calibration), "calibration.csv")
packages <- c("metafor", "riskRegression", "survival")
versions <- vapply(packages, function(p) packageDescription(p)$Version, character(1))
save_table(data.frame(package = c("R", packages), version = c(as.character(getRversion()), unname(versions))), "versions.csv")
