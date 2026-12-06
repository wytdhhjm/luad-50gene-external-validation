.libPaths(c("Rlibs", .libPaths()))
suppressMessages({
  library(survival)
  library(glmnet)
  library(riskRegression)
  library(dcurves)
})

args <- commandArgs(trailingOnly = TRUE)
n_boot <- if (length(args) >= 1) as.integer(args[1]) else 200
root <- normalizePath(".", winslash = "/")
out <- file.path(root, "分析数据", "modeling_v2")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
horizon <- 36
set.seed(2026)
log_step <- function(...) message(format(Sys.time(), "%H:%M:%S"), " ", ...)

# ---------------------------------------------------------------- cohorts ----
read_clinical <- function(cohort) {
  read.csv(file.path(root, "分析数据", "clinical", paste0(cohort, ".csv")),
           stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
}
roman_stage <- function(value) {
  value <- toupper(sub("^STAGE ", "", toupper(value)))
  hit <- regmatches(value, regexpr("^(IV|III|II|I)", value))
  if (length(hit) == 0) NA_real_ else c(I = 1, II = 2, III = 3, IV = 4)[[hit]]
}
tnm_stage <- function(t, n) {
  t <- toupper(t); n <- toupper(n)
  if (!nzchar(t) || !nzchar(n)) return(NA_real_)
  if (n %in% c("N2", "N3") || t == "T4") return(3)
  if (t == "T3" && n == "N1") return(3)
  if (n == "N1" || t == "T3") return(2)
  if (n == "N0" && t %in% c("T1", "T2")) return(1)
  NA_real_
}

cohort_ids <- c("TCGA-LUAD", "GSE68465", "GSE31210", "GSE50081")
clinical <- do.call(rbind, lapply(cohort_ids, read_clinical))
clinical$stage_num <- mapply(function(co, s, t, n) if (co == "GSE68465") tnm_stage(t, n) else roman_stage(s),
                             clinical$cohort, clinical$stage, clinical$t_stage, clinical$n_stage)
clinical$age <- suppressWarnings(as.numeric(clinical$age))
clinical$os_time_months <- suppressWarnings(as.numeric(clinical$os_time_months))
clinical$os_event <- suppressWarnings(as.numeric(clinical$os_event))
clinical$os_time_months[!is.na(clinical$os_time_months) & clinical$os_time_months <= 0] <- 0.01
clinical$male <- as.numeric(clinical$sex == "male")
clinical$stage_ii <- as.numeric(clinical$stage_num == 2)
clinical$stage_iii_iv <- as.numeric(clinical$stage_num >= 3)
clinical$time36 <- pmin(clinical$os_time_months, horizon)
clinical$event36 <- as.numeric(clinical$os_event == 1 & clinical$os_time_months <= horizon)
clinical$complete <- clinical$include_primary == 1 & !is.na(clinical$age) & clinical$sex %in% c("male", "female") &
  !is.na(clinical$os_time_months) & !is.na(clinical$os_event) & !is.na(clinical$stage_num)
clinical$shedden_external <- clinical$cohort == "GSE68465" & clinical$source %in% c("MSKCC", "DFCI")

flow <- do.call(rbind, lapply(cohort_ids, function(co) {
  z <- subset(clinical, cohort == co)
  data.frame(cohort = co, records = nrow(z), eligible_tumours = sum(z$include_primary == 1),
             complete_data = sum(z$complete), stage_I = sum(z$complete & z$stage_num == 1),
             stage_II = sum(z$complete & z$stage_num == 2), stage_III_IV = sum(z$complete & z$stage_num >= 3),
             missing_or_unmapped = sum(z$include_primary == 1 & !z$complete))
}))
write.csv(flow, file.path(out, "cohort_flow.csv"), row.names = FALSE)
print(flow)

early <- subset(clinical, complete & stage_num <= 2)
dev <- subset(early, cohort == "TCGA-LUAD")
dev_all <- subset(clinical, complete & cohort == "TCGA-LUAD")
validation <- list(
  "GSE68465 external" = subset(early, shedden_external),
  "GSE31210" = subset(early, cohort == "GSE31210"),
  "GSE50081" = subset(early, cohort == "GSE50081")
)
gse68465_full <- subset(early, cohort == "GSE68465")

reverse_km_median <- function(z) {
  fit <- survfit(Surv(os_time_months, 1 - os_event) ~ 1, data = z)
  as.numeric(quantile(fit, probs = 0.5)$quantile)
}
km_risk <- function(z) {
  s <- summary(survfit(Surv(os_time_months, os_event) ~ 1, data = z), times = horizon, extend = TRUE)
  c(risk = 1 - s$surv, se = s$std.err)
}
describe <- function(z, label) {
  data.frame(cohort = label, n = nrow(z), deaths = sum(z$os_event), deaths_36m = sum(z$event36),
             km_risk_36m = unname(km_risk(z)["risk"]),
             age_mean = mean(z$age), age_sd = sd(z$age), male = sum(z$male), male_pct = 100 * mean(z$male),
             stage_I = sum(z$stage_num == 1), stage_I_pct = 100 * mean(z$stage_num == 1),
             stage_II = sum(z$stage_num == 2), stage_II_pct = 100 * mean(z$stage_num == 2),
             median_follow_up = reverse_km_median(z))
}
characteristics <- rbind(describe(dev, "TCGA-LUAD"), describe(gse68465_full, "GSE68465 all sites"),
                         do.call(rbind, Map(describe, validation, names(validation))))
write.csv(characteristics, file.path(out, "cohort_characteristics.csv"), row.names = FALSE)
print(characteristics)

# ------------------------------------------------------------- expression ----
common_genes <- readLines(file.path(root, "分析数据", "common_genes.txt"))
expression_cache <- list()
read_expression <- function(cohort) {
  if (is.null(expression_cache[[cohort]])) {
    log_step("Reading expression ", cohort)
    df <- read.delim(gzfile(file.path(root, "分析数据", "expression", paste0(cohort, ".tsv.gz"))),
                     check.names = FALSE, stringsAsFactors = FALSE)
    mat <- as.matrix(df[, -1, drop = FALSE])
    rownames(mat) <- df[[1]]
    expression_cache[[cohort]] <<- mat[common_genes, , drop = FALSE]
  }
  expression_cache[[cohort]]
}
standardise <- function(z) {
  mat <- read_expression(z$cohort[1])[, z$sample_id, drop = FALSE]
  centre <- rowMeans(mat)
  spread <- apply(mat, 1, sd)
  spread[is.na(spread) | spread == 0] <- 1
  t((mat - centre) / spread)
}

gene_sets <- lapply(c(A4 = "SHEDDEN_LUNG_CANCER_GOOD_SURVIVAL_A4.gmt",
                      A5 = "SHEDDEN_LUNG_CANCER_GOOD_SURVIVAL_A5.gmt",
                      A6 = "SHEDDEN_LUNG_CANCER_POOR_SURVIVAL_A6.gmt",
                      A12 = "SHEDDEN_LUNG_CANCER_GOOD_SURVIVAL_A12.gmt"),
                    function(f) intersect(scan(file.path(root, "公共数据", "signatures", f), what = "", quiet = TRUE)[-c(1, 2)],
                                          common_genes))
shedden_scores <- function(x) {
  scores <- sapply(gene_sets, function(g) rowMeans(x[, g, drop = FALSE]))
  scale(scores)
}

x_dev <- standardise(dev)
x_dev_all <- standardise(dev_all)
x_val <- lapply(validation, standardise)
dev <- cbind(dev, shedden_scores(x_dev))
dev_all <- cbind(dev_all, shedden_scores(x_dev_all))
validation <- Map(function(z, x) cbind(z, shedden_scores(x)), validation, x_val)
write.csv(data.frame(cluster = names(gene_sets), genes_available = lengths(gene_sets)),
          file.path(out, "shedden_coverage.csv"), row.names = FALSE)

# --------------------------------------------------------- model helpers ----
breslow_risk <- function(train, train_lp, strata_var, new, new_lp) {
  train_strata <- if (is.null(strata_var)) rep(1, nrow(train)) else train[[strata_var]]
  new_strata <- if (is.null(strata_var)) rep(1, nrow(new)) else new[[strata_var]]
  risk <- rep(NA_real_, nrow(new))
  for (s in unique(new_strata)) {
    idx <- train_strata == s
    tt <- train$time36[idx]; ee <- train$event36[idx]; ll <- train_lp[idx]
    times <- sort(unique(tt[ee == 1]))
    h0 <- sum(vapply(times, function(t) sum(ee[tt == t]) / sum(exp(ll[tt >= t])), numeric(1)))
    risk[new_strata == s] <- 1 - exp(-h0 * exp(new_lp[new_strata == s]))
  }
  risk
}
linear_predictor <- function(beta, data, x = NULL) {
  lp <- numeric(nrow(data))
  for (term in names(beta)) {
    value <- if (!is.null(x) && term %in% colnames(x)) x[, term] else data[[term]]
    lp <- lp + beta[[term]] * value
  }
  lp
}
make_model <- function(beta, strata_var, train, x_train = NULL) {
  beta <- beta[beta != 0]
  list(beta = beta, strata = strata_var, train = train, train_lp = linear_predictor(beta, train, x_train))
}
predict_risk <- function(model, data, x = NULL) {
  breslow_risk(model$train, model$train_lp, model$strata, data, linear_predictor(model$beta, data, x))
}
cox_beta <- function(formula, data) {
  fit <- coxph(formula, data = data, ties = "efron")
  b <- coef(fit)
  names(b) <- gsub("`", "", names(b))
  b
}

clinical_vars <- c("age", "male", "stage_ii", "stage_iii_iv")
cluster_terms <- names(gene_sets)
fit_enet <- function(train, x_train, extra_terms, nfolds, gene_only = FALSE, foldid = NULL) {
  y <- Surv(train$time36, train$event36)
  if (gene_only) {
    design <- x_train
    penalty <- rep(1, ncol(x_train))
  } else {
    design <- cbind(as.matrix(train[, extra_terms, drop = FALSE]), x_train)
    penalty <- c(rep(0, length(extra_terms)), rep(1, ncol(x_train)))
  }
  if (is.null(foldid)) foldid <- sample(rep(seq_len(nfolds), length.out = nrow(train)))
  cv <- suppressWarnings(cv.glmnet(design, y, family = "cox", alpha = 0.5, foldid = foldid,
                                   penalty.factor = penalty, standardize = FALSE, nlambda = 60,
                                   lambda.min.ratio = 0.01, dfmax = 150, cox.ties = "efron"))
  lapply(c(lambda.min = "lambda.min", lambda.1se = "lambda.1se"), function(s) {
    b <- as.matrix(coef(cv, s = s))[, 1]
    b[b != 0]
  })
}

fit_all <- function(train, x_train, nfolds = 10, stage_terms = "stage_ii", foldid = NULL, enet = TRUE) {
  terms <- c("age", "male", stage_terms)
  rhs <- paste(terms, collapse = " + ")
  models <- list()
  models$clinical <- make_model(cox_beta(as.formula(paste("Surv(time36, event36) ~", rhs)), train), NULL, train)
  models$shedden_only <- make_model(cox_beta(Surv(time36, event36) ~ A4 + A5 + A6 + A12, train), NULL, train)
  models$shedden_combined <- make_model(cox_beta(as.formula(paste("Surv(time36, event36) ~", rhs, "+ A4 + A5 + A6 + A12")), train), NULL, train)
  if (enet) {
    fit <- fit_enet(train, x_train, terms, nfolds, foldid = foldid)
    models$enet_combined <- make_model(fit$lambda.min, NULL, train, x_train)
    models$enet_combined_1se <- make_model(fit$lambda.1se, NULL, train, x_train)
  }
  models
}

# ----------------------------------------------------- development fits ----
log_step("Fitting development models")
foldid_dev <- sample(rep(1:10, length.out = nrow(dev)))
models <- fit_all(dev, x_dev, foldid = foldid_dev)
enet_gene_only <- fit_enet(dev, x_dev, NULL, 10, gene_only = TRUE, foldid = foldid_dev)
models$enet_only <- make_model(enet_gene_only$lambda.min, NULL, dev, x_dev)
models_strat <- list(
  clinical = make_model(cox_beta(Surv(time36, event36) ~ age + stage_ii + strata(male), dev), "male", dev),
  shedden_combined = make_model(cox_beta(Surv(time36, event36) ~ age + stage_ii + strata(male) + A4 + A5 + A6 + A12, dev), "male", dev)
)

clinical_fit <- coxph(Surv(time36, event36) ~ age + male + stage_ii, data = dev, ties = "efron")
strat_fit <- coxph(Surv(time36, event36) ~ age + stage_ii + strata(male), data = dev, ties = "efron")
full_fit <- coxph(Surv(os_time_months, os_event) ~ age + male + stage_ii, data = dev, ties = "efron")
coef_table <- function(fit, label) {
  s <- summary(fit)
  data.frame(model = label, term = rownames(s$coefficients), beta = s$coefficients[, "coef"],
             se = s$coefficients[, "se(coef)"], hr = s$conf.int[, "exp(coef)"],
             hr_low = s$conf.int[, "lower .95"], hr_high = s$conf.int[, "upper .95"],
             p = s$coefficients[, "Pr(>|z|)"])
}
write.csv(rbind(coef_table(clinical_fit, "Clinical (primary)"), coef_table(strat_fit, "Clinical, sex-stratified"),
                coef_table(full_fit, "Clinical, full follow-up")),
          file.path(out, "clinical_coefficients.csv"), row.names = FALSE)
ph <- function(fit, label) {
  z <- cox.zph(fit)$table
  data.frame(model = label, term = rownames(z), chisq = z[, "chisq"], df = z[, "df"], p = z[, "p"])
}
shedden_fit <- coxph(Surv(time36, event36) ~ age + male + stage_ii + A4 + A5 + A6 + A12, data = dev, ties = "efron")
write.csv(rbind(ph(full_fit, "Clinical, full follow-up"), ph(clinical_fit, "Clinical (primary)"),
                ph(strat_fit, "Clinical, sex-stratified"), ph(shedden_fit, "Clinical + Shedden clusters")),
          file.path(out, "ph_tests.csv"), row.names = FALSE)
write.csv(coef_table(shedden_fit, "Clinical + Shedden clusters"), file.path(out, "shedden_coefficients.csv"), row.names = FALSE)

enet_genes <- function(model, label) {
  b <- model$beta[setdiff(names(model$beta), clinical_vars)]
  if (length(b) == 0) return(data.frame(model = label, gene = NA_character_, coefficient = NA_real_))
  data.frame(model = label, gene = names(b), coefficient = unname(b))
}
n_genes <- function(model) length(setdiff(names(model$beta), clinical_vars))
write.csv(rbind(enet_genes(models$enet_combined, "clinical + elastic net, lambda.min"),
                enet_genes(models$enet_combined_1se, "clinical + elastic net, lambda.1se"),
                enet_genes(models$enet_only, "elastic net only, lambda.min")),
          file.path(out, "enet_selected_genes.csv"), row.names = FALSE)
log_step("Elastic-net genes: combined lambda.min = ", n_genes(models$enet_combined),
         "; lambda.1se = ", n_genes(models$enet_combined_1se), "; gene-only = ", n_genes(models$enet_only))

log_step("Ranking genes for top-k models")
wald <- vapply(colnames(x_dev), function(g) {
  fit <- tryCatch(coxph(Surv(dev$time36, dev$event36) ~ x_dev[, g]), error = function(e) NULL)
  if (is.null(fit) || !is.finite(coef(fit))) return(0)
  abs(coef(fit) / sqrt(vcov(fit)[1, 1]))
}, numeric(1))
ranked <- names(sort(wald, decreasing = TRUE))
write.csv(data.frame(rank = 1:50, gene = ranked[1:50], abs_wald = unname(wald[ranked[1:50]])),
          file.path(out, "topk_ranked_genes.csv"), row.names = FALSE)
topk_sizes <- c(5, 10, 20, 50)
topk_warnings <- character()
for (k in topk_sizes) {
  genes <- ranked[seq_len(k)]
  train_k <- cbind(dev, x_dev[, genes, drop = FALSE])
  formula_k <- as.formula(paste("Surv(time36, event36) ~ age + male + stage_ii +",
                                paste0("`", genes, "`", collapse = " + ")))
  beta <- withCallingHandlers(cox_beta(formula_k, train_k), warning = function(w) {
    topk_warnings <<- c(topk_warnings, paste0("k=", k, ": ", conditionMessage(w)))
    invokeRestart("muffleWarning")
  })
  models[[paste0("top", k)]] <- make_model(beta, NULL, dev, x_dev)
}
writeLines(if (length(topk_warnings)) topk_warnings else "none", file.path(out, "topk_fit_warnings.txt"))

# ------------------------------------------------------------ evaluation ----
oe_ratio <- function(z, risk) {
  km <- km_risk(z)
  observed <- km[["risk"]]
  expected <- mean(risk)
  se_log <- km[["se"]] / observed
  c(oe = observed / expected, oe_low = observed / expected * exp(-1.96 * se_log),
    oe_high = observed / expected * exp(1.96 * se_log), observed = observed, expected = expected)
}
cal_slope <- function(z, risk) {
  r <- pmin(pmax(risk, 1e-8), 1 - 1e-8)
  z$cll <- log(-log(1 - r))
  if (sd(z$cll) < 1e-10) return(c(slope = NA, slope_low = NA, slope_high = NA))
  fit <- coxph(Surv(time36, event36) ~ cll, data = z)
  b <- coef(fit)[[1]]; se <- sqrt(vcov(fit)[1, 1])
  c(slope = b, slope_low = b - 1.96 * se, slope_high = b + 1.96 * se)
}
score_models <- function(z, risks) {
  Score(risks, formula = Surv(os_time_months, os_event) ~ 1, data = z, times = horizon,
        metrics = c("auc", "brier"), summary = "ipa", contrasts = TRUE, null.model = TRUE,
        se.fit = TRUE, conf.int = 0.95, verbose = 0)
}
pull_contrast <- function(tab, value, model) {
  row <- tab[tab$model == model & tab$reference == "clinical", ]
  sign <- 1
  if (nrow(row) == 0) {
    row <- tab[tab$model == "clinical" & tab$reference == model, ]
    sign <- -1
  }
  if (nrow(row) == 0) return(c(NA, NA, NA, NA, NA))
  est <- sign * row[[value]][1]
  lims <- sort(sign * c(row$lower[1], row$upper[1]))
  c(est, row$se[1], lims, row$p[1])
}
evaluate <- function(z, risks, label) {
  sc <- score_models(z, risks)
  auc <- as.data.frame(sc$AUC$score); brier <- as.data.frame(sc$Brier$score)
  auc_c <- as.data.frame(sc$AUC$contrasts); brier_c <- as.data.frame(sc$Brier$contrasts)
  do.call(rbind, lapply(names(risks), function(m) {
    a <- auc[auc$model == m, ]; b <- brier[brier$model == m, ]
    da <- if (m == "clinical") rep(NA, 5) else pull_contrast(auc_c, "delta.AUC", m)
    db <- if (m == "clinical") rep(NA, 5) else pull_contrast(brier_c, "delta.Brier", m)
    oe <- oe_ratio(z, risks[[m]]); sl <- cal_slope(z, risks[[m]])
    data.frame(cohort = label, model = m, n = nrow(z), deaths = sum(z$os_event), deaths_36m = sum(z$event36),
               auc = a$AUC, auc_se = a$se, auc_low = a$lower, auc_high = a$upper,
               brier = b$Brier, brier_low = b$lower, brier_high = b$upper, ipa = if ("IPA" %in% names(b)) b$IPA else NA,
               delta_auc = da[1], delta_auc_se = da[2], delta_auc_low = da[3], delta_auc_high = da[4], delta_auc_p = da[5],
               delta_brier = db[1], delta_brier_se = db[2], delta_brier_low = db[3], delta_brier_high = db[4], delta_brier_p = db[5],
               oe = oe[["oe"]], oe_low = oe[["oe_low"]], oe_high = oe[["oe_high"]],
               observed_risk = oe[["observed"]], mean_predicted_risk = oe[["expected"]],
               slope = sl[["slope"]], slope_low = sl[["slope_low"]], slope_high = sl[["slope_high"]])
  }))
}

log_step("Evaluating development and validation cohorts")
model_names <- c("clinical", "shedden_only", "shedden_combined", "enet_only", "enet_combined",
                 "enet_combined_1se", paste0("top", topk_sizes))
risks_for <- function(z, x, model_list = models, names_in = model_names) {
  # A combined fit with zero selected genes still has fitted clinical terms.
  r <- lapply(names_in, function(m) predict_risk(model_list[[m]], z, x))
  names(r) <- names_in
  keep <- vapply(r, function(v) sd(v) > 1e-10, logical(1))
  r[keep | names(r) == "clinical"]
}
risk_dev <- risks_for(dev, x_dev)
risk_val <- Map(risks_for, validation, x_val)
constant_models <- setdiff(model_names, names(risk_dev))
performance <- rbind(evaluate(dev, risk_dev, "TCGA-LUAD (apparent)"),
                     do.call(rbind, Map(evaluate, validation, risk_val, names(validation))))
risk_full68465 <- list(clinical = predict_risk(models$clinical, gse68465_full))
performance_full68465 <- evaluate(gse68465_full, risk_full68465, "GSE68465 all sites")
write.csv(performance, file.path(out, "performance_main.csv"), row.names = FALSE)
write.csv(performance_full68465, file.path(out, "performance_gse68465_all_sites.csv"), row.names = FALSE)
writeLines(if (length(constant_models)) constant_models else "none", file.path(out, "constant_models.txt"))

risk_strat <- lapply(validation, function(z) {
  list(clinical = predict_risk(models_strat$clinical, z), shedden_combined = predict_risk(models_strat$shedden_combined, z))
})
performance_strat <- rbind(evaluate(dev, list(clinical = predict_risk(models_strat$clinical, dev),
                                               shedden_combined = predict_risk(models_strat$shedden_combined, dev)),
                                    "TCGA-LUAD (apparent)"),
                           do.call(rbind, Map(evaluate, validation, risk_strat, names(validation))))
write.csv(performance_strat, file.path(out, "performance_sex_stratified.csv"), row.names = FALSE)

prediction_frame <- function(label, z, r) {
  base <- data.frame(cohort = label, sample_id = z$sample_id, stage_num = z$stage_num,
                     os_time_months = z$os_time_months, os_event = z$os_event)
  for (m in model_names) base[[m]] <- if (is.null(r[[m]])) NA_real_ else r[[m]]
  base
}
predictions <- rbind(prediction_frame("TCGA-LUAD", dev, risk_dev),
                     do.call(rbind, Map(prediction_frame, names(validation), validation, risk_val)))
write.csv(predictions, file.path(out, "predictions_36m.csv"), row.names = FALSE)

baseline_hazard_36m <- function(model) {
  train <- model$train
  event_times <- sort(unique(train$time36[train$event36 == 1]))
  sum(vapply(event_times, function(t) {
    sum(train$event36[train$time36 == t]) / sum(exp(model$train_lp[train$time36 >= t]))
  }, numeric(1)))
}
complete_coefficients <- do.call(rbind, lapply(model_names, function(m) {
  coefficients <- models[[m]]$beta
  data.frame(model = rep(m, length(coefficients)), term = as.character(names(coefficients)), coefficient = unname(coefficients),
             row.names = NULL)
}))
write.csv(complete_coefficients, file.path(out, "model_coefficients_complete.csv"), row.names = FALSE)
write.csv(data.frame(model = model_names, horizon_months = horizon,
                     cumulative_baseline_hazard = vapply(models[model_names], baseline_hazard_36m, numeric(1))),
          file.path(out, "model_baselines.csv"), row.names = FALSE)

pool <- function(est, se) {
  ok <- is.finite(est) & is.finite(se) & se > 0
  est <- est[ok]; se <- se[ok]
  w <- 1 / se^2
  fixed <- sum(w * est) / sum(w)
  q <- sum(w * (est - fixed)^2)
  k <- length(est)
  tau2 <- max(0, (q - (k - 1)) / (sum(w) - sum(w^2) / sum(w)))
  wr <- 1 / (se^2 + tau2)
  random <- sum(wr * est) / sum(wr)
  se_r <- sqrt(1 / sum(wr))
  i2 <- if (q > 0) max(0, (q - (k - 1)) / q) * 100 else 0
  c(k = k, estimate = random, low = random - 1.96 * se_r, high = random + 1.96 * se_r,
    p = 2 * pnorm(-abs(random / se_r)), tau2 = tau2, i2 = i2, q_p = pchisq(q, k - 1, lower.tail = FALSE))
}
external <- subset(performance, cohort %in% names(validation))
pooled <- do.call(rbind, lapply(setdiff(unique(external$model), "clinical"), function(m) {
  z <- subset(external, model == m)
  rbind(data.frame(model = m, measure = "delta_auc", t(pool(z$delta_auc, z$delta_auc_se))),
        data.frame(model = m, measure = "delta_brier", t(pool(z$delta_brier, z$delta_brier_se))))
}))
clinical_auc <- subset(external, model == "clinical")
pooled <- rbind(pooled, data.frame(model = "clinical", measure = "auc", t(pool(clinical_auc$auc, clinical_auc$auc_se))))
write.csv(pooled, file.path(out, "pooled_external.csv"), row.names = FALSE)
print(pooled)

log_step("Decision curves")
dca_rows <- list()
for (co in c("TCGA-LUAD", names(validation))) {
  z <- if (co == "TCGA-LUAD") cbind(dev, as.data.frame(risk_dev)) else cbind(validation[[co]], as.data.frame(risk_val[[co]]))
  d <- dca(Surv(os_time_months, os_event) ~ clinical + shedden_combined, data = z, time = horizon,
           thresholds = seq(0.05, 0.50, by = 0.01))$dca
  d$cohort <- co
  dca_rows[[co]] <- as.data.frame(d)
}
dca_all <- do.call(rbind, dca_rows)
write.csv(dca_all[, c("cohort", "variable", "label", "threshold", "net_benefit")], file.path(out, "dca_36m.csv"), row.names = FALSE)

# ----------------------------------------------------- all-stage training ----
log_step("All-stage sensitivity analysis")
foldid_all <- sample(rep(1:10, length.out = nrow(dev_all)))
models_all <- fit_all(dev_all, x_dev_all, stage_terms = c("stage_ii", "stage_iii_iv"), foldid = foldid_all)
validation_all <- lapply(validation, function(z) { z$stage_iii_iv <- 0; z })
risk_all <- Map(function(z, x) {
  risks_for(z, x, models_all, c("clinical", "shedden_combined", "enet_combined"))
}, validation_all, x_val)
performance_all <- do.call(rbind, Map(evaluate, validation_all, risk_all, names(validation)))
write.csv(performance_all, file.path(out, "performance_allstage_training.csv"), row.names = FALSE)
write.csv(enet_genes(models_all$enet_combined, "all-stage clinical + elastic net, lambda.min"),
          file.path(out, "enet_selected_genes_allstage.csv"), row.names = FALSE)

if (n_boot == 0) {
  log_step("Bootstrap skipped; existing internal-validation files were left unchanged")
  capture.output(sessionInfo(), file = file.path(out, "session_info.txt"))
  log_step("Done")
  quit(save = "no")
}

# ------------------------------------------------- internal validation ----
log_step("Bootstrap optimism correction with ", n_boot, " resamples")
quick_metrics <- function(z, risks) {
  sc <- Score(risks, formula = Surv(os_time_months, os_event) ~ 1, data = z, times = horizon,
              metrics = c("auc", "brier"), null.model = FALSE, se.fit = FALSE, verbose = 0)
  a <- as.data.frame(sc$AUC$score); b <- as.data.frame(sc$Brier$score)
  setNames(c(a$AUC, b$Brier), c(paste0("auc_", a$model), paste0("brier_", b$model)))
}
boot_models <- c("clinical", "shedden_combined", "enet_combined")
apparent_risks <- lapply(boot_models, function(m) predict_risk(models[[m]], dev, x_dev))
names(apparent_risks) <- boot_models
apparent <- quick_metrics(dev, apparent_risks)
optimism <- matrix(NA_real_, n_boot, length(apparent), dimnames = list(NULL, names(apparent)))
boot_genes <- rep(NA_integer_, n_boot)
for (b in seq_len(n_boot)) {
  idx <- sample(nrow(dev), replace = TRUE)
  boot <- dev[idx, ]
  x_boot <- x_dev[idx, , drop = FALSE]
  unique_idx <- unique(idx)
  fold_unique <- sample(rep(1:10, length.out = length(unique_idx)))
  foldid_b <- fold_unique[match(idx, unique_idx)]
  fit_b <- tryCatch(fit_all(boot, x_boot, nfolds = 10, foldid = foldid_b), error = function(e) NULL)
  if (is.null(fit_b)) next
  boot_genes[b] <- n_genes(fit_b$enet_combined)
  r_boot <- lapply(boot_models, function(m) predict_risk(fit_b[[m]], boot, x_boot))
  r_orig <- lapply(boot_models, function(m) predict_risk(fit_b[[m]], dev, x_dev))
  names(r_boot) <- names(r_orig) <- boot_models
  m_boot <- tryCatch(quick_metrics(boot, r_boot), error = function(e) NULL)
  m_orig <- tryCatch(quick_metrics(dev, r_orig), error = function(e) NULL)
  if (is.null(m_boot) || is.null(m_orig)) next
  common <- intersect(names(apparent), intersect(names(m_boot), names(m_orig)))
  optimism[b, common] <- m_boot[common] - m_orig[common]
  if (b %% 10 == 0) log_step("Bootstrap ", b, "/", n_boot)
}
internal <- data.frame(metric = names(apparent), apparent = apparent,
                       optimism = colMeans(optimism, na.rm = TRUE),
                       corrected = apparent - colMeans(optimism, na.rm = TRUE),
                       successful_resamples = colSums(!is.na(optimism)))
write.csv(internal, file.path(out, "tcga_internal_validation.csv"), row.names = FALSE)
write.csv(data.frame(resample = seq_len(n_boot), genes_selected = boot_genes),
          file.path(out, "bootstrap_enet_gene_counts.csv"), row.names = FALSE)
print(internal)

capture.output(sessionInfo(), file = file.path(out, "session_info.txt"))
log_step("Done")
