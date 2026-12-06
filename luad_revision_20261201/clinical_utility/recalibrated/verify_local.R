# Independent checks of point estimates from local_analysis.py.
# Rscript --vanilla verify_local.R INDIVIDUAL_INPUT AGGREGATE_DIR [R_LIBS_DIR]
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% c(2L, 3L))
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.UTF-8"))
}
if (length(args) == 3L) .libPaths(c(args[3], .libPaths()))
suppressPackageStartupMessages(library(survival))

patients <- read.csv(args[1])
read_result <- function(name) {
  read.csv(file.path(args[2], paste0("local_", name, ".csv")))
}
fold_table <- read_result("folds")
calibration_table <- read_result("calibration")
decision_table <- read_result("decisions")
benefit_table <- read_result("net_benefit")
movement_table <- read_result("reclassification")
checks <- list()
compare <- function(cohort, measure, actual, expected) {
  stopifnot(length(actual) == length(expected), length(expected) > 0L,
            all(is.finite(actual)), all(is.finite(expected)))
  discrepancy <- max(abs(actual - expected))
  if (discrepancy > 1e-10) stop(cohort, " ", measure, " differs by ", discrepancy)
  checks[[length(checks) + 1L]] <<- data.frame(cohort = cohort, measure = measure,
      comparisons = length(actual), max_absolute_difference = discrepancy)
}
km_risk <- function(x) {
  curve <- survfit(Surv(time, event) ~ 1, data = x, timefix = FALSE)
  stopifnot(max(x$time) >= 36 || tail(curve$surv, 1) == 0)
  1 - summary(curve, times = 36, extend = TRUE)$surv[1]
}
net_benefit <- function(x, flags) {
  if (!any(flags)) return(0)
  risk <- km_risk(x[flags, ])
  100 * mean(flags) * (risk - 0.25 * (1 - risk))
}
policy <- function(clinical, molecular) {
  tested <- clinical >= 0.15 & clinical <= 0.25
  list(tested = tested, clinical = clinical >= 0.2, universal = molecular >= 0.2,
       selective = ifelse(tested, molecular, clinical) >= 0.2,
       all = rep(TRUE, length(tested)), none = rep(FALSE, length(tested)))
}

for (cohort_name in unique(patients$cohort)) {
  x <- subset(patients, cohort == cohort_name)
  stopifnot(!anyDuplicated(x$sample_id))
  hash <- vapply(paste("20261202", cohort_name, x$sample_id, sep = "|"),
      digest::digest, character(1), algo = "sha256", serialize = FALSE, USE.NAMES = FALSE)
  fold <- integer(nrow(x))
  fold[order(hash, method = "radix")] <- rep(1:5, length.out = nrow(x))
  compare(cohort_name, "ID allocation", fold, x$fold)
  updated <- list()
  for (model in c("clinical", "ridge")) {
    x$log_hazard <- log(-log1p(-x[[model]]))
    risk <- rep(NA_real_, nrow(x))
    breslow <- rep(NA_real_, 5)
    for (f in 1:5) {
      held <- fold == f
      fit <- coxph(Surv(pmin(time, 36), event == 1 & time <= 36) ~ offset(log_hazard),
          data = x[!held, ], ties = "breslow", control = coxph.control(timefix = FALSE))
      cumulative <- basehaz(fit, newdata = data.frame(log_hazard = 0))
      breslow[f] <- tail(cumulative$hazard, 1)
      risk[held] <- -expm1(-breslow[f] * exp(x$log_hazard[held]))
    }
    reference <- subset(fold_table, cohort == cohort_name)
    compare(cohort_name, paste(model, "Breslow factor"), breslow,
            reference[[paste0(model, "_scale")]][match(1:5, reference$fold)])
    compare(cohort_name, paste(model, "patient risk"), risk, x[[paste0(model, "_oof")]])
    updated[[model]] <- risk
  }
  risks <- list(frozen = list(clinical = x$clinical, ridge = x$ridge), crossfit = updated)
  by_evaluation <- lapply(risks, function(r) policy(r$clinical, r$ridge))
  mortality <- km_risk(x)
  nb <- list()
  for (evaluation_name in names(risks)) {
    r <- risks[[evaluation_name]]
    d <- by_evaluation[[evaluation_name]]
    prefix <- paste0(evaluation_name, " / ")
    expected <- subset(calibration_table, cohort == cohort_name & evaluation == evaluation_name)
    compare(cohort_name, paste0(prefix, "calibration"),
      c(sapply(r[expected$model], mean), rep(mortality, nrow(expected))),
      c(expected$mean_risk, expected$observed_km_risk))
    expected <- subset(decision_table, cohort == cohort_name & evaluation == evaluation_name)
    observed <- c(sum(d$tested), sum(d$clinical), sum(d$selective), sum(d$universal),
                  sum(d$selective != d$universal))
    compare(cohort_name, paste0(prefix, "patient decisions"), observed,
        unlist(expected[c("tested", "assessments_clinical", "assessments_selective",
                          "assessments_universal", "different_from_universal")]))
    nb[[evaluation_name]] <- vapply(d[c("clinical", "universal", "selective", "all", "none")],
        function(flag) net_benefit(x, flag), numeric(1))
  }
  nb$crossfit_minus_frozen <- nb$crossfit - nb$frozen
  for (evaluation_name in names(nb)) {
    expected <- subset(benefit_table, cohort == cohort_name & evaluation == evaluation_name)
    values <- c(nb[[evaluation_name]], absolute = 0)
    compare(cohort_name, paste(evaluation_name, "net benefit and paired contrasts"),
            values[expected$strategy] - values[expected$reference], expected$estimate_per_100)
  }
  movements <- subset(movement_table, cohort == cohort_name)
  flags <- c(setNames(by_evaluation$frozen, paste0("frozen_", names(by_evaluation$frozen))),
             setNames(by_evaluation$crossfit, paste0("crossfit_", names(by_evaluation$crossfit))))
  observed_death <- x$time <= 36 & x$event == 1
  censored <- x$time <= 36 & x$event == 0
  observed_counts <- matrix(NA_integer_, nrow(movements), 4)
  for (i in seq_len(nrow(movements))) {
    row <- movements[i, ]
    decisions <- if (row$evaluation == "crossfit_minus_frozen") flags else by_evaluation[[row$evaluation]]
    a <- decisions[[row$reference]]
    b <- decisions[[row$strategy]]
    selected <- switch(row$movement, up = !a & b, down = a & !b,
                       both_below = !a & !b, both_above = a & b)
    observed_counts[i, ] <- c(sum(selected), sum(selected & observed_death),
                              sum(selected & censored), sum(selected & x$time > 36))
  }
  compare(cohort_name, "reclassification and follow-up counts", observed_counts,
          as.matrix(movements[c("n", "observed_deaths_36m", "censored_by_36m", "known_alive_36m")]))
}
output <- do.call(rbind, checks)
write.csv(output, file.path(args[2], "r_point_checks.csv"), row.names = FALSE)
cat(sprintf("Checked %d paired quantities; maximum absolute discrepancy %.3g.\n",
            sum(output$comparisons), max(output$max_absolute_difference)))
