# Input is the complete-case TCGA training frame supplied on standard input.
# No patient-level data are stored. Positions in the output are keyed by model and term.
suppressPackageStartupMessages(library(survival))
x <- read.csv(file("stdin"), stringsAsFactors = FALSE)
stopifnot(nrow(x) == 367L)
x$t36 <- pmin(x$os_time_months, 36)
x$e36 <- as.integer(x$os_event == 1 & x$os_time_months <= 36)
stopifnot(sum(x$e36) == 79L)
terms <- c("age", "male", "t2", "t3plus", "npos", "former", "current")
out <- list()
for (genes in c(FALSE, TRUE)) {
  model <- if (genes) "TN_smoking_genes" else "TN_smoking"
  rhs <- if (genes) c(terms, "offset(molecular)") else terms
  fit <- coxph(reformulate(rhs, response = "Surv(t36, e36)"), data = x, ties = "efron")
  beta <- coef(fit)
  eta <- as.vector(as.matrix(x[, terms]) %*% beta)
  if (genes) eta <- eta + x$molecular
  events <- sort(unique(x$t36[x$e36 == 1]))
  h0 <- sum(vapply(events, function(t) {
    sum(x$t36 == t & x$e36 == 1) / sum(exp(eta[x$t36 >= t]))
  }, numeric(1)))
  out[[model]] <- data.frame(model = model,
                             term = c(names(beta), "baseline_hazard_36"), value = c(beta, h0))
}
write.csv(do.call(rbind, out), stdout(), row.names = FALSE)
