# Keep rounded output separate from the numerical values in the fit.
.show_test <- function(x, digits, details) {
  fmt <- function(v) {
    if (is.na(v)) return("NA")
    format(v, digits = digits, trim = TRUE)
  }
  prob <- function(v) format.pval(v, digits = digits, eps = .Machine$double.eps)
  line <- function(label, value) cat(sprintf("%-26s%s\n", label, value))
  tail <- switch(x$alternative, two.sided = "two-sided",
                 less = "lower tail", greater = "upper tail")
  cat("Spillover test for untreated units\n")
  cat(sprintf("%s variance, %s, treatment probability %s\n",
              x$estimator, tail, fmt(x$p)))
  if (details) {
    cat("\n")
    line("Controls / total units", sprintf("%d / %d", x$n_controls, x$n))
    line("Prespecified strata", sprintf("%d (%s)", x$n_strata, x$strata.source))
    line("Informative strata", sprintf("%d of %d", x$informative.strata, x$n_strata))
    line("Edges joining controls", sprintf("%d of %d", x$controlled.edges, x$n.edges))
    line("Maximum degree", x$max.degree)
    cat("\n")
    line("Exposure slope", fmt(x$exposure.slope))
    line("Slope SE under the null", fmt(x$null.slope.se))
    line("Score", fmt(x$score))
    line("Estimated score variance", fmt(x$variance))
    if (x$estimator == "normalized")
      line("Edge ratio", paste0(fmt(x$edge.ratio), if (x$used.fallback) " (fallback)" else ""))
  }
  cat("\n")
  line("Standardized score", fmt(x$statistic))
  line("Analytical p-value", prob(x$p.value))
  if (x$B > 0) {
    line("Rescaled shuffle p-value", prob(x$shuffle.p.value))
    if (details) {
      line("Shuffle variance", fmt(x$shuffle.variance))
      if (!is.na(x$statistic) && !isTRUE(x$shuffle.variance <= 0))
        line("Inclusive exceedances", sprintf("%d of %d draws", x$exceedances, x$B))
    }
  }
  if (length(x$notes)) cat(paste(x$notes, collapse = "\n"), "\n", sep = "")
  if (length(x$diagnostics)) cat(paste(x$diagnostics, collapse = "\n"), "\n", sep = "")
  if (details) cat("\nCalibration is approximate under independent Bernoulli assignment.\n")
  invisible(x)
}

print.spillover_test <- function(x, digits = 5L, ...) {
  .show_test(x, digits, FALSE)
}

summary.spillover_test <- function(object, ...) {
  # Exclude the numerical working quantities used to guard extreme values.
  object$working <- NULL
  class(object) <- "summary.spillover_test"
  object
}

print.summary.spillover_test <- function(x, digits = 5L, ...) {
  .show_test(x, digits, TRUE)
}
