# Public interface. The calculation in engine.R also backs the standalone
# function in the replication archive. Keep presentation separate from it.
spillover_test <- function(y, z, p, edges, strata = NULL,
                           rule = c("switch", "normalized", "direct"),
                           alternative = c("two.sided", "less", "greater"),
                           B = 0L, seed = NULL) {
  rule <- match.arg(rule)
  alternative <- match.arg(alternative)
  if (missing(p) || !is.null(dim(p)))
    stop("Supply p as the known common treatment probability.", call. = FALSE)
  if (!is.null(dim(B)))
    stop("Supply B as a single nonnegative whole number.", call. = FALSE)
  if (!is.null(seed) &&
      (!is.numeric(seed) || length(seed) != 1L || !is.null(dim(seed)) ||
       !is.finite(seed) || seed < 0 || seed != floor(seed) ||
       seed > .Machine$integer.max)) {
    stop("Use NULL or a single nonnegative integer seed up to 2147483647.",
         call. = FALSE)
  }
  if (missing(edges) || is.null(edges) || length(dim(edges)) != 2L)
    stop("Supply edges as a two-column matrix or data frame.", call. = FALSE)
  edges <- as.matrix(edges)
  fit <- .spillover_core(y, z, p, edges, strata, rule, alternative, B, seed)

  # Standardize metadata across the two estimators, retaining earlier field
  # names so existing scripts can also read the returned object.
  fit$p <- as.numeric(p)
  fit$n.edges <- nrow(edges)
  fit$strata.source <- if (is.null(strata)) "degree" else "user"
  if (fit$estimator == "direct") {
    fit$max.degree <- max(fit$degree)
    fit$controlled.edges <- sum(z[edges[, 1L]] == 0 & z[edges[, 2L]] == 0)
    if (is.null(fit$diagnostics)) fit$diagnostics <- character()
  } else {
    fit$n_controls <- fit$n.controls
    fit$n_strata <- fit$strata
  }

  # Count strata in which both observed quantities vary among controls.
  # Use original values so this diagnostic is unaffected by variance scaling.
  i <- c(edges[, 1L], edges[, 2L])
  j <- c(edges[, 2L], edges[, 1L])
  degree <- tabulate(i, nbins = fit$n)
  exposure <- tabulate(i[z[j] == 1], nbins = fit$n) / degree
  if (is.null(strata)) strata <- degree
  g <- match(strata, unique(strata))
  controls <- which(z == 0)
  group <- g[controls]
  first <- controls[match(group, group)]
  varies <- function(v) {
    tabulate(group[v[controls] != v[first]], nbins = fit$n_strata) > 0L
  }
  fit$informative.strata <- sum(varies(exposure) & varies(y))

  # A test can still be defined when the fitted slope is unavailable.
  # The engine already warns about numerical scaling or cancellation.
  notes <- character()
  if (fit$n_controls == 0L) {
    notes <- "No controls were observed. The test returns a p-value of one."
  } else if (is.na(fit$statistic)) {
    notes <- "The estimated score variance is nonpositive. The test returns a p-value of one."
  } else {
    if (isTRUE(fit$used.fallback))
      notes <- "The edge ratio is undefined. The normalized estimator uses zero for this ratio."
    if (is.na(fit$exposure.slope) && !length(fit$diagnostics))
      notes <- c(notes, "Exposure is constant within each control stratum. The slope is undefined.")
    if (B > 0 && isTRUE(fit$shuffle.variance <= 0))
      notes <- c(notes, "The shuffle variance is zero. The shuffle p-value is one.")
  }
  fit$notes <- notes
  if (length(notes)) warning(paste(notes, collapse = " "), call. = FALSE)
  class(fit) <- "spillover_test"
  fit
}
