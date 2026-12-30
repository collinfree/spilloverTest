# These tests use only the public package interface and base R packages.
library(spilloverTest)

equal <- function(x, y, tol = 2e-12) {
  stopifnot(isTRUE(all.equal(x, y, tolerance = tol, check.attributes = FALSE)))
}
expect_error <- function(expr) {
  stopifnot(inherits(tryCatch(expr, error = identity), "error"))
}
expect_warning <- function(expr) {
  observed <- FALSE
  fit <- withCallingHandlers(expr, warning = function(w) {
    observed <<- TRUE
    invokeRestart("muffleWarning")
  })
  stopifnot(observed)
  fit
}

# Reconstruct the assignment covariance by enumerating all 256 assignments
# on an eight-cycle with a chord. This checks the direct estimator without
# using the neighbor-total formula in the package.
edges <- rbind(cbind(1:8, c(2:8, 1)), c(1, 5))
A <- matrix(0, 8, 8)
A[edges] <- A[edges[, 2:1]] <- 1
d <- rowSums(A)
Z <- as.matrix(expand.grid(rep(list(0:1), 8)))
E <- sweep(Z %*% A, 2, d, "/")
z <- c(0, 0, 1, 0, 0, 0, 0, 1)
y <- c(1, 4, NA, 5, 8, 0, 2, NA)
e <- drop(A %*% z) / d

for (p in c(0.3, 0.5, 0.75)) {
  q <- 1 - p
  mass <- p^rowSums(Z) * q^rowSums(1 - Z)
  coeff <- (1 - Z) * (E - p)
  joint <- crossprod(1 - Z, mass * (1 - Z))
  weights <- crossprod(coeff, mass * coeff) / joint
  for (strata in list(NULL, rep("pooled", 8), rep(c("b", "a"), 4))) {
    g <- if (is.null(strata)) d else strata
    groups <- split(which(z == 0), match(g, unique(g))[z == 0])
    w <- x <- numeric(8)
    vp <- 0
    for (s in groups) {
      w[s] <- y[s] - mean(y[s])
      x[s] <- e[s] - mean(e[s])
      vp <- vp + sum(w[s]^2) * var(e[s])
    }
    S <- sum(w * x)
    vd <- sum(outer(w, w) * weights)
    # Compute the normalized correction by summing over unordered edges.
    f <- w / d
    cc <- edges[z[edges[, 1]] + z[edges[, 2]] == 0, , drop = FALSE]
    Tcc <- sum(f[cc]^2)
    rho <- 2 * sum(f[cc[, 1]] * f[cc[, 2]]) / Tcc
    X <- sum(w^2 / d)
    U <- sum((A %*% f)^2)
    vn <- p * q * (max(U - p * X, q * X * rho^2) + p * X * (1 + rho))
    for (method in c("direct", "normalized")) {
      v <- if (method == "direct") vd else vn
      fit <- spillover_test(y, z, p, edges, strata, rule = method)
      equal(fit$score, S)
      equal(fit$variance, v)
      equal(fit$shuffle.variance, vp)
      equal(fit$statistic, S / sqrt(v))
      equal(fit$p.value, 2 * pnorm(-abs(S) / sqrt(v)))
      equal(fit$exposure.slope, S / sum(x^2))
      equal(fit$null.slope.se, sqrt(v) / sum(x^2))
      stopifnot(is.na(fit$shuffle.p.value), is.na(fit$exceedances))
      if (method == "normalized") equal(fit$edge.ratio, rho)
    }
  }
}

# Count strata with both kinds of variation. For the chorded cycle,
# vertices 1 and 5 have different exposures and outcomes, as do the
# degree-two controls. Also check one collapsed stratum and no controls.
for (method in c("direct", "normalized")) {
  count <- function(yy = y, zz = z, group = NULL) {
    f <- suppressWarnings(spillover_test(yy, zz, .5, edges, group, rule = method))
    f$informative.strata
  }
  stopifnot(count() == 2L, count(group = rep("same", 8)) == 1L,
            count(yy = replace(y, 5L, y[1L])) == 1L,
            count(yy = rep(1, 8)) == 0L, count(zz = rep(1L, 8)) == 0L,
            count(group = seq_along(y)) == 0L)
}

# Independently permute the two degree strata using the public seed.
# Signs and the plus-one adjustment are checked for all three alternatives.
groups <- split(which(z == 0), match(d, unique(d))[z == 0])
wc <- numeric(8)
VP <- 0
for (s in groups) {
  wc[s] <- y[s] - mean(y[s])
  VP <- VP + sum(wc[s]^2) * var(e[s])
}
B <- 79L
set.seed(301)
shuffled <- replicate(B, {
  ep <- e
  for (s in groups) ep[s] <- e[sample(s)]
  sum(wc * ep) / sqrt(VP)
})
seed_before <- .Random.seed
for (rule in c("direct", "normalized")) {
  for (tail in c("two.sided", "less", "greater")) {
    fit <- spillover_test(y, z, .75, edges, rule = rule, alternative = tail,
                          B = B, seed = 301L)
    stopifnot(identical(.Random.seed, seed_before))
    orient <- switch(tail, two.sided = abs, greater = identity, less = function(x) -x)
    t0 <- orient(fit$statistic)
    stopifnot(min(abs(orient(shuffled) - t0)) > 1e-9)
    hits <- sum(orient(shuffled) >= t0)
    equal(fit$p.value, (1 + (tail == "two.sided")) * pnorm(-t0))
    stopifnot(fit$exceedances == hits, fit$shuffle.p.value == (1 + hits) / (1 + B))
  }
}

# A true tie qualifies. A nonzero perturbation here increases the
# permutation variance by delta^2/6 relative to the direct variance.
set.seed(41)
ties <- sum(replicate(B, sample.int(3)[3] == 3))
stopifnot(ties > 0, ties < B)
for (delta in c(0, 2^-27)) {
  fit <- spillover_test(c(0, delta, 1, NA), c(0, 0, 0, 1), .5,
                        rbind(c(1, 2), c(3, 4)), B = B, seed = 41)
  stopifnot(fit$exceedances == if (delta == 0) ties else 0L)
}

# The six-vertex example in Section S3.1. For this assignment all
# rescaled shuffles fall strictly below the observed absolute score.
pair_edges <- cbind(c(1, 3, 5), c(2, 4, 6))
paired <- function(p, rule = "switch", z = c(0, 1, 0, 1, 0, 0),
                   alternative = "two.sided") {
  spillover_test(rep(c(1, -1), 3), z, p, pair_edges, rule = rule,
                 alternative = alternative, B = 19L, seed = 7L)
}
direct <- paired(.5)
normalized <- paired(.5, "normalized")
equal(direct$variance, 3 / 8)
equal(normalized$variance, 21 / 40)
for (fit in list(direct, normalized)) {
  equal(fit$score, 1)
  equal(fit$shuffle.variance, 1)
  stopifnot(fit$p.value > .05, fit$exceedances == 0L, fit$shuffle.p.value == 1 / 20)
}
stopifnot(paired(.5 - 2^-52)$estimator == "direct",
          direct$estimator == "direct",
          paired(.5 + 2^-52)$estimator == "normalized")
negative <- expect_warning(paired(.75, "direct"))
stopifnot(negative$variance < 0, negative$p.value == 1,
          negative$shuffle.p.value == 1, paired(.75)$variance > 0)
for (rule in c("direct", "normalized")) {
  absent <- expect_warning(paired(.5, rule, rep(1L, 6)))
  stopifnot(absent$p.value == 1, absent$shuffle.p.value == 1)
  flat <- expect_warning(paired(.25, rule, rep(0L, 6), "greater"))
  stopifnot(flat$variance > 0, flat$score == 0, is.na(flat$exposure.slope),
            flat$p.value == .5, flat$shuffle.p.value == 1)
}
no_edges <- expect_warning(paired(.75, z = c(0, 1, 1, 0, 0, 1)))
stopifnot(no_edges$used.fallback, no_edges$edge.ratio == 0, no_edges$score == 0)

# The worked example, original units, treated outcomes, and display methods.
data("paired_network", package = "spilloverTest")
with(paired_network, {
  fit <- spillover_test(y, z, p, edges)
  equal(fit$score, 8 / 7)
  equal(fit$variance, 72 / 49)
  stopifnot(inherits(fit, "spillover_test"), fit$alternative == "two.sided")
  sm <- summary(fit)
  stopifnot(inherits(sm, "summary.spillover_test"), sm$p.value == fit$p.value)
  for (obj in list(fit, sm)) {
    txt <- capture.output(res <- withVisible(print(obj)))
    stopifnot(length(txt) > 0L, !res$visible, identical(res$value, obj))
  }
  for (rule in c("direct", "normalized")) {
    original <- spillover_test(y, z, p, edges, rule = rule)
    centered <- y - min(y[z == 0])
    centered[z == 1] <- NA_real_
    scaled <- spillover_test(2^150 * centered, as.logical(z), p, edges[, 2:1],
                             rule = rule)
    equal(scaled$score / 2^150, original$score)
    equal(scaled$variance / 2^300, original$variance)
    equal(scaled$p.value, original$p.value)
  }
})

# On the ring the repeated pairs activate the lower bound. Recompute its
# contribution using the two endpoint residuals on each control edge.
data("ring_network", package = "spilloverTest")
with(ring_network, {
  long <- spillover_test(y, z, p, edges)
  short <- spillover_test(y_paired, z, p, edges)
  stopifnot(p == .75, long$estimator == "normalized",
            !long$lower.bound.active, short$lower.bound.active)
  equal(long$score, 17 / 29)
  equal(short$score, -21 / 58)
  w <- (1 - z) * (y_paired - mean(y_paired[z == 0]))
  f <- w / 2
  cc <- edges[z[edges[, 1]] + z[edges[, 2]] == 0, , drop = FALSE]
  rho <- sum((f[cc[, 1]] + f[cc[, 2]])^2) / sum(f[cc]^2) - 1
  X <- sum(w^2) / 2
  equal(short$edge.ratio, rho)
  equal(short$variance, p * (1 - p) * X * ((1 - p) * rho^2 + p * (1 + rho)))
})

# Reject malformed inputs through either variance branch.
for (method in c("direct", "normalized")) {
  call_test <- function(yy = y, zz = z, prob = .5, ed = edges, ...) {
    spillover_test(yy, zz, prob, ed, rule = method, ...)
  }
  for (p0 in c(0, 1, NA_real_, Inf)) expect_error(call_test(prob = p0))
  for (k in c(-1, .25, NA_real_, Inf)) {
    expect_error(call_test(B = k))
    expect_error(call_test(B = 3, seed = k))
  }
  expect_error(call_test(zz = replace(z, 1, 2)))
  expect_error(call_test(yy = replace(y, 1, NA_real_)))
  expect_error(call_test(strata = c(1, 2)))
  expect_error(call_test(strata = replace(d, 3, NA_real_)))
  expect_error(call_test(ed = rbind(edges, c(2, 1))))
  expect_error(call_test(ed = rbind(edges, c(4, 4))))
  expect_error(call_test(ed = edges[edges[, 1] != 8 & edges[, 2] != 8, ]))
  expect_error(call_test(ed = rbind(edges, c(0, 1))))
  expect_error(call_test(ed = rbind(edges, c(1, 2.5))))
}
