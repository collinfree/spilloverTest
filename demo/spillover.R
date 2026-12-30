# This demonstration uses only synthetic records and preserves your objects.
local({
  # Each row of the edge matrix identifies one undirected pair.
  data("paired_network", package = "spilloverTest", envir = environment())
  print(paired_network$edges)
  # Six of twenty vertices were treated. The design probability is 1/2.
  # Treated outcomes play no role in this test.
  d <- paired_network
  d$y[d$z == 1] <- NA_real_
  fit <- with(d, spillover_test(y, z, p, edges, B = 9999, seed = 65))
  print(summary(fit))
  stopifnot(fit$n_controls == 14, fit$estimator == "direct",
            abs(fit$p.value - 0.3457786) < 1e-7)
  # The rescaled shuffle uses inclusive ranks, including the observed score.
  stopifnot(fit$shuffle.p.value == (1 + fit$exceedances) / (1 + fit$B))

  # The probability is higher on this second graph. The default now uses
  # the normalized estimator. Only the analytical reference is requested.
  data("ring_network", package = "spilloverTest", envir = environment())
  runs <- with(ring_network, spillover_test(y, z, p, edges))
  pairs <- with(ring_network, spillover_test(y_paired, z, p, edges))
  print(summary(runs))
  stopifnot(runs$estimator == "normalized", is.na(runs$shuffle.p.value))
  # Moving the same baseline values around the ring can change the
  # estimated variance, even when assignments and degrees stay fixed.
  print(rbind(long_runs = c(score = runs$score, variance = runs$variance),
              repeated_pairs = c(score = pairs$score, variance = pairs$variance)))
  # The p-values refer to one assignment. Evaluating calibration requires
  # repeating the experiment over the assignment distribution.
})
