# spilloverTest

Can treating one person affect a neighbor who remains untreated?
`spilloverTest` tests for spillovers in randomized network experiments.
It uses the outcomes of all observed controls and the fraction of each
control's neighbors assigned treatment.

Two controls can share a neighbor, and a unit's own assignment determines
both whether it is a control and how much treatment its neighbors see.
The test accounts for both sources of dependence when estimating the
variance of the exposure score.

## Installation

Use R 4.1 or later. To install the version described in the paper, run

```r
# Run install.packages("remotes") once if needed.
remotes::install_github("collinfree/spilloverTest@v0.1.1")
library(spilloverTest)
```

Alternatively, download `spilloverTest_0.1.1.tar.gz` from the
[v0.1.1 release](https://github.com/collinfree/spilloverTest/releases/tag/v0.1.1).
Then run the following and select that file when prompted.

```r
install.packages(file.choose(), repos = NULL, type = "source")
library(spilloverTest)
```

The package uses only base R and the standard `stats` package.
It has no compiled code.

## Quick example

The included `paired_network` has 20 people in 10 pairs. Each person
independently had a 50% chance of treatment. Six received it.
Use the design probability 0.5 even though the observed fraction is 0.3.

```r
data(paired_network)
d <- paired_network
d$y[d$z == 1] <- NA_real_  # Only control outcomes are needed.

fit <- with(d, spillover_test(y, z, p, edges))
summary(fit)
fit$p.value
# [1] 0.3457786
```

Each control has one neighbor, so exposure is either zero or one.
The observed mean outcome is about 0.33 higher for controls with a treated partner.
The two-sided analytical test gives a p-value of about 0.346. At the 5%
level, this example provides insufficient evidence of spillovers. Twenty
units make for a useful illustration, but the approximation may be poor
in a network this small.

## When to use the test

- Specify a fixed, undirected graph before treatment assignment. Each
  vertex must have at least one neighbor.
- Assign units independently with the same known probability `p`.
  Designs with fixed treatment totals, cluster assignment, or unequal
  probabilities require separate analysis.
- Put outcomes `y` and assignments `z` in the same vertex order. Use
  `z = 1` for treated units and `z = 0` for controls.
- Supply a two-column edge matrix with vertex IDs from 1 to `length(y)`.
  Include each undirected edge once and omit self-loops.
- The default compares controls with the same number of neighbors.
  Use `strata` to specify another grouping chosen before analysis.

## Choosing a reference distribution

The default test uses a normal approximation. It uses the direct
variance estimator for `p <= 0.5` and the normalized estimator for
`p > 0.5`. To also compute a rescaled permutation p-value, set `B`
to the number of shuffles. For the same example, run

```r
permuted <- with(d, spillover_test(y, z, p, edges, B = 9999, seed = 65))
permuted$shuffle.p.value
# [1] 0.2845
```

With R's default random number generator, 2,844 of the 9,999 shuffles
are at least as extreme as the observed score. Including the observed
score gives (2,844 + 1) / (9,999 + 1) = 0.2845. The supplied seed
preserves the caller's random stream.

Both tests are approximate. Choose the reference distribution, tail,
strata, and variance rule before looking at outcomes. Reporting the
smaller of the two p-values can invalidate the test.

## Why the network matters

```r
data(ring_network)
runs <- with(ring_network, spillover_test(y, z, p, edges))
pairs_fit <- with(ring_network, spillover_test(y_paired, z, p, edges))
round(c(long_runs = runs$variance, repeated_pairs = pairs_fit$variance), 4)
```

The two examples use the same 120 vertices, assignments, and edges.
Each outcome vector has 60 zeros and 60 ones. Arranging those values
in long runs gives an estimated score variance of 1.3000. Repeating
the pattern 0, 0, 1, 1 gives 0.9851. The order changes which outcomes
belong to neighboring units. Here `p = 0.75`, so both calculations use
the normalized estimator.

## Interpretation and diagnostics

Rejection gives evidence that some unit's outcome while untreated
depends on others' treatment assignments. The test cannot identify
which units are affected or estimate the effect of receiving treatment
oneself. Failure to reject can reflect low power or a poor choice of
exposure. The test leaves open spillovers onto treated units.

Inspect `fit$status`, `fit$notes`, and `fit$diagnostics`.
The summary counts strata with variation in both outcomes and exposures
among controls and reports the number of edges joining two controls.
These counts can flag a lack of information. Even without warnings,
calibration can be poor when a few units account for most of the
variation or influence many exposures.

A nonpositive variance estimate sets the corresponding p-value to one.
If exposure is constant within every control stratum, the slope is
undefined.

## Documentation and paper

```r
?spillover_test
?spillover_variance
demo("spillover", package = "spilloverTest")
citation("spilloverTest")
```

Collin Free (2026), *Calibrating regression and permutation tests for
network spillovers*, Sections 2–5. The help topic `?spillover_variance`
gives the variance formulas and a worked calculation.

The package and the paper's standalone function use the same numerical
engine. The separate scripts, seeds, and instructions for reproducing
the paper's figure and tables are available from the author on request.

## License

[MIT](LICENSE.md) © 2026 Collin Free.
