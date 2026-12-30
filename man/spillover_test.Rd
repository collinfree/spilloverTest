\name{spillover_test}
\alias{spillover_test}
\alias{print.spillover_test}
\alias{summary.spillover_test}
\alias{print.summary.spillover_test}
\title{Test for spillovers onto untreated units}
\description{
Test whether an untreated unit's outcome can change when other units'
assignments change. The graph is fixed and treatment is assigned independently
with a known common probability. The test uses all observed controls.
}
\usage{
spillover_test(y, z, p, edges, strata = NULL,
               rule = c("switch", "normalized", "direct"),
               alternative = c("two.sided", "less", "greater"),
               B = 0L, seed = NULL)

\method{print}{spillover_test}(x, digits = 5L, ...)

\method{summary}{spillover_test}(object, ...)

\method{print}{summary.spillover_test}(x, digits = 5L, ...)
}
\arguments{
  \item{y}{Numeric vector with one outcome per vertex, in vertex order.
  All control outcomes must be finite. Treated outcomes are ignored and may
  be \code{NA}.}
  \item{z}{Numeric or logical vector of treatment assignments in the same
  order as \code{y}. Use 1 for treatment and 0 for control.}
  \item{p}{Known common treatment probability strictly between zero and one.
  Use the probability specified by the design, even if the observed proportion
  treated differs.}
  \item{edges}{Two-column numeric matrix or data frame with one row per
  undirected edge. Vertex IDs are positions in \code{y}, from 1 to
  \code{length(y)}. Omit self-loops and supply each edge once. Every vertex
  must occur in an edge.}
  \item{strata}{Optional prespecified vector of nonmissing stratum labels,
  one per vertex. The default groups vertices of equal degree. A constant
  vector uses one stratum.}
  \item{rule}{Variance estimator. Choose \code{"direct"} or
  \code{"normalized"} to use one estimator throughout. The default
  \code{"switch"} uses the direct estimate for \eqn{p \leq 1/2} and
  the normalized estimate for larger probabilities.}
  \item{alternative}{Prespecified tail of the score. Use \code{"two.sided"}
  for either sign, \code{"less"} for a negative association or
  \code{"greater"} for a positive association.}
  \item{B}{Number of independent shuffles within strata. Set this to a
  positive integer below \code{.Machine$integer.max} to request a
  rescaled shuffle p-value. Zero (the default) gives the analytical
  test alone.}
  \item{seed}{Optional whole number from 0 to \code{.Machine$integer.max}.
  By default shuffles use the current random stream. With a supplied seed,
  the function saves and restores \code{.Random.seed}, removing it on exit
  if it was initially absent. This cannot restore state kept elsewhere,
  such as a normal draw cached by the Box-Muller generator. To preserve
  such a cache, use \code{seed = NULL} and manage the stream in the caller.}
  \item{x}{A fitted test or its summary, as appropriate.}
  \item{object}{A fitted test from \code{spillover_test}.}
  \item{digits}{Number of significant digits for printing.}
  \item{...}{Reserved for consistency with the generic functions.}
}
\details{
Under the null, each unit has one fixed outcome whenever untreated, regardless
of other assignments. Its outcome under treatment is unrestricted. Rejection
does not identify the route of a spillover or establish a direct effect of
treatment. Failure to reject leaves open spillovers confined to treated units
and effects poorly captured by the chosen exposures.

For each control, exposure is the fraction of its neighbors assigned treatment.
Center the control exposures and outcomes separately within each stratum.
Let \eqn{x_i} and \eqn{w_i} be these centered values. The score is
\deqn{S = \sum_{i:z_i=0} x_i w_i.}
Its estimated assignment variance accounts for adjacent units and units
sharing neighbors. See \code{\link{spillover_variance}} for both formulas
and a calculation by hand. The analytical p-value uses a standard normal reference
for the score divided by the square root of the estimate.

With positive \code{B}, the function also holds outcomes fixed and independently
permutes observed control exposures within each stratum. It scales the
permuted scores by the square root of the estimated assignment variance
divided by the square root of the conditional shuffle variance. A draw counts
as an exceedance if it is at least as extreme as the observed score in the
chosen tail, including ties. The p-value is \eqn{(1+k)/(1+B)} for \eqn{k}
exceedances. The minimum possible sampled p-value is \eqn{1/(B+1)}.
For close comparisons the function uses integer arithmetic on the
binary floating-point representations of the inputs. Outcomes may be
continuous.

If the estimated assignment variance is nonpositive, the analytical p-value
and any requested shuffle p-value are one. A zero shuffle variance also gives
a requested shuffle p-value of one. With no within-stratum exposure variation,
the slope is undefined. If the estimated assignment variance is positive,
the score is then zero, giving an analytical p-value of one for two sides
and one half for either single tail.

Specify the graph, strata, tail, variance rule and primary reference
before inspecting outcomes. Selecting the smaller p-value after the fact
can inflate the probability of rejection. Both references are approximate.
A few influential vertices, scarce controls or little baseline variation can
impair calibration. The design assumptions exclude assignment with a fixed
total treated, cluster assignment and unequal probabilities.
}
\value{
A list of class \code{"spillover_test"}. The main components are
\describe{
  \item{p.value, shuffle.p.value}{Analytical and sampled rescaled shuffle
  p-values. The second is \code{NA} when \code{B = 0}.}
  \item{score, variance, statistic}{Observed score, estimated variance
  under assignment, and standardized score. The statistic is \code{NA}
  for a nonpositive variance estimate.}
  \item{exposure.slope, null.slope.se}{Regression slope for a one-unit
  increase in exposure and its standard error under the null.
  The slope is descriptive. These entries are \code{NA} when undefined.}
  \item{shuffle.variance, exceedances, B}{Conditional variance of the
  unscaled shuffle score, inclusive exceedance count, and requested number
  of draws. The count is \code{NA} when shuffling is omitted. If degeneracy
  sets the requested p-value to one, the function records \code{B} exceedances
  without simulating draws.}
  \item{rule, estimator, alternative, p}{Requested variance rule, estimator
  used, test tail, and design probability.}
  \item{n, n_controls, n_strata, strata.source}{Number of units, number of
  controls, total number of prespecified strata, and source of strata
  (\code{"degree"} or \code{"user"}).}
  \item{informative.strata}{Number of strata in which both exposures and
  observed outcomes vary among controls. This diagnostic is not a guarantee
  that the approximation is accurate.}
  \item{n.edges, controlled.edges, max.degree}{Number of edges, number
  joining two controls, and maximum degree.}
  \item{edge.ratio, edge.denominator, used.fallback, lower.bound.active}{
  For the normalized estimator, the estimated edge ratio, its denominator,
  whether a zero denominator set the ratio to zero, and whether the lower
  bound exceeded the unconstrained estimate.}
  \item{degree, variance.ratio, variance.method}{For the direct estimator,
  distinct degrees, estimated assignment variance divided by conditional
  shuffle variance when positive in the denominator, and the internal
  variance method.}
  \item{n.controls, strata}{Aliases for the numbers of controls and strata
  returned by the original normalized implementation.}
  \item{status, notes, diagnostics, working}{Calculation status, design
  warnings, numerical warnings and, when needed or when using the normalized
  estimator, working quantities in rescaled units. A report outside the
  floating-point range can be \code{NA} even when the p-value is available.}
}
\code{summary} returns a list of class \code{"summary.spillover_test"}
without the internal working quantities. Both print methods return their
input invisibly.
}
\references{
Free, C. (2026). \emph{Calibrating regression and permutation tests for
network spillovers}. Manuscript, Sections 2--5.
}
\seealso{\code{\link{spillover_variance}}, \code{\link{paired_network}},
\code{\link{ring_network}}}
\examples{
data(paired_network)
fit <- with(paired_network, spillover_test(y, z, p, edges, B = 199, seed = 65))
summary(fit)
fit$p.value

data(ring_network)
with(ring_network, spillover_test(y, z, p, edges))
}
\keyword{htest}
