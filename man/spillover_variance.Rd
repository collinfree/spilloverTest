\name{spillover_variance}
\alias{spillover_variance}
\title{How the assignment variance is estimated}
\description{
The \code{\link{spillover_test}} function estimates the variance of the
exposure score under repeated treatment assignments. The two estimators
use all observed controls. This topic explains the calculation.
}
\details{
Let \eqn{p} be the known treatment probability, \eqn{q = 1-p}, and
\eqn{v = pq}. For a control, subtract the mean outcome among controls in
its stratum to obtain \eqn{w_i}. Write \eqn{d_i} for the degree of vertex
\eqn{i}. Set \eqn{f_i = w_i/d_i} for controls and \eqn{f_i = 0} for treated
vertices. For each vertex, including each treated vertex, let \eqn{b_i}
be the sum of \eqn{f_j} over its neighbors. Define
\deqn{U = \sum_i b_i^2, \qquad X_c = \sum_i d_i f_i^2.}{
U = sum(b^2), X_c = sum(d * f^2).}
A single treatment can enter several controls' exposures. Squaring the
neighbor totals accounts for this dependence.

Let \eqn{C} be the set of undirected edges joining two controls.
Count each such edge once and define
\deqn{H_c = 2\sum_{(i,j)\in C} f_i f_j, \qquad
T = \sum_{(i,j)\in C} (f_i^2+f_j^2).}{
H_c = 2 sum over C of f_i f_j, T = sum over C of (f_i^2 + f_j^2).}
The cross-products account for one unit's treatment entering a neighbor's
exposure while determining whether its own outcome is used.
The direct estimate of the score variance is
\deqn{\widehat V_D = vU + p^2 H_c.}{V_D = v U + p^2 H_c.}
It can be negative when outcomes on neighboring controls tend to lie on
opposite sides of their stratum means.

For the normalized estimate, put \eqn{\rho = H_c/T}{rho = H_c/T} if
\eqn{T > 0} and zero otherwise. The inequality
\eqn{2 |f_i f_j| \leq f_i^2 + f_j^2}{2 abs(f_i f_j) <= f_i^2 + f_j^2}
implies \eqn{|\rho| \leq 1}{abs(rho) <= 1}. The normalized estimate is
\deqn{\widehat V_N = v\left[\max\{U-pX_c, qX_c\rho^2\}
                    +pX_c(1+\rho)\right].}{
V_N = v [max(U - p X_c, q X_c rho^2) + p X_c (1 + rho)].}
The default uses the direct estimate at or below one half and the
normalized estimate above one half. Specify the rule before looking at
the outcomes. For the rescaled shuffle, the separate conditional shuffle
variance describes permutations of the observed controls' exposures.
}
\section{Two disjoint pairs}{
Join vertices 1 and 2, and vertices 3 and 4. Treat only vertex 4. The
three controls have outcomes 0, 0, and 3, and exposures 0, 0, and 1.
The centered outcomes are -1, -1, and 2, so the score is 2.
There is one edge between controls. Thus \eqn{U = X_c = 6},
\eqn{H_c = T = 2}, and \eqn{\rho = 1}{rho = 1}. When \eqn{p = 1/2},
the two variance estimates are 2 and 2.25. This example illustrates
the arithmetic. Four vertices give little basis for normal approximation.
}
\seealso{\code{\link{spillover_test}}}
\examples{
e <- rbind(c(1, 2), c(3, 4))
y <- c(0, 0, 3, NA)
z <- c(0, 0, 0, 1)
d <- spillover_test(y, z, 0.5, e, rule = "direct")
n <- spillover_test(y, z, 0.5, e, rule = "normalized")
c(score = d$score, direct = d$variance, normalized = n$variance)
stopifnot(isTRUE(all.equal(d$score, 2)),
          isTRUE(all.equal(d$variance, 2)),
          isTRUE(all.equal(n$variance, 2.25)))
}
\keyword{htest}
