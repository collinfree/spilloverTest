\name{paired_network}
\alias{paired_network}
\docType{data}
\title{A synthetic experiment on ten disjoint pairs}
\description{
A small graph for learning the interface. The outcomes alternate between
zero and two, and six of the twenty units receive treatment.
}
\usage{data(paired_network)}
\format{A list with four components.
\describe{
  \item{y}{Outcomes in vertex order, \code{rep(c(0, 2), 10)}.}
  \item{z}{Assignments. Vertices 1, 3, 5, 7, 10 and 12 are treated.}
  \item{p}{Design probability 0.5.}
  \item{edges}{A ten-row matrix pairing vertex 1 with 2, 3 with 4, and so on.}
}}
\details{
This constructed assignment illustrates the input format and the two
reference distributions. The small number of pairs gives little assurance
about the normal approximation. This example is separate from the paper's
300-pair calculation.
}
\source{Synthetic example from the replication archive for Free (2026).}
\examples{
data(paired_network)
fit <- do.call(spillover_test, paired_network)
fit$estimator
fit$p.value
}
\keyword{datasets}
