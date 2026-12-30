# Rebuild the two synthetic examples. Run from the source directory with
# Rscript --vanilla data-raw/examples.R
paired_network <- list(
  y = rep(c(0, 2), 10),
  z = replace(numeric(20), c(1, 3, 5, 7, 10, 12), 1),
  p = 0.5,
  edges = matrix(as.double(1:20), ncol = 2, byrow = TRUE)
)
set.seed(4826, kind = "Mersenne-Twister", normal.kind = "Inversion",
         sample.kind = "Rejection")
ring_network <- list(
  y = rep(0:1, each = 60L),
  z = rbinom(120, 1, .75),
  p = .75,
  edges = cbind(1:120, c(2:120, 1L)),
  y_paired = rep(c(0L, 0L, 1L, 1L), 30L)
)
save(paired_network, file = "data/paired_network.rda", version = 3)
save(ring_network, file = "data/ring_network.rda", version = 3)
