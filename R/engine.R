# Computational engine from the paper's standalone R implementation.
# Only its top-level function is renamed here. See interface.R for the public API.
.spillover_core <- function(y, z, p, edges, strata = NULL,
                           rule = c("switch", "normalized", "direct"),
                           alternative = c("two.sided", "less", "greater"),
                           B = 0L, seed = NULL) {
  rule <- match.arg(rule)
  alternative <- match.arg(alternative)
  if (!is.numeric(p) || length(p) != 1L || !is.finite(p) || p <= 0 || p >= 1)
    stop("Provide the known assignment probability in (0, 1).")
  if (!is.numeric(B) || length(B) != 1L || !is.finite(B) || B < 0 ||
      B != floor(B) || B > .Machine$integer.max - 1L)
    stop("B must be a nonnegative whole number below the integer limit.")
  method <- if (rule == "switch") {
    if (p <= 0.5) "direct" else "normalized"
  } else rule
  if (method == "normalized") {
    fit <- normalized_spillover(y, z, p, edges, strata, alternative, B, seed)
  } else {
    if (is.null(edges)) stop("Supply an undirected edge list.")
    n <- length(z)
    if (n < 2L || !is.null(dim(z)) || !(is.numeric(z) || is.logical(z)) ||
        anyNA(z) || any(!(z %in% 0:1))) stop("z must be a binary vector.")
    control <- z == 0
    if (length(y) != n || !is.numeric(y) || !is.null(dim(y)) ||
        any(!is.finite(y[control]))) stop("Supply one finite outcome per control.")
    edges <- as.matrix(edges)
    if (!is.numeric(edges) || ncol(edges) != 2L || nrow(edges) < 1L ||
        any(!is.finite(edges)) || any(edges != floor(edges)) ||
        any(edges < 1 | edges > n)) stop("Use two columns of vertex IDs from 1 to n.")
    i <- c(edges[, 1L], edges[, 2L])
    d <- tabulate(i, nbins = n)
    if (is.null(strata)) strata <- d
    if (!is.atomic(strata) || !is.null(dim(strata)) || length(strata) != n ||
        anyNA(strata)) stop("Supply one prespecified, nonmissing stratum per vertex.")
    g <- match(strata, unique(strata))
    group <- split(which(control), g[control])

    # Each score and variance depends only on within-stratum differences.
    # Strip large offsets BEFORE taking the mean. In this case the values
    # have the same sign and differ by less than a factor of two, so this
    # subtraction is exact for the represented inputs (Sterbenz's lemma).
    y <- as.double(y)
    for (idx in group) {
      u <- y[idx]
      if (all(u == u[1L])) y[idx] <- 0
      else if (diff(range(u)) < max(abs(u))/16) y[idx] <- u - u[1L]
    }
    # Keep the same units in every stratum and in both reference calculations.
    # A power of two avoids additional rounding when squaring would underflow
    # or overflow. The low-level routine retains all graph checks.
    peak <- max(0, abs(y[control]))
    unit <- 1
    if (peak > 0 && (peak < 2^-64 || peak > 2^64)) {
      unit <- 2^min(1023, floor(log2(peak)))
      scaled <- y[control]/unit
      if (any(scaled*unit != y[control]))
        stop("Outcome range exceeds working precision. Recenter or use higher precision.")
      y[control] <- scaled
    }
    if (any(y[control] != 0 & abs(y[control]) < 2^-400))
      stop("Outcome range exceeds safe squaring precision. Recenter or use higher precision.")
    fit <- graph_spillover_test(y, z, p, edges = edges, strata = strata,
                                alternative = alternative,
                                variance_method = "analytical")
    fit$shuffle.p.value <- NA_real_
    fit$exceedances <- NA_integer_
    fit$B <- B
    if (B > 0 && (fit$variance <= 0 || fit$shuffle.variance <= 0)) {
      fit$shuffle.p.value <- 1
      fit$exceedances <- B
    } else if (B > 0) {
      j <- c(edges[, 2L], edges[, 1L])
      e <- rowsum(matrix(as.double(z[j]), ncol = 1L), i, reorder = TRUE)[, 1L] / d
      w <- x <- numeric(length(z))
      for (idx in group) {
        w[idx] <- y[idx] - mean(y[idx])
        x[idx] <- e[idx] - mean(e[idx])
      }
      active <- Filter(function(idx) any(w[idx] != 0) && any(x[idx] != 0), group)
      hits <- .jci_hits(w,x,active,sqrt(fit$shuffle.variance),sqrt(fit$variance),
                        fit$statistic,alternative,B,seed,
                        .jci_exact(y,z,p,edges,d,group,"direct"))
      fit$exceedances <- hits
      fit$shuffle.p.value <- (1 + hits) / (1 + B)
    }
    # Inference above uses working units. Report the original units when
    # representable, even when unit^2 itself would overflow or underflow.
    if (unit != 1) {
      linear <- c("score", "exposure.slope", "null.slope.se")
      quadratic <- c("variance", "shuffle.variance")
      fit$working <- c(list(unit = unit), fit[c(linear, quadratic)])
      issues <- character()
      for (key in c(linear, quadratic)) {
        value <- fit[[key]]
        if (is.na(value)) next
        result <- value * unit
        if (key %in% quadratic) result <- result * unit
        if (!is.finite(result) || (value != 0 && abs(result) < .Machine$double.xmin)) {
          issues <- c(issues, paste(key, "is outside the normal double range. Returned NA."))
          result <- NA_real_
        }
        fit[[key]] <- result
      }
      if (length(issues)) {
        fit$status <- paste(c(if (fit$status != "ok") fit$status, issues), collapse = " ")
        warning(fit$status, call. = FALSE)
      }
      fit$diagnostics <- issues
    }
  }
  fit$rule <- rule
  fit$estimator <- method
  fit
}

# Resolve numerically close comparisons using integers in base R.
# Inputs are the finite binary numbers supplied to R. Only the slow path
# uses this arithmetic. It has no effect on the permutation stream.
.jci_exact <- function(y, z, p, edges, d, groups, method) {
  # Signed base-2^18 digits, least significant first. Digits have magnitude
  # at most 2^18. The length limit keeps every convolution coefficient
  # below 4096 * 2^36 and therefore exactly representable in a double.
  base <- 2^18
  limit <- 4096L
  check <- function(n) {
    if (n > limit) stop("Exact comparison exceeded its digit limit. Use higher precision.")
  }
  carry <- function(x) {
    while (any(abs(x) > base/2)) {
      h <- round(x/base)
      x <- c(x-h*base,0) + c(0,h)
    }
    k <- max(1L,which(x!=0))
    check(k)
    x[seq_len(k)]
  }
  sgn <- function(x) sign(x[length(x)])
  add <- function(x,y) {
    if (length(x)<length(y)) return(add(y,x))
    i <- seq_along(y)
    x[i] <- x[i]+y
    carry(x)
  }
  mul <- function(x,y) {
    if (length(x)<length(y)) return(mul(y,x))
    if (sgn(y)==0) return(0)
    if (length(y)==1L) return(carry(x*y))
    a <- numeric(length(x)+length(y)-1L)
    for (i in which(y!=0)) {
      idx <- seq_along(x)+(i-1L)
      a[idx] <- a[idx]+x*y[i]
    }
    carry(a)
  }
  sq <- function(x) mul(x,x)
  total <- function(x) Reduce(add,x,init=0)
  prodz <- function(...) Reduce(mul,list(...),init=1)
  dot <- function(a,b) total(Map(mul,a,b))
  integer_digits <- function(x) {
    stopifnot(is.finite(x), x==trunc(x))
    v <- numeric()
    repeat {
      hi <- trunc(x/base)
      v <- c(v,x-hi*base)
      if (hi==0) break
      x <- hi
    }
    carry(v)
  }
  pow2 <- function(k) c(numeric(k%/%18),2^(k%%18))
  # Minimal power-of-two denominator for each input, including subnormals.
  dyadic <- function(x) {
    k <- 0
    if (x!=trunc(x)) {
      for (step in c(512,2^(9:0))) {
        u <- x*2^step
        if (u!=trunc(u)) {
          x <- u
          k <- k+step
        }
      }
      x <- 2*x
      k <- k+1
    }
    list(a=integer_digits(x), k=k)
  }
  # Quotients are rounded only for ordinary numeric reporting. Comparisons
  # below always use cross products, without a division or square root.
  ratio <- function(x,y) {
    if (sgn(x)==0) return(0)
    lead <- function(a) {
      i <- seq_len(min(4L,length(a)))
      sum(a[length(a)+1L-i]*base^(1-i))
    }
    r <- lead(x)/lead(y)
    k <- 18*(length(x)-length(y))
    if (abs(k)>1023) {
      step <- sign(k)*min(500,abs(k))
      r <- r*2^step
      k <- k-step
    }
    r <- r*2^k
    if (!is.finite(r) || abs(r)<.Machine$double.xmin)
      stop("Exact result outside working range. Recenter or use higher precision.")
    r
  }
  # Product of distinct positive denominators, and the quotient by each.
  denominators <- function(values) {
    vals <- unique(as.double(values))
    digits <- lapply(vals,integer_digits)
    common <- Reduce(mul,digits,init=1)
    quot <- lapply(seq_along(vals),function(i) Reduce(mul,digits[-i],init=1))
    list(all=common,by=quot[match(values,vals)])
  }
  n <- length(z)
  ids <- which(z==0)
  N <- lengths(groups)
  a <- edges[,1L]
  b <- edges[,2L]
  adj <- split(c(b,a),factor(c(a,b),levels=seq_len(n)))
  prob <- dyadic(p)
  P <- prob$a
  R <- pow2(prob$k)
  Q <- add(R,-P)
  ys <- lapply(as.double(y[ids]),dyadic)
  k <- max(0,vapply(ys,function(x) x$k,0))
  m <- denominators(N)
  h <- denominators(pmax(1,N-1))
  deg <- denominators(d[ids])
  # w, E, F are the control residual, exposure and degree-scaled residual
  # with respective common denominators 2^k M, D and H = 2^k M D.
  H <- prodz(pow2(k),m$all,deg$all)
  Y <- w <- E <- F <- rep(list(0),n)
  Y[ids] <- lapply(ys,function(x) mul(x$a,pow2(k-x$k)))
  E[ids] <- Map(function(i,v) mul(integer_digits(sum(z[adj[[i]]])),v),ids,deg$by)
  VP <- 0
  for (j in seq_along(groups)) {
    ix <- groups[[j]]
    if (length(ix)<2L) next
    avg <- mul(total(Y[ix]),m$by[[j]])
    w[ix] <- lapply(Y[ix],function(x) add(mul(x,m$all),-avg))
    # VP has denominator H^2 M L, L the common multiple for m_g-1.
    scatter <- add(mul(integer_digits(N[j]),dot(E[ix],E[ix])),-sq(total(E[ix])))
    VP <- add(VP,prodz(dot(w[ix],w[ix]),scatter,m$by[[j]],h$by[[j]]))
  }
  F[ids] <- Map(mul,w[ids],deg$by)
  S <- dot(w[ids],E[ids])
  den <- sq(R)
  if (method=="distance_two") {
    psi <- Map(function(u,e) mul(u,add(mul(e,R),-mul(P,deg$all))),w,E)
    V <- total(lapply(ids,function(i) {
      within <- unique(c(i,adj[[i]],unlist(adj[adj[[i]]],use.names=FALSE)))
      mul(psi[[i]],total(psi[within]))
    }))
  } else {
    AF <- lapply(adj,function(ix) total(F[ix]))
    U <- dot(AF,AF)
    C <- dot(F,AF)
    if (method=="normalized") {
      X <- total(Map(function(i) mul(integer_digits(d[i]),sq(F[[i]])),ids))
      T <- total(Map(function(i) mul(integer_digits(sum(z[adj[[i]]]==0)),sq(F[[i]])),ids))
      if (sgn(T)==0) T <- 1  # C is then zero and rho = C/T = 0.
      raw <- mul(add(mul(R,U),-mul(P,X)),sq(T))
      lower <- prodz(Q,X,sq(C))
      constrained <- if (sgn(add(raw,-lower))>=0) raw else lower
      V <- prodz(P,Q,add(constrained,prodz(P,X,add(T,C),T)))
      den <- prodz(den,R,sq(T))
    } else V <- mul(P,add(mul(Q,U),mul(P,C)))
  }
  # The target variance is V/(H^2 den). Compare the two signed scores
  # first. For equal signs compare their squares, reversing if negative.
  ml <- mul(m$all,h$all)
  left <- mul(V,ml)
  right <- prodz(sq(S),VP,den)
  active <- ids[vapply(w[ids],sgn,0)!=0]
  cache <- new.env(parent=emptyenv())
  # Cache repeated exposure patterns for discrete designs. Degrees and
  # integer treated counts identify each exposure without rounding.
  labels <- paste(d,vapply(adj,function(ix) sum(z[ix]),0))
  codes <- match(labels,labels)
  hit <- function(index,alternative) {
    if (sgn(V)<=0 || sgn(VP)<=0) stop("Inconsistent variance sign. Use higher precision.")
    key <- if (length(active)<=256) paste(c(alternative,codes[index[active]]),collapse=",") else NULL
    if (!is.null(key) && !is.null(cache[[key]])) return(cache[[key]])
    ref <- dot(w[active],E[index[active]])
    side <- switch(alternative,two.sided=abs,less=function(x) -x,greater=identity)
    a <- side(sgn(ref))
    b <- side(sgn(S))
    ok <- if (a!=b) a>b else a*sgn(add(mul(sq(ref),left),-right))>=0
    if (!is.null(key) && length(cache)<1024L) cache[[key]] <- ok
    ok
  }
  report <- function() list(score=ratio(S,H),variance=ratio(V,mul(sq(H),den)),
                            shuffle.variance=ratio(VP,mul(sq(H),ml)))
  list(hit=hit,report=report)
}

# The screening threshold requests recomputation rather than declaring a tie.
# The 'exact' argument is evaluated lazily once, only for a close comparison.
.jci_hits <- function(w,x,groups,sd.perm,sd0,statistic,alternative,B,seed,exact) {
  if (!is.null(seed)) {
    had <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
    if (had) saved <- get(".Random.seed",envir=.GlobalEnv)
    on.exit({
      if (had) assign(".Random.seed",saved,envir=.GlobalEnv)
      else if (exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE))
        rm(".Random.seed",envir=.GlobalEnv)
    },add=TRUE)
    set.seed(seed)
  }
  orient <- switch(alternative,two.sided=abs,greater=identity,less=function(t) -t)
  obs <- orient(statistic)
  if (!is.finite(obs)) stop("Nonfinite cutoff. Rescale the outcomes.")
  scale <- max(1,abs(obs),sum(abs(w))/min(sd0,sd.perm))
  index <- seq_along(w)
  hits <- 0L
  for (s in seq_len(B)) {
    for (ix in groups) index[ix] <- ix[sample.int(length(ix))]
    ref <- orient(sum(w*x[index])/sd.perm)
    close <- abs(ref-obs)<=sqrt(.Machine$double.eps)*max(scale,abs(ref))
    ok <- if (close) exact$hit(index,alternative) else ref>obs
    hits <- hits+as.integer(ok)
  }
  hits
}

# Direct implementation
# One-sided or two-sided graph-studentized score test for spillover onto controls.
# The network is fixed, simple and undirected, with no isolated vertices.
# Assignments are independent Bernoulli(p) with KNOWN common probability.
# The normal reference is asymptotic. For fixed p, a bounded maximum degree
# and a bounded number of prespecified strata, calibration follows as H grows.
# H is the reciprocal of the largest share of squared stratum-centered
# baseline outcomes. The default strata are exact degrees. User-supplied strata can
# mix degrees. The null permits arbitrary direct treatment effects.
#
# Supply edges as two integer columns (one undirected edge per row, vertex
# IDs 1,...,length(z)), OR supply a square 0/1 adjacency matrix. Supply one
# outcome per vertex; treated outcomes are ignored and may be NA.
# Prespecify variance_method: "analytical" uses the assignment moments;
# "distance_two" uses products of the observed null scores of vertices
# within two edges. variance.method identifies the estimator used for
# variance, variance.ratio, statistic, p.value, and null.slope.se.
# shuffle.variance is conditional on the observed controls and exposures.
# variance.ratio compares the estimated assignment variance to that value.
# exposure.slope is the OLS slope on exposure with stratum intercepts among
# controls. null.slope.se is its design-based standard error under the null
# of no spillover onto controls. Both require within-stratum exposure variation.
# The test is defined from the score even when the regression slope is undefined.
# When exposure is constant within every stratum, a positive variance and zero
# score give p = 1/2 one-sided or 1 two-sided. A nonpositive variance gives 1.
# Close cancellations trigger a recomputation using integer arithmetic.

graph_spillover_test <- function(y, z, p, edges = NULL, adjacency = NULL,
                                alternative = c("less", "greater", "two.sided"),
                                strata = NULL,
                                variance_method = c("analytical", "distance_two")) {
  alternative <- match.arg(alternative)
  variance_method <- match.arg(variance_method)
  n <- length(z)
  if (n < 2L || !is.null(dim(z)) || !(is.numeric(z) || is.logical(z)) ||
      anyNA(z) || any(!(z %in% c(0, 1)))) {
    stop("z must be a binary vector with at least two entries.")
  }
  control <- z == 0
  if (!is.numeric(y) || !is.null(dim(y)) || length(y) != n ||
      any(!is.finite(y[control]))) {
    stop("Supply one numeric outcome per vertex and a finite value for each control.")
  }
  if (!is.numeric(p) || length(p) != 1L || !is.finite(p) || p <= 0 || p >= 1) {
    stop("p must be the known common treatment probability, strictly between 0 and 1.")
  }
  if (is.null(edges) == is.null(adjacency)) {
    stop("Supply exactly one of edges or adjacency.")
  }
  if (!is.null(adjacency)) {
    if (!is.matrix(adjacency) || !(is.numeric(adjacency) || is.logical(adjacency)) ||
        !all(dim(adjacency) == c(n, n)) || anyNA(adjacency) ||
        any(!(adjacency %in% c(0, 1))) || any(diag(adjacency) != 0) ||
        any(adjacency != t(adjacency))) {
      stop("adjacency must be a symmetric binary n-by-n matrix with zero diagonal.")
    }
    edges <- which(upper.tri(adjacency) & adjacency != 0, arr.ind = TRUE)
  }
  edges <- as.matrix(edges)
  if (!is.numeric(edges) || ncol(edges) != 2L || nrow(edges) < 1L ||
      any(!is.finite(edges)) || any(edges != floor(edges)) ||
      any(edges < 1 | edges > n)) {
    stop("edges must have two columns of vertex IDs from 1 to n.")
  }
  a <- pmin(edges[, 1L], edges[, 2L])
  b <- pmax(edges[, 1L], edges[, 2L])
  if (any(a == b) || anyDuplicated(data.frame(a, b)) > 0L) {
    stop("Loops and repeated undirected edges are incompatible with a simple graph.")
  }
  node <- c(a, b)
  neighbor <- c(b, a)
  degree <- tabulate(node, nbins = n)
  if (any(degree == 0L)) stop("Each vertex must have positive degree.")
  if (is.null(strata)) strata <- degree
  if (!is.atomic(strata) || !is.null(dim(strata)) || length(strata) != n ||
      anyNA(strata)) stop("Supply one prespecified, nonmissing stratum per vertex.")
  group <- match(strata, unique(strata))

  q <- 1 - p
  v <- p * q
  r <- numeric(n)
  if (any(control)) {
    means <- ave(y[control], group[control], FUN = mean)
    r[control] <- (y[control] - means) / q
  }
  values <- cbind(z = as.numeric(z)[neighbor])
  if (variance_method == "analytical") {
    scaled <- r / degree
    values <- cbind(values, b = scaled[neighbor], abs_b = abs(scaled[neighbor]))
  }
  # Each vertex occurs in node. Numeric sorted groups return one row per vertex.
  sums <- rowsum(values, group = node, reorder = TRUE)
  exposure <- sums[, "z"] / degree
  score <- 0
  shuffle_variance <- 0
  exposure_ss <- 0
  for (idx in split(which(control), group[control])) {
    if (length(idx) > 1L) {
      outcome_ss <- sum((q * r[idx])^2)
      exposure_var <- var(exposure[idx])
      if (exposure_var > 0) {
        centered_exposure <- exposure[idx] - mean(exposure[idx])
        score <- score + q * sum(r[idx] * centered_exposure)
      }
      shuffle_variance <- shuffle_variance + outcome_ss * exposure_var
      exposure_ss <- exposure_ss + (length(idx) - 1L) * exposure_var
    }
  }

  if (variance_method == "analytical") {
    # With b = D^{-1}r, the diagonal inclusion correction cancels
    # the v^2 b'Db term. Compute the remaining expression directly.
    ab <- sums[, "b"]
    variance <- q^2 * v * sum(ab^2) + v^2 * sum(scaled * ab)
    abs_ab <- sums[, "abs_b"]
    absolute_sum <- q^2 * v * sum(abs_ab^2) + v^2 * sum(abs(scaled) * abs_ab)
    if (p==0.5 && all(degree==1L)) {
      # On a fair matching the quadratic form is a sum of squares.
      variance <- sum((q*r[a]+q*r[b])^2)/4
    }
  } else {
    psi <- (q * r) * (exposure - p)
    neighbors <- split(neighbor, node)
    pair_sums <- pair_abs_sums <- numeric(n)
    for (i in which(psi != 0)) {
      adjacent <- neighbors[[i]]
      within_two <- unique(c(adjacent, unlist(neighbors[adjacent], use.names = FALSE)))
      # Count each distinct pair in both orders, regardless of how many
      # paths reach it. The diagonal is already included in sum(psi^2).
      partners <- within_two[within_two > i]
      pair_sums[i] <- 2 * psi[i] * sum(psi[partners])
      pair_abs_sums[i] <- 2 * abs(psi[i]) * sum(abs(psi[partners]))
    }
    diagonal <- sum(psi^2)
    variance <- diagonal + sum(pair_sums)
    absolute_sum <- diagonal + sum(pair_abs_sums)
  }
  if (!is.finite(absolute_sum) || !is.finite(variance) ||
      !is.finite(score) || !is.finite(shuffle_variance)) {
    stop("The computed score or variance overflowed; rescale the outcomes.")
  }
  # A small signed difference of large terms can be real or an artifact.
  # Recover the sign before applying the nonpositive-variance rule.
  if ((absolute_sum>0 && abs(variance)<=sqrt(.Machine$double.eps)*max(degree)*absolute_sum) ||
      (variance_method=="analytical" && any(r!=0) && absolute_sum<.Machine$double.xmin)) {
    groups <- split(which(control),group[control])
    exact <- .jci_exact(y,z,p,edges,degree,groups,variance_method)$report()
    variance <- exact$variance
    score <- exact$score
    shuffle_variance <- exact$shuffle.variance
  }
  statistic <- NA_real_
  p_value <- 1
  if (variance > 0) {
    statistic <- score / sqrt(variance)
    p_value <- switch(alternative, less = pnorm(statistic),
                      greater = pnorm(statistic, lower.tail = FALSE),
                      two.sided = 2 * pnorm(-abs(statistic)))
  }
  list(score = score, variance = variance, shuffle.variance = shuffle_variance,
       exposure.slope = if (exposure_ss > 0) score / exposure_ss else NA_real_,
       null.slope.se = if (exposure_ss > 0 && variance > 0) sqrt(variance) / exposure_ss else NA_real_,
       variance.ratio = if (shuffle_variance > 0) variance / shuffle_variance else NA_real_,
       statistic = statistic,
       p.value = p_value, alternative = alternative, n = n, degree = sort(unique(degree)),
       n_controls = sum(control), n_strata = length(unique(group)),
       status = if (variance > 0) "ok" else
         "nonpositive variance estimate; test does not reject",
       variance.method = variance_method)
}

regular_graph_test <- function(y, z, p, edges = NULL, adjacency = NULL,
                               alternative = c("less", "greater", "two.sided"),
                               variance_method = c("analytical", "distance_two")) {
  fit <- graph_spillover_test(y, z, p, edges, adjacency, match.arg(alternative),
                              variance_method = match.arg(variance_method))
  if (length(fit$degree) != 1L) {
    stop("This graph is irregular. Use graph_spillover_test for degree-stratified inference.")
  }
  fit
}

# Normalized implementation
# Normalized variance for the design-based test of spillover onto controls.
# This function always uses the normalized estimator, at every supplied p.
# Base R only. Fixed simple undirected graph without isolated vertices.
# z is independent Bernoulli with common known probability p.
# A control's outcome is fixed under the null. Treated y values may be NA.
# The primary returned p.value uses the normalized analytical variance.
# Optional Monte Carlo rescaled shuffle with inclusive ties and plus-one rank.
# Use one prespecified rule and tail. Neither procedure is finite-sample exact.
# Sourcing this file defines the function and performs no computation.
#
# fit <- normalized_spillover(y, z, p=.75, edges=edges,
#                            alternative="two.sided", B=999, seed=3001)
# The score test remains defined when the slope is unavailable. A nonpositive
# required variance gives P=1. No observed-denominator cutoff is applied.
# Inputs are interpreted as represented in R. A diagnostic flags severe
# sensitivity or out-of-range quantities. See README.md.
# Set B=0 to omit shuffling. Row i of y and z represents vertex i.
# Edges must contain each undirected edge exactly once. Use integer IDs 1:n.
normalized_spillover <- function(y, z, p, edges, strata=NULL,
                                 alternative=c("two.sided","less","greater"),
                                 B=0L, seed=NULL) {
  alternative <- match.arg(alternative)
  n <- length(z)
  if (n<2 || !is.null(dim(z)) || !(is.numeric(z)||is.logical(z)) ||
      anyNA(z) || any(!(z %in% 0:1))) stop("z must be a binary vector.")
  control <- z==0
  if (length(y)!=n || !is.numeric(y) || !is.null(dim(y)) ||
      any(!is.finite(y[control]))) stop("Supply one finite outcome per control.")
  if (length(p)!=1 || !is.numeric(p) || !is.finite(p) || p<=0 || p>=1)
    stop("p must be a known common probability strictly between zero and one.")
  if (!is.numeric(B) || length(B)!=1 || !is.finite(B) || B<0 ||
      B!=floor(B) || B>.Machine$integer.max-1) stop("Invalid shuffle count.")
  edges <- as.matrix(edges)
  if (!is.numeric(edges) || ncol(edges)!=2 || nrow(edges)<1 ||
      any(!is.finite(edges)) || any(edges!=floor(edges)) ||
      any(edges<1 | edges>n)) stop("Use two columns of vertex IDs from 1 to n.")
  a <- pmin(edges[,1],edges[,2])
  b <- pmax(edges[,1],edges[,2])
  if (any(a==b) || anyDuplicated(data.frame(a,b))) stop("Self-loop or repeated edge.")
  i <- c(a,b)
  j <- c(b,a)
  degree <- tabulate(i,nbins=n)
  if (any(degree==0)) stop("All degrees must be positive.")
  if (is.null(strata)) strata <- degree
  if (!is.atomic(strata) || length(strata)!=n || !is.null(dim(strata)) ||
      anyNA(strata)) stop("Provide a prespecified nonmissing stratum for each vertex.")
  g <- match(strata,unique(strata))
  groups <- split(which(control),g[control])
  q <- 1-p
  v <- p*q
  eps <- .Machine$double.eps
  issues <- character()

  # Sum represented numbers as a floating-point expansion. In each step h+l
  # is the exact sum of a and b (FastTwoSum with |a| >= |b|). This preserves
  # small terms even when the leading terms later cancel.
  accurate_sum <- function(x) {
    x <- x[x!=0]
    if (!length(x)) return(0)
    if (all(x==trunc(x)) && sum(abs(x)) < 2^53) return(sum(x))
    parts <- numeric(48L)
    k <- 0L
    for (a in x) {
      m <- 0L
      if (k) for (r in seq_len(k)) {
        b <- parts[r]
        if (abs(a)<abs(b)) {
          tmp <- b
          b <- a
          a <- tmp
        }
        h <- a+b
        l <- b-(h-a)
        if (l!=0) {
          m <- m+1L
          parts[m] <- l
        }
        a <- h
      }
      if (a!=0) {
        m <- m+1L
        parts[m] <- a
      }
      k <- m
    }
    sum(parts[seq_len(k)])
  }
  center <- function(x) {
    if (all(x==x[1L])) return(numeric(length(x)))
    avg <- accurate_sum(x)/length(x)
    # TwoSum records the rounding error of x-avg componentwise. Recover
    # the small correction to avg before forming the final residuals.
    high <- x-avg
    z0 <- high-x
    low <- (x-(high-z0))+(-avg-z0)
    correction <- accurate_sum(c(high,low))/length(x)
    high+(low-correction)
  }
  binary_unit <- function(t) {
    if (t==0) 1 else 2^min(1023,floor(log2(t)))
  }
  # Remove constant groups before choosing the scale. Their outcomes
  # contribute zero even if their offsets are much larger than the rest.
  active <- Filter(function(ids) !all(y[ids]==y[ids[1L]]),groups)
  ids_active <- unlist(active,use.names=FALSE)
  unit <- binary_unit(max(0,abs(as.double(y[ids_active]))))
  w <- x <- numeric(n)
  treated <- rowsum(matrix(as.double(z[j]),ncol=1L),i,reorder=TRUE)[,1L]
  e <- treated/degree
  for (ids in groups) x[ids] <- center(e[ids])
  for (ids in active) {
    u <- y[ids]/unit
    if (any(u*unit!=y[ids]) || any(u!=0 & abs(u)<2^-900))
      stop("Outcome range exceeds safe centering precision. Recenter strata or use higher precision.")
    w[ids] <- center(u)
  }
  if (length(active) && all(w==0))
    stop("Outcome differences were lost in centering. Use higher precision.")
  if (max(abs(w))<.5 && any(w!=0)) {
    # This second power of two restores large common-offset cases.
    factor <- binary_unit(max(abs(w)))
    if (unit*factor==0) stop("Unable to represent the working scale. Rescale outcomes.")
    w <- w/factor
    unit <- unit*factor
  }
  dynamic <- Filter(function(ids) any(x[ids]!=0),active)
  vp <- 0
  for (ids in dynamic) {
    contribution <- sum(w[ids]^2)*sum(x[ids]^2)/(length(ids)-1)
    if (contribution<.Machine$double.xmin)
      stop("Unresolved within-stratum shuffle variance. Recenter or use higher precision.")
    vp <- vp+contribution
  }
  f <- w/degree
  Xc <- sum(degree*f^2)
  both <- control[a] & control[b]
  left <- f[a[both]]
  right <- f[b[both]]
  # Use a separate edge scale. T is zero exactly when every retained
  # endpoint has zero residual. Never classify a positive T as zero by
  # comparing its magnitude with Xc or with a fixed tolerance.
  edge_unit <- binary_unit(max(0,abs(left),abs(right)))
  l <- left/edge_unit
  h <- right/edge_unit
  den <- sum(l^2+h^2)
  fallback <- den==0
  plus <- if (fallback) 1 else min(2,sum((l+h)^2)/den)
  # Keep rho accurate near zero as well as keeping 1+rho accurate near
  # minus one. The expressions are algebraically identical.
  rho <- if (fallback) 0 else if (abs(plus-1)<.5) 2*accurate_sum(l*h)/den else plus-1
  if (!fallback && sqrt(den)*edge_unit<=64*eps*sqrt(Xc))
    issues <- c(issues,"The edge ratio is sensitive to rounding of the supplied outcomes.")
  # In every stratum the outcome residuals sum to zero. Consequently
  # S = -sum_CC(f_i+f_j). Use this identity near a vanishing denominator.
  # Elsewhere choose the exposure offset minimizing the absolute term sum.
  contribution <- function(ids) {
    ww <- w[ids]
    values <- cbind(ww*x[ids], ww*e[ids], -f[ids]*(degree[ids]-treated[ids]))
    accurate_sum(values[,which.min(colSums(abs(values)))])
  }
  score <- if (fallback) 0 else accurate_sum(vapply(dynamic,contribution,numeric(1)))

  # Separating the diagonal avoids a cancellation in U-p*Xc near p=1.
  # For vertices with at most one nonzero neighbor the off-diagonal part
  # of the squared total is exactly zero, including in an isolated matching.
  sums <- rowsum(cbind(f[j], f[j]^2, abs(f[j]), as.double(f[j]!=0)),
                 i,reorder=TRUE)
  if (p>.5) {
    shared <- sums[,4L]>1
    cross <- accurate_sum(sums[shared,1L]^2-sums[shared,2L])
    raw <- cross+q*Xc
  } else {
    raw <- sum(sums[,1L]^2)-p*Xc
  }
  lower <- q*Xc*rho^2
  inner <- max(raw,lower)+p*Xc*plus
  if (p>.5 && any(shared)) {
    # Detect loss of significance only when it can affect the maximum.
    budget <- 16*eps*max(degree[shared])*sum(sums[shared,3L]^2)
    if (raw+budget>=lower && inner<=budget)
      stop("Cancellation in the estimated variance is unresolved. Recompute in higher precision.")
    if (raw+budget>=lower && inner<1e6*budget)
      issues <- c(issues,"Cancellation may limit precision in the estimated variance.")
  } else if (p<=.5 && Xc>0) {
    # When treatments are extremely rare, cancellation in a neighbor
    # total or in rho can affect the much smaller variance on that graph.
    budget <- 16*eps*max(degree)*sqrt(sum(sums[,3L]^2))
    if (sqrt(inner)<=budget)
      stop("Cancellation in the estimated variance is unresolved. Recompute in higher precision.")
    if (sqrt(inner)<1e6*budget)
      issues <- c(issues,"Cancellation may limit precision in the estimated variance.")
  }
  if (any(!is.finite(c(Xc,raw,den,plus,score,vp,inner))) ||
      (any(w!=0) && (Xc<=0 || inner<=0)))
    stop("Unresolved variance in working units. Use higher precision.")
  # Work with standard deviations before squaring. The original units may
  # be too large or small to represent a variance as a normal double.
  sd0 <- sqrt(v)*sqrt(inner)
  if (inner>0 && sd0<.Machine$double.xmin)
    stop("Unresolved standard error in working units. Use higher precision.")
  # When a small rounding error in S can survive standardization, combine
  # terms BEFORE dividing by degree. For c_i = number of control neighbors
  # and a stratum of m controls, the degree-d contribution is
  # sum_i y_i [sum_{j:d_j=d} c_j - m*1{d_i=d} c_i] / (m*d).
  # All weights in brackets are integers. Use Dekker products and a second
  # quotient term to retain cancellations within and across degree groups.
  if (!fallback && sd0>0 && sd0<1e8*eps*sum(abs(w))) {
    product <- function(a,b) {
      ca <- (2^27+1)*a
      cb <- (2^27+1)*b
      ah <- ca-(ca-a)
      bh <- cb-(cb-b)
      al <- a-ah
      bl <- b-bh
      hi <- a*b
      lo <- (((ah*bh-hi)+ah*bl)+al*bh)+al*bl
      c(hi,lo)
    }
    terms <- lapply(dynamic,function(ids) {
      m <- as.double(length(ids))
      d <- degree[ids]
      nc <- d-treated[ids]
      u <- y[ids]/unit
      if (m*max(d)>2^53)
        stop("Integer score coefficients exceed double precision. Use higher precision.")
      unlist(lapply(unique(d[nc>0]),function(k) {
        counts <- nc*(d==k)
        numerator <- product(u,sum(counts)-m*counts)
        denom <- m*k
        hi <- accurate_sum(numerator)/denom
        lo <- accurate_sum(c(numerator,-product(hi,denom)))/denom
        c(hi,lo)
      }),use.names=FALSE)
    })
    score <- accurate_sum(unlist(terms,use.names=FALSE))
  }
  statistic <- if (sd0>0) score/sd0 else NA_real_
  if (sd0>0 && !is.finite(statistic))
    stop("Standardized statistic is out of range. Use higher precision.")
  prob <- if (sd0<=0) 1 else switch(alternative,
      two.sided=2*pnorm(-abs(statistic)), less=pnorm(statistic),
      greater=pnorm(statistic,lower.tail=FALSE))
  sim <- NA_real_
  hits <- NA_integer_
  if (B>0) {
    if (vp<=0 || sd0<=0) {
      sim <- 1
      hits <- B
    } else {
      hits <- .jci_hits(w,x,dynamic,sqrt(vp),sd0,statistic,alternative,B,seed,
                        .jci_exact(y,z,p,edges,degree,groups,"normalized"))
      sim <- (1+hits)/(B+1)
    }
  }
  qe <- sum(x^2)
  # Return the original units whenever they are representable. An unavailable
  # numeric report is never used to decide whether to reject or use rho=0.
  restore <- function(x,name,square=FALSE) {
    y <- x*unit
    if (square) y <- y*y
    if (!is.finite(y) || (x!=0 && abs(y)<.Machine$double.xmin)) {
      issues <<- c(issues,paste(name,"is outside the normal double range. Returned NA."))
      return(NA_real_)
    }
    y
  }
  actual <- restore(score,"Score")
  variance <- restore(sd0,"Variance",TRUE)
  vp_actual <- restore(sqrt(vp),"Shuffle variance",TRUE)
  den_actual <- restore(sqrt(den)*edge_unit,"Edge denominator",TRUE)
  slope <- if (qe>0) restore(score/qe,"Slope") else NA_real_
  se <- if (qe>0 && sd0>0) restore(sd0/qe,"Slope standard error") else NA_real_
  status <- if (sd0<=0) "No within-stratum outcome variation among controls" else
            if (fallback) "Edge ratio unavailable. Used rho = 0" else "ok"
  if (length(issues)) {
    status <- paste(c(if (status!="ok") status,issues),collapse=" ")
    warning(status,call.=FALSE)
  }
  list(score=actual,variance=variance,statistic=statistic,p.value=prob,
       shuffle.variance=vp_actual,shuffle.p.value=sim,exceedances=hits,B=B,
       n=n,n.controls=sum(control),strata=length(unique(g)),max.degree=max(degree),
       alternative=alternative,exposure.slope=slope,null.slope.se=se,
       edge.ratio=rho,edge.denominator=den_actual,controlled.edges=sum(both),
       used.fallback=fallback,lower.bound.active=raw<lower,status=status,
       diagnostics=issues,working=list(unit=unit,score=score,sd=sd0,
       shuffle.sd=sqrt(vp),edge.unit=edge_unit,edge.denominator=den))
}
