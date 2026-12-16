## Posterior summaries and convergence diagnostics for a few long chains.

interval <- function(x, level = 0.95) stats::quantile(x, c((1 - level) / 2, 1 - (1 - level) / 2),
    names = FALSE)

## split R-hat (each chain cut in half; no rank normalisation)
split_rhat <- function(chains) {
  halves <- unlist(lapply(chains, function(x) {
    n <- length(x) %/% 2
    list(x[seq_len(n)], x[n + seq_len(n)])
  }), recursive = FALSE)
  n <- min(lengths(halves))
  halves <- lapply(halves, function(x) x[seq_len(n)])
  W <- mean(vapply(halves, stats::var, 0))
  B <- n * stats::var(vapply(halves, mean, 0))
  sqrt(((n - 1) / n * W + B / n) / W)
}

## effective sample size of one chain from an autoregressive estimate of the
## spectral density at zero: the method of coda::effectiveSize
ess <- function(x) {
  x <- as.numeric(x)
  if (stats::sd(stats::residuals(stats::lm(x ~ seq_along(x)))) < 1e-12) return(0)
  a <- stats::ar(x, aic = TRUE)
  length(x) * stats::var(x) / (a$var.pred / (1 - sum(a$ar))^2)
}

## Monte Carlo standard errors: of a mean from the ESS, of a quantile from batches
mcse_mean <- function(chains) stats::sd(unlist(chains)) / sqrt(sum(vapply(chains, ess, 0)))
mcse_quantile <- function(chains, prob, batches = 20L) {
  q <- unlist(lapply(chains, function(x) {
    m <- length(x) %/% batches
    vapply(seq_len(batches), function(b) stats::quantile(x[(b - 1L) * m + seq_len(m)], prob, names = FALSE),
        0)
  }))
  stats::sd(q) / sqrt(length(q))
}

## pointwise summaries of a surface (points x draws), in blocks to save memory
point_summary <- function(draws_of, n_points, block = 64L) {
  out <- NULL
  for (s in seq(1L, n_points, by = block)) {
    G <- draws_of(s:min(n_points, s + block - 1L))
    q <- apply(G, 1, interval)
    out <- rbind(out, data.frame(mean = rowMeans(G), sd = apply(G, 1, stats::sd), lo = q[1, ], hi = q[2, ]))
  }
  out
}
excludes_zero <- function(lo, hi) lo > 0 | hi < 0
