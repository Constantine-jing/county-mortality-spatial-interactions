## Joint-distribution test of the sampler (Supplementary Section S1.4). Synthetic data only.
##   Rscript --vanilla scripts/12_sampler_validation.R        (a few minutes)
##
## Draw y from the model given the parameters, then update the parameters by one iteration given y,
## and repeat. If an iteration preserves the posterior, the parameters keep their prior
## distribution, whose moments are known. Thirteen moments are compared. The negative control
## leaves the proposal ratio out of the Metropolis-Hastings steps and must fail: each prior p(x) is
## then replaced by a density proportional to p(x) / x.
## The priors here are proper with finite moments; they are not those of the analyses.
source(file.path("R", "setup.R"))
S <- list(nu = 1, n_iter = 1L, n_burn = 0L, prior_spatial = c(3, 2), prior_residual = c(3, 1),
    prior_smooth = c(3, 1), log_range_mean = log(0.3), log_range_sd = 0.4,
    kappa2 = 4, step_spatial = 0.6, step_residual = 0.6, step_range = 0.4, eps_ridge = 0.5, jitter = 1e-8)
set.seed(101)
n <- 30L
D <- pairdist(matrix(runif(2 * n), n, 2))
X <- matrix(runif(2 * n), n, 2)
b1 <- ls_build_one_full(X[, 1], M = 5)
b2 <- ls_build_one_full(X[, 2], M = 5)
int <- build_interaction(b1, b2)
H <- cbind(1, b1$W, b2$W, int$W_uv)
blocks <- list(first = c(list(columns = 2:5), main_effect_penalty(5L)),
    second = c(list(columns = 6:9), main_effect_penalty(5L)),
    interaction = c(list(columns = 10:25), interaction_penalty(int$K_uv, 5L, 5L)))
# second difference at the first three knots
first_row <- (matrix(c(1, -2, 1, 0, 0), 1) %*% ls_contrast_T(5L))[1, ]

inverse_gamma <- function(p) 1 / rgamma(1, p[1], rate = p[2])
mean_log <- function(p) log(p[2]) - digamma(p[1])
from_prior <- function() {
  s <- vapply(blocks, function(b) inverse_gamma(S$prior_smooth), 0)
  coef <- c(rnorm(1, 0, sqrt(S$kappa2)),
      unlist(lapply(seq_along(blocks),
      function(k) drop(backsolve(chol(blocks[[k]]$K / s[k] + S$eps_ridge * blocks[[k]]$ridge),
      rnorm(nrow(blocks[[k]]$K)))))))
  list(spatial_var = inverse_gamma(S$prior_spatial), residual_var = inverse_gamma(S$prior_residual),
      range = exp(rnorm(1, S$log_range_mean, S$log_range_sd)), smooth = s, coef = coef)
}
draw_y <- function(p) drop(H %*% p$coef +
    t(chol(p$spatial_var * matern_cor(D, p$range, 1) + (p$residual_var + S$jitter) * diag(n))) %*% rnorm(n))
moments <- function(p) {
  quad <- vapply(seq_along(blocks), function(k) {
    b <- p$coef[blocks[[k]]$columns]
    drop(t(b) %*% blocks[[k]]$K %*% b) / p$smooth[k]
  }, 0)
  c(log(p$spatial_var), log(p$residual_var), log(p$range), log(p$smooth), p$coef[1],
      sum(blocks$first$null * p$coef[2:5]), sum(blocks$interaction$null * p$coef[10:25]), quad,
      sum(first_row * p$coef[2:5])^2 / p$smooth[1])
}
known <- c("log spatial variance" = mean_log(S$prior_spatial),
    "log residual variance" = mean_log(S$prior_residual), "log range" = S$log_range_mean,
    "log smoothing variance, first effect" = mean_log(S$prior_smooth),
    "log smoothing variance, second effect" = mean_log(S$prior_smooth),
    "log smoothing variance, interaction" = mean_log(S$prior_smooth), "intercept" = 0,
    "linear trend, first effect" = 0, "bilinear term" = 0, "quadratic form, first effect" = 3,
    "quadratic form, second effect" = 3, "quadratic form, interaction" = 15,
    "first second difference, squared" = 1)
run <- function(sampler, sweeps, seed, burn = 500L) {
  set.seed(seed)
  p <- from_prior()
  out <- matrix(NA_real_, sweeps, length(known))
  for (i in seq_len(burn + sweeps)) {
    z <- sampler(draw_y(p), H, D, blocks, p, S)$draws
    p <- list(spatial_var = z$spatial_var, residual_var = z$residual_var, range = z$range,
        smooth = z$smooth[1, ], coef = z$coef[1, ])
    if (i > burn) out[i - burn, ] <- moments(p)
  }
  out
}
z_score <- function(x, expected, batches = 40L) {
  b <- colMeans(matrix(x, ncol = batches))
  (mean(x) - expected) / (stats::sd(b) / sqrt(batches))
}

x <- run(gibbs_sampler, 20000L, 201)
z <- vapply(seq_along(known), function(k) z_score(x[, k], known[k]), 0)
print(data.frame(moment = names(known), prior = round(known, 3), chain = round(colMeans(x), 3),
    z = round(z, 2), row.names = NULL), right = FALSE)
say("largest |z| over the 13 moments: %.2f (limit 4)", max(abs(z)))

no_ratio <- gibbs_sampler
body(no_ratio) <-
    parse(text = gsub("log\\(prop\\) - log\\((spatial_var|residual_var|range)\\)", "0",
    deparse(body(gibbs_sampler))))[[1]]
stopifnot(!identical(body(no_ratio), body(gibbs_sampler)))
x <- run(no_ratio, 6000L, 202)
wrong <- vapply(1:3, function(k) z_score(x[, k], known[k]), 0)
other <- c(mean_log(S$prior_spatial + c(1, 0)), mean_log(S$prior_residual + c(1, 0)),
    S$log_range_mean - S$log_range_sd^2)
as_expected <- vapply(1:3, function(k) z_score(x[, k], other[k]), 0)
say("without the proposal ratio: |z| against the stated priors %s (must exceed 6); against p(x)/x %s (limit 4)",
    paste(sprintf("%.1f", abs(wrong)), collapse = ", "),
    paste(sprintf("%.1f", abs(as_expected)), collapse = ", "))
ok <- max(abs(z)) < 4 && min(abs(wrong)) > 6 && max(abs(as_expected)) < 4
say(if (ok) "SAMPLER VALIDATION PASSED" else "SAMPLER VALIDATION FAILED")
if (!ok) quit(save = "no", status = 1L)
