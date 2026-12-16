## Sampling variances and residual diagnostics (Tables S25 to S27; Figures S3 and S4).
##   Rscript --vanilla scripts/08_residual_diagnostics.R
## Needs: 03_gam_models.R fit pilot and fit national; 04_sampling_variances.R; the chains of the
## fits `national` and `pilot`. Writes output/residuals/. Fits nothing.
##
## The intervals and ranges of Table S26 come from resampling. The published run drew them in a
## longer sequence of random numbers, so they agree here to Monte Carlo error, not digit by digit.
source(file.path("R", "setup.R"))
source(file.path("R", "gam.R"))
need_package("mgcv")
suppressPackageStartupMessages(library(mgcv))
SEED <- 20261114L
OUT <- file.path("output", "residuals")
q3 <- function(x) stats::quantile(x, c(0.5, 0.025, 0.975), names = FALSE)
for (s in c("pilot", "national")) if (!file.exists(f <- file.path("output", "gam",
    paste0(s, "_models.rds")))) stop(f, " is missing; run scripts/03_gam_models.R fit ", s, call. = FALSE)

decile <- function(x) as.integer(ceiling(10 * rank(x, ties.method = "first") / length(x)))
variance_ratio <- function(r, g) stats::var(r[g == 1]) / stats::var(r[g == 10])
bootstrap_ratio <- function(r, g, B = 2000L) {
  a <- r[g == 1]
  b <- r[g == 10]
  interval(replicate(B, stats::var(sample(a, replace = TRUE)) / stats::var(sample(b, replace = TRUE))))
}
## slope of the squared residual on a sampling variance, with the HC3 standard error
slope_hc3 <- function(r, v) {
  X <- cbind(1, v)
  f <- stats::lm.fit(X, r^2)
  XtXi <- solve(crossprod(X))
  h <- rowSums((X %*% XtXi) * X)
  c(slope = unname(f$coefficients[2]),
      se = sqrt((XtXi %*% crossprod(X * (f$residuals / (1 - h))) %*% XtXi)[2, 2]))
}
## Moran's I with equal weights on the eight nearest neighbours
morans_i <- function(r, coords, k = 8L) {
  D <- pairdist(coords)
  diag(D) <- Inf
  z <- r - mean(r)
  sum(z * apply(D, 1, function(d) mean(z[order(d)[seq_len(k)]]))) / sum(z^2)
}
truncated_variance <- function(mu) vapply(mu, function(m) {
  k <- 10:ceiling(max(m, 10) + 14 * sqrt(max(m, 10)) + 80)
  w <- stats::dpois(k, m)
  w <- w / sum(w)
  sum(w * (log(k) - sum(w * log(k)))^2)
}, 0)

## ---- deaths, sampling variances, leverage-adjusted GAM residuals
case <- lapply(c(pilot = "pilot", national = "national"), function(s) {
  x <- read_counties(s)
  m <- readRDS(file.path("output", "gam",
      paste0(s, "_models.rds")))[[if (s == "pilot") "pair_2_3" else "spatial_pair_2_3_tensor_first"]]
  stopifnot(identical(as.numeric(m$y), x$y))
  mu <- x$county$population * exp(as.numeric(m$fitted.values)) / 1e5
  list(x = x, deaths = x$county$deaths, py = x$county$population, fitted = as.numeric(m$fitted.values),
      mu = mu, v_obs = 1 / x$county$deaths, v_fit = 1 / mu, v_trunc = truncated_variance(mu),
      r = as.numeric(stats::residuals(m, type = "response")) / sqrt(1 - m$hat), edf = sum(m$edf),
      scale = m$sig2)
})

## ---- Table S26, Figure S3: observed statistics against two models for the rates.
## H0: constant variance. H1: constant variance plus Poisson variation, kept if at least 10 deaths.
calibrate <- function(z, replicates = 1000L) {
  n <- length(z$mu)
  s2 <- mean(z$r^2)
  extra <- max(s2 - mean(z$v_trunc), 0.005)
  g_mu <- decile(z$mu)
  g_py <- decile(z$py)
  slope <- function(r, v) unname(stats::lm.fit(cbind(1, v), r^2)$coefficients[2])
  stat <- function(r, deaths) {
    g <- decile(deaths)
    c(ratio_by_deaths = variance_ratio(r, g), ratio_by_expected_deaths = variance_ratio(r, g_mu),
        ratio_by_population = variance_ratio(r, g_py), slope_on_1_over_deaths = slope(r, 1 / deaths),
        slope_on_v_fitted = slope(r, z$v_fit), slope_on_v_truncated = slope(r, z$v_trunc),
        mean_residual_lowest_decile = mean(r[g == 1]),
        stats::setNames(tapply(r, g, stats::var), paste0("by_deaths_", 1:10)),
        stats::setNames(tapply(r, g_mu, stats::var), paste0("by_expected_", 1:10)))
  }
  H0 <- function() {
    y <- z$fitted + stats::rnorm(n, 0, sqrt(s2))
    stat(y - z$fitted, z$py * exp(y) / 1e5)
  }
  H1 <- function() {
    lam <- z$mu * exp(stats::rnorm(n, 0, sqrt(extra)))
    lo <- stats::ppois(9, lam)
    d <- pmax(stats::qpois(pmin(lo + (1 - lo) * stats::runif(n), 1 - 1e-15), lam), 10)
    stat(log(d / z$py * 1e5) - z$fitted, d)
  }
  sm <- function(M, h) stats::setNames(data.frame(rowMeans(M), apply(M, 1, stats::quantile, 0.05),
      apply(M, 1, stats::quantile, 0.95)), paste(h, c("mean", "q05", "q95"), sep = "_"))
  a <- replicate(replicates, H0())
  b <- replicate(replicates, H1())
  data.frame(statistic = rownames(a), observed = stat(z$r, z$deaths), sm(a, "H0"), sm(b, "H1"),
      row.names = NULL)
}
set.seed(SEED)
calibration <- do.call(rbind, lapply(names(case), function(s) cbind(sample = s, calibrate(case[[s]]))))
write_table(calibration, file.path(OUT, "gam_residual_calibration.csv"))
gam <- do.call(rbind, lapply(names(case), function(s) {
  z <- case[[s]]
  g <- decile(z$deaths)
  set.seed(SEED)
  ci <- bootstrap_ratio(z$r, g)
  sl <- lapply(list(z$v_obs, z$v_fit, z$v_trunc), function(v) slope_hc3(z$r, v))
  data.frame(sample = s, edf = z$edf, scale = z$scale, ratio = variance_ratio(z$r, g), ratio_lo = ci[1],
      ratio_hi = ci[2], slope_observed = sl[[1]][1], slope_observed_se = sl[[1]][2],
      slope_fitted = sl[[2]][1], slope_fitted_se = sl[[2]][2],
      slope_truncated = sl[[3]][1], slope_truncated_se = sl[[3]][2], morans_i = morans_i(z$r, z$x$coords),
      mean_lowest_decile = mean(z$r[g == 1]), mean_highest_decile = mean(z$r[g == 10]), row.names = NULL)
}))
write_table(gam, file.path(OUT, "gam_residuals.csv"))

## ---- Table S25, Table S27, Figure S4: the Bayesian fits
bayes <- bins <- shares <- NULL
for (s in c("national", "pilot")) {
  z <- case[[s]]
  x <- z$x
  n <- length(x$y)
  ch <- read_chains(s)
  H <- build_model(x, FITS[[s]]$settings)$H
  D <- pairdist(x$coords)
  g <- decile(z$deaths)
  one <- lapply(ch, function(k) {
    d <- k$draws
    nd <- length(d$range)
    r <- as.numeric(x$y - H %*% colMeans(d$coef) - k$spatial_effect$sum / nd)
    r <- r - mean(r)
    s2 <- mean(d$residual_var)
    Sig <- mean(d$spatial_var) * matern_cor(D, mean(d$range), 1) + diag(s2, n)
    di <- s2^2 * diag(chol2inv(chol(Sig + diag(1e-8, n))))
    i <- seq(10L, nd, by = 10L)
    E <- x$y - (H %*% t(d$coef[i, , drop = FALSE]) + k$spatial_effect$every_tenth)
    E <- sweep(E, 2, colMeans(E))
    list(r = r, d = di, pit = rowMeans(stats::pnorm(E / sqrt(outer(s2 - di, d$residual_var[i], "+")))),
        ratio = apply(E[g == 1, ], 2, stats::var) / apply(E[g == 10, ], 2, stats::var),
        residual_var = d$residual_var)
  })
  raw <- (one[[1]]$r + one[[2]]$r) / 2
  std <- raw / sqrt((one[[1]]$d + one[[2]]$d) / 2)
  per_draw <- c(one[[1]]$ratio, one[[2]]$ratio)
  covered <- {
    p <- (one[[1]]$pit + one[[2]]$pit) / 2
    p > 0.025 & p < 0.975
  }
  for (k in c("raw", "standardised")) {
    r <- if (k == "raw") raw else std
    set.seed(SEED)
    ci <- bootstrap_ratio(r, g)
    sl <- slope_hc3(r, z$v_fit)
    bayes <- rbind(bayes, data.frame(fit = s, residual = k, ratio = variance_ratio(r, g), ratio_lo = ci[1],
        ratio_hi = ci[2], slope_fitted = sl[1], slope_fitted_se = sl[2], morans_i = morans_i(r, x$coords),
        row.names = NULL))
  }
  p <- q3(per_draw)
  bayes <- rbind(bayes, data.frame(fit = s, residual = "each tenth draw", ratio = p[1], ratio_lo = p[2],
      ratio_hi = p[3], slope_fitted = NA, slope_fitted_se = NA, morans_i = NA))
  say("%s: the ratio exceeds 2 in %.1f%% of the draws; coverage over all counties %.3f", s,
      100 * mean(per_draw > 2), mean(covered))
  bins <- rbind(bins, data.frame(fit = s, decile = 1:10, counties = as.integer(table(g)),
      variance_standardised = as.numeric(tapply(std, g, stats::var)),
      coverage = as.numeric(tapply(covered, g, mean))))
  s2 <- c(one[[1]]$residual_var, one[[2]]$residual_var)
  for (v in c("v_obs", "v_fit", "v_trunc")) {
    above <- q3(1 - stats::ecdf(z[[v]])(s2))
    quarter <- q3(1 - stats::ecdf(z[[v]])(s2 / 4))
    rel <- q3(mean(z[[v]]) / s2)
    shares <- rbind(shares, data.frame(fit = s, variance = v, mean = mean(z[[v]]), maximum = max(z[[v]]),
        share_above = above[1], share_above_lo = above[2], share_above_hi = above[3],
        share_above_quarter = quarter[1], share_above_quarter_lo = quarter[2],
        share_above_quarter_hi = quarter[3], mean_over_residual_var = rel[1],
        mean_over_residual_var_lo = rel[2], mean_over_residual_var_hi = rel[3]))
  }
}
write_table(bayes, file.path(OUT, "bayesian_residuals.csv"))
write_table(bins, file.path(OUT, "bayesian_residuals_by_decile.csv"))
write_table(shares, file.path(OUT, "sampling_variances.csv"))
d <- case$national$deaths
say("national deaths: %s; fewer than 20 in %d, at most 13 in %d, fewer than 10 expected in %d",
    paste(stats::quantile(d, c(0, .1, .25, .5, .75, .9, 1), names = FALSE), collapse = ", "), sum(d < 20),
    sum(d <= 13), sum(case$national$mu < 10))
op <- options(digits = 4, width = 200)
print(shares, row.names = FALSE)
print(gam, row.names = FALSE)
print(calibration[!grepl("^by_", calibration$statistic), ], row.names = FALSE)
print(bayes, row.names = FALSE)
print(bins, row.names = FALSE)
options(op)
