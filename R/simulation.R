## Design, responses and scores of the paired simulation.
##
## Thin support uses the scaled pilot covariates. Broad support replaces poverty and
## uninsurance by their normalised ranks. A replicate has one null and one signal
## response; both scales receive the same responses, and the signal response is the
## null response plus the interaction h.

source(file.path("config", "simulation.R"))

simulation_design <- function(pilot, C = SIMULATION) {
  X <- pilot$X
  U <- X
  for (j in c("poverty", "uninsurance")) U[, j] <- normalised_rank(X[, j])
  map <- list(poverty = rank_map(X[, "poverty"]), uninsurance = rank_map(X[, "uninsurance"]))
  centre <- apply(X, 2, stats::median)
  spread <- apply(X, 2, stats::IQR)
  h_unit <- function(x2, x3) tanh((x2 - centre[["poverty"]]) / spread[["poverty"]]) *
      tanh((x3 - centre[["uninsurance"]]) / spread[["uninsurance"]])
  r <- corners(C$comparison_ranks, C$comparison_ranks)
  thin <- data.frame(corner = r$corner, u = value_at_rank(map$poverty, r$u),
      v = value_at_rank(map$uninsurance, r$v))
  amplitude <- C$true_contrast / sum(CONTRAST * h_unit(thin$u, thin$v))
  h <- function(x2, x3) amplitude * h_unit(x2, x3)
  f <- list(function(x) C$multiplier * C$heights[["dispensing"]] *
      exp(-(x - C$hump[["centre"]])^2 / (2 * C$hump[["width"]]^2)),
      function(x) C$multiplier * C$heights[["poverty"]] *
      tanh((x - centre[["poverty"]]) / (1.5 * spread[["poverty"]])),
      function(x) C$multiplier * C$heights[["uninsurance"]] *
      tanh((x - centre[["uninsurance"]]) / (1.5 * spread[["uninsurance"]])),
      function(x) 0 * x)
  main <- vapply(seq_along(f), function(j) f[[j]](X[, j]), numeric(nrow(X)))
  mu <- C$null_mean - mean(Reduce(`+`, lapply(seq_along(f), function(j) main[, j])))
  g <- evaluation_grid()
  scale_of <- function(A, cr, to_x2, to_x3) {  # everything that depends on the covariate scale
    b <- main_effect_bases(A, C$knots)
    M <- cbind(1, b[[2]]$W, b[[3]]$W)
    MG <- cbind(1, b[[2]]$design_new(g[, "u"], "W", TRUE), b[[3]]$design_new(g[, "v"], "W", TRUE))
    h_obs <- h(to_x2(A[, 2]), to_x3(A[, 3]))
    h_grid <- h(to_x2(g[, "u"]), to_x3(g[, "v"]))
    S <- in_support(A[, 2], A[, 3], g[, "u"], g[, "v"])
    list(X = A, corners = cr, supported = S, M = M, M_grid = MG, qr_M = qr(M),
        h_projected = drop(h_grid - MG %*% qr.coef(qr(M), h_obs)))
  }
  same <- function(x) x
  out <- list(n = nrow(X), coords = pilot$coords, amplitude = amplitude, mu = mu, main = main,
      h = h(X[, 2], X[, 3]), main_functions = f,
      scale = list(thin = scale_of(X, thin, same, same),
      broad = scale_of(U, r, function(u) value_at_rank(map$poverty, u),
      function(u) value_at_rank(map$uninsurance, u))))
  got <- vapply(out$scale, function(s) sum(s$supported), 1L)
  if (!identical(got, C$supported_points)) stop("supported points ", paste(got, collapse = ", "),
      "; expected ", paste(C$supported_points, collapse = ", "))
  out
}

## the two responses of a replicate and the truth behind them
simulate_responses <- function(design, replicate, C = SIMULATION) {
  L <- chol(matern_cor(pairdist(design$coords), rho = C$range, nu = 1))
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(C$response_seed + replicate)
  b <- sqrt(C$spatial_var) * drop(crossprod(L, stats::rnorm(design$n)))
  e <- stats::rnorm(design$n, 0, sqrt(C$residual_var))
  mean_null <- design$mu + rowSums(design$main)
  null <- mean_null + b + e
  list(replicate = replicate, null = null, signal = null + design$h, mean_null = mean_null, b = b)
}
simulation_case <- function(design, responses, scenario, C = SIMULATION) {
  s <- C$scenarios[scenario, ]
  z <- design$scale[[s$scale]]
  list(name = s$name, scale = z, y = if (s$signal) responses$signal else responses$null,
      truth_contrast = if (s$signal) C$true_contrast else 0,
      truth_mean = responses$mean_null + if (s$signal) design$h else 0,
      truth_surface = if (s$signal) z$h_projected else numeric(length(z$supported)),
      data = list(y = if (s$signal) responses$signal else responses$null, X = z$X, coords = design$coords))
}

## Every surface, fitted or true, has its additive part at the counties removed and is then
## centred over the supported points or over the whole grid; scores use supported points.
project_surface <- function(scale, at_counties, at_grid, reference = "supported") {
  q <- as.matrix(at_grid) - scale$M_grid %*% qr.coef(scale$qr_M, as.matrix(at_counties))
  sweep(q, 2, colMeans(if (reference == "supported") q[scale$supported, , drop = FALSE] else q),
      "-")[scale$supported, , drop = FALSE]
}
score_surface <- function(case, at_counties, at_grid, coef_draws, reference = "supported") {
  z <- case$truth_surface
  truth <- z - mean(if (reference == "supported") z[case$scale$supported] else z)
  truth <- truth[case$scale$supported]
  W <- project_surface(case$scale, at_counties, at_grid, reference)
  s <- point_summary(function(i) W[i, , drop = FALSE] %*% coef_draws, nrow(W))
  c(rmse = sqrt(mean((s$mean - truth)^2)), coverage = mean(truth >= s$lo & truth <= s$hi),
      width = mean(s$hi - s$lo), exclude_zero = mean(excludes_zero(s$lo, s$hi)),
      any_exclusion = as.numeric(any(excludes_zero(s$lo, s$hi))))
}
score_county_mean <- function(case, fitted) {
  e <- fitted - case$truth_mean
  c(county_mean_rmse = sqrt(mean(e^2)), county_mean_offset = mean(e),
      county_mean_shape_rmse = sqrt(mean((e - mean(e))^2)))
}

## ---------------- spatial GAM ----------------
## Four starts (default Newton, BFGS, and Newton from 100 times and 1/100 of the first fit's
## smoothing parameters). Reported: the lowest REML score among the starts that converged.
fit_simulation_gam <- function(case, C = SIMULATION) {
  d <- data.frame(y = case$y, case$scale$X, case$data$coords)
  f <- stats::as.formula(C$gam_formula)
  check <- mgcv::gam(f, data = d, method = "REML", fit = FALSE)
  ti <- Filter(function(s) inherits(s, "tensor.smooth"), check$smooth)[[1]]
  if (ti$last.para - ti$first.para + 1L != 36L || ti$null.space.dim != 1L ||
      length(attr(ti, "del.index"))) stop("mgcv built another interaction basis; use mgcv 1.9-3.")
  run <- function(...) tryCatch(suppressWarnings(mgcv::gam(f, data = d, method = "REML", ...)),
      error = function(e) NULL)
  fits <- list(newton = run(), bfgs = run(optimizer = c("outer", "bfgs")))
  ref <- if (is.null(fits$newton)) fits$bfgs else fits$newton
  if (!is.null(ref)) {
    fits$sp_x100 <- run(in.out = list(sp = ref$sp * 100, scale = ref$sig2))
    fits$sp_div100 <- run(in.out = list(sp = ref$sp / 100, scale = ref$sig2))
  }
  ok <- Filter(function(m) !is.null(m) && isTRUE(m$converged) &&
      (is.null(m$outer.info$conv) || identical(m$outer.info$conv, "full convergence")), fits)
  if (!length(ok)) stop("no start converged")
  k <- which.min(vapply(ok, function(m) m$gcv.ubre[[1]], 0))
  list(fit = ok[[k]], start = names(ok)[k], converged = length(ok))
}
score_simulation_gam <- function(m, case, replicate, scenario, C = SIMULATION) {
  s <- gam_tensor(m, "2_3")
  i <- s$first.para:s$last.para
  g <- evaluation_grid()
  at <- function(u, v) {
    nd <- data.frame(dispensing = 0.5, poverty = u, uninsurance = v, age65 = 0.5, lon = mean(m$model$lon),
        lat = mean(m$model$lat))
    stats::predict(m, nd, type = "lpmatrix")[, i, drop = FALSE]
  }
  w <- drop(CONTRAST %*% at(case$scale$corners$u, case$scale$corners$v))
  est <- sum(w * stats::coef(m)[i])
  z <- stats::qnorm(0.975)
  se <- function(V) sqrt(drop(w %*% V[i, i] %*% w))
  p <- se(m$Vp)
  k <- if (is.null(m$Vc)) NA else se(m$Vc)
  set.seed(C$gam_draw_seed + 1000L * replicate + scenario)
  Z <- matrix(stats::rnorm(length(i) * C$gam_draws), length(i))
  V <- m$Vp[i, i]
  e <- eigen((V + t(V)) / 2, symmetric = TRUE)
  root <- e$vectors %*% (sqrt(pmax(e$values, 0)) * t(e$vectors))
  tm <- stats::predict(m, type = "terms")
  list(contrast = c(gam_est = est, gam_se_vp = p, gam_lo_vp = est - z * p, gam_hi_vp = est + z * p,
      gam_lo_vc = est - z * k, gam_hi_vc = est + z * k),
      surface = score_surface(case, stats::model.matrix(m)[, i], at(g[, "u"], g[, "v"]),
      stats::coef(m)[i] + root %*% Z),
      county_mean = score_county_mean(case,
      attr(tm, "constant") + rowSums(tm[, colnames(tm) != "s(lon,lat)", drop = FALSE])),
      interaction_edf = sum(m$edf[i]))
}

## ---------------- tables from the scores of each replicate ----------------
## contrasts: one row per scenario and replicate, with the columns of inputs/simulation_contrasts_by_replicate.csv
simulation_contrast_table <- function(x) do.call(rbind, lapply(SIMULATION$scenarios$name, function(s) {
  z <- x[x$scenario == s, ]
  n <- nrow(z)
  one <- function(method, est, lo, hi, cm, gs) data.frame(scenario = s, method = method, replicates = n,
      bias = mean(est - z$truth), bias_mcse = stats::sd(est) / sqrt(n), empirical_sd = stats::sd(est),
      rmse = sqrt(mean((est - z$truth)^2)), width = mean(hi - lo),
      covers_truth = sum(lo <= z$truth & hi >= z$truth), excludes_zero = sum(excludes_zero(lo, hi)),
      county_mean_rmse = mean(cm), surface_rmse = mean(gs))
  rbind(one("Bayesian", z$bayes_mean, z$bayes_lo, z$bayes_hi, z$bayes_county_mean_rmse, z$bayes_surface_rmse),
      one("GAM, Vp", z$gam_est, z$gam_lo_vp, z$gam_hi_vp, z$gam_county_mean_rmse, z$gam_surface_rmse),
      one("GAM, Vc", z$gam_est, z$gam_lo_vc, z$gam_hi_vc, z$gam_county_mean_rmse, z$gam_surface_rmse))
}))
## fitted signal contrast minus fitted null contrast of the same replicate
simulation_change_table <- function(x) do.call(rbind, lapply(c("thin", "broad"), function(k) {
  g <- function(s) {
    z <- x[x$scenario == paste0(k, s), ]
    z[order(z$replicate), ]
  }
  a <- g("_signal")
  b <- g("_null")
  stopifnot(identical(a$replicate, b$replicate))
  d <- list(Bayesian = a$bayes_mean - b$bayes_mean, GAM = a$gam_est - b$gam_est)
  do.call(rbind, lapply(names(d),
      function(m) data.frame(support = k, method = m, mean_change = mean(d[[m]]),
      mcse = stats::sd(d[[m]]) / sqrt(length(d[[m]])),
      attenuation = 1 - mean(d[[m]]) / SIMULATION$true_contrast)))
}))
simulation_reference_table <- function(r) do.call(rbind, lapply(SIMULATION$scenarios$name, function(s) {
  z <- r[r$scenario == s, ]
  do.call(rbind, lapply(c(supported = "S", full_grid = "G"),
      function(k) data.frame(scenario = s, reference = if (k == "S") "supported points" else "full grid",
      rmse = mean(z[[paste0(k, "_rmse")]]), width = mean(z[[paste0(k, "_width")]]),
      coverage_percent = 100 * mean(z[[paste0(k, "_coverage")]]),
      exclude_zero_percent = 100 * mean(z[[paste0(k, "_frac_flagged")]]),
      replicates_with_any_exclusion = sum(z[[paste0(k, "_any_flagged")]]), row.names = NULL)))
}))
## Bayesian minus GAM, paired by replicate (Table S11); the MCSE is sd / sqrt(20)
simulation_paired_table <- function(x) do.call(rbind, lapply(SIMULATION$scenarios$name, function(s) {
  z <- x[x$scenario == s, ]
  a <- z$bayes_mean - z$truth
  b <- z$gam_est - z$truth
  m <- function(d) c(mean(d), stats::sd(d) / sqrt(length(d)))
  d <- list(absolute_error = abs(a) - abs(b), squared_error = a^2 - b^2,
      width = (z$bayes_hi - z$bayes_lo) - (z$gam_hi_vp - z$gam_lo_vp),
      county_mean_rmse = z$bayes_county_mean_rmse - z$gam_county_mean_rmse,
      surface_rmse = z$bayes_surface_rmse - z$gam_surface_rmse)
  data.frame(scenario = s, measure = names(d), mean_difference = vapply(d, function(e) m(e)[1], 0),
      mcse = vapply(d, function(e) m(e)[2], 0), row.names = NULL)
}))
## county mean function, GAM surface and effect of the reference level (Tables S13 to S15)
simulation_function_table <- function(x, r) do.call(rbind, lapply(SIMULATION$scenarios$name, function(s) {
  z <- x[x$scenario == s, ]
  w <- r[r$scenario == s, ]
  d <- c(stats::setNames(lapply(c(outer(c("bayes_", "gam_"),
      c("county_mean_rmse", "county_mean_adjusted_rmse"), paste0)), function(k) z[[k]]),
      c(outer(c("bayes_", "gam_"), c("county_mean_rmse", "county_mean_adjusted_rmse"), paste0))),
      list(bayes_absolute_offset = abs(z$bayes_county_mean_offset),
      gam_absolute_offset = abs(z$gam_county_mean_offset), gam_surface_rmse = z$gam_surface_rmse,
      gam_surface_coverage = z$gam_surface_coverage, gam_surface_width = z$gam_surface_width,
      gam_surface_excluded = z$gam_surface_excluded,
      gam_any_exclusion = z$gam_surface_any_exclusion,
      gam_interaction_edf_is_1 = abs(z$gam_interaction_edf - 1) < 0.01, true_shift = w$shift_truth,
      shift_error = w$shift_mean - w$shift_truth, shift_sd = w$shift_sd))
  data.frame(scenario = s, measure = names(d), mean = vapply(d, mean, 0),
      mcse = vapply(d, function(e) stats::sd(e) / sqrt(length(e)), 0), row.names = NULL)
}))
