## Derives the main reported results from the compact files in inputs/ and compares them with
## config/published_values.csv. Base R. Fits nothing and needs no county data.

CHECK_FILES <- list(
    "national_poverty_uninsurance_draws.csv.gz" = list(rows = 72000L,
    columns = c("chain", "log_rr_low_uninsurance", "log_rr_high_uninsurance",
    "interaction_smoothing_variance", "log_contrast_grid_quartiles",
    "log_contrast_grid_10th_90th", "residual_variance", "spatial_variance", "spatial_range")),
    "national_dispensing_poverty_draws.csv.gz" = list(rows = 112000L,
    columns = c("chain", "log_contrast", "interaction_smoothing_variance", "log_contrast_grid_quartiles",
    "log_contrast_grid_10th_90th",
    "residual_variance", "spatial_variance", "spatial_range")),
    "national_surface_points.csv" = list(rows = 224L, key = "grid_point",
    columns = c("grid_point", "poverty_pct", "uninsurance_pct", "county_lo", "county_hi", "supported_lo",
    "supported_hi", "full_grid_lo", "full_grid_hi",
    "posterior_mean", "posterior_sd", "counties_within_0.05", "counties_within_0.075", "counties_within_0.10",
    "unequal_precision_lo", "unequal_precision_hi", "unequal_precision_mean", "unequal_precision_sd")),
    "national_reference_levels.csv" = list(rows = 3L, key = "reference",
    columns = c("reference", "points", "median_width", "median_width_chain1", "median_width_chain2",
    "exclude_zero", "exclude_zero_chain1", "exclude_zero_chain2")),
    "surface_means_by_chain.csv" = list(rows = 224L + 207L + 299L, key = c("fit", "grid_point"),
    columns = c("fit", "grid_point", "chain1_mean", "chain2_mean", "pooled_mean")),
    "national_knot_sensitivity_draws.csv.gz" = list(rows = 72000L,
    columns = c("chain", "log_rr_low_uninsurance", "log_rr_high_uninsurance",
    "interaction_smoothing_variance", "log_contrast_grid_quartiles",
    "log_contrast_grid_10th_90th", "residual_variance", "spatial_variance", "spatial_range")),
    "knot_sensitivity_surface_points.csv" = list(rows = 224L, key = "grid_point",
    columns = c("grid_point", "supported_lo", "supported_hi", "posterior_mean", "posterior_sd",
    "chain1_mean", "chain2_mean")),
    "unequal_precision_summary.csv" = list(rows = 8L, key = "quantity", gaps = TRUE,
    columns = c("quantity", "mean", "median", "lo", "hi", "probability_negative", "ess_chain1", "ess_chain2",
    "split_rhat")),
    "simulation_contrasts_by_replicate.csv" = list(rows = 80L, key = c("scenario", "replicate"),
    columns = c("scenario", "replicate", "truth", "bayes_mean", "bayes_lo", "bayes_hi", "gam_est",
    "gam_lo_vp", "gam_hi_vp", "gam_lo_vc", "gam_hi_vc",
    "bayes_county_mean_rmse", "gam_county_mean_rmse", "bayes_surface_rmse", "gam_surface_rmse")),
    "simulation_surfaces_by_replicate.csv" = list(rows = 80L, key = c("scenario", "replicate"),
    columns = c("scenario", "replicate", "cells", "S_rmse", "S_coverage", "S_width", "S_frac_flagged",
    "S_any_flagged", "G_rmse", "G_coverage", "G_width", "G_frac_flagged", "G_any_flagged")))

## stops on a missing file or column, a wrong number of rows, a repeated key or a missing value
read_check_input <- function(name, dir) {
  f <- file.path(dir, name)
  want <- CHECK_FILES[[name]]
  if (!file.exists(f)) stop("required input missing: ", f, call. = FALSE)
  x <- utils::read.csv(if (grepl("gz$", f)) gzfile(f) else f, check.names = FALSE, stringsAsFactors = FALSE)
  gone <- setdiff(want$columns, names(x))
  if (length(gone)) stop(name, ": missing columns ", paste(gone, collapse = ", "), call. = FALSE)
  if (nrow(x) != want$rows) stop(sprintf("%s: %d rows, expected %d", name, nrow(x), want$rows), call. = FALSE)
  if (!is.null(want$key) && anyDuplicated(x[want$key])) stop(name, ": repeated ",
      paste(want$key, collapse = " and "), call. = FALSE)
  if (!isTRUE(want$gaps) && anyNA(x[want$columns])) stop(name, ": missing values", call. = FALSE)
  x
}

## Every derived quantity, as a named vector. Full precision is kept until the comparison.
derive_quick_check <- function(dir = "inputs") {
  x <- stats::setNames(lapply(names(CHECK_FILES), read_check_input, dir = dir), names(CHECK_FILES))
  out <- numeric(0)
  add <- function(id, value, part = NULL) {
    names(value) <- if (is.null(part)) id else paste(id, part, sep = "_")
    out <<- c(out, value)
  }
  fail <- function(...) stop(..., call. = FALSE)
  est <- c("mean", "lo", "hi")
  ## mean, median, interval, effective sample sizes and split R-hat of the variances and the range
  diagnose <- function(w, tag) for (k in c("residual_variance", "spatial_variance", "spatial_range",
      "interaction_smoothing_variance")) {
    v <- split(w[[k]], w$chain)
    add(paste(tag, k, sep = "_"), c(mean(w[[k]]), stats::median(w[[k]]), interval(w[[k]]), ess(v[[1]]),
        ess(v[[2]]), split_rhat(lapply(v, log))),
        c("mean", "median", "lo", "hi", "ess1", "ess2", "split_rhat"))
  }

  ## ---- national poverty-uninsurance model: 2 x 36,000 draws
  w <- x[["national_poverty_uninsurance_draws.csv.gz"]]
  if (!identical(as.integer(table(w$chain)),
      c(36000L, 36000L))) fail("the two chains must have 36,000 draws each")
  lo <- w$log_rr_low_uninsurance
  hi <- w$log_rr_high_uninsurance
  # the ratio of rate ratios is formed within each draw
  d <- hi - lo
  for (k in c("pooled", "chain1", "chain2")) {
    i <- if (k == "pooled") rep(TRUE, nrow(w)) else w$chain == as.integer(substr(k, 6, 6))
    for (q in c("rr_low", "rr_high", "rr_ratio")) {
      l <- switch(q, rr_low = lo, rr_high = hi, rr_ratio = d)[i]
      add(paste(q, k, sep = "_"), c(stats::median(exp(l)), interval(exp(l)), exp(mean(l)), mean(l > 0)),
          c("median", "lo", "hi", "exp_mean_log", "probability_above_1"))
    }
  }
  contrasts <- list(quartiles = d, grid_quartiles = w$log_contrast_grid_quartiles,
      grid_10th_90th = w$log_contrast_grid_10th_90th)
  for (k in names(contrasts)) {
    v <- contrasts[[k]]
    add(paste0("contrast_", k), c(mean(v), interval(v), stats::sd(v), exp(mean(v)), mean(v < 0),
        stats::median(v)), c(est, "sd", "exp_mean", "probability_negative", "median"))
  }
  ## other scales b of the IG(1, b) prior: weight of a draw = ratio of the two prior densities at its smoothing variance
  b0 <- 0.005
  weighted_quantile <- function(v, weight, p) {
    o <- order(v)
    v[o][which(cumsum(weight[o]) >= p)[1]]
  }
  for (k in c("smaller", "larger")) {
    b <- if (k == "smaller") b0 / 1.5 else b0 * 1.5
    a <- b / b0 * exp(-(b - b0) / w$interaction_smoothing_variance)
    a <- a / sum(a)
    add(paste0("prior_", k), c(sum(a * d),
        exp(c(sum(a * d), weighted_quantile(d, a, 0.025), weighted_quantile(d, a, 0.975))), sum(a[d < 0])),
        c("mean", "ratio", "ratio_lo", "ratio_hi", "probability_negative"))
  }
  diagnose(w, "f8")
  add("f8_contrast_split_rhat", split_rhat(split(d, w$chain)))

  ## ---- national dispensing-poverty model: 2 x 56,000 draws
  y <- x[["national_dispensing_poverty_draws.csv.gz"]]
  if (!identical(as.integer(table(y$chain)),
      c(56000L, 56000L))) fail("the two chains must have 56,000 draws each")
  for (k in c("log_contrast", "log_contrast_grid_quartiles", "log_contrast_grid_10th_90th")) {
    v <- y[[k]]
    add(sub("log_contrast", "dispensing_contrast", k), c(mean(v), interval(v), mean(v < 0)),
        c(est, "probability_negative"))
  }
  add("dispensing_ratio", exp(c(mean(y$log_contrast), interval(y$log_contrast))), est)
  diagnose(y, "f10")

  ## ---- 224 supported grid points, aligned by grid_point
  g <- x[["national_surface_points.csv"]]
  end <- function(r, side) g[[paste(r, side, sep = "_")]]
  flag <- function(r) excludes_zero(end(r, "lo"), end(r, "hi"))
  width <- function(r) stats::median(end(r, "hi") - end(r, "lo"))
  county <- flag("county")
  supported <- flag("supported")
  unequal <- flag("unequal_precision")
  add("points", length(unique(g$grid_point)))
  for (r in c("county", "supported", "full_grid", "unequal_precision"))
  add(r, c(sum(flag(r)), sum(end(r, "lo") > 0), sum(end(r, "hi") < 0), width(r)),
      c("excluded", "above", "below", "width"))
  ## another reference, same fit
  add("references", c(sum(county & supported), sum(county & !supported), sum(!county & supported),
      sum(!county & !supported), sum(county != supported), sum(supported) - sum(county)),
      c("both", "county_only", "supported_only", "neither", "status_changed", "net_change"))
  ## another fit (unequal precision), same reference
  add("precision", c(sum(supported & unequal), sum(supported & !unequal), sum(!supported & unequal),
      sum(supported != unequal)), c("both", "main_only", "unequal_only", "status_changed"))
  add("precision_surface", c(stats::cor(g$posterior_mean, g$unequal_precision_mean),
      stats::median(g$unequal_precision_sd / g$posterior_sd), max(abs(g$posterior_mean) / g$posterior_sd),
      max(abs(g$unequal_precision_mean) / g$unequal_precision_sd),
      max(abs(g$unequal_precision_mean - g$posterior_mean))),
      c("correlation", "sd_ratio", "largest_standardised_main", "largest_standardised_unequal",
      "largest_change"))
  for (r in c("0.05", "0.075", "0.10")) for (m in c(5, 10)) {
    keep <- g[[paste0("counties_within_", r)]] >= m
    add(sprintf("filter_%s_%d", r, m),
        c(sum(keep), sum(supported & keep), 100 * sum(supported & keep) / sum(keep)),
        c("points", "excluded", "percent"))
  }
  h <- x[["national_reference_levels.csv"]]
  if (!setequal(h$reference, c("county", "supported",
      "full_grid"))) fail("national_reference_levels.csv: unexpected references")
  for (i in seq_len(3)) {
    r <- h$reference[i]
    if (h$exclude_zero[i] != sum(flag(r)) ||
        abs(h$median_width[i] -
        width(r)) > 1e-8) fail("national_reference_levels.csv and national_surface_points.csv disagree")
    add(paste0(r, "_by_chain"),
        as.numeric(h[i, c("median_width_chain1", "median_width_chain2", "exclude_zero_chain1",
        "exclude_zero_chain2")]), c("width1", "width2", "excluded1", "excluded2"))
  }

  ## ---- posterior mean surfaces by chain, each centred over its supported points
  z <- x[["surface_means_by_chain.csv"]]
  for (k in c("national", "national_dispensing", "expansion")) {
    v <- z[z$fit == k, ]
    if (max(abs(colMeans(v[c("chain1_mean", "chain2_mean", "pooled_mean")]))) > 1e-10 ||
        max(abs((v$chain1_mean + v$chain2_mean) / 2 - v$pooled_mean)) > 1e-10)
    fail("surface_means_by_chain.csv is inconsistent for ", k)
    add(paste0("surface_", k), c(nrow(v), stats::cor(v$chain1_mean, v$chain2_mean),
        max(abs(v$chain1_mean - v$chain2_mean)), diff(range(v$pooled_mean))),
        c("points", "correlation", "largest_difference", "range"))
  }
  v <- z[z$fit == "national", ]
  if (!identical(v$grid_point, g$grid_point) ||
      max(abs(v$pooled_mean -
      g$posterior_mean)) > 1e-10) fail("the two files with the national surface disagree")

  ## ---- knot-sensitivity fit (F12): ten instead of 12 uninsurance knots, all else as the main fit
  ## (F8); 2 x 36,000 draws. The main fit stays the primary analysis.
  w12 <- x[["national_knot_sensitivity_draws.csv.gz"]]
  if (!identical(as.integer(table(w12$chain)),
      c(36000L, 36000L))) fail("the two chains of the knot-sensitivity fit must have 36,000 draws each")
  d12 <- w12$log_rr_high_uninsurance - w12$log_rr_low_uninsurance
  c12 <- split(d12, w12$chain)
  add("f12_contrast_quartiles", c(mean(d12), interval(d12), stats::sd(d12), exp(mean(d12)), mean(d12 < 0)),
      c(est, "sd", "exp_mean", "probability_negative"))
  add("f12_ratio", exp(interval(d12)), c("lo", "hi"))
  add("f12_contrast_mcse", c(mcse_mean(c12), mcse_quantile(c12, 0.025), mcse_quantile(c12, 0.975)), est)
  for (q in c("low", "high")) {
    l <- exp(w12[[sprintf("log_rr_%s_uninsurance", q)]])
    add(paste0("f12_rr_", q), c(stats::median(l), interval(l)), c("median", "lo", "hi"))
  }
  for (q in c("grid_quartiles", "grid_10th_90th")) {
    v <- w12[[paste0("log_contrast_", q)]]
    add(paste0("f12_contrast_", q), c(mean(v), interval(v)), est)
  }
  diagnose(w12, "f12")
  ## change against the main fit at the same comparison levels
  add("f12_change", c(mean(d12) - mean(d), (mean(d12) - mean(d)) / stats::sd(d),
      diff(interval(d12)) / diff(interval(d))), c("mean", "in_main_sd", "width_ratio"))
  ## its surface at the same 224 points, centred over them
  s12 <- x[["knot_sensitivity_surface_points.csv"]]
  if (!identical(s12$grid_point, g$grid_point)) fail("the surface files of the two knot choices are not aligned")
  if (max(abs(colMeans(s12[c("chain1_mean", "chain2_mean", "posterior_mean")]))) > 1e-10 ||
      max(abs((s12$chain1_mean + s12$chain2_mean) / 2 - s12$posterior_mean)) > 1e-10)
  fail("knot_sensitivity_surface_points.csv is inconsistent")
  knots <- excludes_zero(s12$supported_lo, s12$supported_hi)
  add("f12_surface", c(sum(knots), stats::median(s12$supported_hi - s12$supported_lo), range(s12$posterior_mean),
      stats::cor(s12$chain1_mean, s12$chain2_mean), max(abs(s12$chain1_mean - s12$chain2_mean))),
      c("excluded", "width", "min", "max", "correlation", "largest_difference"))
  ## distance of the nearer interval end from zero, in posterior standard deviations
  nearer <- function(lo, hi, sd) pmin(abs(lo), abs(hi)) / sd
  differ <- supported != knots
  add("f12_against_main", c(sum(supported & knots),
      sum(supported & knots & sign(g$posterior_mean) == sign(s12$posterior_mean)), sum(supported & !knots),
      sum(!supported & knots), sum(differ), stats::cor(g$posterior_mean, s12$posterior_mean),
      max(abs(s12$posterior_mean - g$posterior_mean)),
      max(pmax(nearer(g$supported_lo, g$supported_hi, g$posterior_sd),
      nearer(s12$supported_lo, s12$supported_hi, s12$posterior_sd))[differ]),
      sum(s12$posterior_sd < g$posterior_sd), stats::median(s12$posterior_sd / g$posterior_sd)),
      c("both", "both_same_sign", "main_only", "knots_only", "status_changed", "correlation", "largest_change",
      "nearer_end", "sd_smaller", "sd_ratio"))
  ## the two points of the main fit described in Section S4.2: largest absolute mean overall, and
  ## among points with at least ten counties within 0.075
  dense <- which(g$counties_within_0.075 >= 10)
  at <- c(overall = which.max(abs(g$posterior_mean)), supported = dense[which.max(abs(g$posterior_mean[dense]))])
  for (q in names(at)) add(paste0("f12_extreme_", q),
      as.numeric(s12[at[[q]], c("posterior_mean", "supported_lo", "supported_hi")]), est)

  ## ---- unequal-precision fit: values stored when its chains were summarised
  u <- x[["unequal_precision_summary.csv"]]
  row <- function(k) {
    i <- which(u$quantity == k)
    if (length(i) != 1L) fail("unequal_precision_summary.csv: no row for ", k)
    u[i, ]
  }
  for (k in c("residual_var", "spatial_var", "range", "interaction_smoothing_var", "contrast quartiles",
      "contrast grid_nearest_quartiles", "contrast grid_nearest_10th_90th")) {
    v <- row(k)
    tag <- paste0("unequal_", gsub(" ", "_", k))
    add(tag, as.numeric(v[c("mean", "median", "lo", "hi", "ess_chain1", "ess_chain2", "split_rhat")]),
        c("mean", "median", "lo", "hi", "ess1", "ess2", "split_rhat"))
    if (grepl("^contrast", k)) add(tag, v$probability_negative, "probability_negative")
  }
  add("unequal_ratio", exp(as.numeric(row("contrast quartiles")[est])), est)
  add("unequal_surface_split_rhat", row("largest split R-hat of the surface")$split_rhat)

  ## ---- simulation: 20 paired replicates in each scenario
  b <- x[["simulation_contrasts_by_replicate.csv"]]
  r <- x[["simulation_surfaces_by_replicate.csv"]]
  scenarios <- c("thin_null", "thin_signal", "broad_null", "broad_signal")
  for (z in list(b, r)) if (!all(vapply(scenarios,
      function(s) identical(sort(as.integer(z$replicate[z$scenario == s])), 1:20), TRUE)))
  fail("the simulation files must hold replicates 1 to 20 of each scenario")
  if (!identical(b$truth, ifelse(grepl("signal", b$scenario), 0.25,
      0))) fail("simulation: unexpected true contrasts")
  for (s in scenarios) {
    v <- b[b$scenario == s, ]
    h <- v$truth
    one <- function(tag, e, lo, hi, cm, gs) add(paste("sim", s, tag, sep = "_"),
        c(mean(e - h), sqrt(mean((e - h)^2)), mean(hi - lo), sum(lo <= h & hi >= h),
        sum(excludes_zero(lo, hi)), mean(cm), mean(gs)),
        c("bias", "rmse", "width", "covers_truth", "excludes_zero", "county_mean_rmse", "surface_rmse"))
    one("bayes", v$bayes_mean, v$bayes_lo, v$bayes_hi, v$bayes_county_mean_rmse, v$bayes_surface_rmse)
    one("gam", v$gam_est, v$gam_lo_vp, v$gam_hi_vp, v$gam_county_mean_rmse, v$gam_surface_rmse)
    add(paste("sim", s, "gam_vc", sep = "_"),
        c(sum(v$gam_lo_vc <= h & v$gam_hi_vc >= h), sum(excludes_zero(v$gam_lo_vc, v$gam_hi_vc))),
        c("covers_truth", "excludes_zero"))
    v <- r[r$scenario == s, ]
    for (k in c("S", "G")) add(paste("sim", s, if (k == "S") "supported" else "full_grid", sep = "_"),
        c(mean(v[[paste0(k, "_rmse")]]), mean(v[[paste0(k, "_width")]]),
        100 * mean(v[[paste0(k, "_coverage")]]), 100 * mean(v[[paste0(k, "_frac_flagged")]]),
        sum(v[[paste0(k, "_any_flagged")]])),
        c("rmse", "width", "coverage", "excluded", "any_exclusion"))
  }
  for (k in c("thin", "broad")) {  # the two responses of a replicate share their spatial effect and noise
    a <- b[b$scenario == paste0(k, "_signal"), ]
    n <- b[b$scenario == paste0(k, "_null"), ]
    n <- n[match(a$replicate, n$replicate), ]
    for (m in c("bayes", "gam")) {
      e <- if (m == "bayes") a$bayes_mean - n$bayes_mean else a$gam_est - n$gam_est
      add(paste("sim_change", k, m, sep = "_"), c(mean(e), stats::sd(e) / sqrt(length(e))), c("mean", "mcse"))
    }
  }
  out
}

# A truncated benchmark table must not silently reduce the number of checks.
read_benchmarks <- function(path) {
  if (!file.exists(path)) stop("Missing comparison file: ", path, call. = FALSE)
  p <- utils::read.csv(path, stringsAsFactors = FALSE)
  need <- c("id", "paper_item", "description", "published", "digits", "kind", "support")
  if (!all(need %in% names(p)) || nrow(p) != 437L)
    stop("Expected 437 reference values and all required columns in ", path, call. = FALSE)
  if (anyNA(p[need]) || any(!nzchar(trimws(p$id))) || anyDuplicated(p$id) ||
      !is.numeric(p$published) || any(!is.finite(p$published)) ||
      !all(p$digits %in% 0:6) || !all(p$kind %in% c("count", "value")))
    stop("Invalid reference values, precision or identifiers in ", path, call. = FALSE)
  p
}

## Counts must be equal. Every other value must round to the reported digits: the difference may
## be at most half a unit of the last reported digit, plus 1e-9 for number representation.
run_quick_check <- function(dir = "inputs", published = file.path("config", "published_values.csv"),
    out = file.path("output", "check")) {
  t0 <- proc.time()[[3]]
  p <- read_benchmarks(published)
  v <- tryCatch(derive_quick_check(dir), error = function(e) {
    cat("QUICK CHECK FAILED: ", conditionMessage(e), "\n", sep = "")
    NULL
  })
  if (is.null(v)) return(invisible(FALSE))
  if (anyDuplicated(p$id) || anyDuplicated(names(v))) stop("repeated id in the published or derived values")
  # _4dp: the same quantity, published to four decimals elsewhere
  p$computed <- unname(v[sub("_4dp$", "", p$id)])
  p$difference <- p$computed - p$published
  p$tolerance <- ifelse(p$kind == "count", 0, 0.5 * 10^-p$digits + 1e-9)
  p$pass <- !is.na(p$computed) & abs(p$difference) <= p$tolerance
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  f <- file.path(out, "quick_check.csv")
  utils::write.csv(p[c("id", "paper_item", "description", "support", "published", "digits", "computed",
      "difference", "tolerance", "pass")], f, row.names = FALSE)

  show <- function(id, digits) formatC(v[[id]], format = "f", digits = digits)
  n <- function(id) as.integer(v[[id]])
  cat("\nMain results, derived from the files in inputs/\n\n")
  cat(sprintf("  Poverty rate ratio, 17.7%% versus 10.4%% poverty     %s at 5.6%% uninsurance, %s at 11.4%%\n",
      show("rr_low_pooled_median", 2), show("rr_high_pooled_median", 2)))
  cat(sprintf("  Ratio of the two, exp(mean log contrast)           %s [%s, %s]\n",
      show("rr_ratio_pooled_exp_mean_log", 3), show("rr_ratio_pooled_lo", 3), show("rr_ratio_pooled_hi", 3)))
  cat(sprintf("  The same, allowing for unequal rate precision      %s [%s, %s]\n",
      show("unequal_ratio_mean", 3), show("unequal_ratio_lo", 3), show("unequal_ratio_hi", 3)))
  cat(sprintf("  The same with ten instead of 12 uninsurance knots  %s [%s, %s]\n",
      show("f12_contrast_quartiles_exp_mean", 3), show("f12_ratio_lo", 3), show("f12_ratio_hi", 3)))
  cat(sprintf("  Pointwise 95%% intervals excluding zero, of %d     %d (county reference), %d (supported points), %d (full grid)\n",
      n("points"), n("county_excluded"), n("supported_excluded"), n("full_grid_excluded")))
  cat(sprintf("  Points whose status depends on the reference       %d\n", n("references_status_changed")))
  cat(sprintf("  Simulation, thin support, true contrast 0.25       %d of 20 Bayesian intervals cover it, %d exclude zero\n\n",
      n("sim_thin_signal_bayes_covers_truth"), n("sim_thin_signal_bayes_excludes_zero")))
  for (s in unique(p$support)) cat(sprintf("  %-42s %3d of %3d reference values agree\n", s,
      sum(p$pass[p$support == s]), sum(p$support == s)))
  bad <- p[!p$pass, ]
  if (nrow(bad)) {
    cat("\n  DISAGREE:\n")
    for (i in seq_len(nrow(bad))) cat(sprintf("    %s, %s: published %s, computed %s\n", bad$paper_item[i],
        bad$description[i], format(bad$published[i]), format(bad$computed[i], digits = 8)))
  }
  cat("\n  Not covered here: refitting, and tables that need county data or full chains (results.csv lists them).\n")
  cat("  The estimates of the unequal-precision fit were stored when it was summarised; only script 13 uses its draws.\n")
  cat(sprintf("\n%s: %d of %d values match the benchmarks. Details: %s (%.1f s)\n",
      if (nrow(bad)) "QUICK CHECK FAILED" else "QUICK CHECK PASSED", sum(p$pass), nrow(p), f,
      proc.time()[[3]] - t0))
  invisible(!nrow(bad))
}
