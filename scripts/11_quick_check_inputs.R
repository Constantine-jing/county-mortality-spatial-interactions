## Regenerates the compact files in inputs/ from the full outputs. Fits nothing.
##   Rscript --vanilla scripts/11_quick_check_inputs.R [out=output/inputs]
## Needs: the chains of the fits national, national_dispensing and national_knots10;
## 06_summarise_fit.R for those three fits, expansion and national_unequal_precision;
## 09_simulation.R score.
## Writes to output/inputs by default: compare the files before replacing those in inputs/.
## They hold draws of scalar quantities, summaries at grid points and scores by simulation
## replicate, and no county records.
source(file.path("R", "setup.R"))
OUT <- option("out", file.path("output", "inputs"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
summary_table <- function(fit, name) {
  f <- file.path("output", "summary", fit, paste0(name, ".csv"))
  if (!file.exists(f)) stop(f, " is missing. Run: Rscript --vanilla scripts/06_summarise_fit.R ", fit,
      call. = FALSE)
  utils::read.csv(f)
}
put <- function(x, name) {
  f <- file.path(OUT, name)
  con <- if (grepl("gz$", name)) gzfile(f, "wb", compression = 9) else file(f, "wb")
  utils::write.csv(x, con, row.names = FALSE, quote = FALSE)
  close(con)
  say("wrote %s (%.0f KB)", f, file.size(f) / 1024)
}

## ---- draws of the three national fits with constant residual variance, rounded to five or six
## significant digits. The knot-sensitivity fit (F12) has the columns of the main fit (F8).
data <- read_counties("national")
level <- function(j, p) comparison_levels(data$X[, j], p)
DRAWS <- c(national = "national_poverty_uninsurance_draws.csv.gz",
    national_dispensing = "national_dispensing_poverty_draws.csv.gz",
    national_knots10 = "national_knot_sensitivity_draws.csv.gz")
for (fit in names(DRAWS)) {
  m <- build_model(data, FITS[[fit]]$settings)
  p <- m$pair
  ic <- interaction_columns(m)
  uc <- m$blocks[[p[1]]]$columns
  ch <- read_chains(fit)
  at <- function(u, v) {
    cr <- corners(u, v)
    interaction_rows(m, cr$u, cr$v)
  }
  W <- at(level(p[1], c(0.25, 0.75)), level(p[2], c(0.25, 0.75)))
  near <- function(q) at(nearest_grid(level(p[1], q)), nearest_grid(level(p[2], q)))
  f <- m$basis[[p[1]]]$design_new(level(p[1], c(0.25, 0.75)), "W")
  z <- do.call(rbind, lapply(1:2, function(k) {
    d <- ch[[k]]$draws
    b <- d$coef[, ic]
    main <- drop(d$coef[, uc] %*% (f[2, ] - f[1, ]))
    q <- b %*% t(W)
    con <- function(A) signif(drop(b %*% crossprod(A, CONTRAST)), 5)
    out <- if (fit != "national_dispensing") data.frame(chain = k,
        log_rr_low_uninsurance = signif(main + q[, 2] - q[, 1], 6),
        log_rr_high_uninsurance = signif(main + q[, 4] - q[, 3], 6)) else data.frame(chain = k,
        log_contrast = con(W))
    cbind(out, interaction_smoothing_variance = signif(d$smooth[, "interaction"], 6),
        log_contrast_grid_quartiles = con(near(c(0.25, 0.75))),
        log_contrast_grid_10th_90th = con(near(c(0.1, 0.9))), residual_variance = signif(d$residual_var, 5),
        spatial_variance = signif(d$spatial_var, 5), spatial_range = signif(d$range, 5))
  }))
  put(z, DRAWS[[fit]])
}

## ---- the 224 supported points of the national poverty-uninsurance models
s <- summary_table("national", "surface")
g <- data.frame(grid_point = s$grid_point, poverty_pct = s$u, uninsurance_pct = s$v, county_lo = s$county_lo,
    county_hi = s$county_hi, supported_lo = s$supported_lo, supported_hi = s$supported_hi,
    full_grid_lo = s$full_grid_lo, full_grid_hi = s$full_grid_hi,
    posterior_mean = s$supported_mean, posterior_sd = s$supported_sd, counties_within_0.05 = s$within_0.05,
    counties_within_0.075 = s$within_0.075, counties_within_0.10 = s$within_0.10)
k <- summary_table("national_unequal_precision", "surface")
stopifnot(identical(k$grid_point, s$grid_point))
put(cbind(g, unequal_precision_lo = k$supported_lo, unequal_precision_hi = k$supported_hi,
    unequal_precision_mean = k$supported_mean, unequal_precision_sd = k$supported_sd),
    "national_surface_points.csv")
put(summary_table("national", "references"), "national_reference_levels.csv")
## the same points in the knot-sensitivity fit, supported-grid reference (Section S5.5, Table S35)
k <- summary_table("national_knots10", "surface")
stopifnot(identical(k$grid_point, s$grid_point))
put(data.frame(grid_point = k$grid_point, supported_lo = k$supported_lo, supported_hi = k$supported_hi,
    posterior_mean = k$supported_mean, posterior_sd = k$supported_sd, chain1_mean = k$supported_mean_chain1,
    chain2_mean = k$supported_mean_chain2), "knot_sensitivity_surface_points.csv")

## ---- posterior mean surfaces by chain; diagnostics of the unequal-precision fit
put(do.call(rbind, lapply(c("national", "national_dispensing", "expansion"), function(fit) {
  z <- summary_table(fit, "surface")
  data.frame(fit = fit, grid_point = z$grid_point, chain1_mean = z$supported_mean_chain1,
      chain2_mean = z$supported_mean_chain2, pooled_mean = z$supported_mean)
})), "surface_means_by_chain.csv")
a <- summary_table("national_unequal_precision", "parameters")
b <- summary_table("national_unequal_precision", "contrasts")
d <- summary_table("national_unequal_precision", "diagnostics")
put(rbind(data.frame(quantity = a$parameter, mean = a$mean, median = a$median, lo = a$lo, hi = a$hi,
    probability_negative = NA, ess_chain1 = a$ess_chain1, ess_chain2 = a$ess_chain2,
    split_rhat = a$split_rhat_log),
    data.frame(quantity = paste("contrast", b$levels), mean = b$mean, median = b$median, lo = b$lo, hi = b$hi,
    probability_negative = b$probability_negative, ess_chain1 = b$ess_chain1, ess_chain2 = b$ess_chain2,
    split_rhat = b$split_rhat),
    data.frame(quantity = "largest split R-hat of the surface", mean = NA, median = NA, lo = NA, hi = NA,
    probability_negative = NA, ess_chain1 = NA, ess_chain2 = NA,
    split_rhat = d$value[d$quantity == "surface_max_split_rhat"])), "unequal_precision_summary.csv")

## ---- scores of the simulation
for (f in c("simulation_contrasts_by_replicate.csv", "simulation_surfaces_by_replicate.csv")) {
  p <- file.path("output", "simulation", f)
  if (!file.exists(p)) stop(p, " is missing. Run: Rscript --vanilla scripts/09_simulation.R score",
      call. = FALSE)
  put(utils::read.csv(p), f)
}
