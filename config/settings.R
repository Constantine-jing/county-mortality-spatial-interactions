## Settings of every reported fit. Nothing here is tuned at run time.

## shared by all Bayesian fits
COMMON <- list(
  nu = 1,                            # Matern smoothness
  n_burn = 4000L,                    # discarded iterations; no thinning
  prior_spatial  = c(2, 1),          # inverse gamma, spatial variance (tau^2)
  prior_residual = c(2, 0.3),        # inverse gamma, residual variance (sigma^2)
  prior_smooth   = c(1, 0.005),      # inverse gamma, each smoothing variance
  log_range_mean = log(0.2), log_range_sd = 1,    # log-normal, spatial range (rho)
  kappa2 = 1e6,                      # prior variance of the intercept
  step_spatial = 0.5, step_residual = 0.3, step_range = 0.3,   # random-walk sd, log scale
  eps_ridge = 1e-6,                  # precision of the unpenalised direction of each block
  jitter = 1e-8,
  verbose = TRUE)

with_common <- function(...) utils::modifyList(COMMON, list(...))
POVERTY_UNINSURANCE <- c(2L, 3L)
DISPENSING_POVERTY  <- c(1L, 2L)

## knots: dispensing, poverty, uninsurance, age 65+
## support: number of supported points on the 30 x 30 grid
## levels_by_rank: compare at normalised ranks 0.25 and 0.75 instead of sample quartiles
FITS <- list(
  pilot_first_run = list(
    label = "Five-state pilot, first run (F4)", sample = "pilot", support = 245L,
    levels_by_rank = TRUE, seeds = c(1L, 2L), segments = 40000L,
    settings = with_common(knots = c(12L, 12L, 6L, 12L), pair = POVERTY_UNINSURANCE, n_iter = 40000L)),
  pilot = list(
    label = "Five-state pilot, reported run (F5)", sample = "pilot", support = 245L,
    levels_by_rank = TRUE, seeds = c(3L, 4L), segments = 60000L,
    settings = with_common(knots = c(12L, 12L, 6L, 12L), pair = POVERTY_UNINSURANCE, n_iter = 60000L)),
  expansion = list(
    label = "Thirteen-state expansion (F11)", sample = "expansion", support = 299L,
    seeds = c(1L, 2L), segments = 40000L,
    settings = with_common(knots = c(12L, 12L, 10L, 8L), pair = POVERTY_UNINSURANCE, n_iter = 40000L)),
  national = list(
    label = "National poverty-uninsurance (F8)", sample = "national", support = 224L,
    seeds = c(1L, 2L), segments = 40000L,
    settings = with_common(knots = c(16L, 16L, 12L, 10L), pair = POVERTY_UNINSURANCE, n_iter = 40000L,
                           step_residual = 0.25)),
  national_dispensing = list(       # run in four segments per chain; each one continues the last exactly
    label = "National dispensing-poverty (F10)", sample = "national", support = 207L,
    seeds = c(1L, 2L), segments = rep(15000L, 4),
    settings = with_common(knots = c(16L, 16L, 12L, 10L), pair = DISPENSING_POVERTY, n_iter = 60000L,
                           step_residual = 0.25)),
  national_knots10 = list(          # post hoc knot-sensitivity fit: ten instead of 12 uninsurance knots; F8 stays primary
    label = "National poverty-uninsurance, ten uninsurance knots (F12)", sample = "national", support = 224L,
    seeds = c(1L, 2L), segments = 40000L,
    settings = with_common(knots = c(16L, 16L, 10L, 10L), pair = POVERTY_UNINSURANCE, n_iter = 40000L,
                           step_residual = 0.25)),
  national_unequal_precision = list(
    label = "National poverty-uninsurance with fixed sampling variances", sample = "national", support = 224L,
    seeds = c(1L, 2L), segments = 40000L, sampling_variances = TRUE,
    settings = with_common(knots = c(16L, 16L, 12L, 10L), pair = POVERTY_UNINSURANCE, n_iter = 40000L,
                           step_residual = 0.25)))

## county samples
SAMPLES <- list(
  pilot     = list(states = c("21", "47", "54", "39", "51"), n = 468L),      # KY TN WV OH VA
  expansion = list(states = c("21", "47", "54", "39", "51",                    # the pilot and
                              "48", "12", "13", "28", "01", "45", "37", "40"), n = 1124L),   # TX FL GA MS AL SC NC OK
  national  = list(states = NULL, n = 2332L))                                # conterminous United States

## reporting: 30 x 30 grid on [0, 1]^2; support = convex hull of the observed pairs and the
## 1st-99th percentile box of each covariate
GRID_SIZE <- 30L
SUPPORT_PERCENTILES <- c(0.01, 0.99)

## convergence rules of Supplementary Section S1.4
RULES <- list(ess_per_chain = 400, split_rhat = 1.01, surface_correlation = 0.9)
