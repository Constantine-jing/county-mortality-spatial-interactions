## The paired simulation of Section 4: 20 replicates x 4 scenarios x 2 methods.
SIMULATION <- list(
    replicates = 1:20,
    # this order enters the seeds
    scenarios = data.frame(name = c("thin_null", "thin_signal", "broad_null", "broad_signal"),
    scale = c("thin", "thin", "broad", "broad"), signal = c(FALSE, TRUE, FALSE, TRUE)),
    knots = c(12L, 12L, 6L, 12L), supported_points = c(thin = 245L, broad = 779L),
    ## truth
    true_contrast = 0.25, comparison_ranks = c(0.25, 0.75),
    multiplier = 0.74, heights = c(dispensing = 0.33, poverty = 0.55, uninsurance = 0.50),
    hump = c(centre = 0.5, width = 0.2),
    null_mean = 3.655, spatial_var = 0.17, range = 0.030, residual_var = 0.05,
    response_seed = 20262000L,          # + replicate; spatial draw first, then residual
    ## Bayesian fits: two chains of 40,000 iterations, 4,000 discarded
    chain_seed = 9200000L,              # + 1000 x replicate + 10 x scenario + chain
    n_iter = 40000L, step_residual = 0.3,
    ## spatial GAM, mgcv 1.9-3 under R 4.4.0
    gam_version = "1.9.3",
    gam_formula = paste("y ~ s(dispensing, bs = 'ps', k = 20, m = c(2, 2)) + s(poverty, bs = 'ps', k = 20, m = c(2, 2)) +",
    "s(uninsurance, bs = 'ps', k = 12, m = c(2, 2)) + s(age65, bs = 'ps', k = 20, m = c(2, 2)) +",
    "ti(poverty, uninsurance, bs = 'ps', k = c(10, 5), np = FALSE) + s(lon, lat, bs = 'gp', k = 100, m = 2)"),
    gam_draws = 4000L, gam_draw_seed = 7400000L)          # + 1000 x replicate + scenario
