## Paired simulation (Section 4; Tables 3 and S7, S8, S10 to S15).
##   Rscript --vanilla scripts/09_simulation.R design                 support and knot spacing, corners (seconds)
##   Rscript --vanilla scripts/09_simulation.R responses              writes the 20 response pairs (seconds)
##   Rscript --vanilla scripts/09_simulation.R bayes <task>           one chain, task 1 to 160    EXPENSIVE
##   Rscript --vanilla scripts/09_simulation.R gam <replicate>        four GAM fits, replicate 1 to 20 (mgcv 1.9-3)
##   Rscript --vanilla scripts/09_simulation.R score                  tables from the saved fits
## Needs data/counties/pilot.rds. Writes output/simulation/ and overwrites no fit. `bayes` accepts
## iterations=, burn= and out= for a short trial in a folder of its own.
## Task = 8 (replicate - 1) + 2 (scenario - 1) + chain.
source(file.path("R", "setup.R"))
source(file.path("R", "gam.R"))
source(file.path("R", "simulation.R"))
a <- positional()
C <- SIMULATION
MAIN <- file.path("output", "simulation")
OUT <- option("out", MAIN)
design <- simulation_design(read_counties("pilot"))
responses_file <- file.path(MAIN, "responses.rds")
read_responses <- function(r) {
  if (!file.exists(responses_file)) stop("run: scripts/09_simulation.R responses", call. = FALSE)
  readRDS(responses_file)[[r]]
}
chain_of <- function(r, s, k, out = OUT) file.path(out, "bayes",
    sprintf("%s_replicate%02d_chain%d.rds", C$scenarios$name[s], r, k))
gam_of <- function(r, s, out = OUT) file.path(out, "gam",
    sprintf("%s_replicate%02d.rds", C$scenarios$name[s], r))
settings <- with_common(knots = C$knots, pair = POVERTY_UNINSURANCE, n_iter = C$n_iter,
    step_residual = C$step_residual)

if (identical(a[1], "design")) {
  ## Table S8 and the corner check of Section S3.1. Thin = observed scale, broad = both covariates
  ## ranked; the two middle columns rank one covariate only. A knot rectangle is the product of a
  ## poverty and an uninsurance knot interval; intervals are closed on the right.
  z <- design$scale
  g <- evaluation_grid()
  interval_of <- function(x, M) findInterval(x, ls_choose_knots_equal(x, M), rightmost.closed = TRUE,
      left.open = TRUE)
  one <- function(p, u, cr = NULL) {
    J <- table(factor(interval_of(p, C$knots[2]), seq_len(C$knots[2] - 1L)),
        factor(interval_of(u, C$knots[3]), seq_len(C$knots[3] - 1L)))
    x <- c(supported_grid_points = sum(in_support(p, u, g[, "u"], g[, "v"])), occupied_rectangles = sum(J > 0))
    if (is.null(cr)) return(c(x, rep(NA, 8)))            # not calculated for one ranked covariate
    c(x, rectangles_with_5_counties = sum(J >= 5), largest_count = max(J),
        poverty_intervals_under_5 = sum(rowSums(J) < 5), uninsurance_intervals_under_5 = sum(colSums(J) < 5),
        poverty_intervals_spanned = diff(range(cr$u)) * (C$knots[2] - 1L),
        uninsurance_intervals_spanned = diff(range(cr$v)) * (C$knots[3] - 1L),
        counties_in_comparison_rectangle = sum(p >= min(cr$u) & p <= max(cr$u) & u >= min(cr$v) & u <= max(cr$v)),
        spearman = stats::cor(p, u, method = "spearman"))
  }
  X <- z$thin$X
  U <- z$broad$X
  s8 <- cbind(thin = one(X[, 2], X[, 3], z$thin$corners), poverty_ranked = one(U[, 2], X[, 3]),
      uninsurance_ranked = one(X[, 2], U[, 3]), broad = one(U[, 2], U[, 3], z$broad$corners))
  s8 <- data.frame(quantity = rownames(s8), s8, row.names = NULL)
  write_table(s8, file.path(OUT, "table_support_and_knots.csv"))
  options(width = 200)
  print(s8, digits = 3, row.names = FALSE)
  ## the four corners and the four grid points nearest to each lie in the reporting region
  cs <- do.call(rbind, lapply(names(z), function(k) {
    cr <- z[[k]]$corners
    A <- z[[k]]$X
    data.frame(scale = k, corner = cr$corner, u = cr$u, v = cr$v,
        supported = in_support(A[, 2], A[, 3], cr$u, cr$v),
        four_nearest_grid_points_supported = vapply(1:4, function(i) all(z[[k]]$supported[order((g[, "u"] -
        cr$u[i])^2 + (g[, "v"] - cr$v[i])^2)[1:4]]), TRUE),
        counties_within_0.10 = nearby_count(A[, 2], A[, 3], cr$u, cr$v, 0.10))
  }))
  write_table(cs, file.path(OUT, "design_corners.csv"))
  print(cs, digits = 6, row.names = FALSE)
  stopifnot(cs$supported, cs$four_nearest_grid_points_supported)

} else if (identical(a[1], "responses")) {
  save_new(lapply(C$replicates, function(r) simulate_responses(design, r)), responses_file)
  say("amplitude %.10f, intercept %.9f, true contrast %.2f; %d and %d supported points", design$amplitude,
      design$mu, C$true_contrast, sum(design$scale$thin$supported), sum(design$scale$broad$supported))

} else if (identical(a[1], "bayes") && isTRUE(as.integer(a[2]) %in% 1:160)) {
  t <- as.integer(a[2]) - 1L
  r <- t %/% 8L + 1L
  s <- (t %% 8L) %/% 2L + 1L
  k <- t %% 2L + 1L
  trial <- !is.null(option("iterations"))
  if (trial) {
    settings$n_iter <- as.integer(option("iterations"))
    settings$n_burn <- as.integer(option("burn", 0))
  }
  if (trial && normalizePath(OUT, mustWork = FALSE) == normalizePath(MAIN,
      mustWork = FALSE)) stop("a shortened run needs its own folder, for example out=output/trial",
      call. = FALSE)
  f <- chain_of(r, s, k)
  if (file.exists(f)) stop("already done: ", f, call. = FALSE)
  case <- simulation_case(design, read_responses(r), s)
  seed <- C$chain_seed + 1000L * r + 10L * s + k
  say("%s, replicate %d, chain %d, seed %d, %d iterations%s", case$name, r, k, seed, settings$n_iter,
      if (trial) " | SHORTENED RUN, NOT A RESULT" else "")
  fit <- fit_interaction_model(case$data, settings, seed)
  fit$spatial_effect$every_tenth <- NULL
  save_new(fit, f)

} else if (identical(a[1], "gam") && isTRUE(as.integer(a[2]) %in% C$replicates)) {
  need_package("mgcv")
  suppressPackageStartupMessages(library(mgcv))
  if (as.character(utils::packageVersion("mgcv")) != C$gam_version) stop("the reported fits used mgcv 1.9-3; other versions can build a different interaction basis.",
      call. = FALSE)
  r <- as.integer(a[2])
  for (s in 1:4) {
    f <- gam_of(r, s)
    if (file.exists(f)) {
      say("already done: %s", f)
      next
    }
    case <- simulation_case(design, read_responses(r), s)
    z <- fit_simulation_gam(case)
    m <- z$fit
    save_new(c(list(scenario = case$name, replicate = r, start = z$start, converged = z$converged,
        reml = m$gcv.ubre[[1]]), score_simulation_gam(m, case, r, s)), f)
  }

} else if (identical(a[1], "score")) {
  con <- sur <- dia <- NULL
  for (r in C$replicates) {
    resp <- read_responses(r)
    for (s in 1:4) {
      f <- c(chain_of(r, s, 1), chain_of(r, s, 2), gam_of(r, s))
      if (any(!file.exists(f))) stop("missing: ", paste(f[!file.exists(f)], collapse = ", "), call. = FALSE)
      case <- simulation_case(design, resp, s)
      ch <- lapply(f[1:2], readRDS)
      g <- readRDS(f[3])
      model <- build_model(case$data, settings)
      ic <- interaction_columns(model)
      B <- lapply(ch, function(z) z$draws$coef[, ic, drop = FALSE])
      w <- drop(crossprod(interaction_rows(model, case$scale$corners$u, case$scale$corners$v), CONTRAST))
      d <- lapply(B, function(b) drop(b %*% w))
      p <- unlist(d)
      q <- interval(p)
      grid <- evaluation_grid()
      rows <- interaction_rows(model, grid[, "u"], grid[, "v"])
      beta <- t(do.call(rbind, B))
      one <- lapply(c("supported", "full_grid"),
          function(k) score_surface(case, model$H[, ic], rows, beta, k))
      cm <- score_county_mean(case,
          drop(model$H %*% colMeans(do.call(rbind, lapply(ch, function(z) z$draws$coef)))))
      con <- rbind(con, data.frame(scenario = case$name, replicate = r, truth = case$truth_contrast,
          bayes_mean = mean(p), bayes_sd = stats::sd(p), bayes_lo = q[1], bayes_hi = q[2],
          as.list(g$contrast),
          bayes_county_mean_rmse = cm[["county_mean_rmse"]],
          gam_county_mean_rmse = g$county_mean[["county_mean_rmse"]], bayes_surface_rmse = one[[1]][["rmse"]],
          gam_surface_rmse = g$surface[["rmse"]],
          bayes_county_mean_offset = cm[["county_mean_offset"]],
          gam_county_mean_offset = g$county_mean[["county_mean_offset"]],
          bayes_county_mean_adjusted_rmse = cm[["county_mean_shape_rmse"]],
          gam_county_mean_adjusted_rmse = g$county_mean[["county_mean_shape_rmse"]],
          gam_surface_coverage = g$surface[["coverage"]], gam_surface_width = g$surface[["width"]],
          gam_surface_excluded = g$surface[["exclude_zero"]],
          gam_surface_any_exclusion = g$surface[["any_exclusion"]], gam_interaction_edf = g$interaction_edf))
      nm <- c("rmse", "coverage", "width", "frac_flagged", "any_flagged")
      S <- case$scale$supported
      h <- case$truth_surface
      # average of q over the supported points minus its average over the grid
      shift <- drop((colMeans(rows[S, ]) - colMeans(rows)) %*% beta)
      sur <- rbind(sur, data.frame(replicate = r, scenario = case$name, cells = sum(case$scale$supported),
          as.list(stats::setNames(one[[1]], paste0("S_", nm))),
          as.list(stats::setNames(one[[2]], paste0("G_", nm))),
          shift_truth = mean(h[S]) - mean(h), shift_mean = mean(shift), shift_sd = stats::sd(shift)))
      e <- function(get) min(vapply(ch, function(z) ess(get(z$draws)), 0))
      R <- function(get) split_rhat(lapply(ch, function(z) log(get(z$draws))))
      sm <- function(z) z$smooth[, "interaction"]
      dia <- rbind(dia, data.frame(scenario = case$name, replicate = r, ess_range = e(function(z) z$range),
          ess_spatial_var = e(function(z) z$spatial_var), ess_interaction_smoothing = e(sm),
          ess_contrast = min(vapply(d, ess, 0)),
          largest_split_rhat = max(R(function(z) z$range), R(function(z) z$spatial_var), R(sm),
          split_rhat(d))))
    }
  }
  write_table(con, file.path(OUT, "simulation_contrasts_by_replicate.csv"))
  write_table(sur, file.path(OUT, "simulation_surfaces_by_replicate.csv"))
  write_table(dia, file.path(OUT, "convergence.csv"))
  write_table(simulation_contrast_table(con), file.path(OUT, "table_contrasts.csv"))
  write_table(simulation_change_table(con), file.path(OUT, "table_null_to_signal.csv"))
  write_table(simulation_reference_table(sur), file.path(OUT, "table_reference_levels.csv"))
  write_table(simulation_paired_table(con), file.path(OUT, "table_paired_differences.csv"))
  write_table(simulation_function_table(con, sur), file.path(OUT, "table_fitted_functions.csv"))
  print(simulation_contrast_table(con), digits = 3, row.names = FALSE)
} else stop("usage: scripts/09_simulation.R design | responses | bayes <task 1-160> | gam <replicate 1-20> | score",
    call. = FALSE)
