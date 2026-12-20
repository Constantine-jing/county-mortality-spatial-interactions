## Tables and diagnostics of a fit, from its saved chains. Fits nothing.
##   Rscript --vanilla scripts/06_summarise_fit.R <fit> [out=output/summary]
## Writes <out>/<fit>/:
##   parameters.csv     variances and range: estimates, ESS, split R-hat    (Tables 4a, S16a, S28, S34a)
##   contrasts.csv      four-corner contrasts and ratios of rate ratios     (Tables 4b-c, S18, S28, S29a, S30a, S31, S34b)
##   rate_ratios.csv    rate ratios for higher versus lower first covariate (Table S19a)
##   prior_scale.csv    contrast under other smoothing-prior scales         (Table S19b)
##   smoothing_thirds.csv  SD of the contrast by thirds of the interaction smoothing variance (Section S5.1)
##   corners.csv        location and local support of the corners           (Tables S7, S17)
##   references.csv     the three reference levels, pooled and by chain     (Tables 5a, S20, S33)
##   agreement.csv      classification under two reference levels           (Table 5b)
##   surface.csv        every supported point under each reference          (Figures 5, S1; Table S21)
##   filters.csv        pointwise exclusions after local-support filters    (Tables 4d, S31)
##   main_effects.csv   main effects under two references                   (Figures 4, S2; Table S24)
##   diagnostics.csv    agreement of the two chains, ranks, acceptance      (Tables S16b, S33, S34a)
##   counties.csv       county-level fitted effects for the maps            (Figures 6, 7; local use only)
source(file.path("R", "setup.R"))
a <- positional()
if (length(a) != 1 || !a %in% names(FITS)) stop("fits: ", paste(names(FITS), collapse = ", "), call. = FALSE)
F <- FITS[[a]]
out <- file.path(option("out", file.path("output", "summary")), a)
data <- read_counties(F$sample)
chains <- read_chains(a, option("chains", file.path("output", "chains")))
for (z in chains) if (!identical(z$fips,
    data$county$fips)) stop("the counties of the chains and of the data differ.", call. = FALSE)
model <- build_model(data, F$settings)
pair <- COVARIATES[model$pair]
ic <- interaction_columns(model)
xu <- data$X[, model$pair[1]]
xv <- data$X[, model$pair[2]]
beta <- lapply(chains, function(z) z$draws$coef[, ic, drop = FALSE])
n_each <- nrow(beta[[1]])
pooled <- do.call(rbind, beta)
table_out <- function(x, name) write_table(x, file.path(out, paste0(name, ".csv")))

## ---- variances and range ----
par <- list(residual_var = function(z) z$residual_var, spatial_var = function(z) z$spatial_var,
    range = function(z) z$range,
    interaction_smoothing_var = function(z) z$smooth[, "interaction"])
table_out(do.call(rbind, lapply(names(par), function(k) {
  x <- lapply(chains, function(z) par[[k]](z$draws))
  p <- unlist(x)
  q <- interval(p)
  data.frame(parameter = k, mean = mean(p), sd = stats::sd(p), median = stats::median(p), lo = q[1],
      hi = q[2], ess_chain1 = ess(x[[1]]), ess_chain2 = ess(x[[2]]),
      split_rhat_log = split_rhat(lapply(x, log)), split_rhat_raw = split_rhat(x))
})), "parameters")

## ---- four-corner contrasts ----
levels <- function(p) list(u = comparison_levels(xu, p, isTRUE(F$levels_by_rank)),
    v = comparison_levels(xv, p, isTRUE(F$levels_by_rank)))
ordinary <- function(p) list(u = comparison_levels(xu, p), v = comparison_levels(xv, p))
on_grid <- function(l) lapply(l, nearest_grid)
L <- list(quartiles = levels(c(0.25, 0.75)), grid_nearest_quartiles = on_grid(ordinary(c(0.25, 0.75))),
    grid_nearest_10th_90th = on_grid(ordinary(c(0.1, 0.9))))
ops <- surface_operators(data, model)
S <- ops$supported
if (sum(S) != F$support) stop("the support region differs from the reported one.", call. = FALSE)
contrast_draws <- list()
table_out(do.call(rbind, lapply(names(L), function(k) {
  cr <- corners(L[[k]]$u, L[[k]]$v)
  w <- drop(crossprod(interaction_rows(model, cr$u, cr$v), CONTRAST))
  x <- lapply(beta, function(b) drop(b %*% w))
  contrast_draws[[k]] <<- x
  d <- unlist(x)
  q <- interval(d)
  data.frame(levels = k, low_u = to_original(data, pair[1], cr$u[1]),
      high_u = to_original(data, pair[1], cr$u[2]), low_v = to_original(data, pair[2], cr$v[1]),
      high_v = to_original(data, pair[2], cr$v[3]),
      mean = mean(d), sd = stats::sd(d), median = stats::median(d), lo = q[1], hi = q[2],
      probability_negative = mean(d < 0),
      ratio = exp(mean(d)), ratio_median = stats::median(exp(d)), ratio_lo = exp(q[1]), ratio_hi = exp(q[2]),
      ess_chain1 = ess(x[[1]]), ess_chain2 = ess(x[[2]]), split_rhat = split_rhat(x),
      mcse_mean = mcse_mean(x), mcse_lo = mcse_quantile(x, 0.025), mcse_hi = mcse_quantile(x, 0.975))
})), "contrasts")

cr <- corners(L$quartiles$u, L$quartiles$v)
near <- function(r) nearby_count(xu, xv, cr$u, cr$v, r)
## distance from each corner to the edge of the hull and of the percentile box, scaled covariates
box <- c(stats::quantile(xu, SUPPORT_PERCENTILES), stats::quantile(xv, SUPPORT_PERCENTILES))
hull <- grDevices::chull(xu, xv)
hull <- cbind(xu[hull], xv[hull], xu[c(hull[-1], hull[1])], xv[c(hull[-1], hull[1])])       # one row per edge
to_hull <- function(p) min(apply(hull, 1, function(e) {
  t <- min(max(sum((p - e[1:2]) * (e[3:4] - e[1:2])) / sum((e[3:4] - e[1:2])^2), 0), 1)
  sqrt(sum((p - e[1:2] - t * (e[3:4] - e[1:2]))^2))
}))
table_out(data.frame(corner = cr$corner, weight = CONTRAST, u = to_original(data, pair[1], cr$u),
    v = to_original(data, pair[2], cr$v), u_scaled = cr$u, v_scaled = cr$v,
    supported = in_support(xu, xv, cr$u, cr$v), within_0.05 = near(0.05), within_0.075 = near(0.075),
    within_0.10 = near(0.10), distance_to_hull = apply(cbind(cr$u, cr$v), 1, to_hull),
    distance_to_box = pmin(cr$u - box[1], box[2] - cr$u, cr$v - box[3], box[4] - cr$v)), "corners")

## ---- rate ratios, high versus low u, at low and high v. The main effect of u is included;
## location and the other covariates are fixed, so every other term cancels.
rows <- interaction_rows(model, cr$u, cr$v)
uc <- model$blocks[[model$pair[1]]]$columns
f <- model$basis[[model$pair[1]]]$design_new(cr$u[1:2], type = "W", clip = TRUE)
f <- f[2, ] - f[1, ]
low  <- lapply(chains, function(z) drop(z$draws$coef[, uc] %*% f +
    z$draws$coef[, ic] %*% (rows[2, ] - rows[1, ])))
high <- lapply(chains, function(z) drop(z$draws$coef[, uc] %*% f +
    z$draws$coef[, ic] %*% (rows[4, ] - rows[3, ])))
rr <- function(x, label) {
  p <- unlist(x)
  q <- interval(exp(p))
  data.frame(quantity = label, median = stats::median(exp(p)), lo = q[1], hi = q[2],
      exp_mean_log = exp(mean(p)), probability_above_1 = mean(p > 0), ess_chain1 = ess(x[[1]]),
      ess_chain2 = ess(x[[2]]))
}
table_out(rbind(rr(low, sprintf("rate ratio at %s %.1f", pair[2], to_original(data, pair[2], cr$v[1]))),
    rr(high, sprintf("rate ratio at %s %.1f", pair[2], to_original(data, pair[2], cr$v[3]))),
    rr(Map(`-`, high, low), "ratio of the two rate ratios")), "rate_ratios")

## ---- importance reweighting from the fitted IG(1, b0) prior of the interaction smoothing variance
v <- unlist(lapply(chains, function(z) z$draws$smooth[, "interaction"]))
d <- unlist(contrast_draws$quartiles)
b0 <- F$settings$prior_smooth[2]
weighted_quantile <- function(x, w, p) {
  o <- order(x)
  x <- x[o]
  w <- w[o]
  stats::approx(cumsum(w) - w / 2, x, xout = p, rule = 2)$y
}
## ESS of the weighted mean: its weighted variance over the squared jackknife standard error,
## leaving out one of 20 contiguous blocks per chain at a time
block <- unlist(lapply(seq_along(chains), function(k) 20L * (k - 1L) + ceiling(20 * seq_len(n_each) / n_each)))
table_out(do.call(rbind, lapply(c(b0 / 1.5, b0, 1.5 * b0), function(b) {
  l <- log(b / b0) - (b - b0) / v
  w <- exp(l - max(l))
  w <- w / sum(w)
  q <- weighted_quantile(d, w, c(0.025, 0.975))
  jack <- vapply(unique(block), function(g) sum((w * d)[block != g]) / sum(w[block != g]), 0)
  data.frame(prior_scale = b, mean = sum(w * d), ratio = exp(sum(w * d)), ratio_lo = exp(q[1]),
      ratio_hi = exp(q[2]), probability_negative = sum(w * (d < 0)), largest_weight = max(w),
      kish_ess = 1 / sum(w^2), jackknife_ess = sum(w * (d - sum(w * d))^2) /
      ((length(jack) - 1) / length(jack) * sum((jack - mean(jack))^2)))
})), "prior_scale")

## ---- SD of the contrast within thirds of the pooled draws, ordered by the interaction smoothing variance
third <- cut(v, stats::quantile(v, c(0, 1 / 3, 2 / 3, 1)), include.lowest = TRUE, labels = c("low", "middle", "high"))
table_out(data.frame(third = c("low", "middle", "high"), draws = as.integer(table(third)),
    smoothing_var_from = tapply(v, third, min), smoothing_var_to = tapply(v, third, max),
    sd_contrast = tapply(d, third, stats::sd), row.names = NULL), "smoothing_thirds")

## ---- surface under the three references
pts <- ops$grid[S, ]
W <- ops$rows_grid[S, , drop = FALSE]
centre <- list(supported = colMeans(W), county = rep(0, ncol(W)), full_grid = colMeans(ops$rows_grid))
count <- sapply(c(0.05, 0.075, 0.10), function(r) nearby_count(xu, xv, pts[, "u"], pts[, "v"], r))
surface <- data.frame(grid_point = which(S), u = to_original(data, pair[1], pts[, "u"]),
    v = to_original(data, pair[2], pts[, "v"]), within_0.05 = count[, 1], within_0.075 = count[, 2],
    within_0.10 = count[, 3])
refs <- list()
by_chain <- list()
for (r in names(centre)) {
  WR <- sweep(W, 2, centre[[r]])
  s <- point_summary(function(i) WR[i, , drop = FALSE] %*% t(pooled), nrow(WR))
  names(s) <- paste(r, names(s), sep = "_")
  surface <- cbind(surface, s)
  ck <- lapply(beta, function(b) point_summary(function(i) WR[i, , drop = FALSE] %*% t(b), nrow(WR)))
  by_chain[[r]] <- ck
  lo <- s[[3]]
  hi <- s[[4]]
  refs[[r]] <- data.frame(reference = r, points = nrow(WR), median_width = stats::median(hi - lo),
      above = sum(lo > 0), below = sum(hi < 0), exclude_zero = sum(excludes_zero(lo, hi)),
      median_width_chain1 = stats::median(ck[[1]]$hi - ck[[1]]$lo),
      median_width_chain2 = stats::median(ck[[2]]$hi - ck[[2]]$lo),
      exclude_zero_chain1 = sum(excludes_zero(ck[[1]]$lo, ck[[1]]$hi)),
      exclude_zero_chain2 = sum(excludes_zero(ck[[2]]$lo, ck[[2]]$hi)))
}
surface$supported_mean_chain1 <- by_chain$supported[[1]]$mean
surface$supported_mean_chain2 <- by_chain$supported[[2]]$mean
table_out(do.call(rbind, refs), "references")
ex <- function(r) excludes_zero(surface[[paste0(r, "_lo")]], surface[[paste0(r, "_hi")]])
table_out(data.frame(both = sum(ex("county") & ex("supported")),
    county_only = sum(ex("county") & !ex("supported")), supported_only = sum(!ex("county") & ex("supported")),
    neither = sum(!ex("county") & !ex("supported")), status_changed = sum(ex("county") != ex("supported"))),
    "agreement")

## simultaneous 95% band for g_S: the 95th percentile over draws of the largest standardised deviation
WR <- sweep(W, 2, centre$supported)
m <- surface$supported_mean
s <- surface$supported_sd
largest <- unlist(lapply(split(seq_len(nrow(pooled)), ceiling(seq_len(nrow(pooled)) / 4000)),
    function(i) apply(abs(WR %*% t(pooled[i, , drop = FALSE]) - m) / s, 2, max)))
band <- stats::quantile(largest, 0.95, names = FALSE)
surface$simultaneous_excludes_zero <- abs(m) > band * s
q99 <- NULL
for (i in split(seq_len(nrow(WR)), ceiling(seq_len(nrow(WR)) / 64))) q99 <-
    cbind(q99, apply(WR[i, , drop = FALSE] %*% t(pooled), 1, stats::quantile, probs = c(0.005, 0.995),
    names = FALSE))
surface$pointwise_99_excludes_zero <- excludes_zero(q99[1, ], q99[2, ])
table_out(surface, "surface")
table_out(do.call(rbind, lapply(c(0.05, 0.075, 0.10),
    function(r) do.call(rbind, lapply(c(5, 10), function(k) {
  keep <- surface[[c("0.05" = "within_0.05", "0.075" = "within_0.075",
      "0.1" = "within_0.10")[[as.character(r)]]]] >= k
  data.frame(radius = r, at_least = k, points = sum(keep), exclude_zero = sum(ex("supported") & keep),
      percent = 100 * sum(ex("supported") & keep) / sum(keep))
})))), "filters")

## ---- agreement of the chains, ranks, acceptance
m1 <- by_chain$supported[[1]]$mean
m2 <- by_chain$supported[[2]]$mean
rh <- vapply(split(seq_len(nrow(WR)), ceiling(seq_len(nrow(WR)) / 32)), function(i) {
  G <- lapply(beta, function(b) WR[i, , drop = FALSE] %*% t(b))
  max(vapply(seq_along(i), function(k) split_rhat(list(G[[1]][k, ], G[[2]][k, ])), 0))
}, 0)
rank_at <- function(M, tol = 1e-10) {
  e <- svd(M, nu = 0, nv = 0)$d
  sum(e > tol * max(e))
}
MP <- cbind(1, model$basis[[model$pair[1]]]$W, model$basis[[model$pair[2]]]$W)
big <- which.max(abs(m))
dense <- which(surface$within_0.075 >= 10)
big_dense <- dense[which.max(abs(m[dense]))]
cS <- lapply(beta, function(b) drop(b %*% centre$supported))
cG <- lapply(beta, function(b) drop(b %*% centre$full_grid))
shift <- Map(`-`, cS, cG)      # averages of q over the two grids (Table S33)
dg <- c(retained_draws_per_chain = n_each, surface_correlation = stats::cor(m1, m2),
    surface_max_difference = max(abs(m1 - m2)), surface_min = min(m), surface_max = max(m),
    surface_range = diff(range(m)),
    surface_max_split_rhat = max(rh), simultaneous_multiplier = band,
    simultaneous_exclusions = sum(surface$simultaneous_excludes_zero),
    largest_standardised_mean = max(abs(m) / s),
    extreme_point = surface$grid_point[big], extreme_point_with_10_counties = surface$grid_point[big_dense],
    mean_q_supported = mean(unlist(cS)), sd_q_supported = stats::sd(unlist(cS)),
    mean_q_full_grid = mean(unlist(cG)), sd_q_full_grid = stats::sd(unlist(cG)),
    sd_shift = stats::sd(unlist(shift)), sd_shift_chain1 = stats::sd(shift[[1]]),
    sd_shift_chain2 = stats::sd(shift[[2]]),
    stats::setNames(unlist(lapply(chains, function(z) z$accepted / (n_each + F$settings$n_burn))),
    c(outer(c("acceptance_spatial_var", "acceptance_residual_var", "acceptance_range"), 1:2, paste,
    sep = "_chain"))),
    projection_rank = rank_at(MP), projection_columns = ncol(MP), design_rank = rank_at(model$H),
    design_columns = ncol(model$H), interaction_penalty_rank = model$blocks$interaction$rank,
    interaction_columns = length(ic))
table_out(data.frame(quantity = names(dg), value = unname(dg)), "diagnostics")

## ---- main effects on 101 grid values, centred over the grid or over the counties
x101 <- seq(0, 1, length.out = 101L)
main <- do.call(rbind, lapply(seq_along(COVARIATES), function(j) {
  B <- do.call(rbind, lapply(chains, function(z) z$draws$coef[, model$blocks[[j]]$columns, drop = FALSE]))
  WG <- model$basis[[j]]$design_new(x101, type = "W", clip = TRUE)
  g <- point_summary(function(i) sweep(WG, 2, colMeans(WG))[i, , drop = FALSE] %*% t(B), 101L)
  k <- point_summary(function(i) sweep(WG, 2, colMeans(model$basis[[j]]$W))[i, , drop = FALSE] %*% t(B), 101L)
  shift <- drop(B %*% (colMeans(WG) - colMeans(model$basis[[j]]$W)))
  data.frame(covariate = COVARIATES[j], x_scaled = x101, x = to_original(data, COVARIATES[j], x101),
      inside_1_99 = x101 >= stats::quantile(data$X[, j], 0.01) & x101 <= stats::quantile(data$X[, j], 0.99),
      grid_mean = g$mean, grid_lo = g$lo, grid_hi = g$hi, county_mean = k$mean, county_lo = k$lo,
      county_hi = k$hi, shift_mean = mean(shift), shift_sd = stats::sd(shift))
}))
table_out(main, "main_effects")

## ---- county values for the maps: spatial effect minus its average, and g_S at each county's covariates.
## Every county lies in the hull of the observed pairs, so the percentile box decides.
b_mean <- Reduce(`+`, lapply(chains, function(z) z$spatial_effect$sum)) /
    sum(vapply(chains, function(z) z$spatial_effect$n, 0))
q_bar <- drop(model$H[, ic] %*% colMeans(pooled))
table_out(data.frame(fips = data$county$fips, spatial_effect = b_mean - mean(b_mean),
    interaction = q_bar - sum(centre$supported * colMeans(pooled)),
    inside_support = xu >= box[1] & xu <= box[2] & xv >= box[3] & xv <= box[4]), "counties")

## ---- convergence rules (Section S1.4)
p <- utils::read.csv(file.path(out, "parameters.csv"))
k <- utils::read.csv(file.path(out, "contrasts.csv"))
gate <- p$parameter %in% c("spatial_var", "range", "interaction_smoothing_var")
ok <- c(ess = min(p$ess_chain1[gate], p$ess_chain2[gate]) > RULES$ess_per_chain,
    split_rhat = max(p$split_rhat_log, k$split_rhat, dg[["surface_max_split_rhat"]]) <= RULES$split_rhat,
    surface = dg[["surface_correlation"]] > RULES$surface_correlation)
say("\n%s\nlog contrast %.4f [%.4f, %.4f], ratio of rate ratios %.3f [%.3f, %.3f]", F$label, k$mean[1],
    k$lo[1], k$hi[1], k$ratio[1], k$ratio_lo[1], k$ratio_hi[1])
say("convergence rules: ESS %s, split R-hat %s, agreement of the surfaces %s",
    if (ok[1]) "met" else "NOT met", if (ok[2]) "met" else "NOT met", if (ok[3]) "met" else "NOT met")
