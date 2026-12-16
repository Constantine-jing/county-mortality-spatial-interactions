## A small worked example on synthetic data: the model of the paper, fitted by the same code.
##   Rscript --vanilla run.R toy          or, in R from the repository folder:  source("examples/toy.R")
## About half a minute. Nothing here is a county. The chains are short, so the numbers illustrate
## the calculations and say nothing about convergence or coverage.

source(file.path("R", "setup.R"))
t0 <- proc.time()[[3]]

## ---------------- truth and settings ----------------
TOY <- list(
    seed = 2026L, sites = 120L,
    contrast = 0.30,                                  # true four-corner contrast on the log-rate scale
    spatial_var = 0.04, range = 0.10, residual_var = 0.02,
    f = list(dispensing  = function(x) 0.20 * sin(2 * pi * x),
    poverty = function(x) 0.60 * tanh(3 * (x - 0.4)),
    uninsurance = function(x) 0.30 * x^2,             age65   = function(x) 0 * x),
    knots = c(6L, 6L, 5L, 5L), chains = 2L, iterations = 3000L, burn = 500L,
    levels = c(0.25, 0.75))                           # comparison levels: quartiles of the two covariates

## ---------------- synthetic sites ----------------
## Poverty and uninsurance are skewed and related, so some combinations are rare or absent.
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(TOY$seed)
n <- TOY$sites
unit <- function(x) (x - min(x)) / (max(x) - min(x))
shared <- rnorm(n)
X <- cbind(dispensing = unit(rnorm(n)), poverty = unit(exp(0.35 * (0.6 * shared + 0.8 * rnorm(n)))),
    uninsurance = unit(exp(0.55 * (0.6 * shared + 0.8 * rnorm(n)))), age65 = unit(rnorm(n)))
coords <- cbind(lon = runif(n), lat = 0.6 * runif(n))
xu <- X[, "poverty"]
xv <- X[, "uninsurance"]
corner <- corners(comparison_levels(xu, TOY$levels), comparison_levels(xv, TOY$levels))
shape <- function(u, v) tanh(4 * (u - median(xu))) * tanh(4 * (v - median(xv)))
h <- function(u, v) TOY$contrast / sum(CONTRAST * shape(corner$u, corner$v)) * shape(u, v)
b <- sqrt(TOY$spatial_var) * drop(crossprod(chol(matern_cor(pairdist(coords), TOY$range, 1)), rnorm(n)))
y <- 3.4 + rowSums(vapply(COVARIATES, function(k) TOY$f[[k]](X[, k]), numeric(n))) + h(xu, xv) + b +
    rnorm(n, 0, sqrt(TOY$residual_var))
toy <- list(y = y, X = X, coords = coords)

## ---------------- design checks, before any fitting ----------------
settings <- with_common(knots = TOY$knots, pair = POVERTY_UNINSURANCE, n_iter = TOY$iterations,
    n_burn = TOY$burn, verbose = FALSE)
for (k in combn(4, 2, simplify = FALSE)) {
  W <- main_effect_bases(X, TOY$knots)[k]
  M <- cbind(1, W[[1]]$W, W[[2]]$W)
  stopifnot(qr(M)$rank == ncol(M))
}
model <- build_model(toy, settings)                 # projects the interaction once, at the sites
ops <- surface_operators(toy, model)                # the same projection on the 30 x 30 grid
S <- ops$supported
stopifnot(sum(S) >= 50, in_support(xu, xv, corner$u, corner$v))
say("Toy data: %d sites, knots %s, every pair design has full rank; %d of %d grid points and all four corners are supported.",
    n, paste(TOY$knots, collapse = ", "), sum(S), length(S))

## ---------------- fit ----------------
say("Fitting the spatial model: %d chains of %d iterations, %d discarded ...", TOY$chains, TOY$iterations,
    TOY$burn)
fits <- lapply(seq_len(TOY$chains), function(k) fit_interaction_model(toy, settings, seed = TOY$seed + k))
coef <- do.call(rbind, lapply(fits, function(z) z$draws$coef))
beta <- coef[, interaction_columns(model)]

## ---------------- the two references ----------------
## q averages zero over the sites in every draw. g_S = q - offset averages zero over the supported points.
q_sites  <- model$H[, interaction_columns(model)] %*% t(beta)
q_points <- surface_draws(ops, beta, "county")
offset   <- colMeans(q_points)
g_points <- surface_draws(ops, beta, "supported")

## rate ratios for high versus low poverty, at low and at high uninsurance. The main effect of
## poverty is included; site and other covariates are fixed and cancel.
corner_rows <- interaction_rows(model, corner$u, corner$v)
pc <- model$blocks$poverty$columns
f <- model$basis[[2]]$design_new(corner$u[1:2], type = "W")
main <- drop(coef[, pc] %*% (f[2, ] - f[1, ]))
q_corner <- beta %*% t(corner_rows)
log_rr_low <- main + q_corner[, 2] - q_corner[, 1]
log_rr_high <- main + q_corner[, 4] - q_corner[, 3]
contrast <- drop(q_corner %*% CONTRAST)
contrast_gS <- drop((q_corner - offset) %*% CONTRAST)

## fitted values do not change if the offset moves to the intercept
fitted_q <- model$H %*% t(coef)
fitted_g <- sweep(model$H[, -interaction_columns(model)] %*% t(coef[, -interaction_columns(model)]) +
    sweep(q_sites, 2, offset), 2, offset, "+")
checks <- c(q_mean_over_sites = max(abs(colMeans(q_sites))),
    g_S_mean_over_supported_points = max(abs(colMeans(g_points))),
    contrast_q_minus_contrast_g_S = max(abs(contrast - contrast_gS)),
    fitted_values_after_moving_offset = max(abs(fitted_q - fitted_g)),
    log_ratio_minus_contrast = max(abs(log_rr_high - log_rr_low - contrast)))
if (any(checks > 1e-8)) stop("an identity of the model fails: ",
    paste(names(checks)[checks > 1e-8], collapse = ", "))

sm <- function(x) c(stats::median(x), interval(x))
q_s <- point_summary(function(i) q_points[i, , drop = FALSE], sum(S))
g_s <- point_summary(function(i) g_points[i, , drop = FALSE], sum(S))
q_flag <- excludes_zero(q_s$lo, q_s$hi)
g_flag <- excludes_zero(g_s$lo, g_s$hi)
rl <- sm(exp(log_rr_low))
rh <- sm(exp(log_rr_high))
cc <- interval(contrast)
row <- function(quantity, estimate, lo = NA, hi = NA, note = "") data.frame(quantity, estimate, lo, hi, note)
result <- rbind(
    row("known four-corner log contrast", sum(CONTRAST * h(corner$u, corner$v)), note = "truth"),
    row("fitted four-corner log contrast", mean(contrast), cc[1], cc[2], "posterior mean and 95% interval"),
    row("rate ratio, high versus low poverty, low uninsurance", rl[1], rl[2], rl[3],
    "posterior median and 95% interval"),
    row("rate ratio, high versus low poverty, high uninsurance", rh[1], rh[2], rh[3],
    "posterior median and 95% interval"),
    row("ratio of the two rate ratios", exp(mean(contrast)), exp(cc[1]), exp(cc[2]),
    "exp(posterior mean log contrast)"),
    row("supported points whose interval excludes zero, site reference", sum(q_flag)),
    row("supported points whose interval excludes zero, supported-grid reference", sum(g_flag)),
    row("points whose status depends on the reference", sum(q_flag != g_flag)),
    row(paste("check, largest absolute value:", gsub("_", " ", names(checks))), unname(checks),
    note = "should be zero up to rounding"))

## ---------------- output ----------------
out <- option("out", file.path("output", "toy"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
csv <- file.path(out, "toy_results.csv")
utils::write.csv(result, csv, row.names = FALSE, na = "")
png_file <- file.path(out, "toy_references.png")
lim <- max(abs(q_s$mean), abs(g_s$mean))
pal <- grDevices::colorRampPalette(c("#2166AC", "white", "#B2182B"))(101)
g <- seq(0, 1, length.out = GRID_SIZE)
grDevices::png(png_file, width = 2400, height = 1200, res = 240,
    type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"))
layout(matrix(c(1, 2, 3, 4, 4, 4), 2, byrow = TRUE), widths = c(4, 4, 0.9), heights = c(4, 0.75))
for (k in 1:2) {
  s <- if (k == 1) q_s else g_s
  flag <- if (k == 1) q_flag else g_flag
  Z <- matrix(NA_real_, GRID_SIZE, GRID_SIZE)
  Z[S] <- s$mean
  par(mar = c(4, 4.2, 2.6, 0.6), las = 1, mgp = c(2.6, 0.7, 0))
  half <- diff(g)[1] / 2
  plot(NA, xlim = c(-half, 1 + half), ylim = c(-half, 1 + half), xaxs = "i", yaxs = "i",
      xlab = "poverty-like covariate (scaled)", ylab = "uninsurance-like covariate (scaled)")
  rect(-half, -half, 1 + half, 1 + half, col = "grey90", border = NA)
  image(g, g, Z, col = pal, zlim = c(-lim, lim), add = TRUE)
  points(xu, xv, pch = 16, cex = 0.45, col = adjustcolor("grey15", 0.6))
  pts <- ops$grid[S, ]
  points(pts[flag, 1], pts[flag, 2], pch = 4, cex = 0.6)
  segments(corner$u[c(1, 3, 1, 2)], corner$v[c(1, 3, 1, 1)], corner$u[c(2, 4, 3, 4)], corner$v[c(2, 4, 3, 4)],
      lty = 2)
  points(corner$u, corner$v, pch = 22, bg = "gold", cex = 2.4)
  text(corner$u, corner$v, corner$corner, cex = 0.85, font = 2)
  box()
  title(main = if (k == 1) sprintf("(a) zero = average over the sites: %d exclude zero", sum(flag)) else
      sprintf("(b) zero = average over supported points: %d exclude zero", sum(flag)), cex.main = 1,
      font.main = 1)
}
par(mar = c(4, 0.3, 2.6, 3.4))
plot(NA, xlim = c(0, 1), ylim = c(-lim, lim), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
rasterImage(grDevices::as.raster(matrix(rev(pal), ncol = 1)), 0, -lim, 1, lim, interpolate = FALSE)
axis(4, las = 1)
box()
mtext("log rate", side = 3, line = 0.5, cex = 0.7)
par(mar = c(0, 0, 0, 0))
plot.new()
legend("center", horiz = TRUE, bty = "n",
    legend = c("site", "pointwise 95% interval excludes zero", "comparison corner",
    "outside the support region"), pch = c(16, 4, 22, 15), col = c("grey15", "black", "black", "grey85"),
    pt.bg = c(NA, NA, "gold", NA), pt.cex = c(0.8, 0.9, 1.6, 2), text.width = NA, x.intersp = 0.9)
invisible(grDevices::dev.off())

## ---------------- explanation ----------------
say("\nRate ratio for high versus low poverty: %.2f at low uninsurance, %.2f at high uninsurance.", rl[1],
    rh[1])
say("Four-corner log contrast: true value %.2f, fitted %.2f [%.2f, %.2f]; ratio of the two rate ratios %.2f.",
    TOY$contrast, mean(contrast), cc[1], cc[2], exp(mean(contrast)))
say("\nBoth panels of the figure show the same fit and the same draws. Panel (b) subtracts one number from each")
say("draw: the average of that draw over the supported points. This moves the surface and its intervals, so the")
say("status of %d of %d points changes. It does not change any fitted rate (the number goes to the intercept),",
    sum(q_flag != g_flag), sum(S))
say("either rate ratio or the four-corner contrast, which compares differences between points.")
say("All five identities hold; the largest deviation is %.0e.", max(checks))
say("\nThese are short chains on invented data: illustrative only.")
say("wrote %s\nwrote %s\n%.0f seconds", png_file, csv, proc.time()[[3]] - t0)
