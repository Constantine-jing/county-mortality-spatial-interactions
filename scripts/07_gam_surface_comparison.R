## Agreement of the Bayesian interaction with the two GAM surfaces (Table S22).
##   Rscript --vanilla scripts/07_gam_surface_comparison.R
## Needs: 03_gam_models.R fit national; 06_summarise_fit.R national.
## Each GAM tensor term passes through the projection of the Bayesian model: its least-squares
## fit on [1, W_poverty, W_uninsurance] at the counties is removed at the grid points, and the
## result is centred over the supported points.
source(file.path("R", "setup.R"))
source(file.path("R", "gam.R"))
need_package("mgcv")
suppressPackageStartupMessages(library(mgcv))
f <- c(file.path("output", "gam", "national_models.rds"),
    file.path("output", "summary", "national", "surface.csv"))
if (any(!file.exists(f))) stop("missing: ", paste(f[!file.exists(f)], collapse = ", "), call. = FALSE)
x <- read_counties("national")
gams <- readRDS(f[1])
bayes <- utils::read.csv(f[2])
model <- build_model(x, FITS$national$settings)
b2 <- model$basis[[2]]
b3 <- model$basis[[3]]
g <- evaluation_grid()
S <- in_support(x$X[, 2], x$X[, 3], g[, "u"], g[, "v"])
stopifnot(identical(which(S), bayes$grid_point))
M <- cbind(1, b2$W, b3$W)
M_grid <- cbind(1, b2$design_new(g[, "u"], "W", TRUE), b3$design_new(g[, "v"], "W", TRUE))
qrM <- qr(M)
out <- NULL
for (k in c("non-spatial", "spatial")) {
  m <- gams[[if (k == "spatial") "spatial_pair_2_3_tensor_first" else "pair_2_3"]]
  t_obs <- gam_surface(m, "2_3", x$X[, 2], x$X[, 3])
  t_grid <- gam_surface(m, "2_3", g[, "u"], g[, "v"])
  cf <- qr.coef(qrM, t_obs)
  h <- (t_grid - drop(M_grid %*% cf))[S]
  h <- h - mean(h)
  for (draws in c("chain1", "chain2", "pooled")) {
    b <- bayes[[if (draws == "pooled") "supported_mean" else paste0("supported_mean_", draws)]]
    out <- rbind(out, data.frame(gam = k, bayesian_draws = draws, correlation = cor(b, h),
        same_sign = sum(sign(b) == sign(h)), range_ratio = diff(range(b)) / diff(range(h)),
        rms_difference = sqrt(mean((b - h)^2)),
        removed_percent = 100 * sqrt(sum((M %*% cf)^2) / sum(t_obs^2))))
  }
}
write_table(out, file.path("output", "gam", "surface_comparison.csv"))
print(out, row.names = FALSE, digits = 4)
