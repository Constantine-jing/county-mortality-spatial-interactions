## Fixed sampling variances of the log rates for the unequal-precision fit (Section S5.1).
##   Rscript --vanilla scripts/04_sampling_variances.R        (needs: 03_gam_models.R fit national)
##
## For D ~ Poisson(mu), Var(log D) is about 1 / mu. mu_i is the number of deaths expected under
## the national spatial GAM with the poverty-uninsurance interaction. The fit uses v = 1 / mu.
## v_truncated = Var(log D | D >= 10) accounts for the reporting threshold; it is a comparison only.
source(file.path("R", "setup.R"))
f <- file.path("output", "gam", "national_models.rds")
if (!file.exists(f)) stop(f, " is missing. Run: Rscript --vanilla scripts/03_gam_models.R fit national",
    call. = FALSE)
x <- read_counties("national")
m <- readRDS(f)$spatial_pair_2_3_tensor_first
stopifnot(identical(as.numeric(m$y), x$y))
expected <- x$county$population * exp(as.numeric(m$fitted.values)) / 1e5

truncated_variance <- function(mu, floor = 10) vapply(mu, function(m) {
  top <- ceiling(max(m, floor) + 40 * sqrt(max(m, floor)) + 60)
  low <- max(floor, floor(m - 40 * sqrt(m) - 60))
  k <- seq(low, top)
  lp <- stats::dpois(k, m, log = TRUE)
  w <- exp(lp - max(lp))
  w <- w / sum(w)
  r <- log(k / m)
  sum(w * (r - sum(w * r))^2)
}, 0)
out <- data.frame(fips = x$county$fips, expected_deaths = expected, v = 1 / expected,
    v_truncated = truncated_variance(expected), v_observed = 1 / x$county$deaths)
save_new(out, file.path("output", "sampling_variances.rds"))
say("expected deaths below 10 in %d counties; mean v %.4f, largest %.3f; truncated: mean %.4f, largest %.3f",
    sum(expected < 10), mean(out$v), max(out$v), mean(out$v_truncated), max(out$v_truncated))
