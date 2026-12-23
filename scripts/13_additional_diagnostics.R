## Two diagnostics that need an optional package. Fits nothing.
##   Rscript --vanilla scripts/13_additional_diagnostics.R pareto [fit=national]
##   Rscript --vanilla scripts/13_additional_diagnostics.R rank [fit=national_unequal_precision]
## Both take draws=<file>|chains and out=output/diagnostics.
## pareto  Pareto shape of the importance ratios used to reweight the national fit to another scale
##         of the smoothing prior (Table S19(b)). Package loo. Writes pareto_shape.csv.
## rank    Rank-normalised split R-hat, bulk and tail effective sample sizes (Table S28; Sections
##         S5.4 and S5.5 with fit=national, national_dispensing or national_knots10), next to the
##         effective sample size by chain and the split R-hat used for the convergence rule.
##         Package posterior. Writes rank_diagnostics_<fit>.csv.
## Both read the scalar draws of the fit saved in inputs/ and need no county data. draws=chains
## reads the saved chains of the fit instead, and the rank mode then also the county sample.
## A file of draws has one row per retained draw, chain by chain in sampling order, with the
## columns chain, spatial_range, spatial_variance, residual_variance, interaction_smoothing_variance,
## log_contrast, log_contrast_grid_quartiles and log_contrast_grid_10th_90th. The pareto mode
## uses only chain and interaction_smoothing_variance.
source(file.path("R", "setup.R"))
mode <- positional()
if (length(mode) != 1 || !mode %in% c("pareto", "rank")) stop("modes: pareto, rank", call. = FALSE)
fit <- option("fit", if (mode == "pareto") "national" else "national_unequal_precision")
if (!fit %in% names(FITS)) stop("fits: ", paste(names(FITS), collapse = ", "), call. = FALSE)
F <- FITS[[fit]]
chains_of <- seq_along(F$seeds)
## four national fits have their scalar draws in inputs/; the other fits are read from their chains
SAVED <- c(national = "national_poverty_uninsurance", national_dispensing = "national_dispensing_poverty",
    national_unequal_precision = "national_unequal_precision", national_knots10 = "national_knot_sensitivity")
src <- option("draws", if (fit %in% names(SAVED)) file.path("inputs", paste0(SAVED[[fit]], "_draws.csv.gz")) else
    "chains")
other <- names(SAVED)[paste0(SAVED, "_draws.csv.gz") == basename(src)]
if (length(other) && other != fit) stop(sprintf("%s holds the draws of the fit %s: add fit=%s.", src, other, other),
    call. = FALSE)
package <- function(p) if (!requireNamespace(p, quietly = TRUE)) stop(sprintf(paste(
    "the %s mode needs the R package '%s', which no other script uses.",
    "Install it with install.packages(\"%s\") and run the command again."), mode, p, p), call. = FALSE)
VARIANCES <- c("spatial_range", "spatial_variance", "residual_variance", "interaction_smoothing_variance")
CONTRASTS <- c("log_contrast", "log_contrast_grid_quartiles", "log_contrast_grid_10th_90th")

## ---- draws from a file, or from the saved chains
read_draws <- function(file, columns) {
  if (!file.exists(file)) stop("the file of draws is missing: ", file, call. = FALSE)
  x <- utils::read.csv(if (grepl("gz$", file)) gzfile(file) else file, check.names = FALSE)
  # the national poverty-uninsurance file stores the two log rate ratios; their difference is the contrast
  if (!"log_contrast" %in% names(x) && all(c("log_rr_low_uninsurance", "log_rr_high_uninsurance") %in% names(x)))
  x$log_contrast <- x$log_rr_high_uninsurance - x$log_rr_low_uninsurance
  gone <- setdiff(c("chain", columns), names(x))
  if (length(gone)) stop(file, ": missing columns ", paste(gone, collapse = ", "), call. = FALSE)
  x[c("chain", columns)]
}
chain_draws <- function(contrasts) {
  ch <- tryCatch(read_chains(fit, option("chains", file.path("output", "chains"))), error = function(e) stop(
      conditionMessage(e), " Or give a file of draws: draws=<file>.", call. = FALSE))
  w <- NULL
  if (contrasts) {
    data <- read_counties(F$sample)
    m <- build_model(data, F$settings)
    at <- function(p, by_rank = FALSE, grid = FALSE) {
      l <- lapply(m$pair, function(j) comparison_levels(data$X[, j], p, by_rank))
      if (grid) l <- lapply(l, nearest_grid)
      cr <- corners(l[[1]], l[[2]])
      drop(crossprod(interaction_rows(m, cr$u, cr$v), CONTRAST))
    }
    w <- cbind(at(c(0.25, 0.75), isTRUE(F$levels_by_rank)), at(c(0.25, 0.75), grid = TRUE),
        at(c(0.1, 0.9), grid = TRUE))
    colnames(w) <- CONTRASTS
    ic <- interaction_columns(m)
  }
  do.call(rbind, lapply(chains_of, function(k) {
    d <- ch[[k]]$draws
    out <- data.frame(chain = k, spatial_range = d$range, spatial_variance = d$spatial_var,
        residual_variance = d$residual_var, interaction_smoothing_variance = d$smooth[, "interaction"])
    if (contrasts) cbind(out, d$coef[, ic] %*% w) else out
  }))
}
## the retained draws of every chain, in order, finite, variances positive
check_draws <- function(x) {
  n <- F$settings$n_iter - F$settings$n_burn
  if (!is.numeric(x$chain) || !setequal(x$chain, chains_of) || any(table(x$chain) != n)) stop(sprintf(
      "the fit %s has %d chains of %d retained draws each; the draws supplied do not.", fit,
      length(chains_of), n), call. = FALSE)
  if (is.unsorted(x$chain)) stop("the draws must be stored chain by chain.", call. = FALSE)
  bad <- names(x)[!vapply(x, function(v) is.numeric(v) && all(is.finite(v)), TRUE)]
  if (length(bad)) stop("missing or non-numeric values in: ", paste(bad, collapse = ", "), call. = FALSE)
  if (any(x[intersect(names(x), VARIANCES)] <= 0)) stop("variances and the range must be positive.",
      call. = FALSE)
  n
}

if (mode == "pareto") {
  package("loo")
  x <- if (src == "chains") chain_draws(FALSE) else read_draws(src, "interaction_smoothing_variance")
  n <- check_draws(x)
  v <- x$interaction_smoothing_variance
  b0 <- F$settings$prior_smooth[2]
  shape <- function(l, r) loo::psis(matrix(l, ncol = 1), r_eff = r)
  result <- do.call(rbind, lapply(c(b0 / 1.5, b0, 1.5 * b0), function(b) {
    ## log importance ratio of a draw: the IG(1, b) prior density over the fitted IG(1, b0) density
    l <- log(b / b0) - (b - b0) / v
    ## the fitted prior gives equal weights: there is no tail to fit and the shape is undefined
    if (diff(range(l)) == 0) return(data.frame(prior_scale = b, relative_efficiency = NA, tail_draws = NA,
        pareto_k = NA, pareto_k_chain1 = NA, pareto_k_chain2 = NA))
    ## relative efficiency of the ratios over the chains sets how many tail draws are fitted
    r <- min(1, loo::relative_eff(array(exp(l - max(l)), c(n, length(chains_of), 1)))[1])
    pooled <- shape(l, r)
    by_chain <- vapply(split(l, x$chain), function(z) loo::pareto_k_values(shape(z, r)), 0)
    data.frame(prior_scale = b, relative_efficiency = r, tail_draws = attr(pooled, "tail_len"),
        pareto_k = loo::pareto_k_values(pooled), pareto_k_chain1 = by_chain[1], pareto_k_chain2 = by_chain[2])
  }))
  say("Pareto shape of the importance ratios, %s, draws from %s, loo %s", F$label, src,
      utils::packageVersion("loo"))
} else {
  package("posterior")
  x <- if (src == "chains") chain_draws(TRUE) else read_draws(src, c(VARIANCES, CONTRASTS))
  n <- check_draws(x)
  result <- do.call(rbind, lapply(c(VARIANCES, CONTRASTS), function(q) {
    m <- matrix(x[[q]], nrow = n)                        # iterations by chains
    by_chain <- split(x[[q]], x$chain)
    ## Tail effective sample size as defined by Vehtari et al. (2021) and in posterior up to 1.7.1:
    ## the smaller one of the indicators of x <= its 5% point and x <= its 95% point. From 1.8.0
    ## the package uses x >= the 95% point, which differs only where draws tie at that point.
    below <- function(p) posterior::ess_mean(1 * (m <= stats::quantile(m, p, names = FALSE)))
    data.frame(quantity = q, draws_per_chain = n, ess_chain1 = ess(by_chain[[1]]), ess_chain2 = ess(by_chain[[2]]),
        split_rhat = split_rhat(if (q %in% VARIANCES) lapply(by_chain, log) else by_chain),
        rank_rhat = posterior::rhat(m), bulk_ess = posterior::ess_bulk(m),
        tail_ess = min(below(0.05), below(0.95)), tail_ess_package = posterior::ess_tail(m))
  }))
  say("Rank-normalised diagnostics, %s, draws from %s, posterior %s", F$label, src,
      utils::packageVersion("posterior"))
}
options(width = 200)
print(result, row.names = FALSE, digits = 6)
write_table(result, file.path(option("out", file.path("output", "diagnostics")),
    if (mode == "pareto") "pareto_shape.csv" else paste0("rank_diagnostics_", fit, ".csv")))
