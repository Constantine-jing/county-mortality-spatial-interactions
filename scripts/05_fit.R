## One chain, or one segment of a chain, of a reported Bayesian fit.
##   Rscript --vanilla scripts/05_fit.R <fit> <chain> [segment]
##   fits: pilot_first_run pilot expansion national national_dispensing national_unequal_precision
##         national_knots10
##
## EXPENSIVE: hours to days per chain (README.md lists the recorded times). To see
## that a fit runs on your machine, use a few iterations and a separate folder:
##   Rscript --vanilla scripts/05_fit.R national 1 iterations=20 burn=10 out=output/trial
##
## Writes <out>/<fit>_chain<k>_segment<s>.rds (default folder output/chains) and
## never overwrites a file. Chain k always uses the k-th seed of config/settings.R.
source(file.path("R", "setup.R"))
a <- positional()
if (length(a) < 2 || !a[1] %in% names(FITS)) stop("usage: scripts/05_fit.R <fit> <chain> [segment]; fits: ",
    paste(names(FITS), collapse = ", "), call. = FALSE)
fit_name <- a[1]
F <- FITS[[fit_name]]
chain <- as.integer(a[2])
segment <- if (length(a) > 2) as.integer(a[3]) else 1L
if (!chain %in% seq_along(F$seeds)) stop("chain must be 1 to ", length(F$seeds), call. = FALSE)
if (!segment %in% seq_along(F$segments)) stop("segment must be 1 to ", length(F$segments), call. = FALSE)

S <- F$settings
trial <- !is.null(option("iterations"))
S$n_iter <- if (trial) as.integer(option("iterations")) else F$segments[segment]
S$n_burn <- if (segment > 1L) 0L else as.integer(option("burn", S$n_burn))
out <- option("out", file.path("output", "chains"))
if (trial && normalizePath(out, mustWork = FALSE) == normalizePath(file.path("output", "chains"),
    mustWork = FALSE))
stop("a shortened run needs its own folder, for example out=output/trial", call. = FALSE)
if (S$n_iter <= S$n_burn) stop("burn must be smaller than iterations.", call. = FALSE)
target <- chain_file(fit_name, chain, segment, out)
if (file.exists(target)) stop("already done: ", target, call. = FALSE)

data <- read_counties(F$sample)
g <- evaluation_grid()
if (sum(in_support(data$X[, S$pair[1]], data$X[, S$pair[2]], g[, "u"],
    g[, "v"])) != F$support) stop("the support region differs from the reported one.", call. = FALSE)
v <- NULL
if (isTRUE(F$sampling_variances)) {
  f <- file.path("output", "sampling_variances.rds")
  if (!file.exists(f)) stop(f, " is missing. Run scripts/04_sampling_variances.R first.", call. = FALSE)
  v <- readRDS(f)
  stopifnot(identical(v$fips, data$county$fips))
  v <- v$v
}
state <- NULL
if (segment > 1L) {
  before <- chain_file(fit_name, chain, segment - 1L, out)
  if (!file.exists(before)) stop("run segment ", segment - 1L, " first: ", before, " is missing.",
      call. = FALSE)
  state <- readRDS(before)$state
}
say("%s | chain %d (seed %d) | segment %d of %d | %d iterations, %d discarded | %d counties | knots %s%s",
    F$label, chain, F$seeds[chain], segment, length(F$segments),
    S$n_iter, S$n_burn, nrow(data$X), paste(S$knots, collapse = ", "),
    if (trial) " | SHORTENED RUN, NOT A RESULT" else "")
fit <- fit_interaction_model(data, S, F$seeds[chain], sampling_var = v, state = state)
fit$fit <- fit_name
fit$chain <- chain
fit$segment <- segment
fit$fips <- data$county$fips
save_new(fit, target)
say("acceptance rates: spatial variance %.2f, residual variance %.2f, range %.2f", fit$accepted[1] / S$n_iter,
    fit$accepted[2] / S$n_iter, fit$accepted[3] / S$n_iter)
say("%.1f seconds of set-up, %.3f seconds per iteration", fit$seconds[["setup"]],
    fit$seconds[["sampling"]] / S$n_iter)
