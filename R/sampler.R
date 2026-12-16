## Markov chain Monte Carlo for
##
##   y = H eta + b + e,   b ~ N(0, spatial_var R(range)),
##                        e ~ N(0, diag(residual_var + v)),
##
## where eta holds the intercept, the main effects and one interaction. The
## spatial effect b is integrated out of every update. v is zero in the main
## analyses and holds fixed county sampling variances in the unequal-precision
## analysis.
##
## One iteration draws, in this order,
##   1. eta                         from its Gaussian full conditional
##   2. spatial variance            log-scale random-walk Metropolis-Hastings
##   3. residual variance           the same
##   4. spatial range               the same
##   5. smoothing variances         from their inverse-gamma full conditionals
## and then stores the conditional mean of b.
##
## Names in the paper: spatial_var = tau^2, residual_var = sigma^2, range = rho,
## smooth_main = tau^2_{s,j}, smooth_int = tau^2_{s,uv}.

## prior precision of eta: intercept, main-effect blocks, interaction block
prior_precision <- function(blocks, smooth, kappa2, eps_ridge) {
  p <- 1L + sum(vapply(blocks, function(b) length(b$columns), 1L))
  Q0 <- matrix(0, p, p)
  Q0[1, 1] <- 1 / kappa2
  for (k in seq_along(blocks)) {
    idx <- blocks[[k]]$columns
    Q0[idx, idx] <- Q0[idx, idx] + (1 / smooth[k]) * blocks[[k]]$K + eps_ridge * blocks[[k]]$ridge
  }
  Q0
}

## blocks: one entry per main effect, then the interaction; each holds the
##         columns of H, the penalty K, its rank and its ridge matrix
## start:  spatial_var, residual_var, range and smooth (one value per block)
## rng_state: the random-number state with which the chain goes on (a later
##         segment of a chain); NULL uses the current state
gibbs_sampler <- function(y, H, D, blocks, start, settings, sampling_var = NULL, rng_state = NULL) {
  S <- settings
  y <- as.numeric(y)
  H <- as.matrix(H)
  D <- as.matrix(D)
  n <- length(y)
  p <- ncol(H)
  v <- if (is.null(sampling_var)) rep(0, n) else as.numeric(sampling_var)
  if (length(v) != n || any(!is.finite(v)) || any(v < 0)) stop("sampling_var must hold n finite values >= 0.")
  for (k in seq_along(blocks)) {
    stopifnot(nrow(blocks[[k]]$K) == length(blocks[[k]]$columns))
    check_penalty(blocks[[k]]$K, blocks[[k]]$rank, blocks[[k]]$ridge, names(blocks)[k])
  }

  log_marginal <- function(resid, spatial_var, residual_var, R) {
    Sigma <- spatial_var * R + diag(residual_var + v, n)
    L <- tryCatch(chol(Sigma + diag(S$jitter, n)), error = function(e) NULL)
    if (is.null(L)) return(-Inf)
    logdet <- 2 * sum(log(diag(L)))
    alpha  <- forwardsolve(t(L), resid)
    -0.5 * (logdet + sum(alpha^2))
  }
  log_inverse_gamma <- function(x, prior) -(prior[1] + 1) * log(x) - prior[2] / x
  ## density of the range itself, so it contains -log(range)
  log_lognormal <- function(x) dnorm(log(x), mean = S$log_range_mean, sd = S$log_range_sd, log = TRUE) -
      log(x)

  spatial_var <- start$spatial_var
  residual_var <- start$residual_var
  range <- start$range
  smooth <- start$smooth
  R <- matern_cor(D, rho = range, nu = S$nu)
  if (!is.null(rng_state)) assign(".Random.seed", rng_state, envir = globalenv())

  n_keep <- S$n_iter - S$n_burn
  draws <- list(coef = matrix(NA_real_, n_keep, p),
                spatial_var = numeric(n_keep), residual_var = numeric(n_keep), range = numeric(n_keep),
                smooth = matrix(NA_real_, n_keep, length(blocks), dimnames = list(NULL, names(blocks))))
  b_mean <- matrix(NA_real_, n_keep, n)
  accepted <- c(spatial_var = 0, residual_var = 0, range = 0)

  for (iter in seq_len(S$n_iter)) {

    ## 1. coefficients
    Q0 <- prior_precision(blocks, smooth, S$kappa2, S$eps_ridge)
    Sigma <- spatial_var * R + diag(residual_var + v, n)
    L_Sigma <- chol(Sigma + diag(S$jitter, n))
    y_w <- forwardsolve(t(L_Sigma), y)
    H_w <- forwardsolve(t(L_Sigma), H)
    Q_eta <- crossprod(H_w) + Q0
    U_eta <- chol(Q_eta)
    V_eta <- chol2inv(U_eta)
    m_eta <- as.vector(V_eta %*% crossprod(H_w, y_w))
    z <- rnorm(p)
    eta <- m_eta + as.vector(backsolve(U_eta, z))
    resid <- as.vector(y - H %*% eta)

    ## 2-4. variances and range. log(proposal) - log(current) is the ratio of
    ## the proposal densities of a random walk on the log scale.
    prop <- exp(log(spatial_var) + rnorm(1, 0, S$step_spatial))
    lp_c <- log_marginal(resid, spatial_var, residual_var, R) +
        log_inverse_gamma(spatial_var, S$prior_spatial)
    lp_p <- log_marginal(resid, prop, residual_var, R) + log_inverse_gamma(prop, S$prior_spatial)
    if (log(runif(1)) < (lp_p - lp_c) + (log(prop) - log(spatial_var))) {
      spatial_var <- prop
      accepted[1] <- accepted[1] + 1
    }

    prop <- exp(log(residual_var) + rnorm(1, 0, S$step_residual))
    lp_c <- log_marginal(resid, spatial_var, residual_var, R) +
        log_inverse_gamma(residual_var, S$prior_residual)
    lp_p <- log_marginal(resid, spatial_var, prop, R) + log_inverse_gamma(prop, S$prior_residual)
    if (log(runif(1)) < (lp_p - lp_c) + (log(prop) - log(residual_var))) {
      residual_var <- prop
      accepted[2] <- accepted[2] + 1
    }

    prop <- exp(log(range) + rnorm(1, 0, S$step_range))
    R_prop <- matern_cor(D, rho = prop, nu = S$nu)
    lp_c <- log_marginal(resid, spatial_var, residual_var, R) + log_lognormal(range)
    lp_p <- log_marginal(resid, spatial_var, residual_var, R_prop) + log_lognormal(prop)
    if (log(runif(1)) < (lp_p - lp_c) + (log(prop) - log(range))) {
      range <- prop
      R <- R_prop
      accepted[3] <- accepted[3] + 1
    }

    ## 5. smoothing variances
    for (k in seq_along(blocks)) {
      beta <- eta[blocks[[k]]$columns]
      qf <- as.numeric(t(beta) %*% blocks[[k]]$K %*% beta)
      smooth[k] <- 1 / rgamma(1, shape = S$prior_smooth[1] + blocks[[k]]$rank / 2, rate = S$prior_smooth[2] +
          qf / 2)
    }

    if (iter > S$n_burn) {
      i <- iter - S$n_burn
      draws$coef[i, ] <- eta
      draws$spatial_var[i] <- spatial_var
      draws$residual_var[i] <- residual_var
      draws$range[i] <- range
      draws$smooth[i, ] <- smooth
      ## conditional mean of the spatial effect given the other parameters and y
      L_b <- chol(spatial_var * R + diag(residual_var + v, n) + diag(S$jitter, n))
      Sigma_inv_resid <- backsolve(L_b, forwardsolve(t(L_b), resid))
      b_mean[i, ] <- as.vector(spatial_var * (R %*% Sigma_inv_resid))
    }
    if (isTRUE(S$verbose) && iter %% 500 == 0)
    cat(sprintf("  iteration %d of %d\n", iter, S$n_iter))
  }

  ## every tenth conditional mean is kept for the residual diagnostics
  list(draws = draws,
      spatial_effect = list(sum = colSums(b_mean), sum_sq = colSums(b_mean^2), n = n_keep,
      every_tenth = t(b_mean[seq_len(n_keep) %% 10L == 0L, , drop = FALSE])),
      accepted = accepted,
      ## everything that the next iteration depends on
      state = list(spatial_var = spatial_var, residual_var = residual_var, range = range, smooth = smooth,
      rng = get(".Random.seed", envir = globalenv())))
}
