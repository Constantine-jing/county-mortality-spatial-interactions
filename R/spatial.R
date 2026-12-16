## Distances, Matern correlation and the REML fit that supplies starting values.

pairdist <- function(coords) as.matrix(dist(as.matrix(coords)))

## Matern correlation with smoothness nu. With nu = 1, as in every reported fit,
## R(d) = (d / rho) K_1(d / rho).
matern_cor <- function(D, rho = 0.25, nu = 1.5) {
  D <- as.matrix(D)
  if (rho <= 0) stop("rho must be > 0")
  if (nu  <= 0) stop("nu must be > 0")

  R <- matrix(0, nrow(D), ncol(D))
  diag(R) <- 1

  idx <- (D > 0)
  if (any(idx)) {
    Z <- D[idx] / rho
    R[idx] <- (2^(1 - nu) / gamma(nu)) * (Z^nu) * besselK(Z, nu)
  }
  R
}

## Profile REML for y = X beta + b + e, with lambda = residual / spatial variance.
spatial_reml_fit <- function(y, X, coords, nu = 1.5,
    rho_init = 0.2, lambda_init = 0.1,
    rho_lower = 1e-4, rho_upper = NULL,
    lambda_lower = 1e-8, lambda_upper = Inf,
    jitter = 1e-8) {
      y <- as.numeric(y)
      X <- as.matrix(X)
      n <- length(y)
      p <- ncol(X)
      stopifnot(nrow(X) == n, n > p)

      D <- pairdist(coords)
      if (is.null(rho_upper)) rho_upper <- 10 * max(D)

      ## residual sum of squares and log determinants at (rho, lambda); NULL if not positive definite
      pieces <- function(rho, lambda) {
        Sigma0 <- matern_cor(D, rho = rho, nu = nu) + diag(lambda, n)
        U0 <- tryCatch(chol(Sigma0 + diag(jitter, n)), error = function(e) NULL)
        if (is.null(U0)) return(NULL)
        y_t <- forwardsolve(t(U0), y)
        X_t <- forwardsolve(t(U0), X)
        XtX <- crossprod(X_t)
        UX  <- tryCatch(chol(XtX), error = function(e) NULL)
        if (is.null(UX)) return(NULL)
        beta_hat <- solve(XtX, crossprod(X_t, y_t))
        list(rss = sum((y_t - X_t %*% beta_hat)^2),
            logdet_Sigma0 = 2 * sum(log(diag(U0))), logdet_XtX = 2 * sum(log(diag(UX))))
      }
      negative_reml <- function(par) {
        rho <- exp(par[1])
        lambda <- exp(par[2])
        if (rho < rho_lower || rho > rho_upper) return(1e30)
        if (lambda < lambda_lower || lambda > lambda_upper) return(1e30)
        z <- pieces(rho, lambda)
        if (is.null(z)) return(1e30)
        s2 <- z$rss / (n - p)
        if (!is.finite(s2) || s2 <= 0) return(1e30)
        0.5 * ((n - p) * log(s2) + z$logdet_Sigma0 + z$logdet_XtX)
      }

      opt <- optim(c(log(rho_init), log(lambda_init)), negative_reml, method = "L-BFGS-B",
          lower = c(log(rho_lower), log(lambda_lower)),
          upper = c(log(rho_upper), log(lambda_upper)))
      rho    <- exp(opt$par[1])
      lambda <- exp(opt$par[2])
      spatial_var <- pieces(rho, lambda)$rss / (n - p)
      list(range = rho, spatial_var = spatial_var, residual_var = lambda * spatial_var,
          convergence = opt$convergence)
    }

## Starting values of every chain: an additive spline model with six knots per
## covariate, the spatial term and an independent residual, fitted by REML.
starting_variances <- function(y, X, coords, nu) {
  W <- do.call(cbind, lapply(main_effect_bases(X, rep(6, ncol(X))), `[[`, "W"))
  half <- var(y) / 2
  spatial_reml_fit(y, cbind(1, W), coords, nu = nu, rho_init = 0.2, lambda_init = half / max(half, 0.01))
}
