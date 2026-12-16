## Cubic spline basis indexed by the function values at the knots (LS basis).
##
## A main effect is f(x) = z(x)' theta, where theta holds the heights of the
## curve at M equally spaced knots and the second derivative is zero at both
## ends. The heights sum to zero, theta = T beta, so f(x) = w(x)' beta with
## M - 1 free coefficients. Supplementary Section S1 gives the formulas.

## M x (M - 1) contrast: theta = T beta implies sum(theta) = 0
ls_contrast_T <- function(M) {
  stopifnot(M >= 2)
  T <- matrix(0, nrow = M, ncol = M - 1)
  T[1, ] <- -1
  for (m in 2:M) T[m, m - 1] <- 1
  T
}

## equally spaced knots from the smallest to the largest observed value
ls_choose_knots_equal <- function(x, M) {
  x <- as.numeric(x)
  if (M < 4) stop("Need M >= 4 knots for cubic spline.")
  xmin <- min(x)
  xmax <- max(x)
  if (!is.finite(xmin) || !is.finite(xmax)) stop("x contains non-finite values.")
  if (xmin == xmax) stop("x has zero range.")
  seq(xmin, xmax, length.out = as.integer(M))
}

## A and C relate the knot slopes to the knot heights: slopes = A^{-1} C theta
ls_AC <- function(tau) {
  tau <- sort(unique(as.numeric(tau)))
  M <- length(tau)
  if (M < 4) stop("Need at least 4 knots.")
  if (any(diff(tau) <= 0)) stop("Knots must be strictly increasing.")

  omega     <- rep(NA_real_, M)
  omega_bar <- rep(NA_real_, M)
  for (m in 2:(M - 1)) {
    h_m   <- tau[m]   - tau[m - 1]
    h_mp1 <- tau[m+1] - tau[m]
    omega[m]     <- h_m / (h_m + h_mp1)
    omega_bar[m] <- 1 - omega[m]
  }

  A <- matrix(0, M, M)
  diag(A) <- 2
  A[1, 2] <- 1
  A[M, M-1] <- 1
  for (m in 2:(M - 1)) {
    A[m, m-1] <- omega[m]
    A[m, m+1] <- omega_bar[m]
  }

  C <- matrix(0, M, M)
  h2 <- tau[2] - tau[1]
  hM <- tau[M] - tau[M-1]
  C[1, 1]   <- -1 / h2
  C[1, 2]   <-  1 / h2
  C[M, M-1] <- -1 / hM
  C[M, M]   <-  1 / hM
  for (m in 2:(M - 1)) {
    h_m   <- tau[m]   - tau[m - 1]
    h_mp1 <- tau[m+1] - tau[m]
    C[m, m-1] <- - omega[m]     / h_m
    C[m, m+1] <-   omega_bar[m] / h_mp1
    C[m, m]   <-   omega[m]     / h_m - omega_bar[m] / h_mp1
  }
  C <- 3 * C

  AinvC <- solve(A, C)
  list(A = A, C = C, AinvC = AinvC, tau = tau)
}

## basis functions that carry the knot heights (Phi) and the knot slopes (Psi);
## only the last interval is closed on the right
ls_phi_psi <- function(x, tau) {
  x <- as.numeric(x)
  tau <- sort(unique(as.numeric(tau)))
  M <- length(tau)
  n <- length(x)

  Phi <- matrix(0, n, M)
  Psi <- matrix(0, n, M)

  ## first knot
  h2 <- tau[2] - tau[1]
  idx <- (x >= tau[1]) & (x < tau[2])
  Phi[idx, 1] <- (2 / h2^3) * (x[idx] - tau[2])^2 * (x[idx] - tau[1] + 0.5 * h2)
  Psi[idx, 1] <- (1 / h2^2) * (x[idx] - tau[2])^2 * (x[idx] - tau[1])

  ## last knot
  hM <- tau[M] - tau[M-1]
  idx <- (x >= tau[M-1]) & (x <= tau[M])
  Phi[idx, M] <- -(2 / hM^3) * (x[idx] - tau[M-1])^2 * (x[idx] - tau[M] - 0.5 * hM)
  Psi[idx, M] <-  (1 / hM^2) * (x[idx] - tau[M-1])^2 * (x[idx] - tau[M])

  ## interior knots
  for (m in 2:(M - 1)) {
    h_m   <- tau[m]   - tau[m - 1]
    h_mp1 <- tau[m+1] - tau[m]

    idx1 <- (x >= tau[m-1]) & (x <  tau[m])
    idx2 <- (x >= tau[m])   & (x <  tau[m+1])

    Phi[idx1, m] <- -(2 / h_m^3)   * (x[idx1] - tau[m-1])^2 * (x[idx1] - tau[m] - 0.5 * h_m)
    Phi[idx2, m] <-  (2 / h_mp1^3) * (x[idx2] - tau[m+1])^2 * (x[idx2] - tau[m] + 0.5 * h_mp1)

    Psi[idx1, m] <- (1 / h_m^2)    * (x[idx1] - tau[m-1])^2 * (x[idx1] - tau[m])
    Psi[idx2, m] <- (1 / h_mp1^2)  * (x[idx2] - tau[m+1])^2 * (x[idx2] - tau[m])
  }

  list(Phi = Phi, Psi = Psi)
}

## Basis for one covariate, from M equally spaced knots or from given knots.
##   tau  knots         T  contrast      Z  n x M design for the knot heights
##   W    n x (M - 1) identified design, f(x) = W beta
##   design_new(x_new, type, clip)  the same basis at new values; clip = TRUE
##        moves values outside the knots to the nearest end knot
ls_build_one_full <- function(x, M = NULL, tau = NULL) {
  x <- as.numeric(x)
  if (any(!is.finite(x))) stop("x contains non-finite values.")

  if (is.null(tau)) {
    if (is.null(M)) stop("Provide M when tau is NULL.")
    tau <- ls_choose_knots_equal(x, M)
  } else {
    tau <- sort(as.numeric(tau))
    if (length(tau) < 4) stop("Need at least 4 knots.")
    if (any(diff(tau) <= 0)) stop("tau must be strictly increasing.")
    M <- length(tau)
  }

  ac <- ls_AC(tau)
  bp <- ls_phi_psi(x, ac$tau)
  Phi <- bp$Phi
  Psi <- bp$Psi

  Z <- Phi + Psi %*% ac$AinvC
  colnames(Z) <- paste0("B", 1:ncol(Z))

  T <- ls_contrast_T(M)
  W <- Z %*% T
  colnames(W) <- paste0("W", 1:ncol(W))

  design_new <- function(x_new, type = c("Z", "W"), clip = FALSE) {
    type <- match.arg(type)
    x_new <- as.numeric(x_new)
    if (clip) x_new <- pmin(pmax(x_new, ac$tau[1]), ac$tau[length(ac$tau)])

    bp_new <- ls_phi_psi(x_new, ac$tau)
    Z_new <- bp_new$Phi + bp_new$Psi %*% ac$AinvC
    if (type == "Z") return(Z_new)
    Z_new %*% T
  }

  list(M = M, tau = ac$tau, AinvC = ac$AinvC, T = T,
      Phi = Phi, Psi = Psi, Z = Z, W = W,
      design_new = design_new)
}

## bases for every column of X; M_vec gives the number of knots per column
main_effect_bases <- function(X, M_vec)
lapply(seq_len(ncol(X)), function(j) ls_build_one_full(X[, j], M = M_vec[j]))
