## Second-order random-walk penalties, their ranks and their null directions.
##
## Every penalty K leaves one direction free: the linear trend for a main effect
## and the bilinear surface for an interaction. That direction gets a fixed
## N(0, 1/eps) prior through a rank-one matrix, so the smoothing variance has
## exactly its stated inverse-gamma prior and rank(K) enters its update.

## main effect: second differences of all M knot heights, in the free coefficients
main_effect_penalty <- function(M) {
  M <- as.integer(M)
  if (length(M) != 1L || is.na(M) || M < 4L) stop("need a single knot count M >= 4.")
  D2 <- matrix(0, M - 2L, M)
  for (i in seq_len(M - 2L)) D2[i, i:(i + 2L)] <- c(1, -2, 1)
  K <- crossprod(D2 %*% ls_contrast_T(M))
  nvec <- (2:M) - (M + 1) / 2
  nvec <- nvec / sqrt(sum(nvec^2))
  if (max(abs(K %*% nvec)) > 1e-10) stop("the linear trend is not in the null space of K.")
  list(K = K, rank = M - 2L, ridge = tcrossprod(nvec), null = nvec)
}

## interaction: K_uv from build_interaction(), rank (M_u - 1)(M_v - 1) - 1
interaction_penalty <- function(K_uv, M_u, M_v) {
  d <- nrow(K_uv)
  stopifnot(d == (M_u - 1L) * (M_v - 1L))
  nvec <- kronecker(main_effect_penalty(M_u)$null, main_effect_penalty(M_v)$null)
  if (max(abs(K_uv %*% nvec)) > 1e-8 * max(abs(K_uv)))
  stop("the bilinear surface is not in the null space of K_uv.")
  list(K = K_uv, rank = as.integer(d - 1L), ridge = tcrossprod(nvec), null = nvec)
}

## stops before sampling if a penalty, its rank and its ridge do not belong together
check_penalty <- function(K, rank, ridge, label = "penalty") {
  if (!is.matrix(K) || nrow(K) != ncol(K)) stop(label, ": K must be a square matrix.")
  if (!is.matrix(ridge) || !identical(dim(ridge), dim(K))) stop(label,
      ": ridge must have the dimensions of K.")
  if (max(abs(K - t(K))) > 1e-10 * max(1, max(abs(K))) ||
      max(abs(ridge - t(ridge))) > 1e-10 * max(1, max(abs(ridge))))
  stop(label, ": K and ridge must be symmetric.")
  ev <- eigen((K + t(K)) / 2, symmetric = TRUE, only.values = TRUE)$values
  if (max(ev) <= 0 || min(ev) < -1e-9 * max(ev)) stop(label, ": K is not positive semi-definite.")
  num_rank <- sum(ev > 1e-9 * max(ev))
  if (num_rank != rank) stop(sprintf("%s: supplied rank %d but numerical rank %d.", label, as.integer(rank),
      num_rank))
  er <- eigen((K + ridge + t(K + ridge)) / 2, symmetric = TRUE, only.values = TRUE)$values
  if (min(er) <= 1e-10 * max(er)) stop(label, ": K + ridge is singular.")
  invisible(TRUE)
}
