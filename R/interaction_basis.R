## Tensor-product interaction of two covariates, with the part that belongs to
## the two main effects removed.
##
## Let M_uv = [1, W_u, W_v] at the observed locations and let W_raw be the
## row-wise product of W_u and W_v. The fitted interaction uses
##     W_uv = W_raw - M_uv A_uv,    A_uv = least-squares coefficients,
## so q = W_uv beta_uv averages zero over the observations and is orthogonal to
## both main effects there. The same A_uv is used at every other point.

## second-difference penalty on d coefficients
rw2_penalty_raw <- function(d) {
  if (d < 3) return(matrix(0, d, d))
  D2 <- matrix(0, d - 2, d)
  for (i in seq_len(d - 2)) {
    D2[i, i]     <-  1
    D2[i, i + 1] <- -2
    D2[i, i + 2] <-  1
  }
  crossprod(D2)
}

## two-dimensional penalty on the M_u x M_v knot heights, in the free coefficients
tensor_penalty <- function(K_u_raw, K_v_raw, T_u, T_v) {
  M_u <- nrow(K_u_raw)
  M_v <- nrow(K_v_raw)
  K_uv_raw <- kronecker(K_u_raw, diag(M_v)) + kronecker(diag(M_u), K_v_raw)
  T_uv <- kronecker(T_u, T_v)
  t(T_uv) %*% K_uv_raw %*% T_uv
}

## row i of the result is W_u[i, ] (x) W_v[i, ]; the index of u moves slowest
row_products <- function(W_u, W_v) {
  n   <- nrow(W_u)
  d_u <- ncol(W_u)
  d_v <- ncol(W_v)
  stopifnot(nrow(W_v) == n)
  W_u_rep <- W_u[, rep(seq_len(d_u), each  = d_v), drop = FALSE]
  W_v_rep <- W_v[, rep(seq_len(d_v), times = d_u), drop = FALSE]
  W_u_rep * W_v_rep
}

## The projection, by the default pivoted QR of R (relative tolerance 1e-7).
## A rank-deficient M_uv means that a covariate pair cannot support the knots.
## No reported fit had this problem, so it stops here.
project_out_main_effects <- function(W_raw, W_u, W_v) {
  stopifnot(nrow(W_u) == nrow(W_raw), nrow(W_v) == nrow(W_raw))
  M_uv <- cbind(1, W_u, W_v)
  qr_M <- qr(M_uv)
  if (qr_M$rank < ncol(M_uv))
  stop(sprintf("the main-effect design of this pair has rank %d of %d: use fewer knots.", qr_M$rank,
      ncol(M_uv)))
  A_uv <- qr.coef(qr_M, W_raw)
  list(W_uv = W_raw - M_uv %*% A_uv, A_uv = A_uv)
}

## design, penalty and prediction rule for one pair (arguments: two main-effect bases)
build_interaction <- function(basis_u, basis_v) {
  stopifnot(nrow(basis_u$W) == nrow(basis_v$W))
  proj <- project_out_main_effects(row_products(basis_u$W, basis_v$W), basis_u$W, basis_v$W)
  K_uv <- tensor_penalty(rw2_penalty_raw(basis_u$M), rw2_penalty_raw(basis_v$M), basis_u$T, basis_v$T)
  list(W_uv = proj$W_uv, K_uv = K_uv, A_uv = proj$A_uv)
}

## interaction design at new values, with the projection coefficients of the fit
interaction_design_at <- function(u_new, v_new, basis_u, basis_v, A_uv, clip = TRUE) {
  W_u_new <- basis_u$design_new(u_new, type = "W", clip = clip)
  W_v_new <- basis_v$design_new(v_new, type = "W", clip = clip)
  row_products(W_u_new, W_v_new) - cbind(1, W_u_new, W_v_new) %*% A_uv
}
