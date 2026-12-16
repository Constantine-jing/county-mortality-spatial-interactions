## Where the data support the interaction, and the two ways of reporting it.
##
##   q    the interaction in the likelihood; averages zero over the counties
##   g_S  q minus its average over the supported grid points, draw by draw
##   g_G  q minus its average over the whole grid, draw by draw
## Only the constant differs. Fitted rates and four-corner contrasts do not.

evaluation_grid <- function(size = GRID_SIZE) {
  g <- seq(0, 1, length.out = size)
  as.matrix(expand.grid(u = g, v = g, KEEP.OUT.ATTRS = FALSE))       # u moves fastest
}

## ray casting; vx, vy are the corners of a polygon in order
in_polygon <- function(px, py, vx, vy) {
  n <- length(vx)
  inside <- rep(FALSE, length(px))
  j <- n
  for (i in seq_len(n)) {
    d <- vy[j] - vy[i]
    if (abs(d) > .Machine$double.eps)
    inside <- xor(inside, ((vy[i] > py) != (vy[j] > py)) & (px < (vx[j] - vx[i]) * (py - vy[i]) / d + vx[i]))
    j <- i
  }
  inside
}

## TRUE where (pu, pv) lies in the convex hull of the observed pairs and between
## the 1st and 99th percentiles of both covariates. Uses covariates only.
in_support <- function(xu, xv, pu, pv, percentiles = SUPPORT_PERCENTILES) {
  h <- grDevices::chull(xu, xv)
  bu <- stats::quantile(xu, percentiles)
  bv <- stats::quantile(xv, percentiles)
  unname(in_polygon(pu, pv, xu[h], xv[h]) & pu >= bu[1] & pu <= bu[2] & pv >= bv[1] & pv <= bv[2])
}

## number of observations within `radius` of each point (scaled covariates)
nearby_count <- function(xu, xv, pu, pv, radius)
vapply(seq_along(pu), function(k) sum(sqrt((xu - pu[k])^2 + (xv - pv[k])^2) <= radius), 1L)

## Four corners: a = (low u, low v), b = (high, low), c = (low, high), d = (high, high).
## q(a) - q(b) - q(c) + q(d) is the change in log rate from low to high u at high v
## minus the same change at low v. Main effects and centring constants cancel.
CONTRAST <- c(a = 1, b = -1, c = -1, d = 1)
corners <- function(u_levels, v_levels)
data.frame(corner = c("a", "b", "c", "d"), u = unname(u_levels)[c(1, 2, 1, 2)],
    v = unname(v_levels)[c(1, 1, 2, 2)])

## nearest grid value to each element of x
nearest_grid <- function(x, size = GRID_SIZE) {
  g <- seq(0, 1, length.out = size)
  g[vapply(x, function(z) which.min(abs(g - z)), 1L)]
}

## Rebuilds the model design of a chain and evaluates what the reports need.
##   grid, supported        the 900 points and the support rule
##   rows_grid              interaction design at the grid points
surface_operators <- function(data, model) {
  g <- evaluation_grid()
  xu <- data$X[, model$pair[1]]
  xv <- data$X[, model$pair[2]]
  list(grid = g, supported = in_support(xu, xv, g[, "u"], g[, "v"]),
      rows_grid = interaction_rows(model, g[, "u"], g[, "v"]))
}
interaction_columns <- function(model) model$blocks$interaction$columns

## draws of the interaction at the supported points (points x draws) under one reference
surface_draws <- function(ops, beta, reference = c("supported", "county", "full_grid")) {
  reference <- match.arg(reference)
  W <- ops$rows_grid[ops$supported, , drop = FALSE]
  shift <- switch(reference, supported = colMeans(W), county = rep(0, ncol(W)),
      full_grid = colMeans(ops$rows_grid))
  sweep(W, 2, shift) %*% t(beta)
}

## back to the original units; dispensing was rescaled on the log scale
to_original <- function(data, covariate, t) {
  s <- data$X_scale[data$X_scale$covariate == covariate, ]
  z <- s$lo + t * (s$hi - s$lo)
  if (s$log) exp(z) else z
}

## Comparison levels: the quartiles of the two covariates. The pilot uses the levels
## of the simulation design, the values at normalised ranks 0.25 and 0.75.
normalised_rank <- function(x) {
  r <- rank(x, ties.method = "average")
  (r - min(r)) / (max(r) - min(r))
}
rank_map <- function(x) {
  u <- normalised_rank(x)
  o <- order(x)
  keep <- !duplicated(x[o])
  list(x = x[o][keep], u = u[o][keep])
}
value_at_rank <- function(map, u) stats::approx(map$u, map$x, xout = u, rule = 2)$y
comparison_levels <- function(x, p = c(0.25, 0.75), by_rank = FALSE)
if (by_rank) value_at_rank(rank_map(x), p) else unname(stats::quantile(x, p))
