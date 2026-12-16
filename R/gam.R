## Generalised additive models with mgcv: formulas, records and contrasts.
## Tables S5, S6, S22 and S23 and the sampling variances of the unequal-precision fit.

GAM_PAIRS <- c("1_2", "1_3", "1_4", "2_3", "2_4", "3_4")
pair_of <- function(key) as.integer(strsplit(key, "_", fixed = TRUE)[[1]])
GAM_SPATIAL_K <- c(pilot = 60, national = 200)

## y ~ four smooths [+ ti() terms] [+ s(lon, lat)]. `tensor_first` writes the interaction
## before the spatial smooth; the fit is the same but the AIC correction depends on the order.
gam_formula <- function(pairs = character(0), spatial_k = NA, tensor_first = FALSE) {
  main <- paste("y ~", paste(sprintf("s(%s)", COVARIATES), collapse = " + "))
  ti <- paste(vapply(pairs, function(p) sprintf(" + ti(%s, %s)", COVARIATES[pair_of(p)[1]],
      COVARIATES[pair_of(p)[2]]), ""), collapse = "")
  sp <- if (is.na(spatial_k)) "" else sprintf(" + s(lon, lat, k = %d)", as.integer(spatial_k))
  stats::as.formula(if (tensor_first) paste0(main, ti, sp) else paste0(main, sp, ti))
}

## the models of each sample
gam_models <- function(sample) {
  k <- GAM_SPATIAL_K[[sample]]
  joint <- c("2_3", "2_4")
  # no six-pair spatial screen in the pilot
  spatial_pairs <- if (sample == "national") GAM_PAIRS else joint
  f <- list(additive = gam_formula(), joint = gam_formula(joint), joint_reversed = gam_formula(rev(joint)),
      spatial_additive = gam_formula(spatial_k = k), spatial_joint = gam_formula(joint, k),
      spatial_joint_reversed = gam_formula(rev(joint), k),
      spatial_joint_tensor_first = gam_formula(joint, k, TRUE))
  for (p in GAM_PAIRS) f[[paste0("pair_", p)]] <- gam_formula(p)
  for (p in spatial_pairs) {
    f[[paste0("spatial_pair_", p)]] <- gam_formula(p, k)
    f[[paste0("spatial_pair_", p, "_tensor_first")]] <- gam_formula(p, k, TRUE)
  }
  f
}
gam_data <- function(data) data.frame(y = data$y, data$X, data$coords)

## covariate names in the order of the model's four main effects
gam_covariates <-
    function(m) vapply(m$smooth[vapply(m$smooth,
    function(s) !inherits(s, "tensor.smooth") && length(s$term) == 1L, TRUE)], `[[`, "", "term")
gam_tensor <- function(m, key) {
  want <- gam_covariates(m)[pair_of(key)]
  hit <- Filter(function(s) inherits(s, "tensor.smooth") && identical(s$term, want), m$smooth)
  if (length(hit) == 1L) hit[[1]] else NULL
}
gam_term <- function(m, key) {
  s <- gam_tensor(m, key)
  st <- summary(m)$s.table
  data.frame(edf = st[s$label, "edf"], F = st[s$label, "F"], p = st[s$label, "p-value"])
}
## the fitted interaction at new values of its two covariates
gam_surface <- function(m, key, u, v) {
  s <- gam_tensor(m, key)
  frame <- m$model
  nd <- as.data.frame(lapply(frame[setdiff(names(frame), "y")], function(z) rep(stats::median(z), length(u))))
  nd[[s$term[1]]] <- u
  nd[[s$term[2]]] <- v
  i <- s$first.para:s$last.para
  drop(stats::predict(m, nd, type = "lpmatrix")[, i, drop = FALSE] %*% stats::coef(m)[i])
}
## four-corner contrast with Wald intervals from Vp and Vc; the other terms cancel
gam_contrast <- function(m, key, u_levels, v_levels) {
  cv <- gam_covariates(m)
  cr <- corners(u_levels, v_levels)
  frame <- m$model
  nd <- as.data.frame(lapply(frame[setdiff(names(frame), "y")], function(z) rep(stats::median(z), 4)))
  nd[[cv[pair_of(key)[1]]]] <- cr$u
  nd[[cv[pair_of(key)[2]]]] <- cr$v
  w <- drop(CONTRAST %*% stats::predict(m, nd, type = "lpmatrix"))
  est <- sum(w * stats::coef(m))
  z <- stats::qnorm(0.975)
  do.call(cbind, c(list(data.frame(estimate = est)), lapply(c(vp = FALSE, vc = TRUE), function(u) {
    se <- sqrt(drop(w %*% stats::vcov(m, unconditional = u) %*% w))
    data.frame(se = se, lo = est - z * se, hi = est + z * se)
  })))
}
