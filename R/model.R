## The support-aware additive spatial model with one interaction.
##
## `data` holds y (log rate), X (n x 4, each column scaled to [0, 1], in the
## order dispensing, poverty, uninsurance, age 65+) and coords (n x 2, scaled).
## `settings` comes from config/settings.R. settings$pair = c(2, 3) gives the
## poverty-uninsurance interaction, c(1, 2) dispensing-poverty.

COVARIATES <- c("dispensing", "poverty", "uninsurance", "age65")

## bases, design matrix and penalties; needs no outcome
build_model <- function(data, settings) {
  X <- as.matrix(data$X)
  M <- as.integer(settings$knots)
  pair <- as.integer(settings$pair)
  stopifnot(ncol(X) == length(M), length(pair) == 2L, pair[1] < pair[2])
  basis <- main_effect_bases(X, M)
  int <- build_interaction(basis[[pair[1]]], basis[[pair[2]]])
  ## q must average zero over the observations and carry no main effect there
  off <- max(abs(colSums(int$W_uv)), abs(crossprod(basis[[pair[1]]]$W, int$W_uv)),
      abs(crossprod(basis[[pair[2]]]$W, int$W_uv)))
  if (off > 1e-6) stop(sprintf("the interaction design is not orthogonal to the main effects (%.1e).", off))

  H <- cbind(1, do.call(cbind, lapply(basis, `[[`, "W")), int$W_uv)
  blocks <- list()
  at <- 1L
  for (j in seq_along(basis)) {
    blocks[[colnames(X)[j]]] <- c(list(columns = at + seq_len(M[j] - 1L)), main_effect_penalty(M[j]))
    at <- at + M[j] - 1L
  }
  blocks$interaction <- c(list(columns = at + seq_len(ncol(int$W_uv))),
      interaction_penalty(int$K_uv, M[pair[1]], M[pair[2]]))
  list(H = unname(H), blocks = blocks, basis = basis, A_uv = int$A_uv, pair = pair, knots = M)
}

## q at new covariate values: a matrix that multiplies the interaction coefficients
interaction_rows <- function(model, u_new, v_new)
interaction_design_at(u_new, v_new, model$basis[[model$pair[1]]], model$basis[[model$pair[2]]], model$A_uv)

## One chain, or one segment of a chain. A chain uses set.seed(seed). Passing the
## `state` returned by the previous segment continues that chain exactly.
fit_interaction_model <- function(data, settings, seed, sampling_var = NULL, state = NULL) {
  t0 <- proc.time()[[3]]
  model <- build_model(data, settings)
  D <- pairdist(data$coords)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  if (is.null(state)) {
    set.seed(seed)
    s0 <- starting_variances(data$y, data$X, data$coords, settings$nu)
    start <- list(spatial_var = max(s0$spatial_var, 0.01), residual_var = max(s0$residual_var, 0.01),
        range = s0$range,
        smooth = rep(1, length(model$blocks)))
  } else {
    stopifnot(settings$n_burn == 0L)
    start <- state
  }
  t1 <- proc.time()[[3]]
  fit <- gibbs_sampler(data$y, model$H, D, model$blocks, start, settings, sampling_var, rng_state = state$rng)
  fit$model <- model
  fit$settings <- settings
  fit$seed <- seed
  fit$seconds <- c(setup = t1 - t0, sampling = proc.time()[[3]] - t1)
  fit
}

## joins the segments of one chain
join_segments <- function(parts) {
  out <- parts[[1]]
  if (length(parts) > 1L) {
    d <- lapply(parts, `[[`, "draws")
    out$draws <- list(coef = do.call(rbind, lapply(d, `[[`, "coef")),
        smooth = do.call(rbind, lapply(d, `[[`, "smooth")))
    for (k in c("spatial_var", "residual_var", "range")) out$draws[[k]] <- unlist(lapply(d, `[[`, k))
    out$spatial_effect$every_tenth <- do.call(cbind, lapply(parts, function(p) p$spatial_effect$every_tenth))
    for (k in c("sum", "sum_sq", "n")) out$spatial_effect[[k]] <-
        Reduce(`+`, lapply(parts, function(p) p$spatial_effect[[k]]))
    out$accepted <- Reduce(`+`, lapply(parts, `[[`, "accepted"))
    out$seconds <- Reduce(`+`, lapply(parts, `[[`, "seconds"))
    out$state <- parts[[length(parts)]]$state
  }
  out
}
