## Knot checks and the support region of a sample (Table S1). Uses covariates only.
##   Rscript --vanilla scripts/02_knots_and_support.R <pilot|expansion|national>
##
## Admissible knot vectors give every pair design [1, W_u, W_v] full rank (pivoted QR, relative
## tolerance 1e-7). The national vector has the largest total among ten candidates with, in
## addition, every condition number below 1e5. The pilot vector was chosen by judgement after
## finding the largest admissible number for uninsurance. The script of the additional search
## made for the expansion was not kept, so this one only checks that choice.
source(file.path("R", "setup.R"))
s <- positional()
if (length(s) != 1 || !s %in% names(SAMPLES)) stop("samples: ", paste(names(SAMPLES), collapse = ", "),
    call. = FALSE)
x <- read_counties(s)
fit <- FITS[[s]]
pairs <- utils::combn(4, 2)
knots_at <- function(j, M) ls_build_one_full(x$X[, j], M = M)$W
pair_check <- function(M) {
  W <- lapply(1:4, function(j) knots_at(j, M[j]))
  z <- apply(pairs, 2, function(p) {
    A <- cbind(1, W[[p[1]]], W[[p[2]]])
    e <- svd(A, nu = 0, nv = 0)$d
    c(full = qr(A)$rank == ncol(A), condition = max(e) / min(e))
  })
  data.frame(pair = apply(pairs, 2, paste, collapse = "_"), full_rank = z["full", ] == 1,
      condition = z["condition", ])
}

largest <- vapply(1:4, function(j) max(Filter(function(M) {
  W <- cbind(1, knots_at(j, M))
  qr(W)$rank == ncol(W)
}, 4:20)), 0)
say("largest number of knots (4 to 20) with full rank, intercept included: %s",
    paste(COVARIATES, largest, collapse = ", "))
chosen <- pair_check(fit$settings$knots)
say("\nreported knots %s", paste(fit$settings$knots, collapse = ", "))
print(chosen, row.names = FALSE, digits = 3)
if (s == "national") {
  candidates <- list(c(12, 12, 10, 8), c(12, 12, 10, 10), c(12, 12, 12, 10), c(14, 14, 12, 10),
      c(16, 16, 12, 10), c(16, 16, 14, 12), c(18, 18, 14, 12), c(20, 20, 16, 12), c(16, 16, 12, 12),
      c(14, 14, 12, 12))
  z <- do.call(rbind, lapply(candidates, function(M) {
    p <- pair_check(M)
    data.frame(knots = paste(M, collapse = " "), total = sum(M), all_full_rank = all(p$full_rank),
        worst_condition = max(p$condition))
  }))
  z$admissible <- z$all_full_rank & z$worst_condition < 1e5
  say("")
  print(z, row.names = FALSE, digits = 3)
  best <- z[z$admissible, ]
  best <- best$knots[which.max(best$total)]
  say("largest admissible candidate: %s", best)
  stopifnot(best == paste(fit$settings$knots, collapse = " "))
}
g <- evaluation_grid()
model <- build_model(x, fit$settings)
rank_at <- function(M) {
  e <- svd(M, nu = 0, nv = 0)$d
  sum(e > 1e-10 * max(e))
}
for (f in names(FITS)[vapply(FITS, `[[`, "", "sample") == s]) {
  p <- FITS[[f]]$settings$pair
  n <- sum(in_support(x$X[, p[1]], x$X[, p[2]], g[, "u"], g[, "v"]))
  say("%-28s %s x %s: %d of 900 grid points supported", f, COVARIATES[p[1]], COVARIATES[p[2]], n)
  stopifnot(n == FITS[[f]]$support)
}
say("poverty x uninsurance: interaction columns %d, numerical rank %d; model matrix columns %d, numerical rank %d",
    length(interaction_columns(model)), rank_at(model$H[, interaction_columns(model)]), ncol(model$H),
    rank_at(model$H))
