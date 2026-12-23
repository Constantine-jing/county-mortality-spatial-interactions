## Numerical estimability of the four-corner contrasts (Table 4, Table S16(b), Table S35, Sections
## S4.1 and S5.5). A design calculation from the national county sample: fits nothing, reads no chain.
##   Rscript --vanilla scripts/14_estimability.R [out=output/estimability]
##
## For the designs of the two national models (F8, F10) and of the knot-sensitivity fit (F12) it
## gives: the rank and
## condition number of the projection design M_uv = [1, W_u, W_v]; the numerical rank and nullity of
## the model matrix H at relative singular-value cutoffs 1e-8, 1e-10 and 1e-12; and, at each cutoff,
## r0 = |V0' l| / |l|, the share of the length of the contrast vector l that lies in the numerical
## null space of H (V0: right singular vectors with singular values at or below the cutoff). The
## same is done for the two log rate ratios whose difference is the contrast.
##
## r0 values near 1e-15 are rounding error and change in the first digit with the linear algebra
## library. For the poverty-uninsurance contrasts at the cutoff 1e-10 the paper therefore prints the
## bound "< 1e-14" (F8 and F12), and this script checks bounds, not digits. For dispensing-poverty
## the paper prints 6.7e-12 at 1e-10 and "below 3e-10" over the three cutoffs.
##
## It also gives, for each knot vector, the six projection designs of the knot rule of Section S1.1
## (full column rank by pivoted QR at 1e-7; largest condition number below 1e5) and the number of
## knot rectangles of the interaction that contain a county (Tables S1 and S35).
## Writes estimability.csv, pair_designs.csv and knot_rectangles.csv.
source(file.path("R", "setup.R"))
out <- option("out", file.path("output", "estimability"))
FITS_HERE <- c("national", "national_dispensing", "national_knots10")
CUTOFFS <- c(1e-8, 1e-10, 1e-12)
data <- read_counties("national")
rows <- do.call(rbind, lapply(FITS_HERE, function(fit) {
  F <- FITS[[fit]]
  model <- build_model(data, F$settings)
  p <- model$pair
  xu <- data$X[, p[1]]
  xv <- data$X[, p[2]]
  lu <- comparison_levels(xu, by_rank = isTRUE(F$levels_by_rank))
  lv <- comparison_levels(xv, by_rank = isTRUE(F$levels_by_rank))
  ic <- interaction_columns(model)
  ## corners a, b, c, d = (low, low), (high, low), (low, high), (high, high); weights +1, -1, -1, +1
  corner <- interaction_rows(model, lu[c(1, 2, 1, 2)], lv[c(1, 1, 2, 2)])
  vec <- function(main, int) {
    z <- numeric(ncol(model$H))
    z[model$blocks[[p[1]]]$columns] <- main
    z[ic] <- int
    z
  }
  d_main <- drop(model$basis[[p[1]]]$design_new(lu[2], type = "W", clip = TRUE) -
      model$basis[[p[1]]]$design_new(lu[1], type = "W", clip = TRUE))
  vectors <- list(contrast = vec(0, drop(crossprod(corner, c(1, -1, -1, 1)))),
      log_rate_ratio_low = vec(d_main, corner[2, ] - corner[1, ]),
      log_rate_ratio_high = vec(d_main, corner[4, ] - corner[3, ]))
  MP <- cbind(1, model$basis[[p[1]]]$W, model$basis[[p[2]]]$W)
  dm <- svd(MP, nu = 0, nv = 0)$d
  sv <- svd(model$H, nu = 0, nv = ncol(model$H))
  rel <- sv$d / sv$d[1]
  r0 <- function(l, cut) {
    V0 <- sv$v[, rel <= cut, drop = FALSE]
    sqrt(sum(crossprod(V0, l)^2) / sum(l^2))
  }
  do.call(rbind, lapply(CUTOFFS, function(cut) data.frame(fit = fit, label = F$label,
      knots = paste(F$settings$knots, collapse = " "), pair = paste(COVARIATES[p], collapse = " x "),
      projection_columns = ncol(MP), projection_rank = qr(MP)$rank,
      projection_condition = dm[1] / dm[length(dm)],
      design_columns = ncol(model$H), cutoff = cut, design_rank = sum(rel > cut),
      nullity = sum(rel <= cut), r0_contrast = r0(vectors$contrast, cut),
      r0_log_rate_ratio_low = r0(vectors$log_rate_ratio_low, cut),
      r0_log_rate_ratio_high = r0(vectors$log_rate_ratio_high, cut),
      interaction_penalty_rank = model$blocks$interaction$rank)))
}))
print(rows[, c("fit", "knots", "projection_rank", "projection_columns", "projection_condition", "cutoff",
    "design_rank", "design_columns", "nullity", "r0_contrast")], row.names = FALSE, digits = 3)
table_out <- function(x, name) write_table(x, file.path(out, paste0(name, ".csv")))
table_out(rows, "estimability")

## ---- the knot rule for each knot vector: all six projection designs
pairs <- utils::combn(4, 2)
pair_rows <- do.call(rbind, lapply(unique(lapply(FITS[FITS_HERE], function(F) F$settings$knots)), function(M) {
  W <- lapply(1:4, function(j) ls_build_one_full(data$X[, j], M = M[j])$W)
  do.call(rbind, lapply(seq_len(ncol(pairs)), function(k) {
    A <- cbind(1, W[[pairs[1, k]]], W[[pairs[2, k]]])
    e <- svd(A, nu = 0, nv = 0)$d
    data.frame(knots = paste(M, collapse = " "), pair = paste(COVARIATES[pairs[, k]], collapse = " x "),
        columns = ncol(A), rank = qr(A)$rank, condition = max(e) / min(e))
  }))
}))
say("")
print(pair_rows, row.names = FALSE, digits = 3)
table_out(pair_rows, "pair_designs")

## ---- knot rectangles of the interaction that contain a county. A county on a knot line belongs
## to the rectangle below or to the left of it: intervals (t_k, t_k+1], the first one closed.
rectangles <- do.call(rbind, lapply(FITS_HERE, function(fit) {
  F <- FITS[[fit]]
  p <- F$settings$pair
  M <- F$settings$knots[p]
  cell <- function(x, m) findInterval(x, seq(0, 1, length.out = m), rightmost.closed = TRUE, left.open = TRUE)
  data.frame(fit = fit, knots = paste(F$settings$knots, collapse = " "), rectangles = (M[1] - 1L) * (M[2] - 1L),
      with_a_county = nrow(unique(cbind(cell(data$X[, p[1]], M[1]), cell(data$X[, p[2]], M[2])))))
}))
say("")
print(rectangles, row.names = FALSE)
table_out(rectangles, "knot_rectangles")
at <- function(fit, cut) rows[rows$fit == fit & rows$cutoff == cut, ]
## the values printed in the paper; r0 is compared with a bound
stopifnot(
    at("national", 1e-10)$projection_rank == 27, at("national", 1e-10)$design_rank == 137,
    at("national", 1e-10)$design_columns == 216, at("national", 1e-10)$nullity == 79,
    at("national_dispensing", 1e-10)$projection_rank == 31, at("national_dispensing", 1e-10)$design_columns == 276,
    identical(rows$design_rank[rows$fit == "national_dispensing"], c(169L, 172L, 174L)),
    at("national_knots10", 1e-10)$projection_rank == 25, at("national_knots10", 1e-10)$design_rank == 124,
    at("national_knots10", 1e-10)$design_columns == 184,
    identical(rows$design_rank[rows$fit == "national"], c(135L, 137L, 137L)),
    identical(rows$design_rank[rows$fit == "national_knots10"], c(122L, 124L, 124L)),
    at("national", 1e-10)$r0_contrast < 1e-14, at("national_knots10", 1e-10)$r0_contrast < 1e-14,
    max(at("national", 1e-10)[c("r0_log_rate_ratio_low", "r0_log_rate_ratio_high")]) < 1e-12,
    max(rows$r0_contrast[rows$fit != "national_dispensing"]) < 6e-10,
    abs(at("national_dispensing", 1e-10)$r0_contrast / 6.7e-12 - 1) < 0.05,
    max(rows$r0_contrast[rows$fit == "national_dispensing"]) < 3e-10,
    max(rows$r0_contrast, rows$r0_log_rate_ratio_low, rows$r0_log_rate_ratio_high) < 1e-8,
    all(pair_rows$rank == pair_rows$columns), max(pair_rows$condition) < 1e5,
    all(round(tapply(pair_rows$condition, pair_rows$knots, max) / 1e4, 1) == 3.7),
    rectangles$with_a_county[rectangles$fit == "national"] == 71,
    rectangles$with_a_county[rectangles$fit == "national_knots10"] == 62)
say("\nThe ranks equal the reported ones. r0 of the poverty-uninsurance contrasts is below 1e-14 at the cutoff")
say("1e-10 and below 6e-10 at all three; for dispensing-poverty it is 6.7e-12 at 1e-10 and below 3e-10 throughout.")
say("Both knot vectors meet the knot rule (largest condition number 3.7e4); 71 of 165 and 62 of 135 knot")
say("rectangles contain a county.")
