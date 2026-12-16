## Single-interaction screens, joint models and four-corner contrasts with mgcv.
##   Rscript --vanilla scripts/03_gam_models.R fit <pilot|national>     fits and saves the models
##   Rscript --vanilla scripts/03_gam_models.R tables                   Tables S5, S6 and S23 from the saved models
## The reported fits used R 4.5.2 and mgcv 1.9-3. `fit national` takes a few minutes.
## Writes output/gam/. Saved models hold county data: keep them on your machine.
source(file.path("R", "setup.R"))
source(file.path("R", "gam.R"))
need_package("mgcv")
suppressPackageStartupMessages(library(mgcv))
a <- positional()
OUT <- option("out", file.path("output", "gam"))
model_file <- function(s) file.path(OUT, paste0(s, "_models.rds"))

if (identical(a[1], "fit") && isTRUE(a[2] %in% names(GAM_SPATIAL_K))) {
  if (file.exists(model_file(a[2]))) stop("already done: ", model_file(a[2]), call. = FALSE)
  d <- gam_data(read_counties(a[2]))
  f <- gam_models(a[2])
  models <- list()
  for (k in names(f)) {
    t0 <- proc.time()[[3]]
    models[[k]] <- gam(f[[k]], data = d, method = "REML")
    say("%-34s %6.1f s", k, proc.time()[[3]] - t0)
  }
  if (a[2] == "pilot") {  # leverage check: counties with at least five prescriptions per 100 persons
    x <- read_counties("pilot")
    models$pair_1_2_dispensing_at_least_5 <-
        gam(gam_formula("1_2"), data = d[to_original(x, "dispensing", x$X[, "dispensing"]) >= 5, ],
        method = "REML")
  }
  save_new(models, model_file(a[2]))
} else if (identical(a[1], "tables")) {
  daic <- function(m, small, big) AIC(m[[small]]) - AIC(m[[big]])
  screen <- joint <- contrast <- NULL
  for (s in names(GAM_SPATIAL_K)) {
    if (!file.exists(model_file(s))) stop(model_file(s),
        " is missing. Run: Rscript --vanilla scripts/03_gam_models.R fit ", s, call. = FALSE)
    m <- readRDS(model_file(s))
    for (pre in c("", "spatial_")) {
      spatial <- if (pre == "") "none" else sprintf("s(lon, lat, k = %d)", GAM_SPATIAL_K[[s]])
      id <- function(x) paste0(pre, x)
      for (p in GAM_PAIRS) if (!is.null(m[[id(paste0("pair_", p))]])) {
        t <- gam_term(m[[id(paste0("pair_", p))]], p)
        first <- id(paste0("pair_", p, "_tensor_first"))
        screen <- rbind(screen, data.frame(sample = s, spatial = spatial, pair = p,
            interaction = paste(COVARIATES[pair_of(p)], collapse = " x "), edf = t$edf, p = t$p,
            aic_reduction = daic(m, id("additive"), id(paste0("pair_", p))),
            aic_reduction_tensor_first = if (is.null(m[[first]])) NA else daic(m, id("additive"), first),
            flagged = if (s == "pilot" && pre == "") t$edf > 0.5 && t$p < 0.05 else NA))
      }
      for (p in c("2_3", "2_4")) {
        other <- setdiff(c("2_3", "2_4"), p)
        al <- gam_term(m[[id(paste0("pair_", p))]], p)
        jo <- gam_term(m[[id("joint")]], p)
        joint <- rbind(joint, data.frame(sample = s, spatial = spatial,
            interaction = paste(COVARIATES[pair_of(p)], collapse = " x "), alone_edf = al$edf, alone_p = al$p,
            joint_edf = jo$edf, joint_p = jo$p,
            aic_alone = daic(m, id("additive"), id(paste0("pair_", p))),
            aic_last = daic(m, id(paste0("pair_", other)), id("joint")),
            aic_last_conventional = m[[id(paste0("pair_", other))]]$aic - m[[id("joint")]]$aic))
      }
    }
    if (s == "pilot") {
      x <- read_counties(s)
      say("pilot: deviance explained %.1f%% additive, %.1f%% with 2_3, %.1f%% with 1_2, %.1f%% with 2_3 and the spatial smooth; nested F test for 1_2 p = %.3f; 1_2 without low dispensing p = %.3f",
          100 * summary(m$additive)$dev.expl, 100 * summary(m$pair_2_3)$dev.expl,
          100 * summary(m$pair_1_2)$dev.expl, 100 * summary(m$spatial_pair_2_3_tensor_first)$dev.expl,
          anova(m$additive, m$pair_1_2, test = "F")[2, "Pr(>F)"],
          gam_term(m$pair_1_2_dispensing_at_least_5, "1_2")$p)
    } else {
      x <- read_counties(s)
      lv <- function(j) comparison_levels(x$X[, j])
      row <- function(label, id,
          key) cbind(data.frame(interaction = paste(COVARIATES[pair_of(key)], collapse = " x "),
          model = label), gam_contrast(m[[id]], key, lv(pair_of(key)[1]), lv(pair_of(key)[2])))
      contrast <- rbind(row("one interaction", "pair_2_3", "2_3"), row("joint", "joint", "2_3"),
          row("one interaction, spatial", "spatial_pair_2_3", "2_3"),
          row("joint, spatial", "spatial_joint", "2_3"),
          row("one interaction, spatial", "spatial_pair_1_2", "1_2"))
    }
  }
  write_table(screen, file.path(OUT, "screen.csv"))
  write_table(joint, file.path(OUT, "joint.csv"))
  write_table(contrast, file.path(OUT, "contrasts.csv"))
  op <- options(digits = 4, width = 200)
  print(screen, row.names = FALSE)
  print(joint, row.names = FALSE)
  print(contrast, row.names = FALSE)
  options(op)
} else stop("usage: scripts/03_gam_models.R fit <pilot|national>   or   scripts/03_gam_models.R tables", call. = FALSE)
