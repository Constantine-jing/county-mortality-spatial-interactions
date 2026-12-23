## Reports what can run here. Fits nothing and writes nothing.
## Returns FALSE only if a file of the repository itself is missing or damaged. Missing downloads,
## packages or earlier outputs of the full study are reported, not treated as errors.

run_preflight <- function() {
  ok <- TRUE
  line <- function(state, what, detail = "") cat(sprintf("  %-8s %s%s\n", state, what,
      if (nzchar(detail)) paste0(": ", detail) else ""))
  required <- function(pass, what, detail = "") {
    if (!isTRUE(pass)) ok <<- FALSE
    line(if (isTRUE(pass)) "ok" else "BROKEN", what, if (isTRUE(pass)) "" else detail)
  }

  cat("\nRepository (needed by check and toy)\n")
  required(getRversion() >= "4.2.0", paste("R", getRversion()), "R 4.2 or later is needed")
  # Use an explicit list so deleting a script cannot make the check pass.
  code <- c(
      "R/diagnostics.R", "R/gam.R", "R/interaction_basis.R", "R/model.R", "R/penalties.R",
      "R/preflight.R", "R/quick_check.R", "R/sampler.R", "R/setup.R", "R/simulation.R",
      "R/spatial.R", "R/spline_basis.R", "R/support.R", "config/settings.R",
      "config/simulation.R", "examples/toy.R", "run.R", "scripts/01_county_samples.R",
      "scripts/02_knots_and_support.R", "scripts/03_gam_models.R",
      "scripts/04_sampling_variances.R", "scripts/05_fit.R", "scripts/06_summarise_fit.R",
      "scripts/07_gam_surface_comparison.R", "scripts/08_residual_diagnostics.R",
      "scripts/09_simulation.R", "scripts/10_figures.R", "scripts/11_quick_check_inputs.R",
      "scripts/12_sampler_validation.R", "scripts/13_additional_diagnostics.R",
      "scripts/14_estimability.R")
  missing <- code[!file.exists(code)]
  if (length(missing)) {
    line("BROKEN", "missing R files", paste(missing, collapse = ", "))
    return(invisible(FALSE))
  }
  bad <- Filter(function(f) inherits(tryCatch(parse(f), error = function(e) e, warning = function(e) e),
      "condition"), code)
  required(!length(bad), sprintf("%d R files", length(code)),
      if (length(bad)) paste("cannot be read:", paste(bad, collapse = ", ")) else "")
  if (!ok) return(invisible(FALSE))
  source(file.path("R", "setup.R"))
  source(file.path("R", "simulation.R"))
  source(file.path("R", "quick_check.R"))
  required(all(vapply(FITS, function(f) sum(f$segments) == f$settings$n_iter &&
      f$segments[1] > f$settings$n_burn && length(f$settings$knots) == 4L, TRUE)), "settings of the seven fits",
      "config/settings.R is inconsistent")
  e <- tryCatch({
    for (f in names(CHECK_FILES)) read_check_input(f, "inputs")
    ""
  }, error = conditionMessage)
  required(!nzchar(e), sprintf("%d input files of the quick check", length(CHECK_FILES)), e)
  e <- tryCatch({
    read_benchmarks(file.path("config", "published_values.csv"))
    ""
  }, error = conditionMessage)
  required(!nzchar(e), "437 reference values", e)

  cat("\nOptional packages (full study only)\n")
  have <- function(p) requireNamespace(p, quietly = TRUE)
  ver <- function(p) as.character(utils::packageVersion(p))
  for (p in c("mgcv", "sf", "loo", "posterior")) line(if (have(p)) "ok" else "missing", p,
      if (!have(p)) "see config/software.csv" else
      if (p == "mgcv" && ver(p) != "1.9.3") paste(ver(p), "installed; the reported fits used 1.9-3") else
      ver(p))

  cat("\nDownloads (data/raw; config/data_sources.md explains each one)\n")
  columns <- function(f, sep) tryCatch(sub("^\ufeff", "",
      gsub("\"", "", strsplit(readLines(f, 1L, warn = FALSE, encoding = "UTF-8"), sep, fixed = TRUE)[[1]])),
      error = function(e) character(0))
  raw <- list(c("wonder/Multiple Cause of Death_2018-2024_Single Race.xls", "\t", "County", "County Code", "Deaths",
      "Population", "Crude Rate"),
      c("cdc_dispensing/2023County Opioid Dispensing Rates.csv", ",", "YEAR", "STATE_COUNTY_FIP_U",
      "opioid_dispensing_rate"),
      c("acs/ACSST5Y2023.S1701-Data.csv", ",", "GEO_ID", "S1701_C03_001E", "S1701_C03_001M"),
      c("acs/ACSST5Y2023.S2701-Data.csv", ",", "GEO_ID", "S2701_C05_001E", "S2701_C05_001M"),
      c("acs/ACSST5Y2023.S0101-Data.csv", ",", "GEO_ID", "S0101_C02_030E", "S0101_C02_030M"),
      c("census_centroids/CenPop2020_Mean_CO.txt", ",", "STATEFP", "COUNTYFP", "LATITUDE", "LONGITUDE"))
  for (r in raw) {
    f <- file.path("data", "raw", r[1])
    if (!file.exists(f)) {
      line("missing", r[1])
      next
    }
    gone <- setdiff(r[-(1:2)], columns(f, r[2]))
    line(if (length(gone)) "CHECK" else "ok", r[1],
        if (length(gone)) paste("no column", paste(gone, collapse = ", ")) else "")
  }
  shape <- file.path("data", "raw", "boundaries", "cb_2023_us_county_500k.shp")
  line(if (file.exists(shape)) "ok" else "missing", "boundaries/cb_2023_us_county_500k.shp",
      if (file.exists(shape)) "" else "maps only")

  cat("\nCounty samples (data/counties)\n")
  g <- evaluation_grid()
  for (s in names(SAMPLES)) {
    if (!file.exists(counties_file(s))) {
      line("missing", s, sprintf("%d counties expected", SAMPLES[[s]]$n))
      next
    }
    x <- tryCatch(read_counties(s), error = function(e) e)
    if (inherits(x, "error")) {
      line("CHECK", s, conditionMessage(x))
      next
    }
    for (k in unique(lapply(Filter(function(f) f$sample == s, FITS),
        function(f) list(pair = f$settings$pair, want = f$support)))) {
      n <- sum(in_support(x$X[, k$pair[1]], x$X[, k$pair[2]], g[, "u"], g[, "v"]))
      line(if (n == k$want) "ok" else "CHECK", sprintf("%s, %d counties", s, nrow(x$X)),
          sprintf("%s x %s, %d supported points%s", COVARIATES[k$pair[1]], COVARIATES[k$pair[2]], n,
          if (n == k$want) "" else sprintf(", expected %d", k$want)))
    }
  }

  cat("\nFull study: selected prerequisites only\n")
  counties <- function(s) counties_file(s)
  chains <- function(fit) unlist(lapply(seq_along(FITS[[fit]]$seeds),
      function(k) chain_file(fit, k, seq_along(FITS[[fit]]$segments))))
  gam <- function(s) file.path("output", "gam", paste0(s, "_models.rds"))
  downloads <- file.path("data", "raw", vapply(raw, `[`, "", 1))
  tables <- function(f) file.path("output", "summary", f, "surface.csv")
  v <- file.path("output", "sampling_variances.rds")
  sim <- file.path("output", "simulation")
  input_sources <- c(counties("national"), chains("national"), chains("national_dispensing"),
      chains("national_knots10"), tables("national"), tables("national_dispensing"),
      tables("national_knots10"), tables("expansion"),
      file.path("output", "summary", "national", "references.csv"),
      file.path("output", "summary", "national_unequal_precision",
          c("surface.csv", "parameters.csv", "contrasts.csv", "diagnostics.csv")),
      file.path(sim, c("simulation_contrasts_by_replicate.csv", "simulation_surfaces_by_replicate.csv")))
  both <- unlist(lapply(c("pilot", "national"), counties))
  stages <- list(
      list("01 county samples", downloads),
      list("02 knots and support", unlist(lapply(names(SAMPLES), counties))),
      list("03 GAM screens", both, "mgcv"),
      list("04 sampling variances", c(counties("national"), gam("national"))),
      list("05 fit: pilot, expansion", c(counties("pilot"), counties("expansion"))),
      list("05 fit: national, constant variance (three fits)", counties("national")),
      list("05 fit: national, unequal precision", c(counties("national"), v)),
      list("06 summaries of a fit", chains("national")),
      list("07 GAM surface comparison", c(gam("national"), tables("national")), "mgcv"),
      list("08 residual diagnostics", c(gam("pilot"), gam("national"), chains("national"), chains("pilot")),
      "mgcv"),
      list("09 simulation: responses, fits", counties("pilot"), "mgcv"),
      list("09 simulation: scores", c(file.path(sim, "responses.rds"), file.path(sim, "bayes"),
      file.path(sim, "gam"))),
      list("10 figures", c(counties("national"), tables("national"), shape), c("mgcv", "sf")),
      list("11 inputs of the quick check", input_sources),
      list("13 additional diagnostics", file.path("inputs", paste0("national_", c("poverty_uninsurance",
      "dispensing_poverty", "unequal_precision", "knot_sensitivity"), "_draws.csv.gz")), c("loo", "posterior")),
      list("14 estimability of the contrasts", counties("national")))
  for (s in stages) {
    gone <- s[[2]][!file.exists(s[[2]])]
    pk <- if (length(s) > 2) Filter(Negate(have), s[[3]]) else character(0)
    n <- length(gone)
    line(if (n || length(pk)) "waiting" else "present", s[[1]],
        paste(c(if (n) paste0("needs ", gone[1], if (n > 1) sprintf(" and %d more", n - 1L)),
        if (length(pk)) paste("package", paste(pk, collapse = ", "))), collapse = "; "))
  }
  cat("\nNo model was fitted. ",
      if (ok) "Required scripts and input files passed the preliminary checks." else
      "The repository is incomplete: download it again.", "\n", sep = "")
  invisible(ok)
}
