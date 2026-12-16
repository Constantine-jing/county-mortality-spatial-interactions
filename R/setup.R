## Loads the shared code. Every script is run from the repository root.

if (!file.exists(file.path("R", "setup.R")) || !file.exists(file.path("config", "settings.R")))
stop("Run this command from the repository folder (the one that contains run.R).", call. = FALSE)

source(file.path("config", "settings.R"))
for (f in c("spline_basis", "interaction_basis", "penalties", "spatial", "sampler", "model", "support",
    "diagnostics"))
source(file.path("R", paste0(f, ".R")))
rm(f)

say <- function(...) cat(sprintf(...), "\n", sep = "")

## results of long runs are never overwritten
save_new <- function(object, file) {
  if (file.exists(file)) stop("the file exists and is not overwritten: ", file, call. = FALSE)
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  part <- paste0(file, ".part")
  saveRDS(object, part)
  if (!file.rename(part, file)) stop("could not write ", file, call. = FALSE)
  say("saved %s (%.1f MB)", file, file.size(file) / 1024^2)
}
write_table <- function(x, file) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(x, file, row.names = FALSE)
  say("wrote %s", file)
}

## name=value arguments of a script, e.g. iterations=200
option <- function(name, default = NULL, args = commandArgs(TRUE)) {
  hit <- grep(paste0("^", name, "="), args, value = TRUE)
  if (length(hit)) sub("^[^=]*=", "", hit[1]) else default
}
positional <- function(args = commandArgs(TRUE)) args[!grepl("=", args, fixed = TRUE)]
need_package <- function(p) if (!requireNamespace(p, quietly = TRUE))
stop(sprintf("this step needs the R package '%s'; see config/software.csv.", p), call. = FALSE)

counties_file <- function(sample) file.path("data", "counties", paste0(sample, ".rds"))
read_counties <- function(sample) {
  f <- counties_file(sample)
  if (!file.exists(f)) stop(sprintf("%s is missing. Build it with: Rscript --vanilla scripts/01_county_samples.R %s",
      f, sample), call. = FALSE)
  x <- readRDS(f)
  if (nrow(x$X) != SAMPLES[[sample]]$n) stop(sprintf("the %s sample has %d counties, expected %d.", sample,
      nrow(x$X), SAMPLES[[sample]]$n), call. = FALSE)
  x
}

chain_file <- function(fit, chain, segment = 1L, out = file.path("output", "chains"))
file.path(out, sprintf("%s_chain%d_segment%d.rds", fit, chain, segment))
## both chains of a fit, segments joined
read_chains <- function(fit, out = file.path("output", "chains")) {
  F <- FITS[[fit]]
  lapply(seq_along(F$seeds), function(k) {
    f <- vapply(seq_along(F$segments), function(s) chain_file(fit, k, s, out), "")
    if (any(!file.exists(f))) stop("missing: ", paste(f[!file.exists(f)], collapse = ", "),
        ". Run scripts/05_fit.R first.", call. = FALSE)
    join_segments(lapply(f, readRDS))
  })
}
