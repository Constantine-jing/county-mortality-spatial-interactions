## Entry point. From the repository folder:
##   Rscript --vanilla run.R check       compare the main reported results with the files in inputs/
##   Rscript --vanilla run.R toy         fit the model to a small synthetic example
##   Rscript --vanilla run.R preflight   report which parts of the full study can run here; fits nothing
## The stages of the full study are separate scripts; see README.md. Nothing here starts them.

here <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(here)) setwd(dirname(normalizePath(here[1])))
command <- commandArgs(TRUE)
command <- if (length(command)) command[1] else "help"

if (command == "check") {
  for (f in c("support.R", "diagnostics.R", "quick_check.R")) source(file.path("R", f))
  if (!isTRUE(run_quick_check())) quit(save = "no", status = 1L)
} else if (command == "toy") {
  source(file.path("examples", "toy.R"))
} else if (command == "preflight") {
  source(file.path("R", "preflight.R"))
  if (!isTRUE(run_preflight())) quit(save = "no", status = 1L)
} else {
  known <- command %in% c("help", "--help", "-h")
  if (!known) cat("unknown command: ", command, "\n\n", sep = "")
  cat("Usage, from the repository folder:\n\n",
      "  Rscript --vanilla run.R check       main reported results from saved summaries (seconds, base R)\n",
      "  Rscript --vanilla run.R toy         small synthetic example, real model fit (under a minute, base R)\n",
      "  Rscript --vanilla run.R preflight   what the full study needs and what is present (fits nothing)\n\n",
      "README.md lists the scripts of the full study.\n", sep = "")
  if (!known) quit(save = "no", status = 2L)
}
