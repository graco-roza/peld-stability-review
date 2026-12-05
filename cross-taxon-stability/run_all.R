# Run from repository root: Rscript cross-taxon-stability/run_all.R PROJECT_ROOT ARCHIVES
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
project <- normalizePath(args[1])
archives <- normalizePath(args[2])
base <- "cross-taxon-stability"
source(file.path(base, "common.R"))
set.seed(2026)
for (step in sort(list.files(base, pattern = "^[0-9]{2}_.*[.]R$", full.names = TRUE))) {
  message(basename(step))
  source(step)
}
writeLines(trimws(capture.output(sessionInfo()), which = "right"), file.path(base, "software-versions.txt"))
deps <- c("data.table", "betapart", "ggplot2", "patchwork", "ragg", "scales", "readxl")
versions <- sprintf("%s %s", deps, vapply(deps, function(p) as.character(packageVersion(p)), character(1)))
cat("\nDeclared package versions\n", paste(versions, collapse = "\n"), "\n",
    file = file.path(base, "software-versions.txt"), append = TRUE, sep = "")
