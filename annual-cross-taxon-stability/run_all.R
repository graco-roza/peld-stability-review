args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
project <- normalizePath(args[1L])
archives <- normalizePath(args[2L])
base <- "annual-cross-taxon-stability"
source(file.path(base, "00_config.R"))
stages <- sort(list.files(base, pattern = "^(0[1-9]|1[0-4])_.*[.]R$", full.names = TRUE))
stopifnot(identical(substr(basename(stages),1L,2L),sprintf("%02d",1:14)))
for (stage in stages) {
  message(basename(stage))
  source(stage)
}
deps <- c("data.table", "readxl", "iNEXT", "betapart", "ggplot2", "patchwork", "ragg")
writeLines(c(trimws(capture.output(sessionInfo()), which = "right"), "",
             paste(deps, vapply(deps, function(x) as.character(packageVersion(x)), character(1)))),
           file.path(base, "software-versions.txt"))
