args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
project <- normalizePath(args[1L], mustWork = TRUE)
archives <- normalizePath(args[2L], mustWork = TRUE)
base <- "annual-cross-taxon-stability/reconstruction-revision"
source(file.path("cross-taxon-stability", "common.R"))
source(file.path(base, "reconstruct.R"))
