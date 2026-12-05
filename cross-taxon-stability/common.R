suppressPackageStartupMessages(library(data.table))
out <- file.path(base, "results")
local <- file.path(base, "_local")
for (p in c(out, local, file.path(base, "figures"))) dir.create(p, recursive = TRUE, showWarnings = FALSE)
group_labels <- c(phyto = "Phytoplankton", zoo = "Zooplankton", larvae = "Ichthyoplankton larvae",
                  benthos = "Benthos", fish = "Fish", crust = "Crustaceans", birds = "Birds")
group_order <- names(group_labels)
core_metrics <- c("richness", "taxonomic", "replacement", "nestedness", "quantitative",
                  "aggregate", "functional_feeding", "ses_feeding")
metric_labels <- c(richness = "Richness change", taxonomic = "Sørensen", replacement = "Species replacement",
                   nestedness = "Nestedness", quantitative = "Bray–Curtis", aggregate = "Aggregate abundance",
                   functional_feeding = "Feeding composition", ses_feeding = "Feeding SES")
save_local <- function(x, file) saveRDS(x, file.path(local, paste0(file, ".rds")))
read_local <- function(file) readRDS(file.path(local, paste0(file, ".rds")))
emit <- function(x, file) fwrite(x, file.path(out, paste0(file, ".csv")), na = "")
num <- function(v) suppressWarnings(as.numeric(sub(",", ".", v, fixed = TRUE)))
read_dwca <- function(key) {
  path <- file.path(archives, paste0(key, ".zip"))
  ids <- unzip(path, list = TRUE)$Name
  read <- function(member) {
    selected <- ids[grepl(member, basename(ids))]
    if (!length(selected)) return(data.table())
    stopifnot(length(selected) == 1L)
    fread(cmd = sprintf("unzip -p %s %s", shQuote(path), shQuote(selected)), colClasses = "character",
          sep = "\t", encoding = "UTF-8", quote = "", na.strings = c("", "NA"), showProgress = FALSE)
  }
  list(event = read("^event[.]txt$"), occurrence = read("^occurrence[.]txt$"), measure = read("measurement.*[.]txt$"))
}
date_parse <- function(x) {
  d <- as.IDate(x, format = "%Y-%m-%d")
  slash <- grepl("/", x, fixed = TRUE)
  long <- slash & grepl("/[0-9]{4}$", x)
  d[long] <- as.IDate(x[long], format = "%m/%d/%Y")
  d[slash & !long] <- as.IDate(x[slash & !long], format = "%m/%d/%y")
  d
}
month_index <- function(d) as.integer(format(d, "%Y")) * 12L + as.integer(format(d, "%m")) - 1L
coalesce_string <- function(x, y) ifelse(is.na(x) | !nzchar(x), y, x)
serial <- function(x) num(sub("^.*:", "", x))
month_ids <- function(x) sub("(:[12][0-9]{3}:)([1-9]):", "\\10\\2:", x, perl = TRUE)
finite_mean <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
finite_median <- function(x) if (any(is.finite(x))) median(x[is.finite(x)]) else NA_real_
ci <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 30L) return(c(lower = NA_real_, upper = NA_real_))
  setNames(as.numeric(quantile(x, c(.025, .975))), c("lower", "upper"))
}
# Resample consecutive calendar years jointly for all stations and dimensions.
# An unsampled year stays an empty slot. Windows never wrap around sample endpoints.
year_draws <- function(year, block = 2L, reps = 399L) {
  yr <- seq.int(min(year), max(year))
  roots <- seq_len(max(1L, length(yr) - block + 1L))
  size <- min(block, length(yr))
  by_year <- split(seq_along(year), year)
  replicate(reps, {
    starts <- sample(roots, ceiling(length(yr) / size), replace = TRUE)
    pos <- as.vector(outer(seq_len(size) - 1L, starts, "+"))[seq_along(yr)]
    unlist(by_year[as.character(yr[pos])], use.names = FALSE)
  }, simplify = FALSE)
}
adjust <- function(y, season, time = NULL) {
  # Calendar means estimated in the exact matched panel.
  if (is.null(time)) return(y - ave(y, season, FUN = mean))
  residuals(lm(y ~ factor(season) + time))
}
safe_cor <- function(x, y) {
  if (length(x) < 3L || diff(range(x)) < 1e-12 || diff(range(y)) < 1e-12) return(NA_real_)
  cor(x, y, method = "spearman")
}
