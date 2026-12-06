base <- "regional-cross-taxon-stability"
source(file.path(base,"00_config.R"))
scripts <- sort(list.files(base,pattern="^(0[1-9]|1[01])_.*[.]R$",full.names=TRUE))
stopifnot(identical(substr(basename(scripts),1,2),sprintf("%02d",1:11)))
for(script in scripts){message(basename(script));source(script)}
writeLines(c(trimws(capture.output(sessionInfo()),which="right"),"",vapply(c("data.table","iNEXT","betapart","ggplot2","patchwork","ragg"),
  function(p)paste(p,packageVersion(p)),character(1))),file.path(base,"software-versions.txt"))
