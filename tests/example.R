source("example.R")
d <- read.delim("data/example/input.tsv")
x <- calculate(d)
stopifnot(file.size("results/figures/annotations.png") > 5000)
stopifnot(sum(x$rows)==9, sum(x$distinct)==7, length(unique(d$variant))==6,
          x$distinct[x$category=="missense"]==3)
stopifnot(inherits(try(calculate(rbind(d,d[1,])), silent=TRUE), "try-error"))
message("Counts and duplicate rejection passed")
