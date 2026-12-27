# Run from the project root with Rscript --vanilla.
calculate <- function(d) {
    stopifnot(nrow(d) > 0L, !anyNA(d))
    stopifnot(!anyDuplicated(d[c("variant","transcript")]))
    groups <- split(d$variant,d$consequence)
    data.frame(category=names(groups), rows=lengths(groups),
               distinct=vapply(groups,function(v) length(unique(v)),integer(1)))
}

main <- function() {
    d <- read.delim("data/example/input.tsv", stringsAsFactors = FALSE)
    out <- calculate(d)
    for (folder in c("results/tables", "results/figures"))
        dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    write.table(out, "results/tables/annotations.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
    png("results/figures/annotations.png", width = 1650, height = 990, res = 165)
    on.exit(dev.off())
    par(mar = c(4, 5, 4, 2), las = 1, fg = "#153c50", col.main = "#153c50")
    cols <- c("#116b69", "#a64b26")

    vals <- rbind(out$rows, out$distinct)
    pos <- barplot(vals,beside=TRUE,names.arg=out$category,ylim=c(0,7),border=NA,col=cols,
                   main="Transcript annotations and unique variants",yaxt="n")
    axis(2,at=0:5)
    text(pos,vals+.25,as.vector(vals))
    legend("top",c("Annotation rows","Distinct variants"),fill=cols,horiz=TRUE,bty="n")
    mtext("Synthetic data   |   Categories may overlap",1,2.5)
}

if (sys.nframe() == 0L) main()
