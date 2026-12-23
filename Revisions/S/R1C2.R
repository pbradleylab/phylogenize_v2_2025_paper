#!/usr/bin/env Rscript
# One UpSet plot per dataset, using every available standard taxonomic level.
# Uses the same exact gene IDs and q <= alpha definition as gene_dropout.py.
library(ggplot2)

args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(if (length(args) >= 1) args[[1]] else ".")
out <- if (length(args) >= 2) args[[2]] else file.path(root, "output", "ancombc2_gene_upsets")
alpha <- if (length(args) >= 3) as.numeric(args[[3]]) else 0.05

dir.create(out, recursive=TRUE, showWarnings=FALSE)

levels <- c("phylum", "class", "order", "family", "genus", "species")
datasets <- c("mouse", "marine", "cirrhosis")
pairwise <- list()
inputs <- list()
cnts <- list()

for (dataset in datasets) {
    paths <- setNames(file.path(root, "output", dataset, "ancombc2", levels,
                               "all-results.csv"), levels)
    paths <- paths[file.exists(paths)]
    ranks <- names(paths)
    if (length(ranks) < 2) stop("Need at least two levels for ", dataset)
    tables <- lapply(paths, function(path) {
        x <- read.csv(path, check.names=FALSE, na.strings=c("NA", "NaN", ""))
        stopifnot(all(c("gene", "q.value") %in% names(x)))
        x <- x[!is.na(x$gene), c("gene", "q.value")]
        list(all=unique(x$gene),
             sig=unique(x$gene[!is.na(x$q.value) & x$q.value <= alpha]))
    })
    sets <- lapply(tables, `[[`, "sig")
    genes <- sort(unique(unlist(sets, use.names=FALSE)))
    if (!length(genes)) stop("No significant genes for ", dataset)
    membership <- vapply(sets, function(s) genes %in% s, logical(length(genes)))
    colnames(membership) <- ranks
    
    write.csv(data.frame(gene=genes, membership, check.names=FALSE),
              file.path(out, paste0(dataset, "-membership.csv")), row.names=FALSE)

    # Each gene appears in exactly one column.
    keys <- apply(membership, 1, function(x) paste(as.integer(x), collapse=""))
    cnts <- table(keys)
    keys_sorted <- names(cnts)[order(-as.integer(cnts), names(cnts))]
    n <- length(keys_sorted)
    bits <- t(vapply(strsplit(keys_sorted, ""), as.integer, integer(length(ranks))))
    
    intersections <- data.frame(intersection=seq_len(n),
        levels=vapply(seq_len(n), function(i) paste(ranks[bits[i, ] == 1], collapse=" & "), ""),
        n_genes=as.integer(cnts[keys_sorted]))
    
    write.csv(intersections, file.path(out, paste0(dataset, "-intersections.csv")), row.names=FALSE)
    sizes <- data.frame(level=ranks, y=rev(seq_along(ranks)), n_genes=lengths(sets))
    cnts[[dataset]] <- data.frame(dataset=dataset, sizes[c("level", "n_genes")])
    inputs[[dataset]] <- data.frame(dataset=dataset, level=ranks, input=unname(paths),
        resolved_input=normalizePath(unname(paths)), md5=unname(tools::md5sum(paths)))

    for (a in ranks) for (b in setdiff(ranks, a)) {
        dropped <- setdiff(sets[[a]], sets[[b]])
        pairwise[[length(pairwise) + 1L]] <- data.frame(
            case=dataset, from_level=a, to_level=b,
            significant_from=length(sets[[a]]), significant_to=length(sets[[b]]),
            retained=length(intersect(sets[[a]], sets[[b]])), dropped=length(dropped),
            dropped_absent_from_next=length(setdiff(dropped, tables[[b]]$all)),
            proportion_dropped=if (length(sets[[a]])) length(dropped)/length(sets[[a]]) else NA_real_)}
            
    # Verify that the exclusive intersections reconstruct every input set.
    color <- c(mouse="#426C96", marine="#25897D", cirrhosis="#AD6251")[[dataset]]
    bars <- ggplot(intersections, aes(intersection, n_genes)) +
        geom_col(width=.68, fill=color) +
        geom_text(aes(label=n_genes), vjust=-.35, size=3.3) +
        scale_x_continuous(limits=c(.4, n+.6), expand=c(0, 0)) +
        scale_y_continuous(expand=expansion(mult=c(0, .16))) +
        labs(x=NULL, y="Genes in exclusive intersection") +
        theme_classic(base_size=11) +
        theme(axis.text.x=element_blank(), axis.ticks.x=element_blank(),
              axis.line.x=element_blank(), plot.margin=margin(8, 12, 2, 8))
    
    matrix_data <- expand.grid(intersection=seq_len(n), rank=seq_along(ranks))
    matrix_data$y <- length(ranks) + 1 - matrix_data$rank
    matrix_data$present <- bits[cbind(matrix_data$intersection, matrix_data$rank)] == 1
    
    connectors <- data.frame(intersection=seq_len(n),
        ymin=apply(bits, 1, function(x) min(sizes$y[x == 1])),
        ymax=apply(bits, 1, function(x) max(sizes$y[x == 1])))
    
    matrix_plot <- ggplot(matrix_data, aes(intersection, y)) +
        geom_hline(yintercept=sizes$y, color="#F0F1F3", linewidth=8) +
        geom_segment(data=connectors, aes(x=intersection, xend=intersection, y=ymin, yend=ymax),
                     inherit.aes=FALSE, linewidth=.65, color=color) +
        geom_point(color="#D6D9DD", size=2.8) +
        geom_point(data=matrix_data[matrix_data$present, ], color=color, size=3.1) +
        scale_x_continuous(limits=c(.4, n+.6), expand=c(0, 0)) +
        scale_y_continuous(breaks=sizes$y, labels=tools::toTitleCase(ranks),
                           limits=c(.5, length(ranks)+.5), expand=c(0, 0)) +
        theme_void(base_size=11) + theme(axis.text.y=element_text(color="#30343B"),
                                       plot.margin=margin(2, 12, 8, 8))
    
    totals <- ggplot(sizes, aes(n_genes, y)) +
        geom_col(orientation="y", width=.6, fill=color) +
        geom_text(aes(label=n_genes), hjust=1.15, size=3.3) +
        scale_x_reverse(expand=expansion(mult=c(.3, 0))) +
        scale_y_continuous(limits=c(.5, length(ranks)+.5), expand=c(0, 0)) +
        labs(x="Significant genes per level", y=NULL) +
        theme_classic(base_size=10) +
        theme(axis.text.y=element_blank(), axis.ticks.y=element_blank(),
              axis.line.y=element_blank(), plot.margin=margin(2, 4, 8, 14))
    
    top <- ggplotGrob(bars)
    bottom <- ggplotGrob(matrix_plot)
    top$widths <- bottom$widths <- grid::unit.pmax(top$widths, bottom$widths)
    left <- ggplotGrob(totals)
    left$heights <- bottom$heights <- grid::unit.pmax(left$heights, bottom$heights)
    
    draw <- function() {
        grid::grid.newpage()
        grid::grid.text(paste0(tools::toTitleCase(dataset), ": significant-gene overlap"),
                        x=.035, y=.966, just="left", gp=grid::gpar(fontsize=19, fontface="bold"))
        grid::grid.text(sprintf("ANCOMBC2 | q <= %.2g | %s unique significant genes | %d taxonomic levels",
                                alpha, format(length(genes), big.mark=","), length(ranks)),
                        x=.035, y=.922, just="left", gp=grid::gpar(fontsize=11, col="#555B63"))
        grid::pushViewport(grid::viewport(x=.5, y=.49, width=.96, height=.77,
            layout=grid::grid.layout(2, 2, widths=c(2.7, 10), heights=c(3.1, 1.65))))
        grid::pushViewport(grid::viewport(layout.pos.row=1, layout.pos.col=2))
        grid::grid.draw(top)
        grid::popViewport()
        grid::pushViewport(grid::viewport(layout.pos.row=2, layout.pos.col=2))
        grid::grid.draw(bottom)
        grid::popViewport()
        grid::pushViewport(grid::viewport(layout.pos.row=2, layout.pos.col=1))
        grid::grid.draw(left)
        grid::popViewport(2)
        grid::grid.text("Connected dots identify the levels in each exclusive intersection; bars count exact gene IDs.\nPositive and negative effects pooled. An inactive dot means not significant or absent from that level's results.",
                        x=.035, y=.038, just="left", gp=grid::gpar(fontsize=9, col="#555B63"))}
    
    for (ext in c("png", "pdf", "svg")) {
        path <- file.path(out, paste0(dataset, "-upset.", ext))
        if (ext == "png") png(path, width=14, height=7.5, units="in", res=200)
        if (ext == "pdf") pdf(path, width=14, height=7.5, useDingbats=FALSE)
        if (ext == "svg") svg(path, width=14, height=7.5)
        draw()
        dev.off()}}

# One page with vertically stacked panels~
for (ext in c("png", "pdf", "svg")) {
    path <- file.path(out, paste0("combined-upset.", ext))
    if (ext == "png") png(path, width=12, height=18, units="in", res=300)
    if (ext == "pdf") pdf(path, width=12, height=18, useDingbats=FALSE)
    if (ext == "svg") svg(path, width=12, height=18)
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(layout=grid::grid.layout(3, 1)))
    for (i in seq_along(datasets)) {
        grid::pushViewport(grid::viewport(layout.pos.row=i, layout.pos.col=1))
        draw_panel(panels[[datasets[[i]]]], label=letters[[i]])
        grid::popViewport()
    }
    grid::popViewport()
    dev.off()
}
                   
write.csv(do.call(rbind, pairwise), file.path(out, "all-pairs-gene-dropout.csv"), row.names=FALSE, na="NA")
write.csv(do.call(rbind, cnts), file.path(out, "set-sizes.csv"), row.names=FALSE)
