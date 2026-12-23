#!/usr/bin/env Rscript
# R1C5: transposase double-ring profiles from saved cirrhosis family results. Includes 
# every annotated transposase in the cirrhosis, irrespective of significance.
#
# Input: saved association tests, phenotypes, trees, and gene-presence matrices.
# Output: output/cirrhosis/ancombc2/family/R1C5/

script_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)

root <- if (length(script_arg)) {
    dirname(normalizePath(sub("^--file=", "", script_arg[[1]])))
} else {
    normalizePath(getwd())
}

pkgload::load_all(file.path(root, "package", "phylogenize"), quiet=TRUE)
input_dir <- file.path(root, "output", "cirrhosis", "ancombc2", "family")
out_dir <- file.path(input_dir, "R1C5")

dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)

core_path <- file.path(input_dir, "class-ancombc2-lachnospiraceae.rds")
core <- readRDS(core_path)

stopifnot(core$options("taxon_level") == "family")

# The saved database can contian other reference families. Restrict profiles
# to families actually modeled in this analysis (currently Lachnospiraceae).
families <- sort(unique(core$list_signif$results.matrix$taxon))

annotations <- phylogenize:::gene.report.annotations(core$list_pheno$pz.db, core$list_signif)
genes <- unique(annotations$gene[grepl("transposase", annotations$annotation, ignore.case=TRUE, fixed=FALSE)])
saved_genes <- unique(unlist(lapply(core$list_pheno$pz.db$gene.presence[families], rownames), use.names=FALSE))
genes <- sort(intersect(genes, saved_genes))

# Exact gene IDs include nonsignificant genes. Passing keywords to the report                                                  
# would apply its significance filter, so search annotations above instead.                                                    
opts <- phylogenize:::pz.resolve.options(.opts=core$options, out_dir=out_dir, gene_plot_ids=NULL,gene_plot_pd=c(0, 1), gene_plot_max=Inf, skip_graphs=FALSE)
profiles <- phylogenize:::gene.report.data(core, genes=genes, families=families, .opts=opts)

phylogenize::render_gene_report(
    core, genes=genes, families=families, output_file="R1C5.html",                                                             
    do_cache=FALSE, .opts=opts)
