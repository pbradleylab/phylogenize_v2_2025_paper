library(ape)
library(data.table)
library(ggtree)
library(ggtreeExtra)

strip_globdb <- function(x) {
  sub("^/fs/project/bradley\\.720/db/globdb/v226/globdb_r226_genome_fasta/R226CHUNK[0-9]{3}/|\\.fa\\.gz$", "", x)
}

mouse <- fread("mouse-gut.smp", skip = "=", header = FALSE)
marine  <- fread("marine.smp", skip = "=", header = FALSE)
human <- fread("human-gut.smp", skip = "=", header = FALSE)
midas <- fread("midas.smp", skip = "=", header = FALSE)

tree <- read.tree("bacteria_globdb_r226.tree")

thresholds <- fread("thresholds.tsv")
ani10 <- thresholds[metric == "ani" & relationship == "Same species", threshold_10]

linker <- fread("globdb_k31_md5_source.tsv", header = FALSE)
linker[, V2 := strip_globdb(V2)]
linker[, V2 := sub("\\.fa\\.gz$", "", V2)]

mouse[, V5 := sub("\\.fna$", "", V5)]
mouse[, V5 := sub("mouse-gut/fasta/", "", V5)]

marine[, V5 := sub("\\.fna$", "", V5)]
marine[, V5 := sub("marine/fasta/", "", V5)]

human[, V5 := sub("\\.fna$", "", V5)]
human[, V5 := sub("human-gut/fasta/", "", V5)]

midas[, V5 := sub("\\.fna\\.gz$", "", V5)]
midas[, V5 := sub("midas_1.2/fasta/", "", V5)]


setkey(linker, V1)
lmidas <- linker[midas, on = .(V1 = V2)]
lmouse <- linker[mouse, on = .(V1 = V2)]
lhuman <- linker[human, on = .(V1 = V2)]
lmarine <- linker[marine, on = .(V1 = V2)]

mlmidas <- lmidas[, .SD[which.max(V8)], by = V5]
mlmouse <- lmouse[, .SD[which.max(V8)], by = V5]
mlhuman <- lhuman[, .SD[which.max(V8)], by = V5]
mlmarine <- lmarine[, .SD[which.max(V8)], by = V5]


mlmidas <- mlmidas[V8 >= ani10]
mlhuman <- mlhuman[V8 >= ani10]
mlmouse <- mlmouse[V8 >= ani10]
mlmarine <- mlmarine[V8 >= ani10]

present <- data.table(label = tree$tip.label)
present[, `:=`(
  midas  = label %in% mlmidas$V2,
  mouse  = label %in% mlmouse$V2,
  human  = label %in% mlhuman$V2,
  marine = label %in% mlmarine$V2
)]

keep_tips <- unique(c(
  mlmidas$V2,
  mlmouse$V2,
  mlhuman$V2,
  mlmarine$V2
))
keep_tips2 <- intersect(keep_tips, tree$tip.label)
tree_sub <- keep.tip(tree, keep_tips2)

present <- present[label %in% tree_sub$tip.label]

p <- ggtree(tree_sub, layout = "circular", branch.length = "none")

new_scale_fill <- ggnewscale::new_scale_fill
geom_tile  <- ggplot2::geom_tile

p +
  geom_fruit(
    data = present,
    geom = geom_tile,
    aes(y = label, fill = marine),
    width = 0.03,
    offset = 0.02
  ) +
  scale_fill_manual(values = c("FALSE" = NA, "TRUE" = "cyan")) +
  
  ggnewscale::new_scale_fill() +
  
  geom_fruit(
    data = present,
    geom = geom_tile,
    aes(y = label, fill = mouse),
    width = 0.03,
    offset = 0.05
  ) +
  scale_fill_manual(values = c("FALSE" = NA, "TRUE" = "green")) +

  ggnewscale::new_scale_fill() +
  
  geom_fruit(
    data = present,
    geom = geom_tile,
    aes(y = label, fill = human),
    width = 0.03,
    offset = 0.05
  ) +
  scale_fill_manual(values = c("FALSE" = NA, "TRUE" = "brown")) +
  
  geom_fruit(
    data = present,
    geom = geom_tile,
    aes(y = label, fill = midas),
    width = 0.03,
    offset = 0.02
  ) +
  scale_fill_manual(values = c("FALSE" = NA, "TRUE" = "black")) +
  
  ggnewscale::new_scale_fill() +
  
  ggplot2::theme(legend.position = "none")




