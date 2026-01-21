library(ape)
library(ggtree)
library(tidyverse)
library(ggplot2)
library(viridis)
library(reshape2)
library(pheatmap)
library(plotly)
library(data.table)


read_in_files <- function(lst) {
  out <- lapply(lst, function(f)
    read.table(
      f,
      header=FALSE,
      sep=",",
      comment.char="=",
      blank.lines.skip=TRUE,
      stringsAsFactors=FALSE
    )
  )
  return(out)
}
read_in_tax <- function(lst) {
  out <- lapply(lst, function(f)
    read.table(
      f,
      header=TRUE,
      sep=",",
      comment.char="=",
      blank.lines.skip=TRUE,
      stringsAsFactors=FALSE
    )
  )
  return(out)
}
read_in_map <- function(lst) {
  out <- lapply(lst, function(f) {
    if (file.size(f) == 0) {
      return(data.frame(V1=character(), stringsAsFactors=FALSE))
    }
    read.table(
      f,
      header=FALSE,
      sep="\t",
      comment.char="=",
      blank.lines.skip=TRUE,
      stringsAsFactors=FALSE
    )
  })
  return(out)
}
add_taxonomic_info <- function(df1, df2, tax_list){
  smp_cmp <- lapply(names(smp_cmp), function(nm) {
    df <- smp_cmp[[nm]]
    if (nm %in% names(df1)) {
      tax_df <- df2[[nm]][c("query_name","family","genus","species")]
      tax_prefixed <- tax_df %>%
        rename_with(~ paste0(nm, "_query_", .x), .cols=-query_name)
      df <- df %>%
        left_join(tax_prefixed, by="query_name", relationship="many-to-many")
    }
    df
  }) |> setNames(names(smp_cmp))
  smp_cmp <- lapply(names(smp_cmp), function(nm) {
    df <- smp_cmp[[nm]]
    if (nm %in% names(df1)) {
      tax_df <- df2[[nm]][c("query_name","family","genus","species")]
      tax_prefixed <- tax_df %>%
        rename_with(~ paste0(nm, "_target_", .x), .cols=-query_name)
      df <- df %>%
        left_join(tax_prefixed, by=c("name"="query_name"))
    }
    df
  }) |> setNames(names(smp_cmp))
  smp_cmp <- lapply(names(smp_cmp), function(nm) {
    df <- smp_cmp[[nm]]
    family_query_col <- paste0(nm, "_query_family")
    genus_query_col <- paste0(nm, "_query_genus")
    species_query_col <- paste0(nm, "_query_species")
    family_target_col <- paste0(nm, "_target_family")
    genus_target_col <- paste0(nm, "_target_genus")
    species_target_col <- paste0(nm, "_target_species")
    if (all(c(family_query_col, genus_query_col, species_query_col, family_target_col, genus_target_col, species_target_col) %in% colnames(df))) {
      df <- df %>%
        mutate(
          family_target_match =ifelse(.data[[family_target_col]]  == .data[[family_query_col]],  "same_family",  "different_family"),
          genus_target_match  =ifelse(.data[[genus_target_col]]   == .data[[genus_query_col]],   "same_genus",   "different_genus"),
          species_target_match=ifelse(.data[[species_target_col]] == .data[[species_query_col]], "same_species", "different_species")
        )
    } else {
      message("Skipping ", nm, " — missing expected columns.")
    }
    df
  }) |> setNames(names(smp_cmp))
  return(smp_cmp)
}
check_taxon_level_match <- function(lst){
  print(lst)
  all <- lapply(lst, function(df) {
    df %>%
      mutate(
        family_match  =as.character(family_target_match),
        genus_match  =as.character(genus_target_match),
        species_match=as.character(species_target_match)
      )
  }) %>%
    bind_rows(.id="habitat") %>%
    mutate(
      relationship=case_when(
        family_match == "same_family" & genus_match == "same_genus" & species_match == "same_species" ~ "Same species",
        family_match == "same_family" & genus_match == "same_genus" & species_match == "different_species" ~ "Same genus",
        family_match == "same_family" & genus_match == "different_genus" & species_match == "same_species" ~ "Same family",
        family_match == "different_family" & genus_match == "different_genus" & species_match == "different_species" ~ "Different family",
        TRUE ~ "Other"
      ),
      relationship=factor(
        relationship,
        levels=c(
          "Same species",
          "Same genus",
          "Same family",
          "Different family"
        )
      ),
      similarity =as.numeric(similarity),
      #composition=as.numeric(composition),
      ani        =as.numeric(ani)
    ) %>%
    #select(relationship, similarity, composition, ani) %>%
    select(relationship, similarity, ani) %>%
    pivot_longer(
      #cols=c(similarity, composition, ani),
      cols=c(similarity, ani),
      names_to="metric",
      values_to="value"
    ) %>%
    filter(!is.na(value))
  return(all)
}
plot_threshold_dist <- function(df, thresholds_long) {
  df$rel_num <- as.numeric(df$relationship)
  thresholds_long$rel_num <- as.numeric(thresholds_long$relationship)
  
  ggplot(df, aes(x=relationship, y=value, fill=relationship)) +
    geom_violin(alpha=0.6, trim=FALSE) +
    geom_boxplot(width=0.1, outlier.shape=NA, color="black") +
  geom_segment(
    data=thresholds_long,
    aes(
      x=rel_num - 0.45,
      xend=rel_num + 0.45,
      y=thresh_value,
      yend=thresh_value,
      group=interaction(metric, relationship)
    ),
    inherit.aes=FALSE,
    linetype="dashed",
    linewidth=0.6,
    color="black"
  ) +
  geom_text(
    data=thresholds_long,
    aes(
      x=rel_num + 0.5,    # adjust right of violin (keeps labels readable)
      y=thresh_value,
      label=label,
      group=interaction(metric, relationship)
    ),
    inherit.aes=FALSE,
    hjust=0,
    size=3.5,
    fontface="bold"
  ) +
    facet_wrap(~ metric, scales="free_y", ncol=3) +
    scale_fill_viridis_d(
      option="plasma",
      direction=-1,
      name="Relationship"
    ) +
    theme_minimal() +
    labs(
      title="Distribution of Sourmash Kmer in Self to Self Pairwise Comparison",
      x=NULL,
      y="Metric value"
    ) +
    theme(
      axis.text.x=element_blank(),
      axis.ticks.x=element_blank(),
      legend.position="right",
      strip.text=element_text(size=11, face="bold")
    )
}
make_map_list <- function(map, name) {
  map_list  <- read_in_map(map)
  name_list <- read_in_map(name)
  names(map_list)  <- basename(gsub("_species_map$",     "", tools::file_path_sans_ext(map)))
  names(name_list) <- basename(gsub("_k31_md5_source$", "", tools::file_path_sans_ext(name)))
  
  name_list <- lapply(name_list, function(df) {
    if ("V2" %in% names(df)) df$V2 <- sub(".*(MGYG[0-9]+).*", "\\1", df$V2)
    df
  })
  common <- intersect(names(name_list), names(map_list))
  out <- lapply(common, function(nm) {
    df1 <- name_list[[nm]]
    df2 <- map_list[[nm]]
    merged <- merge(df1, df2, by.x="V2", by.y="V1", all.x=TRUE)
    names(merged) <- c("V1", "md5", "V2")
    merged[complete.cases(merged), ]
  })
  names(out) <- common
  return(out)
}
fix_smp_list <- function(smp_list){
  smp_list <- lapply(
    smp_list,
    function(df) {
      if (is.data.frame(df) && ncol(df) == 6) {
        colnames(df) <- c(
          "similarity", "md5", "name",
          "query_filename", "query_name", "ani"
        )
      }
      df$query_name <- sub(".*(MGYG[0-9]+).*", "\\1", df$query_filename)
      df$query_filename <- NULL
      return(df)
    }
  )
  return(smp_list)
}
merge_smp_map <- function(smp_list, merged_list) {
  common <- intersect(names(smp_list), names(merged_list))
  out <- lapply(common, function(nm) {
    smp <- as.data.table(smp_list[[nm]])
    ref <- as.data.table(unique(merged_list[[nm]][c("md5", "V1")]))
    
    smp[, md5 := as.character(md5)]
    ref[, md5 := as.character(md5)]
    
    setkey(ref, md5)
    merged <- ref[smp, on="md5"]

    if ("V2" %in% names(merged)) {
      merged[, name := V2]
      merged[, c("V2", "V1") := NULL]
    }
    merged$name <- merged$V1
    merged$V1 <- NULL
    merged$md5 <- NULL
    return(as.data.frame(merged))
  })
  names(out) <- common
  return(out)
}
check_same_cluster <- function(smp_list, merged_list) {
  common <- intersect(names(smp_list), names(merged_list))
  out <- lapply(common, function(nm) {
    smp <- smp_list[[nm]]
    mrg <- merged_list[[nm]]
    mrg_sub <- mrg[, c("query_name", "node_head", "family", "genus", "species")]
    df <- dplyr::left_join(smp, mrg_sub, by="query_name")
    df$same_node_head <- df$name == df$node_head
    df
  })
  names(out) <- common
  return(out)
}

load_input_files <- function(
  dir,
  smp_pattern = "\\.smp$",
  tax_pattern = "\\.csv$",
  map_pattern = "\\.txt$",
  name_pattern = "\\.tsv$",
  full.names = TRUE
) {
  smp <- list.files(dir, pattern = smp_pattern, full.names = full.names)
  tax <- list.files(dir, pattern = tax_pattern, full.names = full.names)
  map <- list.files(dir, pattern = map_pattern, full.names = full.names)
  name <- list.files(dir, pattern = name_pattern, full.names = full.names)
  list(
    smp = smp,
    tax = tax,
    map = map,
    name = name
  )
}

args <- commandArgs(trailingOnly = TRUE)
input_dir <- args[1]
files <- load_input_files(input_dir)

smp <- files$smp
tax <- files$tax
map <- files$map
name <- files$name

tax_list <- read_in_tax(tax)
names(tax_list) <- basename(gsub("-taxonomy$", "", tools::file_path_sans_ext(tax)))

# These both need to be processed by the name
map_list <- make_map_list(map, name)
merged_list <- lapply(names(map_list), function(n) {
  # Skip missing entries
  if (is.null(map_list[[n]]) || is.null(tax_list[[n]]))
    return(NULL)
  # Join map_list + tax_list
  df <- dplyr::left_join(map_list[[n]], tax_list[[n]], 
                         by=c("V2"="cluster"))
  # Remove rows containing "Species_rep"
  df <- df[!apply(df, 1, function(x) any(grepl("Species_rep", x))), ]
  # Drop unwanted taxonomy columns if they exist
  drop_cols <- c("domain", "phylum", "class", "order")
  df <- df[ , !(names(df) %in% drop_cols), drop=FALSE]
  df
})
names(merged_list) <- names(map_list)
rm(map); rm(name); rm(tax); rm(map_list)

smp_list <-read_in_files(smp)
names(smp_list) <- tools::file_path_sans_ext(smp)
smp_list <- lapply(smp_list, function(f) f[f$V1 != 1, !(names(f) %in% c("V3", "V7"))])

smp_list <- fix_smp_list(smp_list)
smp_list <- merge_smp_map(smp_list, merged_list)

merged_list <- lapply(merged_list, function(df) {
    if (is.data.frame(df)) {
      if ("V1" %in% names(df)) names(df)[names(df) == "V1"] <- "query_name"
      if ("V2" %in% names(df)) names(df)[names(df) == "V2"] <- "node_head"
    }
    df
  })

# This code block can be removed in lue of the other one below if cmp is used 
# in the final figure.
cmp_list <- vector("list", length(smp_list))
for (i in seq_along(smp_list)) {
  df <- smp_list[[i]]
  cmp_list[[i]] <- df[, c("name", "query_name")]
}
names(cmp_list) <- names(smp_list)
#cmp_list <- read_in_files(cmp)
#cmp_list <- lapply(cmp_list, function(f) f[!apply(f == "similarity", 1, any), ])
#names(cmp_list) <- tools::file_path_sans_ext(cmp)
#cmp_list <- lapply(cmp_list, function(f) f %>%
#                     rename(composition=similarity) %>%
#                     select(name, query_name, composition))

smp_cmp <- check_same_cluster(smp_list, merged_list)
rm(smp); rm(smp_list)
smp_cmp <- add_taxonomic_info(smp_cmp, merged_list, tax_list)
rm(merged_list); rm(tax_list)

all <- check_taxon_level_match(smp_cmp) %>% filter(!is.na(relationship))
rm(smp_cmp)

thresholds <- all %>%
  group_by(metric, relationship) %>%
  summarize(
    threshold_50=quantile(value, 0.50),
    threshold_25=quantile(value, 0.25),
    threshold_10=quantile(value, 0.10),
    threshold_05=quantile(value, 0.05),
    .groups="drop"
  )
relationship_levels <- c("Same species", "Same genus", "Same family", "Different family")
thresholds_long <- thresholds %>%
  pivot_longer(
    cols=starts_with("threshold_"),
    names_to="percentile",
    values_to="thresh_value"
  ) %>%
  mutate(
    percentile=factor(
      percentile,
      levels=c("threshold_05","threshold_10", "threshold_25", "threshold_50"),
      labels=c("5%", "10%", "25%", "50%")
    ),
    label=paste0(percentile, " (", round(thresh_value, 3), ")")
  ) %>%
  mutate(
    v_offset=case_when(
      percentile == "5%" ~ -1.2,
      percentile == "10%" ~ -0.2,
      percentile == "25%" ~ 1.0,
      percentile == "50%" ~  1.8
    )
  ) %>%
  mutate(
    relationship=factor(relationship, levels=relationship_levels),
    relationship_num=as.numeric(relationship)
  )

p1 <- plot_threshold_dist(all, thresholds_long)

saveRDS(p1, "thresholds_figure_marine.rds")
write_csv(thresholds, "thresholds_marine.csv")
