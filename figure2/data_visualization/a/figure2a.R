library(ape)
library(ggtree)
library(tidyverse)
library(ggplot2)
library(viridis)
library(reshape2)
library(pheatmap)
library(plotly)
library(cowplot)
library(patchwork)
library(VennDiagram)
library(grid)
library(eulerr)
library(uuid)

add_taxonomic_info <- function(df1, df2, tax_list){
  smp_cmp <- mapply(function(df1, df2) {
    left_join(df1, df2, by = c("name","query_name"))
  }, df1, df2, SIMPLIFY = FALSE)
  smp_cmp <- lapply(smp_cmp, function(df) {
    df$query_name <- sub("_[0-9]+$", "", df$query_name)
    df
  })
  
  smp_cmp <- lapply(smp_cmp, function(df) {
    df$name <- sub("_+[0-9]+$", "", df$name)
    df
  })
  
  globdb_tax <- tax_list$globdb %>%
    rename_with(~ paste0("globdb_", .x), .cols = -cluster)  # rename all except "cluster"
  smp_cmp <- lapply(smp_cmp, function(df) {
    df %>%
      left_join(globdb_tax, by = c("name" = "cluster"))
  })

  smp_cmp <- lapply(names(smp_cmp), function(nm) {
    df <- smp_cmp[[nm]]
    if (nm %in% names(tax_list)) {
      tax_df <- tax_list[[nm]]
      tax_prefixed <- tax_df %>%
        rename_with(~ paste0(nm, "_", .x), .cols = -cluster)
      df <- df %>%
        left_join(tax_prefixed, by = c("query_name" = "cluster"))
    }
    df
  }) |> setNames(names(smp_cmp))

  smp_cmp <- lapply(names(smp_cmp), function(nm) {
    df <- smp_cmp[[nm]]
    genus_col <- paste0(nm, "_genus")
    species_col <- paste0(nm, "_species")
    if (all(c(genus_col, species_col) %in% colnames(df))) {
      df <- df %>%
        mutate(
          genus_match = ifelse(globdb_genus == .data[[genus_col]], "same_genus", "different_genus"),
          species_match = ifelse(globdb_species == .data[[species_col]], "same_species", "different_species")
        )
    } else {
      message("Skipping ", nm, " — missing expected columns.")
    }
    df
  }) |> setNames(names(smp_cmp))
  return(smp_cmp)
}
get_max <- function(lst, col){
  lapply(lst, function(f) {
    f %>%
      group_by(.data[[col]]) %>%
      slice_max(order_by = V8, n = 1, with_ties = FALSE) %>%
      mutate(ani = as.numeric(V8)) %>%
      ungroup()
  })
}
clean_list <- function(lst){
  clean <- lapply(lst, function(f) f %>%
                      group_by(query_name) %>%
                      mutate(similarity = as.numeric(similarity)) %>%
                      ungroup())
  return(clean)
}
filter_by_family <- function(lst, family){
  all <- lapply(lst, function(df) {
    df %>%
      filter(globdb_family == family) %>%
      mutate(
        # Force to character before binding
        genus_match   = as.character(genus_match),
        species_match = as.character(species_match)
      )
  }) %>%
    bind_rows(.id = "habitat")
  
  all <- all %>%
    mutate(
      relationship = case_when(
        genus_match == "same_genus" & species_match == "same_species" ~ "Same genus & same species",
        genus_match == "same_genus" & species_match == "different_species" ~ "Same genus & different species",
        genus_match == "different_genus" & species_match == "same_species" ~ "Different genus & same species",
        genus_match == "different_genus" & species_match == "different_species" ~ "Different genus & different species",
        TRUE ~ "Other"
      ),
      relationship = factor(
        relationship,
        levels = c(
          "Same genus & same species",
          "Same genus & different species",
          "Different genus & same species",
          "Different genus & different species"
        )
      ),
      similarity  = as.numeric(similarity),
      composition = as.numeric(composition),
      ani         = as.numeric(ani)
    )
  
  df_long <- all %>%
    select(relationship, similarity, composition, ani) %>%
    pivot_longer(
      cols = c(similarity, composition, ani),
      names_to = "metric",
      values_to = "value"
    ) %>%
    filter(!is.na(value))
  
  return(df_long)
}
no_filter_by_family <- function(lst){
  all <- lapply(lst, function(df) {
    df %>%
      mutate(
        # Force to character before binding
        genus_match   = as.character(genus_match),
        species_match = as.character(species_match)
      )
  }) %>%
    bind_rows(.id = "habitat") %>%
    mutate(
      relationship = case_when(
        genus_match == "same_genus" & species_match == "same_species" ~ "Same genus & same species",
        genus_match == "same_genus" & species_match == "different_species" ~ "Same genus & different species",
        genus_match == "different_genus" & species_match == "same_species" ~ "Different genus & same species",
        genus_match == "different_genus" & species_match == "different_species" ~ "Different genus & different species",
        TRUE ~ "Other"
      ),
      relationship = factor(
        relationship,
        levels = c(
          "Same genus & same species",
          "Same genus & different species",
          "Different genus & same species",
          "Different genus & different species"
        )
      ),
      similarity  = as.numeric(similarity),
      composition = as.numeric(composition),
      ani         = as.numeric(ani)
    ) %>%
    select(name, relationship, similarity, composition, ani) %>%
    pivot_longer(
      cols = c(similarity, composition, ani),
      names_to = "metric",
      values_to = "value"
    ) %>%
    filter(!is.na(value))
  return(all)
}
get_median <- function(df) {
  # Compute medians safely
  medians <- df %>%
    group_by(metric, relationship) %>%
    summarise(med = median(value, na.rm = TRUE), .groups = "drop") %>%
    filter(!is.na(med))
  return(medians)
}
plot_threshold_dist <- function(df, medians) {
  ggplot(df, aes(x = relationship, y = value, fill = relationship)) +
    geom_violin(alpha = 0.6, trim = FALSE) +
    geom_boxplot(width = 0.1, outlier.shape = NA, color = "black") +
    geom_crossbar(
      data = medians,
      aes(
        x = relationship,
        y = med,
        ymin = med,
        ymax = med,
        group = metric
      ),
      inherit.aes = FALSE,
      color = "black",
      width = 0.8,
      linewidth = 0.25
    ) +
    geom_text(
      data = medians,
      aes(
        x = relationship,
        y = med,
        label = round(med, 3),
        group = metric
      ),
      inherit.aes = FALSE,
      position = position_nudge(x = -0.25),
      color = "black",
      size = 3.5,
      fontface = "bold",
      hjust = 1,
      vjust = -1.2
    ) +
    facet_wrap(~ metric, scales = "free_y", ncol = 3) +
    scale_fill_viridis_d(option = "plasma", direction = -1) +
    theme_minimal() +
    labs(
      title = "Distribution of Sourmash Metrics",
      x = "Taxonomic relationship",
      y = "Metric value"
    ) +
    theme(
      axis.text.x = element_text(angle = 30, hjust = 1, size = 9),
      legend.position = "none",
      strip.text = element_text(size = 11, face = "bold")
    )
}
get_classification_cnts <- function(df){
  summary_counts <- df %>%
    pivot_longer(
      cols = starts_with("threshold"),
      names_to = "threshold_type",
      values_to = "threshold_value"
    ) %>%
    filter(threshold_type %in% c("threshold_95", "threshold_75", "threshold_50")) %>%
    pivot_wider(
      names_from = threshold_type,
      values_from = threshold_value
    ) %>%
    mutate(
      pass_95 = value >= threshold_95,
      pass_75 = value >= threshold_75,
      pass_50 = value >= threshold_50
    ) %>%
    group_by(name, relationship, metric) %>%
    summarize(
      passed_95 = as.integer(any(pass_95)),
      passed_75_after_failing_95 = as.integer(any(!pass_95 & pass_75)),
      passed_50_after_failing_75 = as.integer(any(!pass_95 & !pass_75 & pass_50)),
      below_50 = as.integer(any(!pass_95 & !pass_75 & !pass_50)),
      .groups = "drop"
    ) %>%
    mutate(
      classification = case_when(
        passed_95 == 1 ~ "strong",
        passed_75_after_failing_95 == 1 ~ "medium",
        below_50 == 1 ~ "very_weak",
        TRUE ~ "weak"
      )
    )
  classified_counts <- summary_counts %>%
    count(classification) %>%
    mutate(
      classification = factor(
        classification,
        levels = c("strong", "medium", "weak", "very_weak"),
        labels = c("Strong", "Medium", "Weak", "Very weak")
      )
    )
  
  weak_entries <- summary_counts %>%
    filter(classification == "weak")
  list(
    counts = classified_counts,
    weak = weak_entries
  )
}
get_midas_classification_cnts <- function(df){
  summary_counts <- df %>%
    pivot_longer(
      cols = starts_with("threshold"),
      names_to = "threshold_type",
      values_to = "threshold_value"
    ) %>%
    filter(threshold_type %in% c("threshold_95", "threshold_75", "threshold_50")) %>%
    pivot_wider(
      names_from = threshold_type,
      values_from = threshold_value
    ) %>%
    mutate(
      pass_95 = value >= threshold_95,
      pass_75 = value >= threshold_75,
      pass_50 = value >= threshold_50
    ) %>%
    group_by(name, query_name, metric) %>%
    summarize(
      passed_95 = as.integer(any(pass_95)),
      passed_75_after_failing_95 = as.integer(any(!pass_95 & pass_75)),
      passed_50_after_failing_75 = as.integer(any(!pass_95 & !pass_75 & pass_50)),
      below_50 = as.integer(any(!pass_95 & !pass_75 & !pass_50)),
      .groups = "drop"
    )
  # Holds the diversity against GlobDB ranking them as Strong, Medium, Weak, 
  # and Very_weak.
  classified <- summary_counts %>%
    mutate(
      classification = case_when(
        passed_95 == 1 ~ "strong",
        passed_75_after_failing_95 == 1 ~ "medium",
        below_50 == 1 ~ "very_weak",
        TRUE ~ "weak"
      )
    ) %>%
    count(classification)
  classified$classification <- factor(
    classified$classification,
    levels = c("strong", "medium", "weak", "very_weak"),
    labels = c("Strong", "Medium", "Weak", "Very weak")
  )
  return(classified)
}
find_name_sources <- function(df, dfs_list) {
  df_names <- lapply(dfs_list, function(x) x$name)
  names(df_names) <- names(dfs_list)
  df$found_in <- lapply(df$name, function(nm) {
    names(df_names)[vapply(df_names, function(v) nm %in% v, logical(1))]
  })
  return(df)
}
get_combined_classifications <- function(classified_midas, classified_mgnify) {
  classified_midas$dataset  <- "MIDAS"
  classified_mgnify$counts$dataset <- "MGnify"
  
  combined <- bind_rows(classified_midas, classified_mgnify$counts)
  all_classes <- c("Strong", "Medium", "Weak", "Very weak")
  combined$classification <- factor(combined$classification, levels = all_classes)
  combined <- combined %>%
    group_by(dataset) %>%
    mutate(
      percent = n / sum(n),
      percent_label = scales::percent(percent, accuracy = 0.1),
      label = paste0(n, " (", percent_label, ")")
    ) %>%
    ungroup()
  combined <- combined %>%
    tidyr::complete(
      dataset,
      classification = all_classes,
      fill = list(
        n = 0,
        percent = 0,
        percent_label = "0.0%",
        label = "0 (0.0%)"
      )
    )
  combined$classification <- factor(combined$classification, levels = all_classes)
  combined <- combined %>%
    group_by(dataset) %>%
    mutate(
      percent = n / sum(n),
      percent_label = scales::percent(percent, accuracy = 0.1),
      label = paste0(n, " (", percent_label, ")")
    ) %>%
    ungroup()
  
  return(combined)
}

smp <- list.files(pattern = "\\.smp$")
tax <- list.files("../../taxonomy", pattern = "\\.csv$", full.names = TRUE)
thresholds <- read_csv("thresholds.csv") #Made form thresholds_figure_1.R
midas_species_list <- read.table("species.txt", header=FALSE)

tax_list <- lapply(tax, function(f) read.table(f, header=TRUE, sep=','))
names(tax_list) <- basename(gsub("-taxonomy$", "", tools::file_path_sans_ext(tax)))

smp_list <- lapply(smp, function(f) read.table(f, header=FALSE, sep=',',comment.char = "="))
names(smp_list) <- tools::file_path_sans_ext(smp)

# Add in the names from the given file names column
smp_list <- lapply(smp_list, function(df) {
  df$V6 <- df$V5 %>%
    basename() %>%
    tools::file_path_sans_ext() %>%
    tools::file_path_sans_ext()
  
  df$midas_not_found <- !(df$V6 %in% midas_species_list$V1)
  missing <- setdiff(midas_species_list$V1, df$V6)
  
  if (length(missing) > 0) {
    template <- df[1, ]
    template[,] <- NA
    add_rows <- template[rep(1, length(missing)), ]
    add_rows$V6 <- missing
    add_rows$midas_not_found <- TRUE
  } else {
    add_rows <- NULL
  }
  rbind(df, add_rows)
})
smp_list_max_other <- get_max(smp_list, "V2")
smp_list_max_midas <- get_max(smp_list, "V6")

ani10 <- thresholds$threshold_10[thresholds$metric == "ani"][1]
venn_plots <- lapply(names(smp_list), function(nm) {
  midas <- smp_list_max_midas[[nm]]
  other <- smp_list_max_other[[nm]]

  shared_idx <- which(other$V8 >= ani10 & !is.na(other$V8) & !duplicated(other$V6))
  duplicated_shared_count <- 
    length(which(other$V8 >= ani10 & !is.na(other$V8))) -
    length(shared_idx)
  other_unique_idx <- which(other$V8 < ani10 & !is.na(other$V8))
  
  # MIDAS unique (based on V6, skipping shared count)
  midas_unique_idx <- which(!duplicated(midas$V6))
  midas_unique_idx <- midas_unique_idx[-seq_len(length(shared_idx))]
  
  mgnify_only  <- length(other_unique_idx) + duplicated_shared_count
  midas_only  <- length(midas_unique_idx)
  shared <- length(shared_idx)
  
  fit <- euler(c(
    MGnify= mgnify_only,
    MIDASv1  = midas_only,
    "MGnify&MIDASv1" = shared
  ))
  p <- plot(
    fit,
    fills = list(fill = c("#E5D8A6", "#B4C9E7"), alpha = 0.6),
    edges = TRUE,
    labels = list(font = 2),
    quantities = TRUE,
    main = nm
  )
  list(name = nm, plot = p)
})
names(venn_plots) <- names(smp_list)

plot_grid(venn_plots$globdb$plot,
          venn_plots$soil$plot,
          venn_plots$`human-gut`$plot,
          venn_plots$`mouse-gut`$plot,
          venn_plots$`cow-rumen`$plot,
          venn_plots$`sheep-gut`$plot,
          venn_plots$`pig-gut`$plot,
          venn_plots$`chicken-gut`$plot, 
          venn_plots$marine$plot,
          venn_plots$`tomato-rhizosphere`$plot,
          venn_plots$`maize-rhizosphere`$plot,
          venn_plots$`human-skin`$plot,
          venn_plots$`human-oral`$plot,
          venn_plots$`human-vaginal`$plot,
          venn_plots$`honeybee-gut`$plot,
          venn_plots$`non-model-fish-gut`$plot,
          venn_plots$`zebrafish-fecal`$plot,
          venn_plots$`barley-rhizosphere`$plot,
          ncol = 4, nrow = 5)
