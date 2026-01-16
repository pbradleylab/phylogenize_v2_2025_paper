library(tidyverse)
library(ggplot2)
library(grid)
library(eulerr)


get_max <- function(lst, col){
  lapply(lst, function(f) {
    f %>%
      group_by(.data[[col]]) %>%
      slice_max(order_by = V8, n = 1, with_ties = FALSE) %>%
      mutate(ani = as.numeric(V8)) %>%
      ungroup()
  })
}


args <- commandArgs(trailingOnly = TRUE)

smp <- list.files(args[1] pattern = "\\.smp$")
tax <- list.files(args[2] pattern = "\\.csv$")
thresholds <- read_csv(args[3])
midas_species_list <- read.table(args[4], header=FALSE)

tax_list <- lapply(tax, function(f) read.table(f, header=TRUE, sep=','))
names(tax_list) <- basename(gsub("-taxonomy$", "", tools::file_path_sans_ext(tax)))

smp_list <- smp_list <- lapply(smp, function(f) read.table(f, header = FALSE, sep = ",", comment.char = "=", fill = TRUE))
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
smp_list$globdb$V6 <- smp_list$globdb$V5 %>% dirname() %>% basename()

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

p0 <- plot_grid(venn_plots$globdb$plot,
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
p1 <- plot_grid(venn_plots$soil$plot,
                venn_plots$`human-gut`$plot,
                venn_plots$`mouse-gut`$plot,
                venn_plots$marine$plot,
                ncol = 3, nrow = 1)

saveRDS(p1, "figure2a.rds")
saveRDS(p0, "figure2a_all.rds")
saveRDS(smp_list, "figure2a_input.rds")
