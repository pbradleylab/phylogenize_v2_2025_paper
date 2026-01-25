# Load required packages
# Clean working example
library(ape)
library(ggtreeExtra)
library(ggtree)
library(ggplot2)
library(dplyr)
library(tidyverse)
library(patchwork)
#======================function to process repermulize() extracted output, and make heatmap:
tree_heatmap_plot <- function(perml_output, fam_abd, fam, model) {
  perml_output=as.data.frame(t(perml_output))
  perml_output$padj <- p.adjust(perml_output$p.value, method = "BH")
  perml_output=perml_output[perml_output$padj < 0.05, ]
  
  # split coeff into + and -
  perml_output_pos=perml_output[perml_output$Estimate > 0, ]
  perml_output_neg=perml_output[perml_output$Estimate < 0, ]
  
  # phenotype table
  phenotype_res <- fam_abd$list_pheno$phenotype_results$phenotype %>% 
    as.data.frame() %>%
    rownames_to_column("Species_MGYG") %>%
    rename(phenotype_res_value = 2)
  
  phenotype_res <- phenotype_res %>%
    left_join(as.data.frame(fam_abd$list_pheno$pz.db$taxonomy),
              by = c("Species_MGYG" = "cluster")) %>%
    dplyr::filter(family == fam)
  
  # prune tree
  tree <- fam_abd$list_pheno$pz.db$trees[[fam]]
  tree_pruned <- keep.tip(tree, phenotype_res$Species_MGYG)
  
  # gene matrix → long df
  gene_binary <- fam_abd$list_pheno$pz.db$gene.presence[[fam]]
  gene_binary_pos <- gene_binary[rownames(gene_binary) %in% rownames(perml_output_pos),
                                 colnames(gene_binary) %in% phenotype_res$Species_MGYG]
  
  gene_binary_neg <- gene_binary[rownames(gene_binary) %in% rownames(perml_output_neg),
                                 colnames(gene_binary) %in% phenotype_res$Species_MGYG]
  
  gene_binary_df_pos=gene_binary_pos |>
    as.matrix() |>
    as.data.frame() |>
    tibble::rownames_to_column("gene_id") |>
    pivot_longer(
      cols = -gene_id,
      names_to = "species",
      values_to = "preabs"
    )
  
  gene_binary_df_neg=gene_binary_neg |>
    as.matrix() |>
    as.data.frame() |>
    tibble::rownames_to_column("gene_id") |>
    pivot_longer(
      cols = -gene_id,
      names_to = "species",
      values_to = "preabs"
    )
  
  # make ggtree
  pheno_tip <- data.frame(
    label = phenotype_res$Species_MGYG,
    value = phenotype_res$phenotype_res_value
  )
  
  p_tree <- ggtree(tree_pruned) %<+% pheno_tip +
    geom_tippoint(aes(color = value), size = 1.5) +
    #scale_color_scico(palette = "broc") +
    scale_colour_viridis_c(option = "magma") + 
    theme_tree2() +
    labs(color = "Phenotype value") +
    theme(
      legend.title = element_text(size = 12),
      legend.text  = element_text(size = 9)
    )
  
  # extract tip order from tree plotting
  tree_data <- p_tree$data
  tip_order <- tree_data$label[tree_data$isTip][
    order(tree_data$y[tree_data$isTip], decreasing = TRUE)]
  
  # apply ordering
  gene_binary_df_pos$method <- c("+ ES")
  gene_binary_df_neg$method <- c("- ES")
  gene_binary_df=rbind(gene_binary_df_neg,
                       gene_binary_df_pos)
  
  gene_binary_df$species <- factor(gene_binary_df$species, levels = tip_order)
  
  # heatmap:
  hm_plot <- ggplot(gene_binary_df,
                    aes(x = gene_id, y = species, fill = preabs)) +
    geom_raster() +                     
    scale_y_discrete(drop = FALSE) +
    scale_fill_gradient2(low = "white",   
                         high = "red",
                         limits = c(0, 1)) +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.x = element_blank(),
      #axis.text.x = element_text(size = 7, color = "black"),
      axis.text.y = element_blank(),   # remove species names
      axis.ticks.y = element_blank()   # remove ticks too
    ) +
    facet_grid(~ method, scales = "free_x", space = "free_x") +
    labs(fill = "Gene Presence", x = "Significant Gene", y="Species", title = paste0("Heatmap of ", fam, " - ", model))
  
  # combined
  p_tree_no_legend <- p_tree + theme(legend.position = "none")
  hm_plot_no_legend <- hm_plot + theme(legend.position = "none")
  
  # Combine plots side by side
  plots_combined <- p_tree_no_legend | hm_plot_no_legend
  
  # Make sure heights match (patchwork automatically aligns heights)
  # Use guides = "collect" to combine legends
  final_plot <- plots_combined + 
    plot_layout(guides = "collect") & 
    theme(legend.position = "right")  # single combined legend on the right
  return(final_plot)
}

#======================function to make double ring:
double_ring_func <- function(gene_name, fam_abd, fam) {
  
  tree <- fam_abd$list_pheno$pz.db$trees[[fam]]  
  
  gene_pres <- fam_abd$list_pheno$pz.db$gene.presence[[fam]]
  test_gene <- as.numeric(gene_pres[gene_name, ])
  names(test_gene) <- colnames(gene_pres)
  
  test_pheno <- fam_abd$list_pheno$phenotype_results$phenotype[
    names(test_gene)
  ]
  
  sc_pheno <- asinh(test_pheno)
  
  ## 🔒 FREEZE DATA HERE
  df_pheno <- tibble::enframe(sc_pheno)
  df_gene  <- tibble::enframe(test_gene)
  
  tr2 <- ggtree(tree, layout = "circular", color = "#888888FF")
  
  bigrange_grad2 <- c(
    "#1551aaff",
    "#1573ffff",
    "#ffffff88",
    "#fca415ff",
    "#aa7115ff"
  )
  
  tr2 +
    ggnewscale::new_scale_fill() +
    geom_fruit(
      data = df_pheno,
      aes(x = 1, y = name, fill = value),
      geom = geom_tile,
      width = 0.05
    ) +
    scale_fill_gradientn(
      name = "phenotype",
      colours = bigrange_grad2,
      limits = c(-max(abs(df_pheno$value)), max(abs(df_pheno$value)))
    ) +
    ggnewscale::new_scale_fill() +
    geom_fruit(
      data = df_gene,
      aes(x = 2, y = name, fill = value),
      geom = geom_tile,
      width = 0.05
    ) +
    scale_fill_gradientn(
      name = "genotype",
      colours = c("white", "black"),
      limits = c(0, 1)
    ) +
    labs(title = gene_name)
}

#======================calculate for Faith diversity:
library(picante)
gene_dist_func=function(sig_output, fam_abd, fam){
  gene_binary=fam_abd$list_pheno$pz.db$gene.presence[[fam]]
  gene_binary <- gene_binary[rownames(gene_binary) %in% sig_output$gene_name,
                             colnames(gene_binary) %in% enframe(fam_abd$list_pheno$phenotype_results$phenotype, 
                                                                name="Species_MGYG",
                                                                value="phenotype_res_value")$Species_MGYG]
  
  #calculate for Faith Diversity:
  tree=fam_abd$list_pheno$pz.db$trees[[fam]]
  gene_binary_dense=as.matrix(gene_binary)
  faith_d=pd(gene_binary_dense, tree) %>% rownames_to_column(var="gene")
  
  #gene count across species:
  species_count=faith_d %>% 
    left_join(fam_abd$list_pheno$pz.db$gene.to.fxn, by="gene") %>%
    inner_join(sig_output, by = c("gene"="gene_name"))
  
  species_count
}

#======================function to apply padjust -> run gene_dist_func() 
#====================== -> separate the output into - and + effect size -> for +,  ->
#====================== for - arrange and take top 20 lowest PD, for + take 20 highest PD
annotate_func=function(extract_out, fam_abd, fam) { #extract_out = the output directly from repermulize())) e.g perml_lm_tara
  #apply padjust:
  perml_ext=as.data.frame(t(extract_out))
  perml_ext$padj<-p.adjust(perml_ext$p.value, method = "BH")
 
  #run gene_dist_func: (annotation will be added here)
  perml_ext=perml_ext %>% rownames_to_column(var = "gene_name")
  perml_ext_pd=gene_dist_func(sig_output = perml_ext,
                 fam_abd = fam_abd,
                 fam = fam)
  
  #separate _pd into + and -:
  perml_neg=perml_ext_pd[perml_ext_pd$Estimate < 0, ]
  perml_pos=perml_ext_pd[perml_ext_pd$Estimate > 0, ]
    
  #filter significant + arrange and take the top 20th PD:
  if (nrow(perml_neg[perml_neg$padj < 0.05, ]) < 20) {
    perml_neg_tophit=arrange(perml_neg[perml_neg$padj < 0.05, ], PD)
  } else {
    perml_neg_tophit=arrange(perml_neg[perml_neg$padj < 0.05, ], PD)[1:20, ]
  }
  perml_pos_tophit=arrange(perml_pos[perml_pos$padj < 0.05, ], -PD)[1:20, ]
  
  #return as a list:
  return(list(neg=perml_neg_tophit,
              pos=perml_pos_tophit,
              neg_full=perml_neg,
              pos_full=perml_pos))
}

#double_ring run creating and saving
double_run_save_func=function(annotate_out, sign, fam, fam_abd, model, dataset) { 
  #run double ring function:
  dr=lapply(annotate_out[[sign]]$gene,
            function(x) double_ring_func(gene_name = x,
                                         fam = fam,
                                         fam_abd = fam_abd))
  
  #rename so can to use that to save files:
  names(dr)<-annotate_out[[sign]]$gene
  
  #save double ring:
  out_dir=paste0("~/Desktop/phyloz_debug/repermulize_out/", dataset, "/double_ring/", model, "/", sign)
  for (i in seq_along(dr)) {
    ggsave(filename = file.path(out_dir, paste0(names(dr)[i], ".svg")), plot = dr[[i]], device = "svg", width = 8, height = 8, units = "in")
  }
}
#=======================================Function to calculate actual runtime of ROBRT (instead first 2k)
real_rt_robrt=function(n_gene_robrt) {
  (n_gene_robrt / 2000) * (nrow(tara_fam_abd$list_pheno$pz.db$gene.presence$Flavobacteriaceae))
}
#=======================================Function to make a fig comparing runtime:
ext_rt_df_func=function(model_rt_ls,          #list of all runtime.csv into factor
                        models,              #name of the models used
                        method_color,        #variable with method color
                        plot_type = "point") { 
  #extract model_rt_ls:
  combined_rt=lapply(model_rt_ls, function(x)
    data.frame(x[, c("elapsed")]))
  
  #combine rt_ls into 1 df:
  combined_rt<-bind_rows(combined_rt)
  combined_rt$method<- models
  
  combined_rt=combined_rt %>% 
    mutate(fixed_elapsed=ifelse(
      method == "ROBRT_MM" | method == "ROBRT_M",
      real_rt_robrt(elapsed), elapsed))
  
  #make a comparing plot:
  if (plot_type == "point") {
    rt_plot=ggplot(combined_rt, aes(x = method, y = fixed_elapsed)) +
      geom_point() +
      theme_minimal()
  } else {
    rt_plot=ggplot(combined_rt, aes(x = method, y = log(fixed_elapsed), fill = method)) +
      geom_col(width = 0.9) +
      scale_fill_manual(
        values = method_cols,
        name = "Tools") +
      labs(
        x = "Tools",
        y = "log(Runtime) (seconds)") +
      theme_minimal() + theme(axis.text.x = element_text(angle = 90, hjust = 1))
  }
  return(rt_plot)
  
}


