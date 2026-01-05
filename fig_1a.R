library(dplyr)
library(tidyverse)
library(ggtree)
library(phylolm)
library(ape)
library(Matrix)
library(ROBRT)
library("castor")
library(pbapply)

#Script for fig 1A (phylogenize) 
#first section: all functions
#2nd section: running all those function:

#========SECTION 1 pvalue distribution comparing outlier vs no-outlier: (real phenotype, fake binary genes values)
#prepare function: 
prep_func=function(fam_abd, fam, n_gene){
  
  #phenotype
  real_pheno=as.data.frame(fam_abd$list_pheno$phenotype_results$phenotype) %>% 
    as.data.frame %>%
    rownames_to_column(var="Species_MGYG") %>%
    rename("phenotype_res_value"=c(2)) %>% 
    left_join(as.data.frame(fam_abd$list_pheno$pz.db$taxonomy), by=c("Species_MGYG"="cluster")) %>%
    dplyr::filter(family == fam) 
  
  #binary - genotype
  real_bin=tara_fam_abd$list_pheno$pz.db$gene.presence[[fam]]
  real_bin1=real_bin[, colnames(real_bin) %in% real_pheno$Species_MGYG]
  real_bin2=real_bin1[1:n_gene, , drop = FALSE] #use first 500 gene id
  
  #tree
  idx=which(names(real_tree) == fam)
  real_tree=tara_fam_abd$list_pheno$pz.db$trees
  real_tree_1=real_tree[[idx]]
  real_tree_filter=keep.tip(real_tree_1, real_pheno$Species_MGYG)
  
  return(list(pheno=real_pheno,
              bin=real_bin2,
              tree=real_tree_filter))
}

#simulated function
#================================Make a function for simulation and fitting model:
#================================For each dataset apply phylolm, ROBRT(OL), and permul_PIC:
source("~/Desktop/phyloz_debug/robust_permul_PIC_ES_functions.R")
run_sim <- function(
    nsim,
    multiplier,
    n_outlier,
    ES, 
    tree, #real tree
    X_template, #marine_bin_sim
    x_gene_real #TRUE or FALSE (TRUE if using real gene, FALSE if using fake gene)
) {
  
  all_sim_results <- vector("list", nsim)
  
  for (n in 1:nsim) {
    message("Running simulation ", n, "/", nsim)
    
    #-----------------------------------------------------------
    # 1. SIMULATE X (gene × species) or USING REAL X value
    #-----------------------------------------------------------
    if (x_gene_real == TRUE) {
      
      #if use a real binary gene:
      x_test = X_template
      
    } else {
      cont_x_trait <- lapply(seq_len(nrow(X_template)), function(i) {
        rTraitCont(phy = tree, model = "BM", sigma = 1)
      })
      x_test <- do.call(rbind, cont_x_trait)
      rownames(x_test) <- rownames(X_template)
    }
  
    #-----------------------------------------------------------
    # 2. Residual noise ∼ BM
    #-----------------------------------------------------------
    residual <- rTraitCont(tree, model = "BM", sigma = 1)
    residual <- residual[colnames(x_test)]
    
    #-----------------------------------------------------------
    # 3. Y trait (null: ES=0)
    #-----------------------------------------------------------
    y_trait <- ES * rTraitCont(tree, model = "BM") + residual
    y_noOL <- data.frame(y_trait = y_trait)
    
    #-----------------------------------------------------------
    # 4. Introduce OUTLIERS
    #-----------------------------------------------------------
    top_idx <- order(residual, decreasing = TRUE)[1:n_outlier]
    
    y_out <- y_trait
    y_out[top_idx] <- y_out[top_idx] * multiplier
    
    y_OL <- data.frame(y_trait = y_out)
    rownames(y_OL) <- rownames(y_noOL)
    
    #-----------------------------------------------------------
    # Fit PHyLoLm (no outlier)
    #-----------------------------------------------------------
    phy_noOL <- lapply(seq_len(nrow(x_test)), function(i) {
      x_vec <- as.numeric(x_test[i, ])
      y_noOL$x_trait <- x_vec
      tryCatch({
        res <- phylolm(
          y_trait ~ x_vec,
          data = y_noOL,
          phy = tree,
          model = "BM",
          measurement_error = TRUE
        )
        list(gene = rownames(x_test)[i], result = res)
      }, error = function(e) NULL)
    })
    
    #-----------------------------------------------------------
    # Fit PHyLoLm (with outlier)
    #-----------------------------------------------------------
    phy_OL <- lapply(seq_len(nrow(x_test)), function(i) {
      x_vec <- as.numeric(x_test[i, ])
      y_OL$x_trait <- x_vec
      tryCatch({
        res <- phylolm(
          y_trait ~ x_vec,
          data = y_OL,
          phy = tree,
          model = "BM",
          measurement_error = TRUE
        )
        list(gene = rownames(x_test)[i], result = res)
      }, error = function(e) NULL)
    })
    
    #-----------------------------------------------------------
    # Fit ROBRT (MM estimator)
    #-----------------------------------------------------------
    robrt_OL <- lapply(seq_len(nrow(x_test)), function(i) {
      x_vec <- as.numeric(x_test[i, ])
      y_OL$x_trait <- x_vec
      tryCatch({
        res <- Conduct.Robust_PhylogeneticRegression(
          handle.Phylogeny = tree,
          Y.trait = y_OL$y_trait,
          X.traits = x_vec,
          vector.Estimators = c("MM"),
          string.Method = "PGLS"
        )
        list(gene = rownames(x_test)[i], result = res)
      }, error = function(e) NULL)
    })
    #-----------------------------------------------------------
    # Fit permul_PIC:
    #-----------------------------------------------------------
    y_vec=setNames(y_OL$y_trait, rownames(y_OL))
    permul_PIC=repermulize_wrapper(
      real_pheno= y_vec,
      real_gene = x_test,
      real_tree = tree,
      n = 1000,
      add_pseudocount = T,
      regression_method = "rlm",
      perm_method = "permutrate"
    )
    #-----------------------------------------------------------
    # Save output for this simulation
    #-----------------------------------------------------------
    all_sim_results[[n]] <- list(
      no_outlier = phy_noOL,
      phy_outlier = phy_OL,
      robrt_outlier = robrt_OL,
      permul_PIC_outlier = permul_PIC
    )
    
    saveRDS(
      list(no_outlier = y_noOL, 
           with_outlier = y_OL),
      paste0("~/Desktop/phyloz_debug/sim_run_null/fake_x_fake_y/sim_run_null_", n, ".rds")
    )
  }
  saveRDS(all_sim_results, "~/Desktop/phyloz_debug/sim_run_null/fake_x_fake_y/sim_run_res_null_", n, ".rds")
  return(all_sim_results)
}

#extract function: 
extract_func=function(method, res_sim) { #res_sim = out[[1]]
  res_sim = res_sim[[method]]
#method of phylolm 
  if (method %in% c("no_outlier", "phy_outlier")) {
    res_df_ls <- list()
    for (i in 1:50) {
      gene_name=res_sim[[i]]$gene
      res=res_sim[[i]]$result
      res_sum=summary(res)$coefficients
      res_df=as.data.frame(res_sum)
      res_df=res_df[2,]
      rownames(res_df)<-NULL
      res_df$gene<-gene_name
      res_df_ls[[length(res_df_ls) + 1]] <- res_df
    }
    res_df_ls=bind_rows(res_df_ls)
    return(res_df_ls)
  } else {
    #method = robrt
    if (method == "robrt_outlier") {
      res_df_ls <- list()
      for (i in 1:50) {
        gene_name <- res_sim[[i]]$gene
        res <- res_sim[[i]]$result$MM
        if (!is.null(res)) {  # skip NULL results
          res_sum <- summary(res)
          res_df <- as.data.frame(res_sum$coefficients[1, , drop = FALSE])  # first coefficient
          rownames(res_df) <- gene_name
          res_df_ls[[length(res_df_ls) + 1]] <- res_df
        }
      }
      res_df_ls <- dplyr::bind_rows(res_df_ls, .id = "gene")  # optional: add .id column
      return(res_df_ls)
      } else {
        out_list <- vector("list", length(res_sim))
        for (i in seq_along(res_sim)) {
        res_df <- as.data.frame(res_sim[i])
        out_list[[i]] <- data.frame(
          gene_name = colnames(res_df),
          coeff = res_df[1, ],
          p.value = res_df[2, ],
          row.names = NULL
        )
      }
        out_list=dplyr::bind_rows(out_list)
        return(out_list)
      }
  }
  }

#========SECTION 2: run each function at the time:
out_prep=prep_func(fam_abd = tara_fam_abd, 
          fam = "Flavobacteriaceae", 
          n_gene = 50)

out=run_sim(
  nsim = 1,
  multiplier = 3,
  n_outlier = 4,
  ES = 0,
  tree = out_prep$tree,
  X_template = out_prep$bin,
  x_gene_real = F
)

extract_func(method = "permul_PIC_outlier",
             res_sim = out[[1]])

