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
#2nd section: running all those function
#3rd section: creating figs (also from running functions)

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
    out_prep, #out_prep = out_prep[[1]] df (including real x, y and tree)
    x_bin, #TRUE or FALSE (T if x is binary)
    y_real = F #default is False 
) {
  
  all_sim_results <- vector("list", nsim)
  
  for (n in 1:nsim) {
    message("Running simulation ", n, "/", nsim)
    
    #-----------------------------------------------------------
    # 1. SIMULATE X (gene × species) (cont OR binary:)
    #-----------------------------------------------------------
    X_template=out_prep$bin
    tree=out_prep$tree
    if (x_bin != TRUE) {
      #if x-trait is cont.
      cont_x_trait <- lapply(seq_len(nrow(X_template)), function(i) rTraitCont(phy = tree, model = "BM", sigma = 1))
      x_test <- do.call(rbind, cont_x_trait)
      rownames(x_test) <- rownames(X_template)
    } else {
      
      #if x-trait is binary
      beta_null <- c(0, 0) 
      x = rTrait(n=1,phy=tree)
      X = cbind(rep(1, nrow(out_prep$pheno)),x)
      bin_x_trait=lapply(seq_len(nrow(X_template)), function(i) 
        rbinTrait(n=1, phy=tree, X=X, beta=beta_null, alpha=1)) 
      x_test=do.call(rbind, bin_x_trait)
      rownames(x_test)<-rownames(X_template)

    }
  
    #-----------------------------------------------------------
    # 2. Y trait - using REAL phenotype
    #----------------------------------------------------------
    #id for the OL:
    if (y_real == T) { #if using real Y phenotype (anti-conservative distribution)
      pheno=out_prep$pheno
      y_OL=pheno[,1:2]
      
      z <- scale(pheno$phenotype_res_value)   # compute z-scores
      outliers <- abs(z) > 4 #Z-score > 4 or 3       
    
      OLy=pheno[outliers, ]$Species_MGYG
      no_OLy=pheno[!pheno$Species_MGYG %in% OLy, ] #removing OL
      no_OLy_replace=data.frame(Species_MGYG=OLy,
                              phenotype_res_value=rnorm(n=length(OLy),
                                                        mean=mean(out_prep$pheno$phenotype_res_value),
                                                        sd=sd(out_prep$pheno$phenotype_res_value, na.rm = TRUE)))
   
      y_noOL=rbind(no_OLy[,1:2], no_OLy_replace) #replacing OL with non-OL
      
    } else {
      y_vec <- rTraitCont(phy = out_prep$tree, model = "BM", sigma = 1)
      y_noOL <- data.frame(
        Species_MGYG = names(y_vec),
        phenotype_res_value = as.numeric(y_vec)
      )
      rownames(y_noOL) <- y_noOL$Species_MGYG
      
      #introduce outliers:
      top_idx <- order(y_vec, decreasing = TRUE)[1:n_outlier]
      
      y_out <- y_vec
      y_out[top_idx] <- y_out[top_idx] * multiplier
      
      y_OL <- data.frame(Species_MGYG=y_noOL$Species_MGYG,
                        phenotype_res_value = y_out)
      rownames(y_OL) <- rownames(y_noOL)
      
    }
   
    #-----------------------------------------------------------
    # Fit PHyLoLm (no outlier)
    #-----------------------------------------------------------
    phy_noOL <- lapply(seq_len(nrow(x_test)), function(i) {
      x_vec <- as.numeric(x_test[i, ])
      y_noOL$x_trait <- x_vec
      rownames(y_noOL) <- y_noOL$Species_MGYG
      res <- phylolm(
          phenotype_res_value ~ x_trait,
          data = y_noOL,
          phy = tree,
          model = "BM",
          measurement_error = F)
      list(gene = rownames(x_test)[i], result = res)
    })
    
    #-----------------------------------------------------------
    # Fit PHyLoLm (with outlier)
    #-----------------------------------------------------------
    phy_OL <- lapply(seq_len(nrow(x_test)), function(i) {
      x_vec <- as.numeric(x_test[i, ])
      y_OL$x_trait <- x_vec
      rownames(y_OL) <- y_OL$Species_MGYG
      res <- phylolm(
          phenotype_res_value ~ x_trait,
          data = y_OL,
          phy = tree,
          model = "BM",
          measurement_error = F
        )
        list(gene = rownames(x_test)[i], result = res)
    })
    
    #-----------------------------------------------------------
    # Fit ROBRT (MM estimator)
    #-----------------------------------------------------------
    robrt_OL <- lapply(seq_len(nrow(x_test)), function(i) {
      x_vec <- as.numeric(x_test[i, ])
      y_OL$x_trait <- x_vec
      res <- Conduct.Robust_PhylogeneticRegression(
          handle.Phylogeny = tree,
          Y.trait = y_OL$phenotype_res_value,
          X.traits = y_OL$x_trait,
          vector.Estimators = c("MM"),
          string.Method = "PGLS"
        )
        list(gene = rownames(x_test)[i], result = res)
    })
    #-----------------------------------------------------------
    # Fit permul_PIC:
    #-----------------------------------------------------------
    message("fitting permulPIC for OL:")
    y_vec=setNames(y_OL$phenotype_res_value, y_OL$Species_MGYG)
    permul_PIC=repermulize_wrapper(
      real_pheno= y_vec,
      real_gene = x_test,
      real_tree = tree,
      n = 1000,
      add_pseudocount = T,
      regression_method = "rlm",
      perm_method = "permutrate"
    )
    
    message("fitting permulPIC for no OL:")
    y_vec_noOL=setNames(y_noOL$phenotype_res_value, y_noOL$Species_MGYG)
    permul_PIC_noOL=repermulize_wrapper(
      real_pheno= y_vec_noOL,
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
      permul_PIC_outlier = permul_PIC,
      permul_PIC_noOL = permul_PIC_noOL
    )
    
    saveRDS(list(no_outlier = y_noOL, 
                 with_outlier = y_OL), "~/Desktop/phyloz_debug/sim_run_null/sim_run_null.rds")
    
  }
  saveRDS(all_sim_results, "~/Desktop/phyloz_debug/sim_run_null/sim_run_res_null.rds")
  return(all_sim_results)
}

#extract function: 
extract_func=function(method, res_sim, n_gene) { #res_sim = out[[1]]
  res_sim = res_sim[[method]]
  #method of phylolm 
  if (method %in% c("no_outlier", "phy_outlier")) {
    res_df_ls <- list()
    for (i in 1:n_gene) {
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
      for (i in 1:n_gene) {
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
        #method:permul_PIC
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

#making -value dist. function:
p_hist_plot=function(extract_output1, extract_output2) { # e.g., extract_func(res[[2]]$no_outlier)
  extract_output1$method<-c("phylolm_outlier")
  extract_output2$method<-c("no_outlier")
  df_combined <- bind_rows(extract_output1, extract_output2)
  p_hist_compare=ggplot(df_combined, aes(x = p.value, fill = method)) +
    geom_histogram(bins = 30, alpha = 0.6, position = "identity") +
    scale_fill_manual(values = c("phylolm_outlier" = "#8d1f17", "no_outlier" = "#046492"),
                      labels = c(
                        "phylolm_outlier" = "with outlier",
                        "no_outlier"      = "without outlier"
                      )) +
    labs(
      x = "P-value",
      y = "Count",
      fill = "Method"
    ) +
    theme_classic(base_size = 12) +
    ggtitle("Null Simulation (n=100)") +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
      axis.text.x = element_text(hjust = 1, size = 10)  # rotate x-axis
    )
  return(p_hist_compare)
}


#========SECTION 2: run each function at the time:
#run prep function:
out_prep=prep_func(fam_abd = tara_fam_abd, 
          fam = "Alcanivoracaceae", 
          n_gene = 100)
tara_fam_abd$list_pheno$pz.db$gene.presence$Alcanivoracaceae
set.seed(123)
#tara_fam_abd$list_pheno$pz.db$trees$Flavobacteriaceae
#run run_sim function:
out=run_sim(
  nsim = 1,
  multiplier = 10,
  n_outlier = 10,
  out_prep = out_prep,
  x_bin = F
)

#run extract_func:

out_phy=extract_func(method = "phy_outlier",
                     res_sim = out[[1]],
                     n_gene=100)
noOL_phy=extract_func(method = "no_outlier",
                       res_sim = out[[1]],
                       n_gene=100)
robrt=extract_func(method = "robrt_outlier",
                   res_sim = out[[1]],
                   n_gene=100)
permulPIC=extract_func(method = "permul_PIC_outlier",
                      res_sim = out[[1]],
                      n_gene=100)

permulPIC_noOL=extract_func(method = "permul_PIC_noOL",
                       res_sim = out[[1]],
                       n_gene=50)

p_hist_plot(out_phy, #with OL goes first
            noOut_phy)

hist(out_phy$p.value)
hist(noOL_phy$p.value)
hist(robrt$`Pr(>|t|)`)
hist(permulPIC$p.value)
hist(permulPIC_noOL$p.value)

#----draft starts here:
ggplot(out_phy, aes(x = p.value)) +
  geom_histogram(
    bins = 13,
    color = "black",
    fill = "grey80"
  ) +
  geom_hline(
    yintercept = nrow(df) / 40,
    linetype = "dashed"
  ) +
  labs(
    x = "P-value",
    y = "Count",
    title = "P-value distribution under the null"
  ) +
  theme_bw()

nrow(out_prep$pheno)


