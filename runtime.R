#make functions for robrt and phylolm:
rbrt_run=function(x_test, y_test_df, tree, est) { 
  x_test=x_test[1:2000,]
  lapply(seq_len(nrow(x_test)), function(i) {
  x_vec <- as.numeric(x_test[i, ])
  y_test_df$x_vec <- x_vec
  if (est == "MM") {
  res <- Conduct.Robust_PhylogeneticRegression(handle.Phylogeny = tree,
					     Y.trait = y_test_df$phenotype_res_value,
					     X.traits = x_vec,
					     vector.Estimators = "MM",
					     string.Method = "PGLS")
  } else {
  res <- Conduct.Robust_PhylogeneticRegression(handle.Phylogeny = tree,
					       Y.trait = y_test_df$phenotype_res_value,
					       X.traits = x_vec,
					       vector.Estimators = "M",
					       string.Method = "PGLS")
  }
  list(gene   = rownames(x_test)[i],
	 result = res)
  })
}

phylolm_run=function(x_test, y_test_df, tree, mea_err = T) {
  lapply(seq_len(nrow(x_test)), function(i) {
  x_vec <- as.numeric(x_test[i, ])
  y_test_df$x_vec <- x_vec
  if (mea_err == T) {
  res <- phylolm(phenotype_res_value ~ x_vec,
                   data = y_test_df,
                   phy = tree,
                   model = "BM",
                   measurement_error = T)
  } else {
  res <- phylolm(phenotype_res_value ~ x_vec,
		 data = y_test_df,
		 phy = tree,
		 model = "BM",
		 measurement_error = F)
  }
  list(gene = rownames(x_test)[i], result = res)
  })
}

#repermulize run:
repermulize_run=function(x_test, y_test_df, tree, regression_method, early_stopping = T) {
  if (regression_method == "rlm") {
	  if (early_stopping == TRUE) {
	    res <- repermulize_wrapper(real_pheno = y_test_df,
		      real_tree = tree,
		      real_gene = x_test,
		      regression_method = "rlm")
	  } else {
	     res <- repermulize_wrapper(real_pheno = y_test_df,
		      real_tree = tree,
		      real_gene = x_test,
		      regression_method = "rlm",
		      early_a = 2000)
	  }
	  
  } else {
    if (early_stopping == T) {
        res <- repermulize_wrapper(real_pheno = y_test_df,
			  real_tree = tree,
			  real_gene = x_test,
			  regression_method = "lm")
    } else {
        res <- repermulize_wrapper(real_pheno = y_test_df,
			  real_tree = tree,
			  real_gene = x_test,
			  regression_method = "lm",
			  early_a = 2000)
    }
  }
}

#function to run POMS:
POMS_run=function(fam_abd, sample1, sample2, fam, x_test) { #sample1 is ref. sample
    #obtain sample groups info:
    metadata=fam_abd$list_pheno$abd.meta$metadata
    sample1=metadata[metadata$env == sample1, ]$sampleid
    sample2=metadata[metadata$env == sample2,]$sampleid
    
    #obtain abd matrix - from real data:
    mtx=fam_abd$list_pheno$abd.meta$mtx
    mtx=mtx[, colnames(mtx) %in% c(sample1, sample2), drop = FALSE]
    abun=mtx %>% #taxa = rows and the samples = columns
    as.data.frame %>%
    rownames_to_column(var="Species_MGYG") %>% 
    left_join(as.data.frame(fam_abd$list_pheno$pz.db$taxonomy), by=c("Species_MGYG"="cluster")) %>%
    dplyr::filter(family == fam) %>%
    dplyr::select(Species_MGYG, contains("ERR")) %>%
    column_to_rownames(var="Species_MGYG")
    
    #process bin (function) - using fake genes + filter the gene binary + convert to 1 and 0
    bin=x_test
    bin=bin[, colnames(bin) %in% rownames(abun), drop = FALSE]
    bin@x <- as.numeric(bin@x > 0)
    bin_t=t(bin)
    bin_t_df=as.data.frame(as.matrix(bin_t))
    
    #process tree:
    tree=fam_abd$list_pheno$pz.db$trees[[fam]]
    tree=keep.tip(tree, rownames(abun))
    tree$node_label <- NULL
    tree_nodes <- makeNodeLabel(tree)
    
    #run POMS:
    res = POMS_pipeline(
     abun = abun,
     func = bin_t_df,
     tree = tree_nodes,
     group1_samples = sample1, #put group1 as reference group
     group2_samples = sample2,
     verbose = TRUE,
     min_num_tips=2,
     min_func_instances=2,
     pseudocount = 0.5)
     
    return(res)
}


#runtime func:
rtime_model_func=function(fam_abd, fam, using_sim = T, out_sim, sample1, sample2) { #out_sim = out_sim[["no_outlier"]] etc.
                                                                                    #sample1 = "SRF" (ref. sample group)
                                                                                    #sample2 = "MES"
  fam_df=dplyr::filter(fam_abd$list_pheno$pz.db$taxonomy, family==fam)
  if (using_sim == F) {  
  phenotype_res=enframe(fam_abd$list_pheno$phenotype_results$phenotype,
                        value = "phenotype_res_value",
                        name = "Species_MGYG") %>% filter(Species_MGYG %in% fam_df$cluster)
  } else {

  phenotype_res=out_sim %>% filter(Species_MGYG %in% fam_df$cluster) 
  #print(class(phenotype_res))
  #print(phenotype_res)
  #print(colnames(phenotype_res))
  
  }

  bin_fam=fam_abd$list_pheno$pz.db$gene.presence[[fam]]
  bin_fam=bin_fam[, colnames(bin_fam) %in% phenotype_res$Species_MGYG]
  
  tree_fam=fam_abd$list_pheno$pz.db$trees[[fam]]
  tree_fam=keep.tip(tree_fam, phenotype_res$Species_MGYG)
  
  #sanity check:
  print(length(intersect(colnames(bin_fam), phenotype_res$Species_MGYG)))
  print(length(intersect(colnames(bin_fam), tree_fam$tip.label)))

  #run phylolm (with meas_err) + runtime 
  print(colnames(phenotype_res))
  rownames(phenotype_res)<-NULL
  print(head(phenotype_res,5))
  phenotype_res_mtx=phenotype_res %>% column_to_rownames(var="Species_MGYG")
  #phylolm_rt=system.time({
  #  phylolm_res=phylolm_run(x_test = bin_fam,
  #                          y_test_df = phenotype_res_mtx,
  #                          tree = tree_fam,
 # 			    mea_err = F)
  #})
  
  #run phylolm (w/o meas_err) + runtime:
  #phylolm_rt_me=system.time({
  #  phylolm_res_me=phylolm_run(x_test = bin_fam,
  #			       y_test_df = phenotype_res_mtx,
  #			       tree = tree_fam,
  #			       mea_err = T)
  # })

  #run robrt_mm + runtime:
   #rbrt_rt_mm=system.time({
   # rbrt_res_mm=rbrt_run(x_test = bin_fam,
   #  			 y_test_df = phenotype_res_mtx,
   #  			 tree = tree_fam,
   #			 est = "MM")
  #})

  #run robrt_m + runtime:
  #rbrt_rt_m=system.time({
  #  rbrt_res_m=rbrt_run(x_test = bin_fam,
  #		       	y_test_df = phenotype_res_mtx,
  #			tree = tree_fam,
  #			est = "M")
  #})
  
  #run repermulize_wrapper rlm + runtime:
  phenotype_res_vec=setNames(phenotype_res_mtx$phenotype_res_value, rownames(phenotype_res_mtx))
  #repermulize_rt_rlm=system.time({
  #  perml_res_rlm=repermulize_run(x_test = bin_fam,
  #				  y_test_df = phenotype_res_vec,
  #				  tree = tree_fam,
  #				  regression_method = "rlm")
  #})
 
  #run repermulize_wrapper lm + runtime:
  #repermulize_rt_lm=system.time({
  #  perml_res_lm=repermulize_run(x_test = bin_fam,
  #		                 y_test_df = phenotype_res_vec,
  #		                 tree = tree_fam,
  #		                 regression_method = "lm")
  #})
  
  #run repermulize_wrapper rlm (no ES) + runtime:
  repermulize_rt_rlm_noES=system.time({
    perml_res_rlm_noES=repermulize_run(x_test = bin_fam,
  				  y_test_df = phenotype_res_vec,
  				  tree = tree_fam,
  				  regression_method = "rlm",
  				  early_stopping = F)
  })
  
  #run repermulize_wrapper lm (no ES) + runtime:
  #repermulize_rt_lm_noES=system.time({
  #  perml_res_lm_noES=repermulize_run(x_test = bin_fam,
  #		                 y_test_df = phenotype_res_vec,
  #		                 tree = tree_fam,
  #		                 regression_method = "lm",
  #		                 early_stopping = F)
  #})
  
  
  #run POMS, using simulated genes, but real phenotype mtx:
  #POMS_rt <- system.time({
  #  POMS_res <- POMS_run(
  #    fam_abd = fam_abd,
  #    fam = fam,
  #    sample1 = sample1,
  #    sample2 = sample2,
  #    x_test = bin_fam)
      
  #})
  
  
  #save everything:
  #saveRDS(phylolm_res, paste0("/fs/project/bradley.720/projects/phylogenize_v2/permulation/runtime_rds/",fam, "_model_phylolm_res.rds"))
  #saveRDS(phylolm_res_me, paste0("/fs/project/bradley.720/projects/phylogenize_v2/permulation/runtime_rds/", fam, "_model_phylolm_res_me.rds"))
  #saveRDS(rbrt_res_mm, paste0("/fs/project/bradley.720/projects/phylogenize_v2/permulation/runtime_rds/", fam, "_model_robrt_mm"))
  #saveRDS(rbrt_res_m, paste0("/fs/project/bradley.720/projects/phylogenize_v2/permulation/runtime_rds/", fam, "_model_robrt_m")) 
  #saveRDS(perml_res_rlm, paste0("/fs/project/bradley.720/projects/phylogenize_v2/permulation/runtime_rds/", fam, "_model_repermulize_rlm")) 
  #saveRDS(perml_res_lm, paste0("/fs/project/bradley.720/projects/phylogenize_v2/permulation/runtime_rds/", fam, "_model_repermulize_lm"))
  #saveRDS(perml_res_lm_noES, paste0("/fs/project/bradley.720/projects/phylogenize_v2/permulation/runtime_rds/", fam, "_model_repermulize_lm_noES"))
  saveRDS(perml_res_rlm_noES, paste0("/fs/project/bradley.720/projects/phylogenize_v2/permulation/runtime_rds/", fam, "_model_repermulize_rlm_noES"))
  #saveRDS(POMS_res, paste0("/fs/project/bradley.720/projects/phylogenize_v2/permulation/runtime_rds/", fam, "_POMS"))
  
  
  #write.csv(as.list(phylolm_rt_me), 
  #	    paste0("/fs/project/bradley.720/projects/phylogenize_v2/permulation/runtime_df/runtime_", fam, "_phylolm_me.csv"), row.names=F)
  #write.csv(as.list(phylolm_rt),
  #	    paste0("/fs/project/bradley.720/projects/phylogenize_v2/permulation/runtime_df/runtime_", fam, "_phylolm.csv"), row.names = F)
  #write.csv(as.list(rbrt_rt_m), 
  # 	paste0("/fs/project/bradley.720/projects/phylogenize_v2/permulation/runtime_df/runtime_", fam, "_robrt_m.csv"), row.names=F)
  #write.csv(as.list(rbrt_rt_mm),
  #	    paste0("/fs/project/bradley.720/projects/phylogenize_v2/permulation/runtime_df/runtime_", fam, "_robrt_mm.csv"), row.names = F)
  #write.csv(as.list(repermulize_rt_rlm),
  #	    paste0("/fs/project/bradley.720/projects/phylogenize_v2/permulation/runtime_df/runtime_", fam, "_repermulize_rlm.csv"), row.names = F)
  #write.csv(as.list(repermulize_rt_lm),
  #	    paste0("/fs/project/bradley.720/projects/phylogenize_v2/permulation/runtime_df/runtime_", fam, "_repermulize_lm.csv"), row.names = F) 
  #write.csv(as.list(repermulize_rt_lm_noES),
  #	    paste0("/fs/project/bradley.720/projects/phylogenize_v2/permulation/runtime_df/runtime_", fam, "_repermulize_lm_noES.csv"), row.names = F) 
  write.csv(as.list(repermulize_rt_rlm_noES),
  	    paste0("/fs/project/bradley.720/projects/phylogenize_v2/permulation/runtime_df/runtime_", fam, "_repermulize_rlm_noES.csv"), row.names = F) 
  #write.csv(as.list(POMS_rt),
  #	    paste0("/fs/project/bradley.720/projects/phylogenize_v2/permulation/runtime_df/runtime_", fam, "_POMS.csv"), row.names = F) 

}


