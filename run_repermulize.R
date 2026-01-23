#library and import:

devtools::load_all("/Users/tran.986/Desktop/phylogenize/package/repermulize")
library(ape)
library(phylolm)
library(pbapply)
tara_fam_abd=readRDS("~/Desktop/phyloz_debug/tara_2026_fam_abd.rds")
if_fam_abd=readRDS("~/Desktop/phyloz_debug/if_2026_fam_abd.rds")
cirr_fam_abd=readRDS("~/Desktop/phyloz_debug/cirr_fam_2026.rds")

source("~/Desktop/phyloz_debug/Fig1_finished/fig_1a.R")
source("~/Desktop/phyloz_debug/heatmap.R")
#source("~/Desktop/phylogenize/package/repermulize/R/repermulize.R")

#prep for input:
#--------------------------MICE IF DATASET:
perml_in=prep_func(fam_abd = if_fam_abd, 
                   fam = "Muribaculaceae", 
                   n_gene = nrow(if_fam_abd$list_pheno$pz.db$gene.presence$Muribaculaceae))

pheno=perml_in$pheno
pheno=setNames(pheno$phenotype_res_value, pheno$Species_MGYG)

#--------------------------MARINE TARA DATASET:
perml_in_tara=prep_func(fam_abd = tara_fam_abd, 
                   fam = "Flavobacteriaceae", 
                   n_gene = nrow(tara_fam_abd$list_pheno$pz.db$gene.presence$Flavobacteriaceae))

pheno_tara=perml_in_tara$pheno
pheno_tara=setNames(pheno_tara$phenotype_res_value, pheno_tara$Species_MGYG)

#--------------------------CIRRHOSIS DATASET:
perml_in_cirr=prep_func(fam_abd = cirr_fam_abd, 
                        fam = "Lachnospiraceae", 
                        n_gene = nrow(cirr_fam_abd$list_pheno$pz.db$gene.presence$Lachnospiraceae))

pheno_cirr=perml_in_cirr$pheno
pheno_cirr=setNames(pheno_cirr$phenotype_res_value, pheno_cirr$Species_MGYG)

#run updated repermulize_wrapper (2026):--------------------DO NOT RE RUN THIS PART
#--------------------------MICE IF DATASET:
#perml_rlm=repermulize_wrapper(real_pheno = pheno,
#                    real_tree = perml_in$tree,
#                    real_genes = perml_in$bin,
 #                   regression_method = "rlm")

#perml_lm=repermulize_wrapper(real_pheno = pheno,
#                             real_tree = perml_in$tree,
#                             real_genes = perml_in$bin,
#                             regression_method = "lm")

#--------------------------MARINE TARA DATASET:
#perml_lm_tara=repermulize_wrapper(real_pheno = pheno_tara,
#                             real_tree = perml_in_tara$tree,
#                             real_genes = perml_in_tara$bin,
#                             regression_method = "lm")

#perml_rlm_tara=repermulize_wrapper(real_pheno = pheno_tara,
#                                 real_tree = perml_in_tara$tree,
#                                  real_genes = perml_in_tara$bin,
#                                  regression_method = "rlm")

#--------------------------CIRRHOSIS DATASET:
#perml_lm_cirr=repermulize_wrapper(real_pheno = pheno_cirr,
#                            real_tree = perml_in_cirr$tree,
#                            real_genes = perml_in_cirr$bin,
#                            regression_method = "lm")

perml_rlm_cirr=repermulize_wrapper(real_pheno = pheno_cirr,
                                  real_tree = perml_in_cirr$tree,
                                  real_genes = perml_in_cirr$bin,
                                  regression_method = "rlm")

#----------------- ---save perml output (in "phylogenize" dir) - do re-run repermulize again
#saveRDS(perml_rlm, "~/Desktop/phyloz_debug/repermulize_out/mice/perml_rlm_muri.rds")
#saveRDS(perml_lm, "~/Desktop/phyloz_debug/repermulize_out/mice/perml_lm_muri.rds")
#saveRDS(perml_lm_tara, "~/Desktop/phyloz_debug/repermulize_out/tara/perml_lm_flavo.rds")
#saveRDS(perml_rlm_tara, "~/Desktop/phyloz_debug/repermulize_out/tara/perml_rlm_flavo.rds")
#saveRDS(perml_lm_cirr, "~/Desktop/phyloz_debug/repermulize_out/cirrhosis/perml_lm_lachno.rds")
#saveRDS(perml_rlm_cirr, "~/Desktop/phyloz_debug/repermulize_out/cirrhosis/perml_rlm_lachno.rds")

perml_lm=readRDS("~/Desktop/phyloz_debug/repermulize_out/mice/repermulize_out_rds/perml_lm_muri.rds")
perml_rlm=readRDS("~/Desktop/phyloz_debug/repermulize_out/mice/repermulize_out_rds/perml_rlm_muri.rds")
perml_rlm_tara=readRDS("~/Desktop/phyloz_debug/repermulize_out/tara/repermulize_out_rds/perml_rlm_flavo.rds")
perml_lm_tara=readRDS("~/Desktop/phyloz_debug/repermulize_out/tara/repermulize_out_rds/perml_lm_flavo.rds")

#===========================================extract output and apply pvalue adjustment:
#===========================================
#--------------------------IF:
#--rlm:
perml_muri=annotate_func(extract_out = perml_rlm,
                         fam_abd = if_fam_abd,
                         fam = "Muribaculaceae")
#write.csv(perml_muri$neg, "~/Desktop/phyloz_debug/repermulize_out/mice/neg_ES_perml_muri_rlm.csv")
#write.csv(perml_muri$pos, "~/Desktop/phyloz_debug/repermulize_out/mice/pos_ES_perml_muri_rlm.csv")

#--lm:
perml_muri_lm=annotate_func(extract_out = perml_lm,
                            fam_abd = if_fam_abd,
                            fam = "Muribaculaceae")

#write.csv(perml_muri_lm$neg, "~/Desktop/phyloz_debug/repermulize_out/mice/neg_ES_perml_muri_lm.csv")  
#write.csv(perml_muri_lm$pos, "~/Desktop/phyloz_debug/repermulize_out/mice/pos_ES_perml_muri_lm.csv")  

#--------------------------TARA DATASET:
#--rlm:
perml_flavo_rlm=annotate_func(extract_out = perml_rlm_tara,
                             fam_abd = tara_fam_abd,
                             fam = "Flavobacteriaceae")
#write.csv(perml_flavo_rlm$neg, "~/Desktop/phyloz_debug/repermulize_out/tara/neg_ES_perml_flavo_rlm.csv") 
#write.csv(perml_flavo_rlm$pos, "~/Desktop/phyloz_debug/repermulize_out/tara/pos_ES_perml_flavo_rlm.csv")

#--lm:
perml_flavo_lm=annotate_func(extract_out = perml_lm_tara,
                             fam_abd = tara_fam_abd,
                             fam = "Flavobacteriaceae")
#write.csv(perml_flavo_lm$neg, "~/Desktop/phyloz_debug/repermulize_out/tara/neg_ES_perml_flavo_lm.csv") 
#write.csv(perml_flavo_lm$pos, "~/Desktop/phyloz_debug/repermulize_out/tara/pos_ES_perml_flavo_lm.csv")

#--------------------------CIRRHOSIS DATASET:
#--lm:
perml_lachno_lm=annotate_func(extract_out = perml_lm_cirr,
                              fam_abd = cirr_fam_abd,
                              fam = "Lachnospiraceae")
#write.csv(perml_lachno_lm$neg, "~/Desktop/phyloz_debug/repermulize_out/cirrhosis/annotation/neg_ES_perml_lachno_lm.csv")
#write.csv(perml_lachno_lm$pos, "~/Desktop/phyloz_debug/repermulize_out/cirrhosis/annotation/pos_ES_perml_lachno_lm.csv")

#--rlm:
perml_lachno_rlm=annotate_func(extract_out = perml_rlm_cirr,
                              fam_abd = cirr_fam_abd,
                              fam = "Lachnospiraceae")
#write.csv(perml_lachno_rlm$neg, "~/Desktop/phyloz_debug/repermulize_out/cirrhosis/annotation/neg_ES_perml_lachno_rlm.csv")
#write.csv(perml_lachno_rlm$pos, "~/Desktop/phyloz_debug/repermulize_out/cirrhosis/annotation/pos_ES_perml_lachno_rlm.csv")

#===========================================make a heatmap for those significants
#===========================================#Save those heatmap:
#--------------------------IF:
#lm:
hm_muri_lm=tree_heatmap_plot(fam_abd = if_fam_abd,
                  perml_output = perml_lm, 
                  fam = "Muribaculaceae",
                  model = "lm")
#ggsave("~/Desktop/phyloz_debug/repermulize_out/mice/hm_muri_lm.svg", hm_muri_lm, width = 10, height = 10,units = "in")

#rlm:
hm_muri_rlm=tree_heatmap_plot(fam_abd = if_fam_abd,
                              perml_output = perml_rlm,
                              fam = "Muribaculaceae",
                              model = "rlm")
#ggsave("~/Desktop/phyloz_debug/repermulize_out/mice/hm_muri_rlm.svg", hm_muri_rlm, width = 10, height = 10,units = "in")

#--------------------------TARA:
#lm:
hm_flavo_lm=tree_heatmap_plot(fam_abd = tara_fam_abd,
                  perml_output = perml_lm_tara, #output directly from repermulize()
                  fam = "Flavobacteriaceae",
                  model = "lm")
#ggsave("~/Desktop/phyloz_debug/repermulize_out/tara/hm_flavo_lm.svg", hm_flavo_lm, width = 10, height = 10,units = "in")

#rlm
hm_flavo_rlm=tree_heatmap_plot(fam_abd=tara_fam_abd,
                               perml_output = perml_rlm_tara,
                               fam = "Flavobacteriaceae",
                               model = "rlm")
#ggsave("~/Desktop/phyloz_debug/repermulize_out/tara/hm_flavo_rlm.svg", hm_flavo_rlm, width = 10, height = 10,units = "in")

#--------------------------CIRRHOSIS:
#lm:
hm_lachno_lm=tree_heatmap_plot(fam_abd = cirr_fam_abd,
                               perml_output = perml_lm_cirr,
                               fam = "Lachnospiraceae",
                               model = "lm")
#ggsave("~/Desktop/phyloz_debug/repermulize_out/cirrhosis/heatmap/hm_lachno_lm.svg", hm_lachno_lm, width = 10, height = 10,units = "in")

#rlm:
hm_lachno_rlm=tree_heatmap_plot(fam_abd = cirr_fam_abd,
                               perml_output = perml_rlm_cirr,
                               fam = "Lachnospiraceae",
                               model = "rlm")
ggsave("~/Desktop/phyloz_debug/repermulize_out/cirrhosis/heatmap/hm_lachno_rlm.svg", hm_lachno_rlm, width = 10, height = 10,units = "in")

#===========================================
#===========================================Making double ring:
#--------------------------IF:
#lm - negative:
double_run_save_func(annotate_out=perml_muri_lm,
                     sign="neg",
                     fam="Muribaculaceae",
                     fam_abd=if_fam_abd,
                     model="lm",
                     dataset="mice")
#lm - positive:
double_run_save_func(annotate_out=perml_muri_lm, #output directly from annotate_func
                     sign="pos",
                     fam="Muribaculaceae",
                     fam_abd=if_fam_abd,
                     model="lm",
                     dataset="mice")
#rlm - negative:
double_run_save_func(annotate_out=perml_muri,
                     sign="neg",
                     fam="Muribaculaceae",
                     fam_abd=if_fam_abd,
                     model="rlm",
                     dataset="mice")
#rlm - positive:
double_run_save_func(annotate_out=perml_muri,
                     sign="pos",
                     fam="Muribaculaceae",
                     fam_abd=if_fam_abd,
                     model="rlm",
                     dataset="mice")

#--------------------------TARA:
#lm - negative:
double_run_save_func(annotate_out=perml_flavo_lm,
                     sign="neg",
                     fam="Flavobacteriaceae",
                     fam_abd=tara_fam_abd,
                     model="lm",
                     dataset="tara")

#lm - positve:
double_run_save_func(annotate_out=perml_flavo_lm,
                     sign="pos",
                     fam="Flavobacteriaceae",
                     fam_abd=tara_fam_abd,
                     model="lm",
                     dataset="tara")

#rlm - negative:
double_run_save_func(annotate_out=perml_flavo_rlm,
                     sign="neg",
                     fam="Flavobacteriaceae",
                     fam_abd=tara_fam_abd,
                     model="rlm",
                     dataset="tara")

#rlm - positive:
double_run_save_func(annotate_out=perml_flavo_rlm,
                     sign="pos",
                     fam="Flavobacteriaceae",
                     fam_abd=tara_fam_abd,
                     model="rlm",
                     dataset="tara")

#--------------------------CIRRHOSIS:
#lm - negative:
double_run_save_func(annotate_out=perml_lachno_lm,
                     sign="neg",
                     fam="Lachnospiraceae",
                     fam_abd=cirr_fam_abd,
                     model="lm",
                     dataset="cirrhosis")

#lm - positive:
double_run_save_func(annotate_out=perml_lachno_lm,
                     sign="pos",
                     fam="Lachnospiraceae",
                     fam_abd=cirr_fam_abd,
                     model="lm",
                     dataset="cirrhosis")

#rlm - negative:
double_run_save_func(annotate_out=perml_lachno_rlm,
                     sign="neg",
                     fam="Lachnospiraceae",
                     fam_abd=cirr_fam_abd,
                     model="rlm",
                     dataset="cirrhosis")

#rlm - positive:
double_run_save_func(annotate_out=perml_lachno_rlm,
                     sign="pos",
                     fam="Lachnospiraceae",
                     fam_abd=cirr_fam_abd,
                     model="rlm",
                     dataset="cirrhosis")

