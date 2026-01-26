library(parallel)
library(dplyr)
library(tidyverse)
library(ggtree)
library(phylolm)
library(ape)
library(pbapply)
library(POMS)
library(Matrix)
library(ROBRT)
library(tibble)
library(repermulize)
devtools::load_all("/fs/project/bradley.720/projects/phylogenize_v2/phylogenize/package/phylogenize")
#devtools::install("/fs/project/bradley.720/projects/phylogenize_v2/phylogenize_repermulize/package/repermulize/R")
# source your function:
source("/fs/project/bradley.720/projects/phylogenize_v2/permulation/runtime.R")   # file containing your function
source("/fs/project/bradley.720/projects/phylogenize_v2/permulation/sim_2026.R")
#source("/fs/project/bradley.720/projects/phylogenize_v2/phylogenize_repermulize/package/repermulize/R/repermulize.R")
#export objects:
tara_fam_abd=readRDS("/fs/project/bradley.720/projects/phylogenize_v2/phylogenize/package/phylogenize/output_2026/tara/tara_2026_fam_abd.rds")
#if_fam_abd=readRDS("/fs/project/bradley.720/projects/phylogenize_v2/phylogenize/package/phylogenize/output_2026/if/if_2026_fam_abd.rds")

#run the simulation to create them first (save it and use it later for repermulize()- updated)
#right now we only have the phylolm, ROBRT methods functions written
#out_prep=prep_func(fam_abd = tara_fam_abd,
#		   fam = "Flavobacteriaceae",
#		   n_gene = 72545)

#run_sim(nsim = 1,
#	multiplier = 5,
#	n_outlier = 5,
#	out_prep=out_prep,
#	x_bin = F,
#	y_real = T, #real phenotype, simulated genes
#	sim_dir_save="/fs/project/bradley.720/projects/phylogenize_v2/permulation/simulation/test4_2026/sim_ds_for_runtime.rds")

#import the sim obj:
out_sim=readRDS("/fs/project/bradley.720/projects/phylogenize_v2/permulation/simulation/test4_2026/sim_ds_for_runtime.rds")

# run the runtime function:
families=list("Flavobacteriaceae")
#fam_abd=if_fam_abd

NCORES <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "8"))

mclapply(
  families,
  function(fam) {
    message("Running: ", fam)
    rtime_model_func(fam_abd = tara_fam_abd, 
		     fam = fam,
		     using_sim = T,
		     out_sim = as.data.frame(out_sim[["with_outlier"]]), # <-- unchanged
		     sample1 = "SRF",
		     sample2 = "MES")
  },
  mc.cores = NCORES
)

message("done")
