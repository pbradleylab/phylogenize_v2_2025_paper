library(Matrix)
library(POMS)
library(ape)

source("~/Desktop/phyloz_debug/heatmap.R")
#create a function to create a dot plot for runtime comparison:
#compare number of hits
poms_rt=read_csv("~/Desktop/phyloz_debug/runtime/0126/runtime_Flavobacteriaceae_POMS.csv")
phylolm_me_rt=read_csv("~/Desktop/phyloz_debug/runtime/0126/runtime_Flavobacteriaceae_phylolm_me.csv")
phylolm_rt=read_csv("~/Desktop/phyloz_debug/runtime/0126/runtime_Flavobacteriaceae_phylolm.csv")
permul_lm_rt=read_csv("~/Desktop/phyloz_debug/runtime/0126/runtime_Flavobacteriaceae_repermulize_lm.csv")
permul_rlm_rt=read_csv("~/Desktop/phyloz_debug/runtime/0126/runtime_Flavobacteriaceae_repermulize_rlm.csv")
permul_lm_noES_rt=read_csv("~/Desktop/phyloz_debug/runtime/0126/runtime_Flavobacteriaceae_repermulize_lm_noES.csv")
permul_rlm_noES_rt=read_csv("~/Desktop/phyloz_debug/runtime/0126/runtime_Flavobacteriaceae_repermulize_rlm_noES.csv")
rbrt_mm_rt=read_csv("~/Desktop/phyloz_debug/runtime/0126/runtime_Flavobacteriaceae_robrt_mm.csv")
rbrt_m_rt=read_csv("~/Desktop/phyloz_debug/runtime/0126/runtime_Flavobacteriaceae_robrt_m.csv")  

#combine all _rt.csv into a list:
models_rt=list(poms_rt, phylolm_me_rt, phylolm_rt, permul_lm_rt, permul_rlm_rt, permul_lm_noES_rt, permul_rlm_noES_rt, rbrt_mm_rt, rbrt_m_rt)

#put all runtime_df into 1 list - run the function on that list
models_name=factor(c("POMS", "phylolm_ME", "phylolm", "Permul_lm", "Permul_rlm","Permul_lm_noES","Permul_rlm_noES", "ROBRT_MM", "ROBRT_M"))

#run ext_rt_df_func:
method_cols <- c(
  phylolm = "#3c129fff",
  phylolm_ME = "#1067d3ff",
  Permul_rlm = "#076c94ff",
  Permul_lm = "#09b2cdff",
  Permul_rlm_noES = "#6e2142",
  Permul_lm_noES = "#a03a61",
  ROBRT_MM = "#e5583cff",
  ROBRT_M = "#b56e60",
  POMS = "#c6ae0dff"
)
runtime_plot=ext_rt_df_func(model_rt_ls = models_rt,
               models = models_name,
               plot_type = "bar",
               method_color = method_cols)
ggsave("~/Desktop/phyloz_debug/repermulize_out/runtime/runtime_compared.svg", runtime_plot, width = 8, height = 9,units = "in")
