library(binom)
library(ggplot2)
library(dplyr)


raw <- bind_rows(
  read.table("kraken2_midas1_summary_cirrhosis.tsv", header=TRUE, sep="\t") %>%
    mutate(dataset = "Human Cirrhosis"),
  read.table("kraken2_midas1_summary_mouse.tsv", header=TRUE, sep="\t") %>%
    mutate(dataset = "Mouse Microbiome"),
  read.table("kraken2_midas1_summary_ocean.tsv", header=TRUE, sep="\t") %>%
    mutate(dataset = "Polar Ocean")
)

# Generate confidence intervals for the kraken2 and midas1 mapped reads. 
df <- raw %>%
  mutate(
    kraken2_ci_low  = binom.confint(
      x = kraken2_mapped,
      n = total_reads,
      methods = "wilson"
    )$lower * 100,
    
    kraken2_ci_high = binom.confint(
      x = kraken2_mapped,
      n = total_reads,
      methods = "wilson"
    )$upper * 100,
    
    midas1_ci_low   = binom.confint(
      x = midas1_mapped,
      n = total_reads,
      methods = "wilson"
    )$lower * 100,
    
    midas1_ci_high  = binom.confint(
      x = midas1_mapped,
      n = total_reads,
      methods = "wilson"
    )$upper * 100
  )

# Order the samples and transform to long.
df <- df %>%
  group_by(dataset) %>%
  arrange(kraken2_pct) %>%
  mutate(sample_rank = row_number()) %>%
  ungroup()
df <- df %>%
  select(dataset, kraken2_pct, midas1_pct) %>%
  pivot_longer(
    cols = c(kraken2_pct, midas1_pct),
    names_to = "metric",
    values_to = "pct"
  ) %>%
  mutate(metric = recode(metric,
                         kraken2_pct = "Kraken2",
                         midas1_pct  = "MIDAS1"))

p0 <- ggplot(df, aes(dataset, pct, fill = metric)) +
  geom_boxplot(
    position = position_dodge(0.8),
    width = 0.5,
    outlier.shape = NA,
    alpha = 0.7
  ) +
  geom_jitter(
    aes(color = metric),
    position = position_jitterdodge(0.15, 0.8),
    size = 1.2,
    alpha = 0.6
  ) +
  scale_fill_manual(values = c(Kraken2="#56B4E9", MIDAS1="#009E73")) +
  scale_color_manual(values = c(Kraken2="#56B4E9", MIDAS1="#009E73")) +
  labs(y = "Percent of mapped reads", x = "") +
  theme_bw() +
  theme(legend.title = element_blank())

saveRDS(p0, "figure2b.rds")
