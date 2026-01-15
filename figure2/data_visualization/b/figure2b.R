library(ggplot2)
library(dplyr)
library(tidyr)

# Load combined species-resolution table
raw <- read.table(
  "species_resolution_all_methods.tsv",
  header = TRUE,
  sep = "\t"
)

# Recode dataset names for plotting (optional but nice)
raw <- raw %>%
  mutate(
    dataset = recode(
      environment,
      cirrhosis = "Human Cirrhosis",
      fasting   = "Mouse Microbiome",
      ocean     = "Tara Ocean (Polar)"
    ),
    method = recode(
      method,
      Kraken2 = "Kraken2",
      MIDAS   = "MIDAS1"
    )
  )

# Keep only what we need for plotting
df <- raw %>%
  select(dataset, method, log10_pass_species)

# Plot log10 species counts
p0 <- ggplot(df, aes(dataset, log10_pass_species, fill = method)) +
  geom_boxplot(
    position = position_dodge(0.8),
    width = 0.5,
    outlier.shape = NA,
    alpha = 0.7
  ) +
  geom_jitter(
    aes(color = method),
    position = position_jitterdodge(0.15, 0.8),
    size = 1.2,
    alpha = 0.6
  ) +
  scale_fill_manual(values = c(Kraken2 = "#56B4E9", MIDAS1 = "#009E73")) +
  scale_color_manual(values = c(Kraken2 = "#56B4E9", MIDAS1 = "#009E73")) +
  labs(
    y = expression(log[10] * " Confident Species Count"),
    x = ""
  ) +
  theme_bw() +
  theme(
    legend.title = element_blank(),
    panel.grid.minor = element_blank()
  )

saveRDS(p0, "figure2b_species_count_logcounts.rds")
