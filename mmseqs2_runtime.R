library(tidyverse)

df <- tribble(
    ~sensitivity, ~time,    ~num_seqs,
    0,            0,        344257408,
    1,            1366.02,  102352494,
    2,            1889.87,  90383384,
    3,            2048.12,  84007460,
    4,            3842.97,  80688958,
    5,            6560.85,  79255597
)

time_rng <- range(df$time, na.rm = TRUE)
seq_rng  <- range(df$num_seqs, na.rm = TRUE)

scale_factor <- diff(seq_rng) / diff(time_rng)
offset <- seq_rng[1] - time_rng[1] * scale_factor

df <- df %>%
    mutate(time_scaled = time * scale_factor + offset)
theme_min_clean <- theme_minimal(base_size = 18) +
    theme(
        panel.grid.minor = element_blank(),
        panel.grid.major = element_blank(),
        axis.line = element_line(),
        legend.position = "bottom",
        plot.title   = element_text(size = 20, face = "bold"),
        axis.title   = element_text(size = 18),
        axis.text    = element_text(size = 16),
        legend.text  = element_text(size = 16)
    )

ggplot(df, aes(x = sensitivity)) +
    geom_line(aes(y = num_seqs, color = "num_seqs"), linewidth = 1) +
    geom_point(aes(y = num_seqs, color = "num_seqs"), size = 3) +
    geom_text(
        aes(y = num_seqs, label = scales::comma(num_seqs), color = "num_seqs"),
        vjust = -0.8, size = 5, show.legend = FALSE
    ) +
    geom_line(aes(y = time_scaled, color = "time"), linewidth = 1) +
    geom_point(aes(y = time_scaled, color = "time"), size = 2) +
    geom_text(
        aes(y = time_scaled, label = sprintf("%.2f", time), color = "time"),
        vjust = 1.5, size = 5, show.legend = FALSE
    ) +
    scale_x_continuous(breaks = df$sensitivity) +
    scale_y_continuous(
        name = "Number of sequences",
        labels = scales::label_comma(),
        sec.axis = sec_axis(
            trans = ~ (. - offset) / scale_factor,
            name = "Time (mins)"
        )
    ) +
    labs(
        x = "Sensitivity",
        title = "MMSeqs2 mapping of GlobDB v226 Number of Sequences and Time vs Sensitivity"
    ) +
    scale_color_manual(values = c("num_seqs" = "blue", "time" = "darkgreen")) +
    guides(color = guide_legend(title = NULL)) +
    theme_min_clean
