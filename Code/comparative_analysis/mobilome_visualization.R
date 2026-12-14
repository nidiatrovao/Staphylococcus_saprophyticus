#!/usr/bin/env Rscript
# Module 4: Raincloud visualization of IS6-family (IS431/IS257) flanking distances
# Environment: R 4.3.2, ggplot2, ggdist, dplyr, readr

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggdist)
  library(dplyr)
  library(readr)
})

# Input table generated from Module 3 + cohort metadata (ISS vs. Terrestrial)
dist_df <- read_tsv("results/mecA_mobilome_deduplicated_distances.tsv", show_col_types = FALSE)

# Reshape upstream (regulatory/operon border) and downstream (cassette flank) IS431/IS257 distances
plot_df <- bind_rows(
  dist_df %>%
    filter(!is.na(Nearest_Upstream_IS_bp)) %>%
    transmute(
      Assembly,
      Cohort = ifelse(grepl("^F11_|^ISS_", Assembly), "ISS (F11_3S_D3_EB2)", "Terrestrial"),
      Boundary = "Upstream (mecI/mecR1 flank)",
      Distance_kb = Nearest_Upstream_IS_bp / 1000
    ),
  dist_df %>%
    filter(!is.na(Nearest_Downstream_IS_bp)) %>%
    transmute(
      Assembly,
      Cohort = ifelse(grepl("^F11_|^ISS_", Assembly), "ISS (F11_3S_D3_EB2)", "Terrestrial"),
      Boundary = "Downstream (mecA 3' flank)",
      Distance_kb = Nearest_Downstream_IS_bp / 1000
    )
)

terrestrial_df <- plot_df %>% filter(Cohort == "Terrestrial")
iss_df <- plot_df %>% filter(Cohort != "Terrestrial")

p <- ggplot(terrestrial_df, aes(x = Boundary, y = Distance_kb, fill = Boundary, color = Boundary)) +
  ggdist::stat_halfeye(
    adjust = 0.6,
    width = 0.55,
    .width = 0,
    justification = -0.25,
    point_colour = NA,
    alpha = 0.65
  ) +
  geom_boxplot(
    width = 0.14,
    outlier.shape = NA,
    alpha = 0.85,
    color = "#1f2937"
  ) +
  geom_jitter(
    width = 0.06,
    size = 1.6,
    alpha = 0.65
  ) +
  geom_point(
    data = iss_df,
    aes(x = Boundary, y = Distance_kb),
    shape = 23,
    size = 3.6,
    fill = "#d97706",
    color = "#111827",
    stroke = 0.9
  ) +
  scale_fill_manual(values = c("#2b6cb0", "#2f855a")) +
  scale_color_manual(values = c("#2b6cb0", "#2f855a")) +
  labs(
    title = "IS431/IS257 Boundary Distances Flanking the Class A mec Operon",
    subtitle = "Terrestrial MRSS distribution (rainclouds) overlaid with ISS isolate F11_3S_D3_EB2 (diamond)",
    x = NULL,
    y = "Edge-to-edge distance from mecA boundary (kb)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(face = "bold", color = "#111827"),
    plot.title = element_text(face = "bold", size = 13)
  )

dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
ggsave("results/figures/SCCmec_IS431_raincloud.svg", plot = p, width = 7.5, height = 5.0)
ggsave("results/figures/SCCmec_IS431_raincloud.pdf", plot = p, width = 7.5, height = 5.0)
