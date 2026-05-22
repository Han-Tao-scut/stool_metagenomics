#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(gridExtra)
  library(grid)
  library(scales)
})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[[1]] else getwd()
root <- normalizePath(root, mustWork = TRUE)

font_cache <- file.path(root, "tmp", "r_font_cache")
dir.create(font_cache, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(XDG_CACHE_HOME = font_cache)

analysis_root <- file.path(root, "results", "down_analyse")
species_dir <- file.path(analysis_root, "01_species_simplification")
integrated_dir <- file.path(analysis_root, "06_integrated_summary")
outdir <- file.path(species_dir, "figures")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

metric_input <- file.path(integrated_dir, "figure_input_species_simplification.tsv")
score_input <- file.path(species_dir, "species_ecology_scores.tsv")
model_input <- file.path(species_dir, "species_ecology_models.tsv")
top_species_input <- file.path(species_dir, "top_species_by_group.tsv")
metaphlan_input <- file.path(root, "results", "joined_tables", "merged_metaphlan_species.tsv")
metadata_input <- file.path(root, "protocol", "resource", "sample_metadata.tsv")

metrics <- c(
  "SpeciesRichness",
  "EffectiveSpeciesNumber",
  "Dominance",
  "Top5SpeciesFraction",
  "SpeciesContractionScore"
)

metric_labels <- c(
  SpeciesRichness = "Species richness",
  EffectiveSpeciesNumber = "Effective species number",
  Dominance = "Dominance",
  Top5SpeciesFraction = "Top 5 species fraction",
  SpeciesContractionScore = "Species contraction score"
)

format_p <- function(x) {
  ifelse(x < 0.001, formatC(x, format = "e", digits = 2), formatC(x, format = "f", digits = 3))
}

format_beta <- function(x) {
  ifelse(abs(x) >= 10, formatC(x, format = "f", digits = 2), formatC(x, format = "f", digits = 3))
}

if (file.exists(metric_input)) {
  metric_data <- read_tsv(metric_input, show_col_types = FALSE) %>%
    filter(metric %in% metrics) %>%
    mutate(value = as.numeric(value))
} else {
  metric_data <- read_tsv(score_input, show_col_types = FALSE) %>%
    select(sample_id, group, all_of(metrics)) %>%
    pivot_longer(all_of(metrics), names_to = "metric", values_to = "value") %>%
    mutate(module = "Species simplification")
}

metric_data <- metric_data %>%
  mutate(
    group = factor(group, levels = c("Elderly", "Centenarian")),
    metric = factor(metric, levels = metrics),
    metric_label = factor(metric_labels[as.character(metric)], levels = metric_labels[metrics])
  )

models <- read_tsv(model_input, show_col_types = FALSE) %>%
  filter(metric %in% metrics, model == "main__Score~Group") %>%
  mutate(
    metric = factor(metric, levels = metrics),
    metric_label = factor(metric_labels[as.character(metric)], levels = metric_labels[metrics]),
    label = paste0("beta = ", format_beta(estimate), "\np = ", format_p(p))
  )

annotation <- metric_data %>%
  group_by(metric, metric_label) %>%
  summarise(
    y_min = min(value, na.rm = TRUE),
    y_max = max(value, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(y = y_max + pmax((y_max - y_min) * 0.10, abs(y_max) * 0.02, 0.01)) %>%
  left_join(models %>% select(metric, label), by = "metric") %>%
  mutate(x = 1.5)

write_tsv(
  annotation %>% select(metric, label, x, y),
  file.path(outdir, "species_simplification_panel_model_annotations.tsv")
)

group_cols <- c(Elderly = "#4C78A8", Centenarian = "#D55E00")

make_metric_plot <- function(ncol = 5, show_title = TRUE) {
  set.seed(20260510)
  ggplot(metric_data, aes(x = group, y = value, fill = group, color = group)) +
    geom_violin(width = 0.78, alpha = 0.22, trim = FALSE, linewidth = 0, color = NA) +
    geom_boxplot(width = 0.28, outlier.shape = NA, alpha = 0.70, linewidth = 0.45, color = "#252A32") +
    geom_point(
      position = position_jitter(width = 0.11, height = 0),
      size = 1.25,
      alpha = 0.62,
      stroke = 0
    ) +
    geom_text(
      data = annotation,
      aes(x = x, y = y, label = label),
      inherit.aes = FALSE,
      size = 3.0,
      lineheight = 0.92,
      color = "#222222"
    ) +
    facet_wrap(~metric_label, scales = "free_y", ncol = ncol) +
    scale_fill_manual(values = group_cols) +
    scale_color_manual(values = group_cols) +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.22))) +
    labs(
      title = if (show_title) "Species simplification in centenarian gut microbiomes" else NULL,
      subtitle = if (show_title) "Violin, boxplot and sample-level points; annotations show main model beta and p value" else NULL,
      x = NULL,
      y = NULL
    ) +
    theme_bw(base_size = 10) +
    theme(
      plot.title = element_text(face = "bold", size = 13, margin = margin(b = 4)),
      plot.subtitle = element_text(size = 9, color = "#555555", margin = margin(b = 8)),
      strip.background = element_rect(fill = "#F2F3F5", color = "#D5D8DC"),
      strip.text = element_text(face = "bold", size = 9),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.x = element_text(angle = 25, hjust = 1, vjust = 1),
      legend.position = "none"
    )
}

top_n_per_group <- 15
top_species <- read_tsv(top_species_input, show_col_types = FALSE) %>%
  filter(rank <= top_n_per_group) %>%
  pull(species) %>%
  unique()

metadata <- read_tsv(metadata_input, show_col_types = FALSE) %>%
  mutate(group = factor(group, levels = c("Elderly", "Centenarian")))

metaphlan <- read_tsv(metaphlan_input, show_col_types = FALSE)
sample_cols <- setdiff(names(metaphlan), c("clade_name", "NCBI_tax_id"))

species_means <- metaphlan %>%
  mutate(species = sub(".*\\|", "", clade_name)) %>%
  filter(species %in% top_species) %>%
  select(species, all_of(sample_cols)) %>%
  pivot_longer(all_of(sample_cols), names_to = "sample_column", values_to = "abundance") %>%
  mutate(
    sample_id = sub("_profile$", "", sample_column),
    abundance = as.numeric(abundance)
  ) %>%
  inner_join(metadata, by = "sample_id") %>%
  group_by(species, group) %>%
  summarise(
    mean_abundance = mean(abundance, na.rm = TRUE),
    detected_fraction = mean(abundance > 0, na.rm = TRUE),
    .groups = "drop"
  )

species_order <- species_means %>%
  group_by(species) %>%
  summarise(max_mean_abundance = max(mean_abundance, na.rm = TRUE), .groups = "drop") %>%
  arrange(max_mean_abundance) %>%
  pull(species)

heatmap_data <- species_means %>%
  mutate(
    group = factor(group, levels = c("Elderly", "Centenarian")),
    species_label = gsub("_", " ", sub("^s__", "", species)),
    species_label = factor(species_label, levels = gsub("_", " ", sub("^s__", "", species_order)))
  )

write_tsv(
  heatmap_data %>% arrange(desc(as.numeric(species_label)), group),
  file.path(outdir, "species_simplification_top_species_heatmap_input.tsv")
)

heatmap_plot <- ggplot(heatmap_data, aes(x = group, y = species_label, fill = mean_abundance)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.1f", mean_abundance)), size = 2.6, color = "#17202A") +
  scale_fill_gradientn(
    colors = c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B"),
    name = "Mean relative\nabundance (%)"
  ) +
  labs(
    title = paste0("Top ", top_n_per_group, " species per group"),
    subtitle = "Union of group-wise top taxa",
    x = NULL,
    y = NULL
  ) +
  theme_bw(base_size = 9) +
  theme(
    plot.title = element_text(face = "bold", size = 11, margin = margin(b = 3)),
    plot.subtitle = element_text(size = 8, color = "#555555", margin = margin(b = 6)),
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 25, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 7.3),
    legend.position = "bottom",
    legend.key.width = unit(0.55, "cm"),
    legend.key.height = unit(0.20, "cm")
  )

metric_horizontal <- make_metric_plot(ncol = 5, show_title = TRUE)
metric_vertical <- make_metric_plot(ncol = 1, show_title = FALSE) +
  labs(title = "Species simplification metrics") +
  theme(plot.title = element_text(face = "bold", size = 11, margin = margin(b = 6)))

composite <- arrangeGrob(
  metric_vertical,
  heatmap_plot,
  ncol = 2,
  widths = c(1.85, 1.0),
  top = textGrob(
    "Species simplification and dominant taxa shifts",
    gp = gpar(fontface = "bold", fontsize = 14),
    x = unit(0, "npc"),
    hjust = 0
  )
)

ggsave(
  file.path(outdir, "species_simplification_5panel_violin_box_scatter.pdf"),
  metric_horizontal,
  width = 13.2,
  height = 4.8,
  device = cairo_pdf
)
ggsave(
  file.path(outdir, "species_simplification_5panel_violin_box_scatter.png"),
  metric_horizontal,
  width = 13.2,
  height = 4.8,
  dpi = 320
)

ggsave(
  file.path(outdir, "species_simplification_top_species_heatmap.pdf"),
  heatmap_plot,
  width = 5.2,
  height = 7.4,
  device = cairo_pdf
)
ggsave(
  file.path(outdir, "species_simplification_top_species_heatmap.png"),
  heatmap_plot,
  width = 5.2,
  height = 7.4,
  dpi = 320
)

ggsave(
  file.path(outdir, "species_simplification_5panel_with_top_species_heatmap.pdf"),
  composite,
  width = 11.6,
  height = 10.5,
  device = cairo_pdf
)
ggsave(
  file.path(outdir, "species_simplification_5panel_with_top_species_heatmap.png"),
  composite,
  width = 11.6,
  height = 10.5,
  dpi = 320
)

message("Wrote species simplification figures to: ", outdir)
