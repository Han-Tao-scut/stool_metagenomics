#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(gridExtra)
  library(grid)
  library(scales)
  library(RColorBrewer)
})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[[1]] else getwd()
root <- normalizePath(root, mustWork = TRUE)

font_cache <- file.path(root, "tmp", "r_font_cache")
dir.create(font_cache, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(XDG_CACHE_HOME = font_cache)

analysis_root <- file.path(root, "results", "down_analyse")
species_dir <- file.path(analysis_root, "01_species_simplification")
outdir <- file.path(root, "results", "figures", "figure2_species_simplification")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

paths <- list(
  metadata = file.path(root, "protocol", "resource", "sample_metadata.tsv"),
  metaphlan = file.path(root, "results", "joined_tables", "merged_metaphlan_species.tsv"),
  scores = file.path(species_dir, "species_ecology_scores.tsv"),
  models = file.path(species_dir, "species_ecology_models.tsv"),
  group_summary = file.path(species_dir, "species_ecology_group_summary.tsv")
)

if (!file.exists(paths$metadata)) {
  paths$metadata <- file.path(root, "protocol", "script", "resource", "sample_metadata.tsv")
}

group_cols <- c(
  Elderly = "#4C6F91",
  Centenarian = "#C76F5A"
)

metric_labels <- c(
  SpeciesRichness = "Detected species richness",
  EffectiveSpeciesNumber = "Effective species number",
  Dominance = "Dominance",
  Top5SpeciesFraction = "Top-five species fraction",
  SpeciesContractionScore = "Species contraction score"
)

fmt_num <- function(x, digits = 2) formatC(x, format = "f", digits = digits)
fmt_p <- function(x) {
  ifelse(x < 0.001, formatC(x, format = "e", digits = 2), formatC(x, format = "f", digits = 3))
}
fmt_beta <- function(x) {
  ifelse(abs(x) >= 10, fmt_num(x, 2), fmt_num(x, 3))
}
short_species <- function(x) gsub("_", " ", sub("^s__", "", x))
abbr_species <- function(x) {
  y <- short_species(x)
  vapply(y, function(one) {
    parts <- strsplit(one, "\\s+")[[1]]
    if (length(parts) >= 2) {
      paste0(substr(parts[1], 1, 1), ". ", paste(parts[-1], collapse = " "))
    } else {
      one
    }
  }, character(1))
}

scores <- read_tsv(paths$scores, show_col_types = FALSE) %>%
  mutate(group = factor(group, levels = c("Elderly", "Centenarian")))

models <- read_tsv(paths$models, show_col_types = FALSE)
group_summary <- read_tsv(paths$group_summary, show_col_types = FALSE)

make_half_violin <- function(data, metric, width = 0.32) {
  plot_data <- data %>%
    transmute(
      group = factor(group, levels = c("Elderly", "Centenarian")),
      x_center = as.numeric(group),
      value = .data[[metric]]
    ) %>%
    filter(is.finite(value))

  bind_rows(lapply(split(plot_data, plot_data$group), function(df) {
    dens <- density(
      df$value,
      n = 256,
      from = min(df$value, na.rm = TRUE),
      to = max(df$value, na.rm = TRUE),
      na.rm = TRUE
    )
    x_center <- unique(df$x_center)[1]
    scaled <- dens$y / max(dens$y) * width
    tibble(
      group = df$group[1],
      x = c(rep(x_center, length(dens$x)), x_center + rev(scaled)),
      y = c(dens$x, rev(dens$x))
    )
  }))
}

metric_annotation <- function(metric, include_adjusted = FALSE, adjusted_only = FALSE) {
  main <- models %>%
    filter(metric == !!metric, model == "main__Score~Group") %>%
    slice(1)
  adj <- models %>%
    filter(metric == !!metric, model == "adjusted__Score~Group+log1p_GeneFamily_UNMAPPED_CPM") %>%
    slice(1)

  if (adjusted_only) {
    return(paste0("Adjusted beta = ", fmt_beta(adj$estimate), "\nAdjusted p = ", fmt_p(adj$p)))
  }

  label <- paste0("beta = ", fmt_beta(main$estimate), "\np = ", fmt_p(main$p))
  if (include_adjusted) {
    label <- paste0(label, "\nAdjusted beta = ", fmt_beta(adj$estimate), "\nAdjusted p = ", fmt_p(adj$p))
  }
  label
}

make_raincloud <- function(metric, panel_title, y_title, annotation_label, compact = FALSE) {
  plot_data <- scores %>%
    transmute(
      sample_id,
      group = factor(group, levels = c("Elderly", "Centenarian")),
      x_num = as.numeric(group),
      value = .data[[metric]]
    ) %>%
    filter(is.finite(value))

  violin_data <- make_half_violin(scores, metric, width = ifelse(compact, 0.25, 0.32))
  y_rng <- range(plot_data$value, na.rm = TRUE)
  y_span <- diff(y_rng)
  ann_y <- y_rng[2] + y_span * ifelse(compact, 0.16, 0.12)

  ggplot(plot_data, aes(x = x_num, y = value, color = group, fill = group)) +
    geom_polygon(
      data = violin_data,
      aes(x = x, y = y, group = group, fill = group),
      inherit.aes = FALSE,
      color = NA,
      alpha = 0.38
    ) +
    geom_boxplot(
      aes(group = group),
      width = ifelse(compact, 0.18, 0.22),
      outlier.shape = NA,
      alpha = 0.72,
      linewidth = 0.42,
      color = "#20242A"
    ) +
    geom_point(
      aes(x = x_num + 0.18),
      position = position_jitter(width = ifelse(compact, 0.055, 0.07), height = 0),
      size = ifelse(compact, 1.05, 1.35),
      alpha = 0.52,
      stroke = 0
    ) +
    annotate(
      "text",
      x = 1.12,
      y = ann_y,
      label = annotation_label,
      hjust = 0,
      vjust = 1,
      size = ifelse(compact, 2.45, 2.75),
      lineheight = 0.88,
      color = "#222222"
    ) +
    scale_x_continuous(
      breaks = c(1, 2),
      labels = c("Elderly", "Centenarian"),
      limits = c(0.62, 2.48)
    ) +
    scale_fill_manual(values = group_cols) +
    scale_color_manual(values = group_cols) +
    scale_y_continuous(expand = expansion(mult = c(0.08, ifelse(compact, 0.30, 0.25)))) +
    labs(title = panel_title, x = NULL, y = y_title) +
    theme_classic(base_size = 8, base_family = "sans") +
    theme(
      plot.title = element_text(face = "bold", size = ifelse(compact, 8.5, 10), margin = margin(b = 4)),
      axis.title.y = element_text(size = ifelse(compact, 7, 8)),
      axis.text = element_text(size = ifelse(compact, 6.5, 7)),
      axis.text.x = element_text(angle = 25, hjust = 1, vjust = 1),
      axis.line = element_line(linewidth = 0.4),
      axis.ticks = element_line(linewidth = 0.35),
      legend.position = "none",
      plot.margin = margin(4, 6, 4, 4)
    )
}

panel_a <- make_raincloud(
  "SpeciesRichness",
  "A  Species richness",
  metric_labels[["SpeciesRichness"]],
  metric_annotation("SpeciesRichness", include_adjusted = TRUE),
  compact = FALSE
)

panel_b <- make_raincloud(
  "EffectiveSpeciesNumber",
  "B  Effective species number",
  metric_labels[["EffectiveSpeciesNumber"]],
  metric_annotation("EffectiveSpeciesNumber", adjusted_only = TRUE),
  compact = FALSE
)

panel_c1 <- make_raincloud(
  "Dominance",
  "C1  Dominance",
  "Maximum species fraction",
  metric_annotation("Dominance"),
  compact = TRUE
)

panel_c2 <- make_raincloud(
  "Top5SpeciesFraction",
  "C2  Top-five species fraction",
  "Top-five fraction",
  metric_annotation("Top5SpeciesFraction"),
  compact = TRUE
)

panel_c <- arrangeGrob(
  textGrob(
    "C  Dominance structure\nNo marked increase in abundance concentration",
    gp = gpar(fontface = "bold", fontsize = 8.8, fontfamily = "sans", lineheight = 0.92),
    x = 0,
    hjust = 0
  ),
  arrangeGrob(panel_c1, panel_c2, ncol = 2),
  ncol = 1,
  heights = c(0.12, 1.0)
)

panel_d <- make_raincloud(
  "SpeciesContractionScore",
  "D  Species contraction score",
  metric_labels[["SpeciesContractionScore"]],
  metric_annotation("SpeciesContractionScore", adjusted_only = TRUE),
  compact = FALSE
)

representative_species <- c(
  "s__Bacteroides_uniformis",
  "s__Escherichia_coli",
  "s__Bifidobacterium_pseudocatenulatum",
  "s__Alistipes_putredinis",
  "s__Alistipes_finegoldii",
  "s__Parabacteroides_distasonis",
  "s__Streptococcus_salivarius",
  "s__Bifidobacterium_adolescentis",
  "s__Faecalibacterium_prausnitzii",
  "s__Ruminococcus_bromii",
  "s__Eubacterium_rectale"
)

metadata <- read_tsv(paths$metadata, show_col_types = FALSE) %>%
  mutate(group = factor(group, levels = c("Elderly", "Centenarian")))

metaphlan <- read_tsv(paths$metaphlan, show_col_types = FALSE)
sample_cols <- setdiff(names(metaphlan), c("clade_name", "NCBI_tax_id"))

species_dot <- metaphlan %>%
  mutate(species = sub(".*\\|", "", clade_name)) %>%
  filter(species %in% representative_species) %>%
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
    detection_rate = mean(abundance > 0, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    species_label = factor(abbr_species(species), levels = abbr_species(representative_species)),
    group = factor(group, levels = c("Centenarian", "Elderly")),
    log10_mean_abundance = log10(mean_abundance + 0.01)
  )

write_tsv(species_dot, file.path(outdir, "Figure2E_representative_species_dot_heatmap_input.tsv"))
write_tsv(group_summary, file.path(outdir, "Figure2_group_summary_used.tsv"))
write_tsv(
  models %>% filter(metric %in% names(metric_labels)),
  file.path(outdir, "Figure2_model_results_used.tsv")
)

panel_e <- ggplot(species_dot, aes(x = species_label, y = group)) +
  geom_point(
    aes(size = detection_rate, fill = log10_mean_abundance),
    shape = 21,
    color = "#20242A",
    stroke = 0.25,
    alpha = 0.95
  ) +
  scale_size(range = c(2.0, 8.5), labels = percent_format(accuracy = 1), name = "Detection rate") +
  scale_fill_gradientn(
    colors = brewer.pal(9, "YlOrRd"),
    name = "log10 mean\nabundance (%)"
  ) +
  labs(
    title = "E  Representative species shifts",
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 8, base_family = "sans") +
  theme(
    plot.title = element_text(face = "bold", size = 10, margin = margin(b = 6)),
    axis.text.x = element_text(size = 6.8, angle = 40, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 7.2),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    panel.grid.major.x = element_line(color = "#ECECEC", linewidth = 0.3),
    panel.grid.major.y = element_line(color = "#ECECEC", linewidth = 0.3),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 6.5),
    plot.margin = margin(4, 6, 4, 4)
  )

figure2 <- arrangeGrob(
  arrangeGrob(panel_a, panel_b, panel_c, ncol = 3, widths = c(1.22, 1.0, 1.08)),
  panel_d,
  panel_e,
  ncol = 1,
  heights = c(1.2, 0.82, 1.0),
  top = textGrob(
    "Figure 2 | Species-level ecological simplification in centenarian gut microbiomes",
    gp = gpar(fontface = "bold", fontsize = 14, fontfamily = "sans"),
    x = 0,
    hjust = 0
  )
)

ggsave(
  file.path(outdir, "Figure2_species_level_ecological_simplification.pdf"),
  figure2,
  width = 13.5,
  height = 10.2,
  device = cairo_pdf,
  bg = "white"
)
ggsave(
  file.path(outdir, "Figure2_species_level_ecological_simplification.png"),
  figure2,
  width = 13.5,
  height = 10.2,
  dpi = 320,
  bg = "white"
)
ggsave(
  file.path(outdir, "Figure2_species_level_ecological_simplification.tif"),
  figure2,
  width = 13.5,
  height = 10.2,
  dpi = 600,
  device = "tiff",
  compression = "lzw",
  bg = "white"
)

message("Wrote Figure 2 outputs to: ", outdir)
