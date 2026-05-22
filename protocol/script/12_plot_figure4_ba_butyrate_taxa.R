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
taxa_dir <- file.path(analysis_root, "04_bile_acid_butyrate_taxa")
outdir <- file.path(root, "results", "figures", "figure4_ba_butyrate_taxa")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

paths <- list(
  scores = file.path(taxa_dir, "ba_butyrate_taxa_scores.tsv"),
  models = file.path(taxa_dir, "ba_butyrate_taxa_models.tsv"),
  group_summary = file.path(taxa_dir, "ba_butyrate_taxa_group_summary.tsv"),
  ba_breakdown = file.path(taxa_dir, "ba_candidate_taxa_breakdown.tsv"),
  butyrate_breakdown = file.path(taxa_dir, "butyrate_candidate_taxa_breakdown.tsv")
)

group_cols <- c(
  Elderly = "#4C6F91",
  Centenarian = "#C76F5A"
)

metric_labels <- c(
  BA_Carrier_Balance = "BA carrier balance",
  BA_Carrier_Richness = "BA carrier richness",
  BA_Carrier_SumAbundance = "BA carrier summed abundance",
  ButyrateProducer_SumAbundance = "Butyrate-producer summed abundance",
  ButyrateProducer_Richness = "Butyrate-producer richness",
  ButyrateDepletionBalance = "Butyrate depletion balance"
)

fmt_p <- function(x) {
  ifelse(x < 0.001, formatC(x, format = "e", digits = 2), formatC(x, format = "f", digits = 3))
}
fmt_beta <- function(x) {
  ifelse(abs(x) >= 10, formatC(x, format = "f", digits = 2), formatC(x, format = "f", digits = 3))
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

make_half_violin <- function(data, metric, width = 0.30) {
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

metric_annotation <- function(metric, include_adjusted = FALSE) {
  main <- models %>%
    filter(metric == !!metric, model == "main__Score~Group") %>%
    slice(1)
  label <- paste0("beta = ", fmt_beta(main$estimate), "\np = ", fmt_p(main$p))

  if (include_adjusted) {
    adj <- models %>%
      filter(metric == !!metric, model == "adjusted__Score~Group+log1p_GeneFamily_UNMAPPED_CPM") %>%
      slice(1)
    label <- paste0(label, "\nAdjusted beta = ", fmt_beta(adj$estimate), "\nAdjusted p = ", fmt_p(adj$p))
  }
  label
}

make_raincloud <- function(metric, panel_title, y_title, include_adjusted = FALSE, compact = FALSE) {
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
  ann_y <- y_rng[2] + y_span * ifelse(compact, 0.20, 0.14)

  ggplot(plot_data, aes(x = x_num, y = value, color = group, fill = group)) +
    geom_polygon(
      data = violin_data,
      aes(x = x, y = y, group = group, fill = group),
      inherit.aes = FALSE,
      color = NA,
      alpha = 0.40
    ) +
    geom_boxplot(
      aes(group = group),
      width = ifelse(compact, 0.18, 0.22),
      outlier.shape = NA,
      alpha = 0.74,
      linewidth = 0.42,
      color = "#20242A"
    ) +
    geom_point(
      aes(x = x_num + 0.17),
      position = position_jitter(width = ifelse(compact, 0.055, 0.07), height = 0),
      size = ifelse(compact, 1.05, 1.28),
      alpha = 0.52,
      stroke = 0
    ) +
    annotate(
      "text",
      x = 1.08,
      y = ann_y,
      label = metric_annotation(metric, include_adjusted = include_adjusted),
      hjust = 0,
      vjust = 1,
      size = ifelse(compact, 2.25, 2.60),
      lineheight = 0.88,
      color = "#222222"
    ) +
    scale_x_continuous(
      breaks = c(1, 2),
      labels = c("Elderly", "Centenarian"),
      limits = c(0.62, 2.46)
    ) +
    scale_fill_manual(values = group_cols) +
    scale_color_manual(values = group_cols) +
    scale_y_continuous(expand = expansion(mult = c(0.08, ifelse(compact, 0.36, 0.30)))) +
    labs(title = panel_title, x = NULL, y = y_title) +
    theme_classic(base_size = 8, base_family = "sans") +
    theme(
      plot.title = element_text(face = "bold", size = ifelse(compact, 8.2, 9.8), margin = margin(b = 4)),
      axis.title.y = element_text(size = ifelse(compact, 6.8, 7.4)),
      axis.text = element_text(size = ifelse(compact, 6.4, 6.8)),
      axis.text.x = element_text(angle = 25, hjust = 1, vjust = 1),
      axis.line = element_line(linewidth = 0.40),
      axis.ticks = element_line(linewidth = 0.35),
      legend.position = "none",
      plot.margin = margin(4, 5, 4, 4)
    )
}

panel_a <- make_raincloud(
  "BA_Carrier_Balance",
  "A  BA_Carrier_Balance",
  metric_labels[["BA_Carrier_Balance"]],
  include_adjusted = TRUE
)

panel_b1 <- make_raincloud(
  "BA_Carrier_Richness",
  "B1  BA_Carrier_Richness",
  metric_labels[["BA_Carrier_Richness"]],
  compact = TRUE
)

panel_b2 <- make_raincloud(
  "BA_Carrier_SumAbundance",
  "B2  BA_Carrier_SumAbundance",
  metric_labels[["BA_Carrier_SumAbundance"]],
  compact = TRUE
)

panel_b <- arrangeGrob(
  textGrob(
    "B  Candidate BA carrier taxa are more frequent and abundant",
    gp = gpar(fontface = "bold", fontsize = 9.2, fontfamily = "sans"),
    x = 0,
    hjust = 0
  ),
  arrangeGrob(panel_b1, panel_b2, ncol = 2),
  ncol = 1,
  heights = c(0.12, 1.0)
)

ba_taxa <- c(
  "s__Alistipes_finegoldii",
  "s__Alistipes_putredinis",
  "s__Clostridium_scindens",
  "s__Eggerthella_lenta",
  "s__Parabacteroides_distasonis",
  "s__Parabacteroides_merdae"
)

ba_dot <- read_tsv(paths$ba_breakdown, show_col_types = FALSE) %>%
  filter(taxon %in% ba_taxa) %>%
  mutate(
    taxon_label = factor(abbr_species(taxon), levels = abbr_species(ba_taxa)),
    group = factor(group, levels = c("Centenarian", "Elderly")),
    log10_mean_abundance = log10(mean_abundance + 0.01)
  )

panel_c <- ggplot(ba_dot, aes(x = taxon_label, y = group)) +
  geom_point(
    aes(size = detected_fraction, fill = log10_mean_abundance),
    shape = 21,
    color = "#20242A",
    stroke = 0.25,
    alpha = 0.95
  ) +
  scale_size(range = c(2.0, 8.7), labels = percent_format(accuracy = 1), name = "Detection rate") +
  scale_fill_gradientn(
    colors = brewer.pal(9, "YlOrRd"),
    name = "log10 mean\nabundance (%)"
  ) +
  labs(
    title = "C  Representative candidate BA carrier taxa",
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 8, base_family = "sans") +
  theme(
    plot.title = element_text(face = "bold", size = 9.8, margin = margin(b = 6)),
    axis.text.x = element_text(size = 6.8, angle = 38, hjust = 1, vjust = 1),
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

panel_d1 <- make_raincloud(
  "ButyrateProducer_SumAbundance",
  "D1  ButyrateProducer_SumAbundance",
  metric_labels[["ButyrateProducer_SumAbundance"]],
  compact = TRUE
)

panel_d2 <- make_raincloud(
  "ButyrateProducer_Richness",
  "D2  ButyrateProducer_Richness",
  metric_labels[["ButyrateProducer_Richness"]],
  compact = TRUE
)

panel_d <- arrangeGrob(
  textGrob(
    "D  Butyrate-producer-associated taxa are depleted",
    gp = gpar(fontface = "bold", fontsize = 9.2, fontfamily = "sans"),
    x = 0,
    hjust = 0
  ),
  arrangeGrob(panel_d1, panel_d2, ncol = 2),
  ncol = 1,
  heights = c(0.12, 1.0)
)

panel_e <- make_raincloud(
  "ButyrateDepletionBalance",
  "E  ButyrateDepletionBalance",
  metric_labels[["ButyrateDepletionBalance"]]
)

write_tsv(
  scores %>% select(sample_id, group, all_of(names(metric_labels))),
  file.path(outdir, "Figure4_panels_A_B_D_E_sample_input.tsv")
)
write_tsv(
  models %>% filter(metric %in% names(metric_labels)),
  file.path(outdir, "Figure4_panels_A_B_D_E_model_results.tsv")
)
write_tsv(
  group_summary %>% filter(metric %in% names(metric_labels)),
  file.path(outdir, "Figure4_group_summary_used.tsv")
)
write_tsv(
  ba_dot %>% arrange(taxon_label, group),
  file.path(outdir, "Figure4_panel_C_candidate_BA_carrier_taxa_input.tsv")
)
write_tsv(
  read_tsv(paths$butyrate_breakdown, show_col_types = FALSE),
  file.path(outdir, "Figure4_butyrate_candidate_taxa_breakdown_used.tsv")
)

figure4 <- arrangeGrob(
  arrangeGrob(panel_a, panel_b, panel_c, ncol = 3, widths = c(1.04, 1.35, 1.22)),
  arrangeGrob(panel_d, panel_e, ncol = 2, widths = c(1.45, 0.95)),
  ncol = 1,
  heights = c(1.10, 0.94),
  top = textGrob(
    "Figure 4 | Selective enrichment of bile-acid-associated carrier ecology and depletion of butyrate-associated taxa",
    gp = gpar(fontface = "bold", fontsize = 13.2, fontfamily = "sans"),
    x = 0,
    hjust = 0
  )
)

ggsave(
  file.path(outdir, "Figure4_ba_carrier_ecology_butyrate_taxa_depletion.pdf"),
  figure4,
  width = 13.5,
  height = 8.6,
  device = cairo_pdf,
  bg = "white"
)
ggsave(
  file.path(outdir, "Figure4_ba_carrier_ecology_butyrate_taxa_depletion.png"),
  figure4,
  width = 13.5,
  height = 8.6,
  dpi = 320,
  bg = "white"
)
ggsave(
  file.path(outdir, "Figure4_ba_carrier_ecology_butyrate_taxa_depletion.tiff"),
  figure4,
  width = 13.5,
  height = 10.2,
  dpi = 600,
  device = "tiff",
  compression = "lzw",
  bg = "white"
)

message("Wrote Figure 4 outputs to: ", outdir)
