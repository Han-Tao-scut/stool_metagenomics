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
contrib_dir <- file.path(analysis_root, "03_contribution_architecture")
outdir <- file.path(root, "results", "figures", "figure3_functional_streamlining")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

paths <- list(
  sample_summary = file.path(contrib_dir, "sample_contribution_architecture_summary_by_attr_threshold.tsv"),
  threshold_models = file.path(contrib_dir, "contribution_architecture_threshold_summary.tsv")
)

group_cols <- c(
  Elderly = "#4C6F91",
  Centenarian = "#C76F5A"
)

threshold_cols <- c(
  `AF >= 0.0` = "#B8BCC2",
  `AF >= 0.5` = "#C76F5A",
  `AF >= 0.7` = "#2F2F33"
)

metric_labels <- c(
  MeanContributorRichness = "Mean contributor richness",
  MeanFRI = "Mean FRI\nContribution diversity",
  MeanTopContributorFraction = "Mean top-contributor fraction",
  FunctionalStreamliningScore = "Functional streamlining score"
)

forest_labels <- c(
  MeanContributorRichness = "Contributor richness",
  MeanFRI = "Mean FRI",
  MeanTopContributorFraction = "Top contributor fraction",
  FunctionalStreamliningScore = "Streamlining score"
)

fmt_p <- function(x) {
  ifelse(x < 0.001, formatC(x, format = "e", digits = 2), formatC(x, format = "f", digits = 3))
}
fmt_beta <- function(x) {
  ifelse(abs(x) >= 1, formatC(x, format = "f", digits = 3), formatC(x, format = "f", digits = 4))
}

sample_summary_all <- read_tsv(paths$sample_summary, show_col_types = FALSE) %>%
  mutate(group = factor(group, levels = c("Elderly", "Centenarian")))

threshold_models <- read_tsv(paths$threshold_models, show_col_types = FALSE)

primary_threshold <- 0.5
metrics <- names(metric_labels)

sample_summary <- sample_summary_all %>%
  filter(attr_threshold == primary_threshold)

primary_models <- threshold_models %>%
  filter(
    attr_threshold == primary_threshold,
    model == "main__Score~Group",
    metric %in% metrics
  )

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

metric_annotation <- function(metric) {
  row <- primary_models %>%
    filter(metric == !!metric) %>%
    slice(1)
  paste0("beta = ", fmt_beta(row$estimate), "\np = ", fmt_p(row$p))
}

make_raincloud <- function(metric, panel_title, y_title, emphasize = FALSE) {
  plot_data <- sample_summary %>%
    transmute(
      sample_id,
      group = factor(group, levels = c("Elderly", "Centenarian")),
      x_num = as.numeric(group),
      value = .data[[metric]]
    ) %>%
    filter(is.finite(value))

  violin_data <- make_half_violin(sample_summary, metric)
  y_rng <- range(plot_data$value, na.rm = TRUE)
  y_span <- diff(y_rng)
  ann_y <- y_rng[2] + y_span * 0.15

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
      width = 0.22,
      outlier.shape = NA,
      alpha = 0.75,
      linewidth = ifelse(emphasize, 0.52, 0.42),
      color = "#20242A"
    ) +
    geom_point(
      aes(x = x_num + 0.17),
      position = position_jitter(width = 0.065, height = 0),
      size = 1.20,
      alpha = 0.52,
      stroke = 0
    ) +
    annotate(
      "text",
      x = 1.08,
      y = ann_y,
      label = metric_annotation(metric),
      hjust = 0,
      vjust = 1,
      size = 2.55,
      lineheight = 0.90,
      color = "#222222"
    ) +
    scale_x_continuous(
      breaks = c(1, 2),
      labels = c("Elderly", "Centenarian"),
      limits = c(0.62, 2.46)
    ) +
    scale_fill_manual(values = group_cols) +
    scale_color_manual(values = group_cols) +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.30))) +
    labs(title = panel_title, x = NULL, y = y_title) +
    theme_classic(base_size = 8, base_family = "sans") +
    theme(
      plot.title = element_text(face = "bold", size = 9.8, margin = margin(b = 4)),
      axis.title.y = element_text(size = 7.2, face = ifelse(emphasize, "bold", "plain")),
      axis.text = element_text(size = 6.7),
      axis.text.x = element_text(angle = 25, hjust = 1, vjust = 1),
      axis.line = element_line(linewidth = ifelse(emphasize, 0.52, 0.40)),
      axis.ticks = element_line(linewidth = 0.35),
      legend.position = "none",
      plot.margin = margin(4, 5, 4, 4)
    )
}

panel_a <- make_raincloud(
  "MeanContributorRichness",
  "A  MeanContributorRichness",
  metric_labels[["MeanContributorRichness"]]
)

panel_b <- make_raincloud(
  "MeanFRI",
  "B  MeanFRI",
  metric_labels[["MeanFRI"]]
)

panel_c <- make_raincloud(
  "MeanTopContributorFraction",
  "C  MeanTopContributorFraction",
  metric_labels[["MeanTopContributorFraction"]]
)

panel_d <- make_raincloud(
  "FunctionalStreamliningScore",
  "D  FunctionalStreamliningScore",
  metric_labels[["FunctionalStreamliningScore"]],
  emphasize = TRUE
)

forest_data <- threshold_models %>%
  filter(
    attr_threshold %in% c(0, 0.5, 0.7),
    model == "main__Score~Group",
    metric %in% metrics
  ) %>%
  mutate(
    threshold_label = factor(
      paste0("AF >= ", format(attr_threshold, nsmall = 1)),
      levels = names(threshold_cols)
    ),
    metric_label = factor(forest_labels[metric], levels = forest_labels[metrics])
  )

write_tsv(
  sample_summary %>% select(sample_id, group, attr_threshold, all_of(metrics)),
  file.path(outdir, "Figure3_panels_A_to_D_sample_input.tsv")
)
write_tsv(
  primary_models %>% arrange(match(metric, metrics)),
  file.path(outdir, "Figure3_panels_A_to_D_model_results.tsv")
)
write_tsv(
  forest_data %>% arrange(metric_label, threshold_label),
  file.path(outdir, "Figure3_panel_E_threshold_sensitivity_input.tsv")
)

panel_e <- ggplot(forest_data, aes(x = estimate, y = threshold_label, color = threshold_label)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#858585", linewidth = 0.38) +
  geom_segment(aes(x = ci_low, xend = ci_high, yend = threshold_label), linewidth = 0.62) +
  geom_point(size = 2.35) +
  facet_wrap(~metric_label, scales = "free_x", nrow = 1) +
  scale_color_manual(values = threshold_cols, name = NULL) +
  labs(
    title = "E  AttributedFraction threshold sensitivity",
    x = "Group effect, Centenarian vs Elderly",
    y = NULL
  ) +
  theme_classic(base_size = 8, base_family = "sans") +
  theme(
    plot.title = element_text(face = "bold", size = 10, margin = margin(b = 5)),
    strip.background = element_rect(fill = "#F3F4F6", color = "#D0D4DA", linewidth = 0.35),
    strip.text = element_text(face = "bold", size = 7.5),
    axis.title.x = element_text(size = 7.5),
    axis.text.x = element_text(size = 6.6),
    axis.text.y = element_text(size = 7),
    axis.line = element_line(linewidth = 0.4),
    axis.ticks = element_line(linewidth = 0.35),
    legend.position = "bottom",
    legend.text = element_text(size = 7),
    legend.key.width = unit(0.45, "cm"),
    panel.spacing.x = unit(0.55, "lines"),
    plot.margin = margin(5, 5, 4, 4)
  )

figure3 <- arrangeGrob(
  arrangeGrob(panel_a, panel_b, panel_c, panel_d, ncol = 4, widths = c(1, 1, 1, 1)),
  panel_e,
  ncol = 1,
  heights = c(1.06, 0.92),
  top = textGrob(
    "Figure 3 | Functional streamlining of pathway contribution architecture in centenarian gut microbiomes",
    gp = gpar(fontface = "bold", fontsize = 14, fontfamily = "sans"),
    x = 0,
    hjust = 0
  )
)

ggsave(
  file.path(outdir, "Figure3_functional_streamlining_pathway_contribution_architecture.pdf"),
  figure3,
  width = 13.5,
  height = 7.8,
  device = cairo_pdf,
  bg = "white"
)
ggsave(
  file.path(outdir, "Figure3_functional_streamlining_pathway_contribution_architecture.png"),
  figure3,
  width = 13.5,
  height = 7.8,
  dpi = 320,
  bg = "white"
)
ggsave(
  file.path(outdir, "Figure3_functional_streamlining_pathway_contribution_architecture.tiff"),
  figure3,
  width = 13.5,
  height = 10.2,
  dpi = 600,
  device = "tiff",
  compression = "lzw",
  bg = "white"
)
message("Wrote Figure 3 outputs to: ", outdir)
