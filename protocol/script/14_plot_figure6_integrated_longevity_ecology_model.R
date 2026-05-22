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

integrated_dir <- file.path(root, "results", "down_analyse", "06_integrated_summary")
outdir <- file.path(root, "results", "figures", "figure6_integrated_longevity_ecology_model")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

paths <- list(
  scores = file.path(integrated_dir, "main_sample_scores.tsv"),
  index_models = file.path(integrated_dir, "integrated_index_models.tsv")
)

group_cols <- c(Elderly = "#4C6F91", Centenarian = "#C76F5A")
module_cols <- c(
  species = "#C76F5A",
  contribution = "#8E6BAE",
  ba = "#D8A33D",
  butyrate = "#4F9A8B",
  integrated = "#2F3542"
)

index_metrics <- c(
  "SpeciesSimplificationIndex",
  "BACarrierEcologyIndex",
  "ButyrateDepletionIndex",
  "IntegratedLongevityEcologyScore"
)
index_titles <- c(
  SpeciesSimplificationIndex = "Species simplification",
  BACarrierEcologyIndex = "BA carrier ecology",
  ButyrateDepletionIndex = "Butyrate depletion",
  IntegratedLongevityEcologyScore = "Integrated ecology"
)

fmt_p <- function(x) ifelse(x < 0.001, formatC(x, format = "e", digits = 2), formatC(x, format = "f", digits = 4))
fmt_beta <- function(x) formatC(x, format = "f", digits = 3)

scores <- read_tsv(paths$scores, show_col_types = FALSE) %>%
  mutate(group = factor(group, levels = c("Elderly", "Centenarian")))
index_models <- read_tsv(paths$index_models, show_col_types = FALSE)

make_half_violin <- function(data, metric, width = 0.25) {
  plot_data <- data %>%
    transmute(group = factor(group, levels = c("Elderly", "Centenarian")),
              x_center = as.numeric(group), value = .data[[metric]]) %>%
    filter(is.finite(value))
  bind_rows(lapply(split(plot_data, plot_data$group), function(df) {
    dens <- density(df$value, n = 256, from = min(df$value, na.rm = TRUE),
                    to = max(df$value, na.rm = TRUE), na.rm = TRUE)
    x_center <- unique(df$x_center)[1]
    scaled <- dens$y / max(dens$y) * width
    tibble(group = df$group[1], x = c(rep(x_center, length(dens$x)), x_center + rev(scaled)),
           y = c(dens$x, rev(dens$x)))
  }))
}

metric_annotation <- function(metric) {
  row <- index_models %>% filter(metric == !!metric, model == "main__Score~Group") %>% slice(1)
  paste0("beta = ", fmt_beta(row$estimate), "\np = ", fmt_p(row$p))
}

make_index_plot <- function(metric, panel_title) {
  plot_data <- scores %>%
    transmute(group = factor(group, levels = c("Elderly", "Centenarian")),
              x_num = as.numeric(group), value = .data[[metric]]) %>%
    filter(is.finite(value))
  y_rng <- range(plot_data$value, na.rm = TRUE)
  ann_y <- y_rng[2] + diff(y_rng) * 0.18

  ggplot(plot_data, aes(x = x_num, y = value, color = group, fill = group)) +
    geom_polygon(data = make_half_violin(scores, metric),
                 aes(x = x, y = y, group = group, fill = group),
                 inherit.aes = FALSE, color = NA, alpha = 0.40) +
    geom_boxplot(aes(group = group), width = 0.18, outlier.shape = NA,
                 alpha = 0.74, linewidth = 0.40, color = "#20242A") +
    geom_point(aes(x = x_num + 0.15), position = position_jitter(width = 0.055, height = 0),
               size = 1.05, alpha = 0.50, stroke = 0) +
    annotate("text", x = 1.05, y = ann_y, label = metric_annotation(metric),
             hjust = 0, vjust = 1, size = 2.25, lineheight = 0.88) +
    scale_x_continuous(breaks = c(1, 2), labels = c("Elderly", "Centenarian"), limits = c(0.62, 2.44)) +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.35))) +
    scale_fill_manual(values = group_cols) +
    scale_color_manual(values = group_cols) +
    labs(title = panel_title, x = NULL, y = "Index score") +
    theme_classic(base_size = 8, base_family = "sans") +
    theme(plot.title = element_text(face = "bold", size = 8.4, margin = margin(b = 3)),
          axis.title.y = element_text(size = 6.8),
          axis.text = element_text(size = 6.2),
          axis.text.x = element_text(angle = 25, hjust = 1, vjust = 1),
          axis.line = element_line(linewidth = 0.38),
          axis.ticks = element_line(linewidth = 0.32),
          legend.position = "none",
          plot.margin = margin(3, 4, 3, 3))
}

panel_a <- arrangeGrob(
  grobs = Map(make_index_plot, index_metrics, paste0("A", seq_along(index_metrics), "  ", index_titles[index_metrics])),
  ncol = 4,
  top = textGrob("A  Integrated ecological indices",
                 gp = gpar(fontface = "bold", fontsize = 10.5, fontfamily = "sans"), x = 0, hjust = 0)
)

# Panel B: fixed-layout network from sample-level Spearman correlations.
node_info <- tibble::tribble(
  ~metric, ~label, ~module, ~x, ~y,
  "SpeciesRichness", "Species\nrich.", "species", 0.16, 0.76,
  "MeanContributorRichness", "Contrib.\nrich.", "contribution", 0.40, 0.84,
  "MeanFRI", "FRI", "contribution", 0.58, 0.70,
  "MeanTopContributorFraction", "Top\ncontrib.", "contribution", 0.58, 0.52,
  "FunctionalStreamliningScore", "Stream.\nscore", "contribution", 0.38, 0.42,
  "BA_Carrier_Balance", "BA\nbalance", "ba", 0.32, 0.16,
  "BA_Carrier_TaxonStratifiedGeneFamilyCPMSum", "BA GF\nproxy", "ba", 0.64, 0.16,
  "ButyrateDepletionBalance", "Butyr.\nbalance", "butyrate", 0.16, 0.30,
  "IntegratedLongevityEcologyScore", "Int.\nscore", "integrated", 0.82, 0.48
)

cor_pairs <- combn(node_info$metric, 2, simplify = FALSE)
edge_data <- bind_rows(lapply(cor_pairs, function(pair) {
  dat <- scores %>% select(all_of(pair)) %>% filter(if_all(everything(), is.finite))
  test <- suppressWarnings(cor.test(dat[[pair[1]]], dat[[pair[2]]], method = "spearman", exact = FALSE))
  tibble(metric_x = pair[1], metric_y = pair[2], spearman_rho = unname(test$estimate), p = test$p.value)
})) %>%
  mutate(q = p.adjust(p, method = "BH"))

forced_edges <- tibble::tribble(
  ~metric_x, ~metric_y,
  "SpeciesRichness", "MeanContributorRichness",
  "SpeciesRichness", "FunctionalStreamliningScore",
  "BA_Carrier_Balance", "BA_Carrier_TaxonStratifiedGeneFamilyCPMSum",
  "BA_Carrier_Balance", "ButyrateDepletionBalance"
)

plot_edges <- edge_data %>%
  semi_join(bind_rows(
    edge_data %>% filter(abs(spearman_rho) >= 0.35, q < 0.05) %>% select(metric_x, metric_y),
    forced_edges
  ), by = c("metric_x", "metric_y")) %>%
  left_join(node_info %>% select(metric, x, y), by = c("metric_x" = "metric")) %>%
  rename(x1 = x, y1 = y) %>%
  left_join(node_info %>% select(metric, x, y), by = c("metric_y" = "metric")) %>%
  rename(x2 = x, y2 = y) %>%
  mutate(edge_type = ifelse(spearman_rho >= 0, "Positive", "Negative"),
         edge_width = rescale(abs(spearman_rho), to = c(0.45, 1.8)))

write_tsv(edge_data, file.path(outdir, "Figure6_panel_B_all_core_metric_correlations.tsv"))
write_tsv(plot_edges, file.path(outdir, "Figure6_panel_B_network_edges_used.tsv"))

panel_b <- ggplot() +
  geom_curve(data = plot_edges,
             aes(x = x1, y = y1, xend = x2, yend = y2, color = edge_type, linewidth = edge_width),
             curvature = 0.12, alpha = 0.78, lineend = "round") +
  geom_point(data = node_info, aes(x = x, y = y, fill = module),
             shape = 21, size = 8.1, color = "white", stroke = 0.85) +
  geom_text(data = node_info, aes(x = x, y = y, label = label),
            size = 2.25, lineheight = 0.84, color = "white", fontface = "bold") +
  annotate("text", x = 0.45, y = 0.02, label = "BA balance - BA GF proxy: rho = 0.919\nBA balance - Butyrate balance: rho = -0.359",
           size = 2.45, hjust = 0, lineheight = 0.90, color = "#222222") +
  scale_fill_manual(values = module_cols, guide = "none") +
  scale_color_manual(values = c(Positive = "#C76F5A", Negative = "#4C6F91"), name = NULL) +
  scale_linewidth_identity() +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = TRUE) +
  labs(title = "B  Correlation network among core ecological metrics") +
  theme_void(base_size = 8, base_family = "sans") +
  theme(plot.title = element_text(face = "bold", size = 10, hjust = 0),
        legend.position = "bottom",
        legend.text = element_text(size = 7))

# Panel C: association-based working model, drawn as editable vector shapes.
box_df <- tibble::tribble(
  ~id, ~x, ~y, ~w, ~h, ~fill, ~label,
  "gut", 0.12, 0.78, 0.20, 0.12, "#F3F4F6", "Centenarian\ngut microbiome",
  "rich", 0.38, 0.86, 0.20, 0.11, "#FDE8E0", "Reduced\nspecies richness",
  "contrib", 0.62, 0.86, 0.23, 0.11, "#EFE7F6", "Fewer pathway\ncontributors",
  "stream", 0.84, 0.75, 0.24, 0.13, "#EDE7F6", "Concentrated pathway\ncontribution architecture",
  "ba", 0.36, 0.36, 0.24, 0.13, "#FFF2CC", "Candidate BA carrier\necology enriched",
  "gf", 0.63, 0.36, 0.25, 0.13, "#F7E4B1", "Taxon-stratified\ngene-family proxy enriched",
  "but", 0.36, 0.15, 0.25, 0.12, "#DDEFEA", "Butyrate-producer\naxis depleted",
  "state", 0.73, 0.12, 0.30, 0.14, "#2F3542", "Globally streamlined,\nselectively reorganized\necological state"
)

arrows <- tibble::tribble(
  ~x, ~y, ~xend, ~yend, ~col,
  0.22, 0.78, 0.28, 0.84, "#555555",
  0.48, 0.86, 0.50, 0.86, "#555555",
  0.735, 0.86, 0.72, 0.78, "#555555",
  0.48, 0.34, 0.505, 0.34, "#D8A33D",
  0.49, 0.15, 0.58, 0.13, "#4F9A8B",
  0.70, 0.32, 0.72, 0.18, "#555555",
  0.78, 0.69, 0.76, 0.19, "#555555"
)

microbes <- tibble::tribble(
  ~x, ~y, ~fill, ~size,
  0.09, 0.70, "#C76F5A", 4.0,
  0.13, 0.66, "#8E6BAE", 3.5,
  0.16, 0.71, "#D8A33D", 4.5,
  0.19, 0.67, "#B0B7C3", 3.0,
  0.37, 0.47, "#D8A33D", 5.0,
  0.42, 0.45, "#8E6BAE", 4.2,
  0.30, 0.47, "#D8A33D", 4.0,
  0.30, 0.05, "#4F9A8B", 2.4,
  0.36, 0.04, "#4F9A8B", 2.0
)

panel_c <- ggplot() +
  geom_segment(data = arrows, aes(x = x, y = y, xend = xend, yend = yend),
               arrow = arrow(length = unit(0.15, "cm")), linewidth = 0.65, color = arrows$col) +
  geom_rect(data = box_df,
            aes(xmin = x - w/2, xmax = x + w/2, ymin = y - h/2, ymax = y + h/2, fill = fill),
            color = "#2F3542", linewidth = 0.45) +
  geom_text(data = box_df, aes(x = x, y = y, label = label),
            size = 2.8, lineheight = 0.88, fontface = "bold",
            color = ifelse(box_df$id == "state", "white", "#222222")) +
  geom_point(data = microbes, aes(x = x, y = y, fill = fill, size = size),
             shape = 21, color = "white", stroke = 0.45, show.legend = FALSE) +
  annotate("text", x = 0.55, y = 0.98, label = "Global streamlining", fontface = "bold", size = 3.2) +
  annotate("text", x = 0.55, y = 0.54, label = "Selective carrier-niche reconfiguration", fontface = "bold", size = 3.2) +
  scale_fill_identity() +
  scale_size_identity() +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  labs(title = "C  Final working model of the centenarian gut ecological state") +
  theme_void(base_size = 8, base_family = "sans") +
  theme(plot.title = element_text(face = "bold", size = 10, hjust = 0))

write_tsv(
  scores %>% select(sample_id, group, all_of(index_metrics)),
  file.path(outdir, "Figure6_panel_A_integrated_indices_input.tsv")
)
write_tsv(index_models %>% filter(metric %in% index_metrics), file.path(outdir, "Figure6_panel_A_index_models_used.tsv"))
write_tsv(box_df, file.path(outdir, "Figure6_panel_C_model_boxes.tsv"))

figure6 <- arrangeGrob(
  panel_a,
  arrangeGrob(panel_b, panel_c, ncol = 2, widths = c(0.38, 0.62)),
  ncol = 1,
  heights = c(0.36, 0.64),
  top = textGrob(
    "Figure 6 | Integrated longevity ecology model linking global streamlining with selective carrier-niche enrichment",
    gp = gpar(fontface = "bold", fontsize = 13.2, fontfamily = "sans"),
    x = 0,
    hjust = 0
  )
)

ggsave(file.path(outdir, "Figure6_integrated_longevity_ecology_model.pdf"),
       figure6, width = 13.5, height = 9.2, device = cairo_pdf, bg = "white")
ggsave(file.path(outdir, "Figure6_integrated_longevity_ecology_model.png"),
       figure6, width = 13.5, height = 9.2, dpi = 320, bg = "white")
ggsave(file.path(outdir, "Figure6_integrated_longevity_ecology_model.tiff"),
       figure6, width = 13.5, height = 9.2, dpi = 600, device = "tiff", compression = "lzw", bg = "white")
message("Wrote Figure 6 outputs to: ", outdir)
