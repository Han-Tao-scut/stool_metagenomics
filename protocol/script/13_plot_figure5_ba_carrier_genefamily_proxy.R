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
gf_dir <- file.path(analysis_root, "05_ba_carrier_genefamily_proxy")
integrated_dir <- file.path(analysis_root, "06_integrated_summary")
outdir <- file.path(root, "results", "figures", "figure5_ba_carrier_genefamily_proxy")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

paths <- list(
  sample_scores = file.path(integrated_dir, "main_sample_scores.tsv"),
  models = file.path(gf_dir, "ba_carrier_genefamily_proxy_models.tsv"),
  group_summary = file.path(gf_dir, "ba_carrier_genefamily_proxy_group_summary.tsv"),
  taxon_summary = file.path(gf_dir, "ba_carrier_taxon_genefamily_group_summary.tsv"),
  spearman = file.path(integrated_dir, "integrated_spearman_correlation.tsv")
)

group_cols <- c(Elderly = "#4C6F91", Centenarian = "#C76F5A")
rain_metrics <- c(
  "BA_Carrier_TaxonStratifiedGeneFamilyCPMSum",
  "BA_Carrier_TaxonStratifiedGeneFamilyDetectedCount"
)

fmt_p <- function(x) ifelse(x < 0.001, formatC(x, format = "e", digits = 2), formatC(x, format = "f", digits = 3))
fmt_beta <- function(x) ifelse(abs(x) >= 100, formatC(x, format = "f", digits = 2), formatC(x, format = "f", digits = 3))
abbr_species <- function(x) {
  y <- gsub("_", " ", sub("^s__", "", x))
  vapply(y, function(one) {
    parts <- strsplit(one, "\\s+")[[1]]
    if (length(parts) >= 2) paste0(substr(parts[1], 1, 1), ". ", paste(parts[-1], collapse = " ")) else one
  }, character(1))
}

sample_scores <- read_tsv(paths$sample_scores, show_col_types = FALSE) %>%
  mutate(group = factor(group, levels = c("Elderly", "Centenarian")))
models <- read_tsv(paths$models, show_col_types = FALSE)
group_summary <- read_tsv(paths$group_summary, show_col_types = FALSE)
taxon_summary <- read_tsv(paths$taxon_summary, show_col_types = FALSE)
spearman <- read_tsv(paths$spearman, show_col_types = FALSE)

make_half_violin <- function(data, metric, width = 0.32) {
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
  main <- models %>% filter(metric == !!metric, model == "main__Score~Group") %>% slice(1)
  adj <- models %>% filter(metric == !!metric, model == "adjusted__Score~Group+log1p_GeneFamily_UNMAPPED_CPM") %>% slice(1)
  paste0("beta = ", fmt_beta(main$estimate), "\np = ", fmt_p(main$p),
         "\nAdjusted beta = ", fmt_beta(adj$estimate), "\nAdjusted p = ", fmt_p(adj$p))
}

make_raincloud <- function(metric, title, y_title) {
  plot_data <- sample_scores %>%
    transmute(sample_id, group = factor(group, levels = c("Elderly", "Centenarian")),
              x_num = as.numeric(group), value = .data[[metric]]) %>%
    filter(is.finite(value))
  y_rng <- range(plot_data$value, na.rm = TRUE)
  ann_y <- y_rng[2] + diff(y_rng) * 0.14

  ggplot(plot_data, aes(x = x_num, y = value, color = group, fill = group)) +
    geom_polygon(data = make_half_violin(sample_scores, metric),
                 aes(x = x, y = y, group = group, fill = group),
                 inherit.aes = FALSE, color = NA, alpha = 0.40) +
    geom_boxplot(aes(group = group), width = 0.22, outlier.shape = NA,
                 alpha = 0.74, linewidth = 0.42, color = "#20242A") +
    geom_point(aes(x = x_num + 0.17), position = position_jitter(width = 0.07, height = 0),
               size = 1.25, alpha = 0.52, stroke = 0) +
    annotate("text", x = 1.08, y = ann_y, label = metric_annotation(metric),
             hjust = 0, vjust = 1, size = 2.58, lineheight = 0.88, color = "#222222") +
    scale_x_continuous(breaks = c(1, 2), labels = c("Elderly", "Centenarian"), limits = c(0.62, 2.46)) +
    scale_y_continuous(labels = label_comma(), expand = expansion(mult = c(0.08, 0.30))) +
    scale_fill_manual(values = group_cols) +
    scale_color_manual(values = group_cols) +
    labs(title = title, x = NULL, y = y_title) +
    theme_classic(base_size = 8, base_family = "sans") +
    theme(plot.title = element_text(face = "bold", size = 10, margin = margin(b = 4)),
          axis.title.y = element_text(size = 7.4),
          axis.text = element_text(size = 6.8),
          axis.text.x = element_text(angle = 25, hjust = 1, vjust = 1),
          axis.line = element_line(linewidth = 0.40),
          axis.ticks = element_line(linewidth = 0.35),
          legend.position = "none",
          plot.margin = margin(4, 5, 4, 4))
}

panel_a <- make_raincloud(
  "BA_Carrier_TaxonStratifiedGeneFamilyCPMSum",
  "A  BA_Carrier_TaxonStratifiedGeneFamilyCPMSum",
  "BA carrier gene-family CPM sum"
)
panel_b <- make_raincloud(
  "BA_Carrier_TaxonStratifiedGeneFamilyDetectedCount",
  "B  BA_Carrier_TaxonStratifiedGeneFamilyDetectedCount",
  "BA carrier gene-family detected count"
)

carrier_taxa <- c(
  "s__Parabacteroides_distasonis",
  "s__Alistipes_finegoldii",
  "s__Parabacteroides_merdae",
  "s__Alistipes_putredinis",
  "s__Clostridium_scindens",
  "s__Eggerthella_lenta"
)

taxon_plot_data <- taxon_summary %>%
  filter(matched_taxon %in% carrier_taxa) %>%
  mutate(group = factor(group, levels = c("Elderly", "Centenarian")))
taxon_order <- taxon_plot_data %>%
  filter(group == "Centenarian") %>%
  arrange(desc(mean_cpm_sum)) %>%
  pull(matched_taxon)
taxon_plot_data <- taxon_plot_data %>%
  mutate(taxon_label = factor(abbr_species(matched_taxon), levels = rev(abbr_species(taxon_order))))

panel_c <- ggplot(taxon_plot_data, aes(x = mean_cpm_sum, y = taxon_label, color = group)) +
  geom_segment(aes(x = 0, xend = mean_cpm_sum, yend = taxon_label), linewidth = 0.62, alpha = 0.78) +
  geom_point(size = 2.45, alpha = 0.95) +
  scale_color_manual(values = group_cols, name = NULL) +
  scale_x_continuous(labels = label_comma(), expand = expansion(mult = c(0, 0.08))) +
  labs(title = "C  Representative carrier taxa gene-family CPM contribution",
       x = "Mean gene-family CPM contribution", y = NULL) +
  theme_classic(base_size = 8, base_family = "sans") +
  theme(plot.title = element_text(face = "bold", size = 10, margin = margin(b = 5)),
        axis.title.x = element_text(size = 7.4),
        axis.text.x = element_text(size = 6.8),
        axis.text.y = element_text(size = 7.0, face = "italic"),
        axis.line = element_line(linewidth = 0.40),
        axis.ticks = element_line(linewidth = 0.35),
        legend.position = "bottom",
        legend.text = element_text(size = 7),
        plot.margin = margin(4, 5, 4, 4))

coupling_data <- sample_scores %>%
  transmute(sample_id, group = factor(group, levels = c("Elderly", "Centenarian")),
            BA_Carrier_Balance, log1p_BA_Carrier_TaxonStratifiedGeneFamilyCPMSum) %>%
  filter(is.finite(BA_Carrier_Balance), is.finite(log1p_BA_Carrier_TaxonStratifiedGeneFamilyCPMSum))

rho_row <- spearman %>%
  filter((metric_x == "BA_Carrier_Balance" & metric_y == "BA_Carrier_TaxonStratifiedGeneFamilyCPMSum") |
           (metric_y == "BA_Carrier_Balance" & metric_x == "BA_Carrier_TaxonStratifiedGeneFamilyCPMSum")) %>%
  slice(1)
rho_label <- paste0("Spearman rho = ", formatC(rho_row$spearman_rho, format = "f", digits = 3), "\np = ", fmt_p(rho_row$p))

fit <- lm(log1p_BA_Carrier_TaxonStratifiedGeneFamilyCPMSum ~ BA_Carrier_Balance, data = coupling_data)
x_grid <- tibble(BA_Carrier_Balance = seq(min(coupling_data$BA_Carrier_Balance), max(coupling_data$BA_Carrier_Balance), length.out = 200))
pred <- predict(fit, newdata = x_grid, interval = "confidence")
x_grid <- bind_cols(x_grid, as_tibble(pred))

panel_d <- ggplot(coupling_data, aes(x = BA_Carrier_Balance, y = log1p_BA_Carrier_TaxonStratifiedGeneFamilyCPMSum)) +
  geom_ribbon(data = x_grid, aes(x = BA_Carrier_Balance, ymin = lwr, ymax = upr),
              inherit.aes = FALSE, fill = "#8C8C8C", alpha = 0.18) +
  geom_point(aes(color = group), size = 1.60, alpha = 0.64, stroke = 0) +
  geom_line(data = x_grid, aes(x = BA_Carrier_Balance, y = fit),
            inherit.aes = FALSE, color = "#222222", linewidth = 0.72) +
  annotate("text", x = min(coupling_data$BA_Carrier_Balance) + 0.08,
           y = max(coupling_data$log1p_BA_Carrier_TaxonStratifiedGeneFamilyCPMSum) - 0.06,
           label = rho_label, hjust = 0, vjust = 1, size = 2.8, lineheight = 0.90) +
  scale_color_manual(values = group_cols, name = NULL) +
  labs(title = "D  BA carrier balance vs gene-family proxy",
       x = "BA carrier balance",
       y = "log1p(BA carrier gene-family CPM sum)") +
  theme_classic(base_size = 8, base_family = "sans") +
  theme(plot.title = element_text(face = "bold", size = 10, margin = margin(b = 5)),
        axis.title = element_text(size = 7.4),
        axis.text = element_text(size = 6.8),
        axis.line = element_line(linewidth = 0.40),
        axis.ticks = element_line(linewidth = 0.35),
        legend.position = "bottom",
        legend.text = element_text(size = 7),
        plot.margin = margin(4, 5, 4, 4))

write_tsv(sample_scores %>% select(sample_id, group, BA_Carrier_Balance, all_of(rain_metrics),
                                   log1p_BA_Carrier_TaxonStratifiedGeneFamilyCPMSum),
          file.path(outdir, "Figure5_panels_A_B_D_sample_input.tsv"))
write_tsv(models %>% filter(metric %in% c(rain_metrics, "log1p_BA_Carrier_TaxonStratifiedGeneFamilyCPMSum")),
          file.path(outdir, "Figure5_panels_A_B_model_results.tsv"))
write_tsv(group_summary, file.path(outdir, "Figure5_group_summary_used.tsv"))
write_tsv(taxon_plot_data %>% arrange(taxon_label, group),
          file.path(outdir, "Figure5_panel_C_taxon_lollipop_input.tsv"))
write_tsv(rho_row, file.path(outdir, "Figure5_panel_D_spearman_used.tsv"))

figure5 <- arrangeGrob(
  arrangeGrob(panel_a, panel_b, ncol = 2),
  arrangeGrob(panel_c, panel_d, ncol = 2),
  ncol = 1,
  heights = c(1, 1),
  top = textGrob(
    "Figure 5 | Enhanced taxon-stratified gene-family proxy of candidate bile-acid-associated carrier taxa",
    gp = gpar(fontface = "bold", fontsize = 13.5, fontfamily = "sans"),
    x = 0,
    hjust = 0
  )
)

ggsave(file.path(outdir, "Figure5_enhanced_taxon_stratified_ba_carrier_genefamily_proxy.pdf"),
       figure5, width = 13.5, height = 9.1, device = cairo_pdf, bg = "white")
ggsave(file.path(outdir, "Figure5_enhanced_taxon_stratified_ba_carrier_genefamily_proxy.png"),
       figure5, width = 13.5, height = 9.1, dpi = 320, bg = "white")
ggsave(file.path(outdir, "Figure5_enhanced_taxon_stratified_ba_carrier_genefamily_proxy.tiff"),
       figure5, width = 13.5, height = 9.1, dpi = 600, device = "tiff", compression = "lzw", bg = "white")
message("Wrote Figure 5 outputs to: ", outdir)
