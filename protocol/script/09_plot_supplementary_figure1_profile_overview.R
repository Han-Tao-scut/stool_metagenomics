#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(ggbeeswarm)
  library(ggrepel)
  library(scales)
})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[[1]] else getwd()
root <- normalizePath(root, mustWork = TRUE)

font_cache <- file.path(root, "tmp", "r_font_cache")
dir.create(font_cache, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(XDG_CACHE_HOME = font_cache)

analysis_root <- file.path(root, "results", "down_analyse")
joined_root <- file.path(root, "results", "joined_tables")
outdir <- file.path(root, "results", "figures", "supplementary_figure1_profile_overview")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

paths <- list(
  metadata = file.path(root, "protocol", "resource", "sample_metadata.tsv"),
  species = file.path(joined_root, "merged_metaphlan_species.tsv"),
  qc = file.path(analysis_root, "00_manifest_qc", "combined_qc_metrics.tsv"),
  qc_group = file.path(analysis_root, "00_manifest_qc", "qc_group_comparison.tsv"),
  pathway_diag = file.path(analysis_root, "02_pathway_universe", "pathway_universe_diagnostic.tsv"),
  pathway_sample = file.path(analysis_root, "02_pathway_universe", "sample_pathway_universe_summary.tsv"),
  pathway_group = file.path(analysis_root, "02_pathway_universe", "sample_pathway_universe_group_summary.tsv"),
  attributed_fraction = file.path(analysis_root, "03_contribution_architecture", "sample_pathway_attributed_fraction.tsv"),
  contribution_summary = file.path(analysis_root, "03_contribution_architecture", "sample_contribution_architecture_summary_by_attr_threshold.tsv")
)

group_cols <- c(
  Elderly = "#4C6F91",
  Centenarian = "#C76F5A"
)

feature_cols <- c(
  all = "#BFC3C7",
  ba = "#D99A2B",
  butyrate = "#5C8D73",
  qualified = "#A45140",
  technical = "#111111",
  excluded = "#D3D6D8"
)

theme_ed <- function(base_size = 7.4) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      axis.line = element_line(linewidth = 0.38, color = "#242424"),
      axis.ticks = element_line(linewidth = 0.32, color = "#242424"),
      axis.title = element_text(size = 7.4, color = "#202020"),
      axis.text = element_text(size = 6.6, color = "#303030"),
      plot.title = element_text(face = "bold", size = 9.6, margin = margin(b = 4)),
      plot.subtitle = element_text(size = 6.7, color = "#404040", margin = margin(b = 3)),
      legend.title = element_blank(),
      legend.text = element_text(size = 6.5),
      legend.key.height = unit(0.30, "cm"),
      legend.key.width = unit(0.36, "cm"),
      plot.margin = margin(5, 6, 5, 5)
    )
}

normalize_sample_name <- function(x) {
  x <- basename(as.character(x))
  srr <- regmatches(x, regexpr("SRR[0-9]+", x))
  out <- ifelse(nchar(srr) > 0, srr, x)
  out <- sub("_profile$", "", out)
  out <- sub("_pathabundance_cpm.*$", "", out)
  out <- sub("_pathcoverage$", "", out)
  out <- sub("_genefamilies_cpm$", "", out)
  out
}

short_taxon <- function(x) {
  gsub("_", " ", sub("^s__", "", sub(".*\\|", "", x)))
}

is_ba_carrier_taxon <- function(clade) {
  taxon <- sub(".*\\|", "", clade)
  genus <- sub(".*\\|g__", "", clade)
  genus <- sub("\\|s__.*$", "", genus)
  species <- sub("^s__", "", taxon)
  genus %in% c("Alistipes", "Odoribacter", "Parabacteroides") |
    species %in% c("Clostridium_scindens", "Eggerthella_lenta")
}

is_butyrate_taxon <- function(clade) {
  species <- sub("^s__", "", sub(".*\\|", "", clade))
  species %in% c("Faecalibacterium_prausnitzii", "Eubacterium_rectale", "Roseburia_intestinalis")
}

fmt_p <- function(x) {
  ifelse(x < 0.001, scientific(x, digits = 2), number(x, accuracy = 0.001))
}

make_half_violin <- function(data, value_col, group_col = "group", width = 0.30) {
  plot_data <- data %>%
    transmute(
      group = factor(.data[[group_col]], levels = c("Elderly", "Centenarian")),
      x_center = as.numeric(group),
      value = .data[[value_col]]
    ) %>%
    filter(is.finite(value))

  bind_rows(lapply(split(plot_data, plot_data$group), function(df) {
    if (nrow(df) < 2 || length(unique(df$value)) < 2) {
      return(tibble(group = df$group[1], x = numeric(), y = numeric()))
    }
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

make_raincloud <- function(data, value_col, y_lab, subtitle = NULL, ann = NULL) {
  plot_data <- data %>%
    transmute(
      sample_id,
      group = factor(group, levels = c("Elderly", "Centenarian")),
      x_num = as.numeric(group),
      value = .data[[value_col]]
    ) %>%
    filter(is.finite(value))

  violin_data <- make_half_violin(plot_data, "value")
  y_rng <- range(plot_data$value, na.rm = TRUE)
  y_span <- diff(y_rng)
  if (!is.finite(y_span) || y_span == 0) y_span <- abs(y_rng[2])
  ann_y <- y_rng[2] + y_span * 0.15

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
      width = 0.20,
      outlier.shape = NA,
      alpha = 0.76,
      linewidth = 0.38,
      color = "#222222"
    ) +
    ggbeeswarm::geom_quasirandom(
      aes(x = x_num + 0.17),
      width = 0.08,
      size = 0.95,
      alpha = 0.50,
      stroke = 0
    ) +
    annotate(
      "text",
      x = 1.03,
      y = ann_y,
      label = ann %||% "",
      hjust = 0,
      vjust = 1,
      size = 2.25,
      lineheight = 0.90,
      color = "#222222"
    ) +
    scale_x_continuous(
      breaks = c(1, 2),
      labels = c("Elderly", "Centenarian"),
      limits = c(0.58, 2.45)
    ) +
    scale_fill_manual(values = group_cols) +
    scale_color_manual(values = group_cols) +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.26))) +
    labs(x = NULL, y = y_lab, subtitle = subtitle) +
    theme_ed() +
    theme(
      legend.position = "none",
      axis.text.x = element_text(angle = 25, hjust = 1, vjust = 1),
      plot.subtitle = element_text(size = 6.4, color = "#333333")
    )
}

`%||%` <- function(a, b) if (!is.null(a)) a else b

metadata <- read_tsv(paths$metadata, show_col_types = FALSE) %>%
  transmute(sample_id = normalize_sample_name(sample_id), group) %>%
  mutate(group = factor(group, levels = c("Elderly", "Centenarian")))

qc <- read_tsv(paths$qc, show_col_types = FALSE) %>%
  mutate(group = factor(group, levels = c("Elderly", "Centenarian")))

qc_group <- read_tsv(paths$qc_group, show_col_types = FALSE)

species_raw <- read_tsv(paths$species, show_col_types = FALSE)
species_sample_cols <- setdiff(names(species_raw), c("clade_name", "NCBI_tax_id"))
species_sample_map <- tibble(
  raw_col = species_sample_cols,
  sample_id = normalize_sample_name(species_sample_cols)
) %>%
  filter(sample_id %in% metadata$sample_id)

species_matrix <- species_raw %>%
  select(clade_name, all_of(species_sample_map$raw_col))
names(species_matrix) <- c("clade_name", species_sample_map$sample_id)

species_landscape <- species_matrix %>%
  rowwise() %>%
  mutate(
    prevalence = mean(c_across(-clade_name) > 0, na.rm = TRUE),
    mean_relative_abundance = mean(c_across(-clade_name), na.rm = TRUE)
  ) %>%
  ungroup() %>%
  transmute(
    species = sub(".*\\|", "", clade_name),
    species_label = short_taxon(clade_name),
    prevalence,
    mean_relative_abundance,
    log10_mean_relative_abundance = log10(mean_relative_abundance + 1e-6),
    is_ba_carrier = is_ba_carrier_taxon(clade_name),
    is_butyrate_producer = is_butyrate_taxon(clade_name),
    feature_set = case_when(
      is_ba_carrier ~ "Candidate BA carrier",
      is_butyrate_producer ~ "Butyrate producer",
      TRUE ~ "Other species"
    )
  )

write_tsv(species_landscape, file.path(outdir, "SupplementaryFigure1_panel_A_species_landscape_input.tsv"))

panel_a_labels <- species_landscape %>%
  filter(is_ba_carrier | is_butyrate_producer) %>%
  arrange(desc(mean_relative_abundance)) %>%
  slice_head(n = 9)

panel_a <- ggplot(species_landscape, aes(x = prevalence, y = log10_mean_relative_abundance)) +
  geom_point(color = feature_cols[["all"]], size = 1.05, alpha = 0.72) +
  geom_point(
    data = filter(species_landscape, is_ba_carrier),
    shape = 21,
    fill = "white",
    color = feature_cols[["ba"]],
    stroke = 0.65,
    size = 1.75,
    alpha = 0.95
  ) +
  geom_point(
    data = filter(species_landscape, is_butyrate_producer),
    shape = 21,
    fill = "white",
    color = feature_cols[["butyrate"]],
    stroke = 0.75,
    size = 1.95,
    alpha = 0.98
  ) +
  ggrepel::geom_text_repel(
    data = panel_a_labels,
    aes(label = species_label),
    size = 2.0,
    min.segment.length = 0.05,
    segment.size = 0.22,
    box.padding = 0.18,
    point.padding = 0.08,
    max.overlaps = 30,
    color = "#303030"
  ) +
  annotate(
    "text",
    x = 0.02,
    y = max(species_landscape$log10_mean_relative_abundance, na.rm = TRUE),
    hjust = 0,
    vjust = 1,
    size = 2.25,
    lineheight = 0.92,
    label = paste0(
      nrow(species_landscape), " species\n",
      sum(species_landscape$is_ba_carrier), " BA carrier candidates\n",
      sum(species_landscape$is_butyrate_producer), " butyrate producers"
    )
  ) +
  scale_x_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1), expand = expansion(mult = c(0.01, 0.04))) +
  labs(
    title = "A  MetaPhlAn species profile",
    subtitle = "Prevalence-abundance landscape across all locked samples",
    x = "Species prevalence",
    y = expression(log[10]("mean relative abundance + 1e-6"))
  ) +
  theme_ed() +
  theme(legend.position = "none")

pathway_diag <- read_tsv(paths$pathway_diag, show_col_types = FALSE) %>%
  mutate(
    pathway_class = case_when(
      exclusion_reason == "technical_row" ~ "Technical rows",
      in_global_universe == 1 ~ "Coverage-qualified",
      TRUE ~ "Excluded"
    ),
    pathway_class = factor(pathway_class, levels = c("Excluded", "Coverage-qualified", "Technical rows")),
    log10_mean_cpm = log10(mean_abundance_cpm + 1)
  )

write_tsv(pathway_diag, file.path(outdir, "SupplementaryFigure1_panel_B_pathway_landscape_input.tsv"))

panel_b <- ggplot() +
  geom_point(
    data = filter(pathway_diag, pathway_class == "Excluded"),
    aes(x = prevalence_joint, y = log10_mean_cpm),
    color = feature_cols[["excluded"]],
    size = 1.05,
    alpha = 0.70
  ) +
  geom_point(
    data = filter(pathway_diag, pathway_class == "Coverage-qualified"),
    aes(x = prevalence_joint, y = log10_mean_cpm),
    color = feature_cols[["qualified"]],
    size = 1.25,
    alpha = 0.90
  ) +
  geom_point(
    data = filter(pathway_diag, pathway_class == "Technical rows"),
    aes(x = prevalence_joint, y = log10_mean_cpm),
    shape = 17,
    color = feature_cols[["technical"]],
    size = 1.75,
    alpha = 0.95
  ) +
  geom_vline(xintercept = 0.20, linetype = "dashed", color = "#777777", linewidth = 0.32) +
  annotate(
    "label",
    x = 0.03,
    y = max(pathway_diag$log10_mean_cpm, na.rm = TRUE),
    hjust = 0,
    vjust = 1,
    size = 2.15,
    label.padding = unit(0.10, "lines"),
    fill = "white",
    color = "#222222",
    label = "88 coverage-qualified pathways\npathcoverage >= 0.5\nCPM > 0; joint prevalence >= 20%"
  ) +
  scale_x_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1), expand = expansion(mult = c(0.01, 0.04))) +
  labs(
    title = "B  HUMAnN pathway profile",
    subtitle = "MetaCyc pathway prevalence-abundance landscape",
    x = "Joint prevalence",
    y = expression(log[10]("mean pathway CPM + 1"))
  ) +
  theme_ed() +
  theme(legend.position = "none")

tech_metrics <- c("GeneFamily_UNMAPPED_CPM", "Pathway_UNINTEGRATED_CPM")
panel_c_input <- qc %>%
  select(sample_id, group, all_of(tech_metrics)) %>%
  pivot_longer(all_of(tech_metrics), names_to = "metric", values_to = "value") %>%
  mutate(
    metric_label = recode(
      metric,
      GeneFamily_UNMAPPED_CPM = "GeneFamily UNMAPPED CPM",
      Pathway_UNINTEGRATED_CPM = "Pathway UNINTEGRATED CPM"
    )
  )

panel_c_anns <- qc_group %>%
  filter(metric %in% tech_metrics) %>%
  mutate(
    metric_label = recode(
      metric,
      GeneFamily_UNMAPPED_CPM = "GeneFamily UNMAPPED CPM",
      Pathway_UNINTEGRATED_CPM = "Pathway UNINTEGRATED CPM"
    ),
    ann = paste0(
      "C mean ", number(centenarian_mean, accuracy = 0.01), "\n",
      "E mean ", number(elderly_mean, accuracy = 0.01), "\n",
      "Welch p = ", fmt_p(welch_p)
    )
  )

write_tsv(panel_c_input, file.path(outdir, "SupplementaryFigure1_panel_C_technical_metrics_input.tsv"))
write_tsv(panel_c_anns, file.path(outdir, "SupplementaryFigure1_panel_C_technical_metrics_annotations.tsv"))

panel_c <- ggplot(panel_c_input, aes(x = group, y = value, color = group, fill = group)) +
  geom_violin(width = 0.78, alpha = 0.33, linewidth = 0.25, trim = TRUE) +
  geom_boxplot(width = 0.20, outlier.shape = NA, alpha = 0.78, linewidth = 0.36, color = "#222222") +
  ggbeeswarm::geom_quasirandom(width = 0.18, size = 0.72, alpha = 0.45, stroke = 0) +
  geom_text(
    data = panel_c_anns,
    aes(x = 1.03, y = Inf, label = ann),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 1.12,
    size = 2.05,
    lineheight = 0.88,
    color = "#222222"
  ) +
  facet_wrap(~metric_label, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = group_cols) +
  scale_color_manual(values = group_cols) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0.07, 0.30))) +
  labs(
    title = "C  HUMAnN technical annotation metrics",
    subtitle = "Annotation and mapping profile before downstream analysis",
    x = NULL,
    y = "CPM"
  ) +
  theme_ed() +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 6.6),
    axis.text.x = element_text(angle = 25, hjust = 1, vjust = 1)
  )

pathway_sample <- read_tsv(paths$pathway_sample, show_col_types = FALSE) %>%
  mutate(group = factor(group, levels = c("Elderly", "Centenarian")))
pathway_group <- read_tsv(paths$pathway_group, show_col_types = FALSE)

panel_d_ann <- pathway_group %>%
  arrange(match(group, c("Centenarian", "Elderly"))) %>%
  transmute(txt = paste0(substr(group, 1, 1), " mean ", number(mean_n_universe_joint_pass, accuracy = 0.01))) %>%
  pull(txt) %>%
  paste(collapse = "\n")
panel_d_ann <- paste0("Global universe: 88 pathways\n", panel_d_ann)

write_tsv(pathway_sample, file.path(outdir, "SupplementaryFigure1_panel_D_pathway_coverage_input.tsv"))
write_tsv(pathway_group, file.path(outdir, "SupplementaryFigure1_panel_D_pathway_coverage_group_summary.tsv"))

panel_d <- make_raincloud(
  pathway_sample,
  "n_universe_joint_pass",
  "Coverage-qualified pathways per sample",
  subtitle = "pathcoverage >= 0.5, unstratified CPM > 0 within the global universe",
  ann = panel_d_ann
) +
  labs(title = "D  Pathway coverage and qualified universe") +
  annotate(
    "label",
    x = 2.42,
    y = min(pathway_sample$n_universe_joint_pass, na.rm = TRUE),
    hjust = 1,
    vjust = 0,
    size = 2.0,
    label.padding = unit(0.10, "lines"),
    fill = "white",
    label = "Universe definition:\nexclude technical rows\njoint prevalence >= 20%"
  )

attributed_fraction <- read_tsv(paths$attributed_fraction, show_col_types = FALSE) %>%
  left_join(select(qc, sample_id, group), by = "sample_id") %>%
  mutate(group = factor(group, levels = c("Elderly", "Centenarian")))
contribution_summary <- read_tsv(paths$contribution_summary, show_col_types = FALSE) %>%
  mutate(group = factor(group, levels = c("Elderly", "Centenarian")))

panel_e1_input <- attributed_fraction %>%
  filter(is.finite(AttributedFraction))

panel_e2_input <- contribution_summary %>%
  filter(attr_threshold == 0.5) %>%
  select(sample_id, group, attr_threshold, NPathwaysWithContributionMetrics)

write_tsv(panel_e1_input, file.path(outdir, "SupplementaryFigure1_panel_E1_attributed_fraction_input.tsv"))
write_tsv(panel_e2_input, file.path(outdir, "SupplementaryFigure1_panel_E2_valid_contribution_metrics_input.tsv"))

panel_e1 <- ggplot(panel_e1_input, aes(x = AttributedFraction, fill = group, color = group)) +
  geom_density(alpha = 0.24, linewidth = 0.48, adjust = 1.0) +
  geom_vline(xintercept = c(0, 0.7), linetype = "dotted", color = "#777777", linewidth = 0.34) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "#222222", linewidth = 0.42) +
  annotate(
    "text",
    x = 0.505,
    y = Inf,
    label = "Primary threshold\nAF >= 0.5",
    hjust = 0,
    vjust = 1.08,
    size = 2.10,
    lineheight = 0.90,
    color = "#222222"
  ) +
  annotate(
    "text",
    x = 0.705,
    y = Inf,
    label = "Sensitivity\n0.0, 0.7",
    hjust = 0,
    vjust = 2.75,
    size = 1.95,
    lineheight = 0.90,
    color = "#555555"
  ) +
  scale_fill_manual(values = group_cols) +
  scale_color_manual(values = group_cols) +
  scale_x_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0.01, 0.01))) +
  coord_cartesian(xlim = c(0, 1.05)) +
  labs(
    title = "E1  AttributedFraction distribution",
    x = "AttributedFraction",
    y = "Density"
  ) +
  theme_ed() +
  theme(legend.position = c(0.20, 0.82), legend.background = element_blank())

panel_e2 <- make_raincloud(
  panel_e2_input,
  "NPathwaysWithContributionMetrics",
  "Pathways with contribution metrics",
  subtitle = "Primary AttributedFraction threshold >= 0.5",
  ann = paste0("n = ", nrow(panel_e2_input), " samples")
) +
  labs(title = "E2  Valid contribution metrics per sample")

panel_e <- panel_e1 + panel_e2 + plot_layout(widths = c(1.18, 1.0)) +
  plot_annotation(title = "E  Stratified Pathway|Species contribution availability") &
  theme(plot.title = element_text(face = "bold", size = 9.6, margin = margin(b = 4)))

title_plot <- ggplot() +
  annotate(
    "text",
    x = 0,
    y = 1,
    hjust = 0,
    vjust = 1,
    label = "Extended Data Figure 1 | MetaPhlAn and HUMAnN profiling overview before downstream ecological analysis",
    fontface = "bold",
    size = 3.9,
    color = "#111111"
  ) +
  annotate(
    "text",
    x = 0,
    y = 0.18,
    hjust = 0,
    vjust = 0,
    label = "MetaPhlAn and HUMAnN profiling provided a structured taxonomic, functional, coverage and species-attribution landscape suitable for downstream ecological analyses.",
    size = 2.35,
    color = "#303030"
  ) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
  theme_void() +
  theme(plot.margin = margin(0, 5, 0, 5))

figure <- title_plot / ((panel_a + panel_b) / (panel_c + panel_d) / panel_e) +
  plot_layout(heights = c(0.13, 1), guides = "collect") &
  theme(legend.position = "bottom")

ggsave(
  file.path(outdir, "ExtendedDataFigure1_MetaPhlAn_HUMAnN_profile_overview.pdf"),
  figure,
  width = 7.2,
  height = 9.2,
  units = "in",
  device = cairo_pdf
)

ggsave(
  file.path(outdir, "ExtendedDataFigure1_MetaPhlAn_HUMAnN_profile_overview.svg"),
  figure,
  width = 7.2,
  height = 9.2,
  units = "in",
  device = svg
)

ggsave(
  file.path(outdir, "ExtendedDataFigure1_MetaPhlAn_HUMAnN_profile_overview.png"),
  figure,
  width = 10,
  height = 12,
  units = "in",
  dpi = 600
)

ggsave(
  file.path(outdir, "ExtendedDataFigure1_MetaPhlAn_HUMAnN_profile_overview.tiff"),
  figure,
  width = 10,
  height = 12,
  units = "in",
  dpi = 600,
  device = "tiff",
  compression = "lzw",
  bg = "white"
)

message("Wrote Extended Data Figure 1 to: ", outdir)
