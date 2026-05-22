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
outdir <- file.path(root, "results", "figures", "main_story")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

paths <- list(
  metadata = file.path(root, "protocol", "resource", "sample_metadata.tsv"),
  metaphlan = file.path(root, "results", "joined_tables", "merged_metaphlan_species.tsv"),
  species_scores = file.path(analysis_root, "01_species_simplification", "species_ecology_scores.tsv"),
  species_models = file.path(analysis_root, "01_species_simplification", "species_ecology_models.tsv"),
  top_species = file.path(analysis_root, "01_species_simplification", "top_species_by_group.tsv"),
  contrib_edges = file.path(analysis_root, "03_contribution_architecture", "effective_species_pathway_edges.tsv"),
  contrib_path_models = file.path(analysis_root, "03_contribution_architecture", "pathway_contribution_models_by_attr_threshold.tsv"),
  contrib_threshold = file.path(analysis_root, "03_contribution_architecture", "contribution_architecture_threshold_summary.tsv"),
  sample_scores = file.path(analysis_root, "06_integrated_summary", "main_sample_scores.tsv"),
  core_models = file.path(analysis_root, "06_integrated_summary", "integrated_core_metric_topline.tsv"),
  ba_models = file.path(analysis_root, "04_bile_acid_butyrate_taxa", "ba_butyrate_taxa_models.tsv"),
  candidate_models = file.path(analysis_root, "04_bile_acid_butyrate_taxa", "candidate_taxa_models.tsv"),
  ba_breakdown = file.path(analysis_root, "04_bile_acid_butyrate_taxa", "ba_candidate_taxa_breakdown.tsv"),
  butyrate_breakdown = file.path(analysis_root, "04_bile_acid_butyrate_taxa", "butyrate_candidate_taxa_breakdown.tsv"),
  ba_gf_models = file.path(analysis_root, "05_ba_carrier_genefamily_proxy", "ba_carrier_genefamily_proxy_models.tsv"),
  ba_gf_summary = file.path(analysis_root, "05_ba_carrier_genefamily_proxy", "ba_carrier_taxon_genefamily_group_summary.tsv")
)

theme_story <- function(base_size = 9) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#E8E8E8", linewidth = 0.3),
      strip.background = element_rect(fill = "#F2F3F5", color = "#D3D7DC"),
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold", size = base_size + 3, margin = margin(b = 4)),
      plot.subtitle = element_text(color = "#555555", size = base_size, margin = margin(b = 6)),
      legend.title = element_text(size = base_size - 1),
      legend.text = element_text(size = base_size - 1)
    )
}

save_plot <- function(plot, filename, width, height) {
  ggsave(file.path(outdir, paste0(filename, ".pdf")), plot, width = width, height = height, device = cairo_pdf, bg = "white")
  ggsave(file.path(outdir, paste0(filename, ".png")), plot, width = width, height = height, dpi = 320, bg = "white")
}

short_species <- function(x) gsub("_", " ", sub("^s__", "", x))
abbr_species <- function(x) {
  y <- short_species(x)
  vapply(y, function(one) {
    if (one == "Other carrier taxa") return(one)
    parts <- strsplit(one, "\\s+")[[1]]
    if (length(parts) >= 2) paste0(substr(parts[1], 1, 1), ". ", paste(parts[-1], collapse = " ")) else one
  }, character(1))
}
compact_species <- function(x, max_chars = 14) {
  y <- abbr_species(x)
  vapply(y, function(one) {
    if (nchar(one) <= max_chars) return(one)
    parts <- strsplit(one, "\\s+")[[1]]
    if (length(parts) < 2) return(paste0(substr(one, 1, max_chars - 1), "."))
    prefix <- parts[1]
    rest <- paste(parts[-1], collapse = " ")
    rest_chars <- max(1, max_chars - nchar(prefix) - 2)
    paste(prefix, paste0(substr(rest, 1, rest_chars), "."))
  }, character(1))
}
short_contributor <- function(x) {
  y <- sub(".*s__", "", x)
  y <- sub("^g__", "", y)
  gsub("_", " ", y)
}
short_pathway <- function(x, max_chars = 58) {
  y <- sub(":.*$", "", x)
  ifelse(nchar(y) > max_chars, paste0(substr(y, 1, max_chars - 1), "..."), y)
}
fmt_p <- function(x) ifelse(x < 0.001, formatC(x, format = "e", digits = 2), formatC(x, format = "f", digits = 3))

group_cols <- c(Elderly = "#4C78A8", Centenarian = "#D55E00")
effect_cols <- c("#2B6CB0", "#F7F7F7", "#C2410C")

metadata <- read_tsv(paths$metadata, show_col_types = FALSE) %>%
  mutate(group = factor(group, levels = c("Elderly", "Centenarian")))

sample_scores <- read_tsv(paths$sample_scores, show_col_types = FALSE) %>%
  mutate(group = factor(group, levels = c("Elderly", "Centenarian")))

core_models <- read_tsv(paths$core_models, show_col_types = FALSE)

# -------------------------------------------------------------------------
# Figure 1: study design, hypothesis branching, and analysis framework
# -------------------------------------------------------------------------

fig1a_boxes <- tibble::tribble(
  ~id, ~xmin, ~xmax, ~ymin, ~ymax, ~fill, ~label,
  "question", 0.4, 3.4, 5.6, 7.6, "#EAF2F8",
  "Centenarian gut microbiome:\nglobal redundancy or\nfunctional streamlining?",
  "path_a", 4.6, 8.6, 7.1, 9.4, "#F8F9FA",
  "Pathway A\nGlobal redundancy enhanced\n\nspecies richness up\nFRI up\nnetwork survival up",
  "path_b", 4.6, 8.6, 3.2, 5.8, "#FFF4E6",
  "Pathway B\nFunctional streamlining\n\nspecies richness down\nFRI down\ntop contributor dominance up\nspecific niche preserved/enriched",
  "support", 9.0, 11.8, 3.7, 5.2, "#FDEBD0",
  "Data support\nPathway B"
)

fig1a <- ggplot() +
  geom_rect(
    data = fig1a_boxes,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill),
    color = "#2F3542", linewidth = 0.45
  ) +
  geom_text(data = fig1a_boxes, aes(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2, label = label),
            size = 3.1, lineheight = 0.92, fontface = "bold") +
  geom_segment(aes(x = 3.5, y = 6.6, xend = 4.55, yend = 8.25),
               arrow = arrow(length = unit(0.18, "cm")), linewidth = 0.5) +
  geom_segment(aes(x = 3.5, y = 6.5, xend = 4.55, yend = 4.55),
               arrow = arrow(length = unit(0.18, "cm")), linewidth = 0.8, color = "#D55E00") +
  geom_segment(aes(x = 8.65, y = 4.5, xend = 8.95, yend = 4.5),
               arrow = arrow(length = unit(0.18, "cm")), linewidth = 0.8, color = "#D55E00") +
  scale_fill_identity() +
  coord_cartesian(xlim = c(0, 12.1), ylim = c(2.8, 9.8), expand = FALSE) +
  labs(title = "a  Hypothesis branch") +
  theme_void(base_size = 9) +
  theme(plot.title = element_text(face = "bold", hjust = 0, size = 11))

pipeline <- tibble::tribble(
  ~step, ~x, ~label,
  1, 0.8, "shotgun\nmetagenomes",
  2, 2.7, "MetaPhlAn\nspecies profiles",
  3, 4.6, "HUMAnN\npathway profiles",
  4, 6.5, "stratified\nPathway|Species\ncontributions",
  5, 8.7, "species\nsimplification",
  6, 10.6, "contribution\narchitecture",
  7, 12.5, "BA carrier\nproxy"
)
pipeline_arrows <- pipeline %>%
  arrange(step) %>%
  mutate(next_x = lead(x)) %>%
  filter(!is.na(next_x))

fig1b <- ggplot() +
  geom_rect(aes(xmin = -0.1, xmax = 1.6, ymin = 2.35, ymax = 3.05),
            fill = "#EAF2F8", color = "#2F3542", linewidth = 0.45) +
  geom_text(aes(x = 0.75, y = 2.7, label = "Centenarian n = 103\nElderly n = 105"),
            size = 3.0, lineheight = 0.9, fontface = "bold") +
  geom_rect(data = pipeline, aes(xmin = x - 0.7, xmax = x + 0.7, ymin = 0.8, ymax = 1.9),
            fill = "#FFFFFF", color = "#2F3542", linewidth = 0.45) +
  geom_text(data = pipeline, aes(x = x, y = 1.35, label = label), size = 2.75, lineheight = 0.88) +
  geom_segment(data = pipeline_arrows,
               aes(x = x + 0.72, xend = next_x - 0.72, y = 1.35, yend = 1.35),
               arrow = arrow(length = unit(0.15, "cm")), linewidth = 0.45) +
  labs(title = "b  Data workflow") +
  coord_cartesian(xlim = c(-0.2, 13.4), ylim = c(0.4, 3.35), expand = FALSE) +
  theme_void(base_size = 9) +
  theme(plot.title = element_text(face = "bold", hjust = 0, size = 11))

layer_boxes <- tibble::tribble(
  ~x, ~y, ~label, ~fill,
  1.2, 4.5, "Species layer\nrelative abundance,\nrichness, dominance", "#EAF2F8",
  1.2, 2.7, "Pathway contribution layer\nHUMAnN stratified\nPathway|Species matrix", "#F8F9FA",
  1.2, 0.9, "Carrier niche /\nstreamlining layer\nBA carrier proxy,\nbutyrate axis", "#FFF4E6"
)

fig1c <- ggplot() +
  geom_rect(data = layer_boxes, aes(xmin = x - 1.0, xmax = x + 1.0, ymin = y - 0.55, ymax = y + 0.55, fill = fill),
            color = "#2F3542", linewidth = 0.45) +
  geom_text(data = layer_boxes, aes(x = x, y = y, label = label), size = 2.8, lineheight = 0.87, fontface = "bold") +
  geom_segment(aes(x = 1.2, xend = 1.2, y = 3.9, yend = 3.25),
               arrow = arrow(length = unit(0.16, "cm")), linewidth = 0.5) +
  geom_segment(aes(x = 1.2, xend = 1.2, y = 2.1, yend = 1.45),
               arrow = arrow(length = unit(0.16, "cm")), linewidth = 0.5) +
  geom_rect(aes(xmin = 2.8, xmax = 5.4, ymin = 1.25, ymax = 4.25), fill = "#FFFFFF", color = "#D3D7DC") +
  geom_text(aes(x = 4.1, y = 3.85, label = "Innovation focus"), fontface = "bold", size = 3.0) +
  geom_text(aes(x = 4.1, y = 2.8, label = "Which species carry\nwhich pathway functions?"),
            size = 2.9, lineheight = 0.9) +
  geom_text(aes(x = 4.1, y = 1.85, label = "Function is interpreted\nthrough carrier ecology,\nnot only abundance."),
            size = 2.75, lineheight = 0.9, color = "#555555") +
  labs(title = "c  Analysis framework") +
  coord_cartesian(xlim = c(0.0, 5.7), ylim = c(0.2, 5.2), expand = FALSE) +
  scale_fill_identity() +
  theme_void(base_size = 9) +
  theme(plot.title = element_text(face = "bold", hjust = 0, size = 11))

fig1 <- arrangeGrob(fig1a, fig1b, fig1c, ncol = 1, heights = c(1.25, 0.85, 1.0),
                    top = textGrob("Figure 1. Study design and ecological hypothesis", gp = gpar(fontface = "bold", fontsize = 14), x = 0, hjust = 0))
save_plot(fig1, "Figure1_study_design_hypothesis_framework", 12.0, 10.5)

# -------------------------------------------------------------------------
# Figure 2: species simplification
# -------------------------------------------------------------------------

metaphlan <- read_tsv(paths$metaphlan, show_col_types = FALSE)
sample_cols <- setdiff(names(metaphlan), c("clade_name", "NCBI_tax_id"))

species_long <- metaphlan %>%
  mutate(species = sub(".*\\|", "", clade_name)) %>%
  select(species, all_of(sample_cols)) %>%
  pivot_longer(all_of(sample_cols), names_to = "sample_column", values_to = "abundance") %>%
  mutate(sample_id = sub("_profile$", "", sample_column), abundance = as.numeric(abundance)) %>%
  inner_join(metadata, by = "sample_id")

rank_data <- species_long %>%
  group_by(group, species) %>%
  summarise(mean_abundance = mean(abundance, na.rm = TRUE), .groups = "drop") %>%
  group_by(group) %>%
  arrange(desc(mean_abundance), .by_group = TRUE) %>%
  mutate(rank = row_number()) %>%
  ungroup() %>%
  filter(rank <= 120, mean_abundance > 0)

write_tsv(rank_data, file.path(outdir, "Figure2a_rank_abundance_input.tsv"))

fig2a <- ggplot(rank_data, aes(x = rank, y = mean_abundance, color = group)) +
  geom_line(linewidth = 0.85) +
  geom_point(size = 1.1, alpha = 0.85) +
  scale_color_manual(values = group_cols, name = NULL) +
  scale_y_log10(labels = label_number(accuracy = 0.01)) +
  labs(title = "a  Rank-abundance landscape", x = "Species rank", y = "Mean relative abundance (%)") +
  theme_story(9) +
  theme(legend.position = c(0.76, 0.80), legend.background = element_rect(fill = "white", color = "#DDDDDD"))

rich <- sample_scores %>% select(sample_id, group, SpeciesRichness)
rich_sum <- rich %>%
  group_by(group) %>%
  summarise(mean = mean(SpeciesRichness), se = sd(SpeciesRichness) / sqrt(n()), n = n(), .groups = "drop") %>%
  mutate(ci_low = mean - qt(0.975, n - 1) * se, ci_high = mean + qt(0.975, n - 1) * se)
rich_models <- read_tsv(paths$species_models, show_col_types = FALSE) %>%
  filter(metric == "SpeciesRichness", model %in% c("main__Score~Group", "adjusted__Score~Group+log1p_GeneFamily_UNMAPPED_CPM")) %>%
  mutate(model_label = ifelse(grepl("^main", model), "Main", "UNMAPPED adjusted"))

fig2b_left <- ggplot(rich, aes(x = group, y = SpeciesRichness, color = group)) +
  geom_point(position = position_jitter(width = 0.12, height = 0), alpha = 0.55, size = 1.4) +
  geom_pointrange(data = rich_sum, aes(x = group, y = mean, ymin = ci_low, ymax = ci_high),
                  inherit.aes = FALSE, linewidth = 0.65, size = 0.65, color = "#111111") +
  scale_color_manual(values = group_cols) +
  labs(title = "b  Species richness", x = NULL, y = "Species richness") +
  theme_story(9) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 25, hjust = 1))

fig2b_right <- ggplot(rich_models, aes(x = estimate, y = model_label)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#888888") +
  geom_segment(aes(x = ci_low, xend = ci_high, yend = model_label), linewidth = 0.55) +
  geom_point(size = 2.5, color = "#D55E00") +
  geom_text(aes(label = paste0("p=", fmt_p(p))), nudge_y = 0.18, size = 2.6) +
  labs(title = "Effect size", x = "Beta: Centenarian vs Elderly", y = NULL) +
  theme_story(8) +
  theme(panel.grid.major.y = element_blank())

fig2b <- arrangeGrob(fig2b_left, fig2b_right, ncol = 2, widths = c(1.25, 1.0))

top_species <- read_tsv(paths$top_species, show_col_types = FALSE) %>%
  filter(rank <= 20) %>%
  pull(species) %>%
  unique()
top_species_heat <- species_long %>%
  filter(species %in% top_species) %>%
  group_by(group, species) %>%
  summarise(mean_abundance = mean(abundance), detection = mean(abundance > 0), .groups = "drop")
species_order <- top_species_heat %>%
  group_by(species) %>%
  summarise(max_mean = max(mean_abundance), .groups = "drop") %>%
  arrange(max_mean) %>%
  pull(species)
top_species_heat <- top_species_heat %>%
  mutate(species_label = factor(compact_species(species), levels = compact_species(species_order)))
write_tsv(top_species_heat, file.path(outdir, "Figure2c_top_species_bubble_heatmap_input.tsv"))

fig2c <- ggplot(top_species_heat, aes(x = group, y = species_label)) +
  geom_point(aes(size = detection, fill = mean_abundance), shape = 21, color = "#1F2933", alpha = 0.95) +
  scale_fill_gradientn(colors = brewer.pal(9, "YlOrRd"), name = "Mean abundance (%)") +
  scale_size(range = c(2.4, 8.8), name = "Detection") +
  labs(title = "c  Top species composition", x = NULL, y = NULL) +
  theme_story(8) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), panel.grid = element_blank(), legend.position = "bottom")

z_metrics <- c("SpeciesRichness", "EffectiveSpeciesNumber", "Dominance", "Top5SpeciesFraction")
z_labels <- c(
  SpeciesRichness = "Richness",
  EffectiveSpeciesNumber = "Effective species",
  Dominance = "Dominance",
  Top5SpeciesFraction = "Top 5 fraction"
)
z_data <- sample_scores %>%
  select(group, all_of(z_metrics)) %>%
  mutate(across(all_of(z_metrics), ~ as.numeric(scale(.x)))) %>%
  pivot_longer(all_of(z_metrics), names_to = "metric", values_to = "z") %>%
  group_by(group, metric) %>%
  summarise(mean_z = mean(z), .groups = "drop") %>%
  mutate(metric_label = factor(z_labels[metric], levels = z_labels[z_metrics]))

fig2d <- ggplot(z_data, aes(x = group, y = metric_label, fill = mean_z)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%+.2f", mean_z)), size = 3) +
  scale_fill_gradient2(low = "#2B6CB0", mid = "white", high = "#C2410C", midpoint = 0, name = "Mean z-score") +
  labs(title = "d  Species contraction glyph", x = NULL, y = NULL) +
  theme_story(8) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), panel.grid = element_blank(), legend.position = "bottom")

fig2 <- arrangeGrob(
  arrangeGrob(fig2a, fig2b, ncol = 2, widths = c(1.1, 1.35)),
  arrangeGrob(fig2c, fig2d, ncol = 2, widths = c(1.55, 1.0)),
  ncol = 1,
  heights = c(1.0, 1.15),
  top = textGrob("Figure 2. Species-level simplification", gp = gpar(fontface = "bold", fontsize = 14), x = 0, hjust = 0)
)
save_plot(fig2, "Figure2_species_simplification_ecology", 13.2, 10.2)

# -------------------------------------------------------------------------
# Figure 3: pathway contribution architecture streamlining
# -------------------------------------------------------------------------

cartoon_edges <- bind_rows(
  tibble(group = "Elderly", species = paste0("S", 1:9), y = seq(0.9, 4.1, length.out = 9), share = c(0.14, 0.13, 0.12, 0.12, 0.11, 0.10, 0.10, 0.09, 0.09)),
  tibble(group = "Centenarian", species = paste0("S", 1:5), y = seq(1.2, 3.8, length.out = 5), share = c(0.52, 0.24, 0.13, 0.07, 0.04))
) %>%
  mutate(group = factor(group, levels = c("Elderly", "Centenarian")))
cartoon_pathway_node <- tibble(
  group = factor(c("Elderly", "Centenarian"), levels = c("Elderly", "Centenarian")),
  x = 3.0,
  y = 2.5,
  label = "Pathway\nP"
)

fig3a <- ggplot(cartoon_edges) +
  geom_curve(aes(x = 1.0, y = y, xend = 3.0, yend = 2.5, linewidth = share, color = group),
             curvature = 0.18, alpha = 0.72, show.legend = FALSE) +
  geom_point(aes(x = 1.0, y = y, size = share, fill = group), shape = 21, color = "#222222", show.legend = FALSE) +
  geom_point(data = cartoon_pathway_node, aes(x = x, y = y), inherit.aes = FALSE,
             size = 13, shape = 21, fill = "#F8F9FA", color = "#222222") +
  geom_text(aes(x = 1.0, y = y, label = species), size = 2.8) +
  geom_text(data = cartoon_pathway_node, aes(x = x, y = y, label = label), inherit.aes = FALSE,
            size = 3.0, fontface = "bold") +
  scale_color_manual(values = group_cols) +
  scale_fill_manual(values = group_cols) +
  scale_linewidth(range = c(0.4, 3.6)) +
  scale_size(range = c(3.0, 9.5)) +
  facet_wrap(~group) +
  coord_cartesian(xlim = c(0.55, 3.45), ylim = c(0.4, 4.6), expand = FALSE) +
  labs(title = "a  Contributor architecture cartoon") +
  theme_void(base_size = 9) +
  theme(plot.title = element_text(face = "bold", hjust = 0, size = 11), strip.text = element_text(face = "bold"))

path_models <- read_tsv(paths$contrib_path_models, show_col_types = FALSE)
candidate_paths <- path_models %>%
  filter(attr_threshold == 0.5, model == "main__Score~Group", metric %in% c("ContributorRichness", "FRI", "TopContributorFraction")) %>%
  mutate(oriented = case_when(
    metric %in% c("ContributorRichness", "FRI") ~ -estimate,
    metric == "TopContributorFraction" ~ estimate,
    TRUE ~ estimate
  )) %>%
  group_by(pathway) %>%
  summarise(score = sum(oriented, na.rm = TRUE), n_match = sum(oriented > 0), .groups = "drop") %>%
  arrange(desc(n_match), desc(score))
example_pathway <- candidate_paths$pathway[[1]]

edges <- read_tsv(paths$contrib_edges, show_col_types = FALSE) %>%
  inner_join(metadata, by = "sample_id") %>%
  filter(pathway == example_pathway)

flow_data <- edges %>%
  group_by(group, contributor) %>%
  summarise(cpm = sum(stratified_cpm, na.rm = TRUE), .groups = "drop") %>%
  group_by(group) %>%
  mutate(share = cpm / sum(cpm), rank = rank(-share, ties.method = "first")) %>%
  filter(rank <= 8) %>%
  arrange(group, desc(share)) %>%
  group_by(group) %>%
  mutate(y = seq(0.8, 4.2, length.out = n()), contributor_label = short_contributor(contributor)) %>%
  ungroup()
flow_pathway_node <- tibble(
  group = factor(c("Elderly", "Centenarian"), levels = c("Elderly", "Centenarian")),
  x = 3.1,
  y = 2.5,
  label = "Pathway\nP"
)
write_tsv(flow_data, file.path(outdir, "Figure3b_example_pathway_flow_input.tsv"))

fig3b <- ggplot(flow_data) +
  geom_curve(aes(x = 1, y = y, xend = 3.1, yend = 2.5, linewidth = share, color = group),
             curvature = 0.18, alpha = 0.78, show.legend = FALSE) +
  geom_point(aes(x = 1, y = y, size = share, fill = group), shape = 21, color = "#222222", show.legend = FALSE) +
  geom_text(aes(x = 0.74, y = y, label = contributor_label), hjust = 1, size = 2.05) +
  geom_point(data = flow_pathway_node, aes(x = x, y = y), inherit.aes = FALSE,
             size = 12, shape = 21, fill = "white", color = "#222222") +
  geom_text(data = flow_pathway_node, aes(x = x, y = y, label = label), inherit.aes = FALSE,
            size = 2.4, fontface = "bold", lineheight = 0.85) +
  scale_color_manual(values = group_cols) +
  scale_fill_manual(values = group_cols) +
  scale_linewidth(range = c(0.4, 4.2)) +
  scale_size(range = c(2.5, 9.0)) +
  facet_wrap(~group) +
  coord_cartesian(xlim = c(-1.35, 3.65), ylim = c(0.35, 4.65), expand = FALSE) +
  labs(title = "b  Example Pathway|Species flows", subtitle = short_pathway(example_pathway, 48)) +
  theme_void(base_size = 8) +
  theme(plot.title = element_text(face = "bold", hjust = 0, size = 11),
        plot.subtitle = element_text(size = 8, color = "#555555"),
        strip.text = element_text(face = "bold"))

heat_metric_order <- c("ContributorRichness", "FRI", "TopContributorFraction", "AttributedFraction")
effect_heat <- path_models %>%
  filter(attr_threshold == 0.5, model == "main__Score~Group", metric %in% heat_metric_order) %>%
  mutate(
    oriented_logq = case_when(
      metric %in% c("ContributorRichness", "FRI") ~ -sign(estimate) * pmin(-log10(q), 5),
      TRUE ~ sign(estimate) * pmin(-log10(q), 5)
    )
  )
selected_pathways <- effect_heat %>%
  group_by(pathway) %>%
  summarise(streamlining_signal = sum(oriented_logq, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(streamlining_signal)) %>%
  slice_head(n = 26) %>%
  pull(pathway)
effect_heat <- effect_heat %>%
  filter(pathway %in% selected_pathways) %>%
  mutate(
    pathway_label = factor(short_pathway(pathway, 42), levels = rev(short_pathway(selected_pathways, 42))),
    metric = factor(metric, levels = heat_metric_order)
  )
write_tsv(effect_heat, file.path(outdir, "Figure3c_pathway_effect_heatmap_input.tsv"))

fig3c <- ggplot(effect_heat, aes(x = metric, y = pathway_label, fill = oriented_logq)) +
  geom_tile(color = "white", linewidth = 0.45) +
  scale_fill_gradient2(low = "#2B6CB0", mid = "#F7F7F7", high = "#C2410C", midpoint = 0,
                       name = "Direction-weighted\n-log10(q)") +
  labs(title = "c  Pathway-level streamlining signal", x = NULL, y = NULL) +
  theme_story(7.5) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), panel.grid = element_blank(), legend.position = "bottom")

threshold_data <- read_tsv(paths$contrib_threshold, show_col_types = FALSE) %>%
  filter(model == "main__Score~Group", metric %in% c("MeanContributorRichness", "MeanFRI", "MeanTopContributorFraction", "FunctionalStreamliningScore")) %>%
  mutate(metric = factor(metric, levels = c("MeanContributorRichness", "MeanFRI", "MeanTopContributorFraction", "FunctionalStreamliningScore")),
         attr_threshold = factor(attr_threshold, levels = c(0, 0.5, 0.7)))
write_tsv(threshold_data, file.path(outdir, "Figure3d_attributed_fraction_sensitivity_input.tsv"))

fig3d <- ggplot(threshold_data, aes(x = attr_threshold, y = estimate, group = metric, color = metric)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#888888") +
  geom_line(linewidth = 0.65) +
  geom_point(size = 2.0) +
  facet_wrap(~metric, scales = "free_y", ncol = 2) +
  labs(title = "d  AttributedFraction sensitivity", x = "AttributedFraction threshold", y = "Beta") +
  theme_story(8) +
  theme(legend.position = "none")

fig3 <- arrangeGrob(
  arrangeGrob(fig3a, fig3b, ncol = 2, widths = c(1, 1)),
  arrangeGrob(fig3c, fig3d, ncol = 2, widths = c(1.25, 1.0)),
  ncol = 1,
  heights = c(0.82, 1.25),
  top = textGrob("Figure 3. Functional streamlining of pathway contribution architecture", gp = gpar(fontface = "bold", fontsize = 14), x = 0, hjust = 0)
)
save_plot(fig3, "Figure3_contribution_architecture_streamlining", 13.6, 11.0)

# -------------------------------------------------------------------------
# Figure 4: bile-acid-associated candidate carrier ecology proxy
# -------------------------------------------------------------------------

ba_breakdown <- read_tsv(paths$ba_breakdown, show_col_types = FALSE)
ba_models <- read_tsv(paths$candidate_models, show_col_types = FALSE)
ba_gf_summary <- read_tsv(paths$ba_gf_summary, show_col_types = FALSE)

core_ba <- c(
  "s__Alistipes_finegoldii",
  "s__Alistipes_putredinis",
  "s__Clostridium_scindens",
  "s__Eggerthella_lenta",
  "s__Parabacteroides_distasonis",
  "s__Parabacteroides_merdae"
)

ba_node <- ba_breakdown %>%
  filter(taxon %in% core_ba) %>%
  select(taxon, group, mean_abundance, detected_fraction) %>%
  pivot_wider(names_from = group, values_from = c(mean_abundance, detected_fraction)) %>%
  left_join(
    ba_models %>% filter(taxon %in% core_ba, metric == "abundance", model == "main__Score~Group") %>%
      select(taxon, estimate, q),
    by = "taxon"
  ) %>%
  mutate(
    label = short_species(taxon),
    detection_diff = detected_fraction_Centenarian - detected_fraction_Elderly,
    x = c(2.2, 1.2, 1.0, 2.7, 3.7, 4.0),
    y = c(3.8, 2.6, 1.2, 1.1, 2.5, 3.7)
  )
write_tsv(ba_node, file.path(outdir, "Figure4a_ba_niche_nodes_input.tsv"))

fig4a <- ggplot(ba_node) +
  geom_segment(aes(x = 2.55, y = 2.45, xend = x, yend = y), color = "#A0A0A0", linewidth = 0.45) +
  annotate("point", x = 2.55, y = 2.45, size = 18, shape = 21, fill = "#FFF4E6", color = "#2F3542") +
  annotate("text", x = 2.55, y = 2.45, label = "BA carrier\nniche", fontface = "bold", size = 3.1, lineheight = 0.9) +
  geom_point(aes(x = x, y = y, size = mean_abundance_Centenarian, fill = estimate, stroke = pmax(detection_diff, 0.02) * 5),
             shape = 21, color = "#2F3542", alpha = 0.95) +
  geom_text(aes(x = x, y = y - 0.42, label = label), size = 2.4, lineheight = 0.85) +
  scale_size(range = c(5, 16), name = "Centenarian\nmean abundance") +
  scale_fill_gradient2(low = "#2B6CB0", mid = "white", high = "#C2410C", midpoint = 0, name = "Abundance\nbeta") +
  coord_cartesian(xlim = c(0.35, 4.85), ylim = c(0.35, 4.45), expand = FALSE) +
  labs(title = "a  BA carrier niche map") +
  theme_void(base_size = 8) +
  theme(plot.title = element_text(face = "bold", hjust = 0, size = 11), legend.position = "right")

ba_gf_wide <- ba_gf_summary %>%
  filter(matched_taxon %in% core_ba) %>%
  select(taxon = matched_taxon, group, mean_cpm_sum, mean_detected_count) %>%
  pivot_wider(names_from = group, values_from = c(mean_cpm_sum, mean_detected_count))
ba_bubble <- ba_node %>%
  left_join(ba_gf_wide, by = "taxon") %>%
  transmute(
    taxon,
    species_label = short_species(taxon),
    `Mean abundance` = mean_abundance_Centenarian - mean_abundance_Elderly,
    `Detection frequency` = detection_diff,
    `Gene-family CPM proxy` = mean_cpm_sum_Centenarian - mean_cpm_sum_Elderly,
    `Detected gene-family count` = mean_detected_count_Centenarian - mean_detected_count_Elderly
  ) %>%
  pivot_longer(-c(taxon, species_label), names_to = "feature", values_to = "effect") %>%
  group_by(feature) %>%
  mutate(effect_scaled = effect / max(abs(effect), na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(
    species_label = factor(species_label, levels = rev(short_species(core_ba))),
    feature = factor(feature, levels = c("Mean abundance", "Detection frequency", "Gene-family CPM proxy", "Detected gene-family count"))
  )
write_tsv(ba_bubble, file.path(outdir, "Figure4b_carrier_taxa_bubble_heatmap_input.tsv"))

fig4b <- ggplot(ba_bubble, aes(x = feature, y = species_label)) +
  geom_point(aes(fill = effect_scaled, size = abs(effect_scaled)), shape = 21, color = "#222222") +
  scale_fill_gradient2(low = "#2B6CB0", mid = "white", high = "#C2410C", midpoint = 0, name = "Scaled effect") +
  scale_size(range = c(2.5, 8.5), guide = "none") +
  labs(title = "b  Carrier taxa proxy matrix", x = NULL, y = NULL) +
  theme_story(8) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), panel.grid = element_blank(), legend.position = "bottom")

treemap_raw <- ba_gf_summary %>%
  filter(group == "Centenarian") %>%
  arrange(desc(mean_cpm_sum))
treemap_data <- bind_rows(
  treemap_raw %>% slice_head(n = 6),
  treemap_raw %>%
    slice(-(1:6)) %>%
    summarise(
      matched_taxon = "Other carrier taxa",
      group = "Centenarian",
      n = NA_real_,
      mean_cpm_sum = sum(mean_cpm_sum, na.rm = TRUE),
      median_cpm_sum = NA_real_,
      mean_detected_count = NA_real_,
      median_detected_count = NA_real_,
      detection_fraction = NA_real_
    )
) %>%
  mutate(
    frac = mean_cpm_sum / sum(mean_cpm_sum),
    xmin = lag(cumsum(frac), default = 0),
    xmax = cumsum(frac),
    label = case_when(
      matched_taxon == "Other carrier taxa" ~ paste0("Other carrier\ntaxa\n", percent(frac, accuracy = 0.1)),
      frac >= 0.08 ~ paste0(abbr_species(matched_taxon), "\n", percent(frac, accuracy = 0.1)),
      TRUE ~ percent(frac, accuracy = 0.1)
    )
  )
write_tsv(treemap_data, file.path(outdir, "Figure4c_ba_gf_treemap_input.tsv"))

fig4c <- ggplot(treemap_data) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = 1, fill = mean_cpm_sum),
            color = "white", linewidth = 0.8) +
  geom_text(aes(x = (xmin + xmax) / 2, y = 0.5, label = label), size = 2.55, lineheight = 0.85) +
  scale_fill_gradientn(colors = brewer.pal(9, "Oranges"), name = "Centenarian\nmean CPM") +
  labs(title = "c  Carrier gene-family CPM contribution mosaic", x = NULL, y = NULL) +
  theme_void(base_size = 8) +
  theme(plot.title = element_text(face = "bold", hjust = 0, size = 11), legend.position = "bottom")

mechanism_boxes <- tibble::tribble(
  ~x, ~label, ~fill,
  1, "Centenarian-associated\nBA carrier taxa", "#FFF4E6",
  3, "taxon-stratified\ngene-family signal", "#F8F9FA",
  5, "possible link to\nsecondary bile acid ecology", "#EAF2F8"
)
fig4d <- ggplot(mechanism_boxes) +
  geom_rect(aes(xmin = x - 0.75, xmax = x + 0.75, ymin = 1.4, ymax = 2.5, fill = fill),
            color = "#2F3542", linewidth = 0.45) +
  geom_text(aes(x = x, y = 1.95, label = label), size = 2.9, fontface = "bold", lineheight = 0.88) +
  annotate("segment", x = 1.78, xend = 2.22, y = 1.95, yend = 1.95, arrow = arrow(length = unit(0.15, "cm"))) +
  annotate("segment", x = 3.78, xend = 4.22, y = 1.95, yend = 1.95, arrow = arrow(length = unit(0.15, "cm"))) +
  annotate("rect", xmin = 0.55, xmax = 5.45, ymin = 0.25, ymax = 1.0, fill = "#F2F3F5", color = "#6B7280") +
  annotate("text", x = 3.0, y = 0.62, label = "Proxy only: no direct metabolite or targeted enzyme homolog evidence",
           size = 2.9, fontface = "bold", color = "#444444") +
  coord_cartesian(xlim = c(0, 6), ylim = c(0.1, 2.8), expand = FALSE) +
  scale_fill_identity() +
  labs(title = "d  Mechanistic anchor with interpretation boundary") +
  theme_void(base_size = 8) +
  theme(plot.title = element_text(face = "bold", hjust = 0, size = 11))

fig4 <- arrangeGrob(
  arrangeGrob(fig4a, fig4b, ncol = 2, widths = c(1.05, 1.05)),
  arrangeGrob(fig4c, fig4d, ncol = 2, widths = c(1.0, 1.1)),
  ncol = 1,
  top = textGrob("Figure 4. Selective enrichment of bile-acid-associated candidate carrier ecology", gp = gpar(fontface = "bold", fontsize = 14), x = 0, hjust = 0)
)
save_plot(fig4, "Figure4_bile_acid_carrier_ecology_proxy", 13.0, 9.8)

# -------------------------------------------------------------------------
# Figure 5: BA carrier vs butyrate axis
# -------------------------------------------------------------------------

fig5a <- ggplot(sample_scores, aes(x = ButyrateDepletionBalance, y = BA_Carrier_Balance, color = group)) +
  geom_vline(xintercept = median(sample_scores$ButyrateDepletionBalance, na.rm = TRUE), linetype = "dashed", color = "#999999") +
  geom_hline(yintercept = median(sample_scores$BA_Carrier_Balance, na.rm = TRUE), linetype = "dashed", color = "#999999") +
  geom_point(alpha = 0.68, size = 1.9) +
  stat_ellipse(aes(fill = group), geom = "polygon", alpha = 0.12, color = NA) +
  scale_color_manual(values = group_cols, name = NULL) +
  scale_fill_manual(values = group_cols, name = NULL) +
  labs(title = "a  BA carrier vs butyrate-producer balance", x = "Butyrate-producer-associated balance", y = "BA carrier balance") +
  theme_story(9) +
  theme(legend.position = "bottom")

butyrate_breakdown <- read_tsv(paths$butyrate_breakdown, show_col_types = FALSE)
taxa_for_tile <- c(core_ba, "s__Faecalibacterium_prausnitzii", "s__Eubacterium_rectale", "s__Roseburia_intestinalis")
taxa_type <- tibble(
  taxon = taxa_for_tile,
  axis = c(rep("BA carrier", length(core_ba)), rep("Butyrate producer", 3))
)
all_breakdown <- bind_rows(ba_breakdown, butyrate_breakdown) %>%
  filter(taxon %in% taxa_for_tile) %>%
  select(taxon, group, mean_abundance, detected_fraction) %>%
  pivot_wider(names_from = group, values_from = c(mean_abundance, detected_fraction))
taxa_effect <- ba_models %>%
  filter(taxon %in% taxa_for_tile, metric == "abundance", model == "main__Score~Group") %>%
  select(taxon, estimate, q) %>%
  right_join(taxa_type, by = "taxon") %>%
  left_join(all_breakdown, by = "taxon") %>%
  mutate(
    detection_effect = detected_fraction_Centenarian - detected_fraction_Elderly,
    abundance_effect = mean_abundance_Centenarian - mean_abundance_Elderly,
    q_signal = -log10(q)
  )
taxa_tile <- taxa_effect %>%
  transmute(taxon, axis, `Abundance effect` = abundance_effect, `Detection effect` = detection_effect, `-log10(q)` = q_signal) %>%
  pivot_longer(-c(taxon, axis), names_to = "feature", values_to = "value") %>%
  group_by(feature) %>%
  mutate(value_scaled = value / max(abs(value), na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(
    species_label = factor(abbr_species(taxon), levels = rev(abbr_species(taxa_for_tile))),
    feature = factor(feature, levels = c("Abundance effect", "Detection effect", "-log10(q)"))
  )
write_tsv(taxa_tile, file.path(outdir, "Figure5b_taxa_contrast_tile_input.tsv"))

fig5b <- ggplot(taxa_tile, aes(x = feature, y = species_label, fill = value_scaled)) +
  geom_tile(color = "white", linewidth = 0.55) +
  geom_text(aes(label = sprintf("%.2f", value)), size = 2.4) +
  scale_fill_gradient2(low = "#2B6CB0", mid = "white", high = "#C2410C", midpoint = 0, name = "Scaled value") +
  facet_grid(axis ~ ., scales = "free_y", space = "free_y") +
  labs(title = "b  Taxa-level contrast tile", x = NULL, y = NULL) +
  theme_story(8) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), panel.grid = element_blank(), legend.position = "bottom")

balance_models <- read_tsv(paths$ba_models, show_col_types = FALSE) %>%
  filter(metric %in% c("BA_Carrier_Balance", "ButyrateDepletionBalance", "BA_to_Butyrate_Balance"),
         model %in% c("main__Score~Group", "adjusted__Score~Group+log1p_GeneFamily_UNMAPPED_CPM")) %>%
  mutate(
    metric_label = recode(metric,
                          BA_Carrier_Balance = "BA carrier balance",
                          ButyrateDepletionBalance = "Butyrate-producer balance",
                          BA_to_Butyrate_Balance = "BA-to-butyrate balance"),
    model_label = ifelse(grepl("^main", model), "Main", "UNMAPPED adjusted"),
    metric_label = factor(metric_label, levels = c("BA carrier balance", "Butyrate-producer balance", "BA-to-butyrate balance")),
    y_base = as.numeric(metric_label),
    y_pos = y_base + ifelse(model_label == "Main", -0.10, 0.10)
  )
write_tsv(balance_models, file.path(outdir, "Figure5c_balance_forest_input.tsv"))

fig5c <- ggplot(balance_models, aes(x = estimate, y = y_pos, color = model_label, shape = model_label)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#777777") +
  geom_segment(aes(x = ci_low, xend = ci_high, yend = y_pos), linewidth = 0.55) +
  geom_point(size = 2.3) +
  scale_color_manual(values = c(Main = "#111111", `UNMAPPED adjusted` = "#D55E00"), name = NULL) +
  scale_shape_manual(values = c(Main = 16, `UNMAPPED adjusted` = 17), name = NULL) +
  scale_y_continuous(breaks = seq_along(levels(balance_models$metric_label)), labels = levels(balance_models$metric_label)) +
  labs(title = "c  Balance decomposition", x = "Beta: Centenarian vs Elderly", y = NULL) +
  theme_story(8) +
  theme(legend.position = "bottom", panel.grid.major.y = element_blank())

fig5 <- arrangeGrob(
  fig5a,
  arrangeGrob(fig5b, fig5c, ncol = 2, widths = c(1.2, 1.0)),
  ncol = 1,
  heights = c(1.0, 1.25),
  top = textGrob("Figure 5. BA carrier ecology and butyrate-producer axis shift", gp = gpar(fontface = "bold", fontsize = 14), x = 0, hjust = 0)
)
save_plot(fig5, "Figure5_ba_carrier_vs_butyrate_axis", 12.8, 10.2)

# -------------------------------------------------------------------------
# Figure 6: integrated ecological model
# -------------------------------------------------------------------------

hourglass <- data.frame(
  x = c(1.0, 3.0, 5.0, 5.0, 3.0, 1.0),
  y = c(4.2, 3.0, 4.0, 1.0, 2.2, 0.8)
)
fig6 <- ggplot() +
  geom_polygon(data = hourglass, aes(x = x, y = y), fill = "#F2F3F5", color = "#2F3542", linewidth = 0.6) +
  geom_rect(aes(xmin = 0.15, xmax = 1.75, ymin = 0.25, ymax = 4.75), fill = "#EAF2F8", color = "#2F3542", linewidth = 0.45) +
  geom_text(aes(x = 0.95, y = 4.35, label = "Elderly control"), fontface = "bold", size = 3.6) +
  geom_text(aes(x = 0.95, y = 3.4, label = "broad species pool\nhigher contributor richness / FRI\nstronger butyrate-producer axis"),
            size = 3.0, lineheight = 0.95) +
  geom_text(aes(x = 3.0, y = 2.55, label = "ageing-associated\nrestructuring"), fontface = "bold", size = 3.3, lineheight = 0.9) +
  geom_segment(aes(x = 1.85, xend = 2.45, y = 2.55, yend = 2.55), arrow = arrow(length = unit(0.16, "cm"))) +
  geom_segment(aes(x = 3.55, xend = 4.15, y = 2.55, yend = 2.55), arrow = arrow(length = unit(0.16, "cm"))) +
  geom_rect(aes(xmin = 4.25, xmax = 5.85, ymin = 0.25, ymax = 4.75), fill = "#FFF4E6", color = "#2F3542", linewidth = 0.45) +
  geom_text(aes(x = 5.05, y = 4.35, label = "Centenarian"), fontface = "bold", size = 3.6) +
  geom_text(aes(x = 5.05, y = 3.35, label = "species richness lower\npathway contribution streamlined\ntop contributor dominance higher\nBA carrier niche enriched\nbutyrate balance depleted"),
            size = 2.9, lineheight = 0.95) +
  geom_rect(aes(xmin = 4.42, xmax = 5.68, ymin = 0.55, ymax = 1.25), fill = "#FDEBD0", color = "#D55E00", linewidth = 0.55) +
  geom_text(aes(x = 5.05, y = 0.9, label = "selective niche\npreservation/enrichment"), fontface = "bold", size = 2.8, lineheight = 0.9, color = "#9A3412") +
  coord_cartesian(xlim = c(0, 6), ylim = c(0, 5), expand = FALSE) +
  labs(title = "Figure 6. Integrated ecological model") +
  theme_void(base_size = 9) +
  theme(plot.title = element_text(face = "bold", hjust = 0, size = 14, margin = margin(b = 8)))
save_plot(fig6, "Figure6_integrated_ecological_model", 11.0, 6.2)

writeLines(c(
  paste0("Generated: ", Sys.time()),
  paste0("Output directory: ", outdir),
  "Figures:",
  "Figure1_study_design_hypothesis_framework",
  "Figure2_species_simplification_ecology",
  "Figure3_contribution_architecture_streamlining",
  "Figure4_bile_acid_carrier_ecology_proxy",
  "Figure5_ba_carrier_vs_butyrate_axis",
  "Figure6_integrated_ecological_model"
), con = file.path(outdir, "run_info.txt"))

message("Wrote main story figures to: ", outdir)
