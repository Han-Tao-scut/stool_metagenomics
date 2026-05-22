#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
  library(vegan)
  library(pheatmap)
  library(grid)
})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[[1]] else getwd()
root <- normalizePath(root, mustWork = TRUE)

font_cache <- file.path(root, "tmp", "r_font_cache")
dir.create(font_cache, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(XDG_CACHE_HOME = font_cache)

joined_dir <- file.path(root, "results", "joined_tables")
analysis_dir <- file.path(root, "results", "down_analyse")
outdir <- file.path(root, "results", "figures", "exploratory_atlas")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

paths <- list(
  metadata = file.path(root, "protocol", "resource", "sample_metadata.tsv"),
  metaphlan = file.path(joined_dir, "merged_metaphlan_species.tsv"),
  path_unstrat = file.path(joined_dir, "all_samples_pathabundance_cpm_unstratified.tsv"),
  main_scores = file.path(analysis_dir, "06_integrated_summary", "main_sample_scores.tsv"),
  ba_scores = file.path(analysis_dir, "04_bile_acid_butyrate_taxa", "ba_butyrate_taxa_scores.tsv"),
  contrib_summary = file.path(analysis_dir, "03_contribution_architecture", "sample_contribution_architecture_summary_by_attr_threshold.tsv"),
  contrib_edges = file.path(analysis_dir, "03_contribution_architecture", "effective_species_pathway_edges.tsv")
)

stopifnot(file.exists(paths$metadata), file.exists(paths$metaphlan), file.exists(paths$path_unstrat))

group_cols <- c(Elderly = "#4C78A8", Centenarian = "#D55E00")
heat_cols <- colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(101)
abund_cols <- c("#4C78A8", "#F58518", "#54A24B", "#E45756", "#72B7B2", "#B279A2",
                "#FF9DA6", "#9D755D", "#BAB0AC", "#2F4B7C", "#A05195", "#FFA600",
                "#8CD17D", "#499894", "#E15759", "#79706E")

theme_atlas <- function(base_size = 10) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#E8E8E8", linewidth = 0.25),
      strip.background = element_rect(fill = "#F2F3F5", color = "#D2D6DC"),
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold", size = base_size + 3),
      plot.subtitle = element_text(color = "#555555"),
      legend.title = element_text(size = base_size - 1),
      legend.text = element_text(size = base_size - 1)
    )
}

save_plot <- function(plot, stem, width, height) {
  ggsave(file.path(outdir, paste0(stem, ".pdf")), plot, width = width, height = height, device = cairo_pdf, bg = "white")
  ggsave(file.path(outdir, paste0(stem, ".png")), plot, width = width, height = height, dpi = 320, bg = "white")
}

short_species <- function(x) {
  x <- sub(".*s__", "", x)
  x <- gsub("_", " ", x)
  parts <- strsplit(x, "\\s+")
  vapply(parts, function(p) {
    if (length(p) >= 2) paste0(substr(p[1], 1, 1), ". ", paste(p[-1], collapse = " ")) else p[1]
  }, character(1))
}

short_pathway <- function(x, n = 50) {
  y <- sub(":.*$", "", x)
  ifelse(nchar(y) > n, paste0(substr(y, 1, n - 1), "..."), y)
}

zscore_rows <- function(mat) {
  t(scale(t(mat)))
}

metadata <- read_tsv(paths$metadata, show_col_types = FALSE) %>%
  mutate(group = factor(group, levels = c("Elderly", "Centenarian")))

metaphlan <- read_tsv(paths$metaphlan, show_col_types = FALSE)
species_cols <- setdiff(names(metaphlan), c("clade_name", "NCBI_tax_id"))

species_long <- metaphlan %>%
  mutate(species = sub(".*\\|", "", clade_name)) %>%
  select(species, all_of(species_cols)) %>%
  pivot_longer(all_of(species_cols), names_to = "sample_column", values_to = "abundance") %>%
  mutate(
    sample_id = sub("_profile$", "", sample_column),
    abundance = as.numeric(abundance)
  ) %>%
  inner_join(metadata, by = "sample_id")

species_mat <- species_long %>%
  select(species, sample_id, abundance) %>%
  pivot_wider(names_from = sample_id, values_from = abundance, values_fill = 0) %>%
  as.data.frame()
rownames(species_mat) <- species_mat$species
species_mat$species <- NULL
species_mat <- as.matrix(species_mat[, metadata$sample_id, drop = FALSE])

# Figure 1: taxonomic composition and alpha diversity
top_taxa <- species_long %>%
  group_by(species) %>%
  summarise(mean_abundance = mean(abundance), .groups = "drop") %>%
  arrange(desc(mean_abundance)) %>%
  slice_head(n = 15) %>%
  pull(species)

composition <- species_long %>%
  mutate(species_group = ifelse(species %in% top_taxa, species, "Other species")) %>%
  group_by(sample_id, group, species_group) %>%
  summarise(abundance = sum(abundance), .groups = "drop") %>%
  mutate(species_group = factor(species_group, levels = c(top_taxa, "Other species")))

sample_order <- species_long %>%
  group_by(sample_id, group) %>%
  summarise(richness = sum(abundance > 0), top1 = max(abundance), .groups = "drop") %>%
  arrange(group, desc(top1), desc(richness)) %>%
  pull(sample_id)

composition <- composition %>%
  mutate(sample_id = factor(sample_id, levels = sample_order), species_label = short_species(as.character(species_group)))
levels(composition$species_label)[levels(composition$species_label) == "Other species"] <- "Other species"

fig1a <- ggplot(composition, aes(x = sample_id, y = abundance, fill = species_label)) +
  geom_col(width = 0.92, linewidth = 0) +
  facet_grid(~group, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = setNames(abund_cols[seq_along(unique(composition$species_label))], unique(composition$species_label))) +
  labs(title = "Species composition", subtitle = "Top 15 species plus remaining taxa", x = NULL, y = "Relative abundance (%)", fill = NULL) +
  theme_atlas(9) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom")
save_plot(fig1a, "01_species_composition_stacked_bar", 12, 6.5)

if (file.exists(paths$main_scores)) {
  alpha_metrics <- read_tsv(paths$main_scores, show_col_types = FALSE) %>%
    mutate(group = factor(group, levels = c("Elderly", "Centenarian"))) %>%
    select(sample_id, group, SpeciesRichness, ShannonDiversity, EffectiveSpeciesNumber, Dominance, Top5SpeciesFraction) %>%
    pivot_longer(-c(sample_id, group), names_to = "metric", values_to = "value") %>%
    mutate(metric = factor(metric, levels = c("SpeciesRichness", "ShannonDiversity", "EffectiveSpeciesNumber", "Dominance", "Top5SpeciesFraction")))

  fig1b <- ggplot(alpha_metrics, aes(group, value, fill = group, color = group)) +
    geom_violin(width = 0.82, alpha = 0.22, trim = FALSE, linewidth = 0, color = NA) +
    geom_boxplot(width = 0.28, outlier.shape = NA, alpha = 0.75, color = "#23272F") +
    geom_point(position = position_jitter(width = 0.12, height = 0), size = 1.15, alpha = 0.55, stroke = 0) +
    facet_wrap(~metric, scales = "free_y", nrow = 1) +
    scale_fill_manual(values = group_cols) +
    scale_color_manual(values = group_cols) +
    labs(title = "Alpha diversity and dominance", x = NULL, y = NULL) +
    theme_atlas(9) +
    theme(legend.position = "none", axis.text.x = element_text(angle = 25, hjust = 1))
  save_plot(fig1b, "02_species_alpha_diversity_violin", 12, 4.2)
}

# Figure 2: species heatmap and Bray-Curtis PCoA
top_heat_species <- species_long %>%
  group_by(species) %>%
  summarise(mean_abundance = mean(abundance), prevalence = mean(abundance > 0), .groups = "drop") %>%
  arrange(desc(mean_abundance)) %>%
  slice_head(n = 35) %>%
  pull(species)

species_group_mean <- species_long %>%
  filter(species %in% top_heat_species) %>%
  group_by(species, group) %>%
  summarise(mean_abundance = mean(abundance), .groups = "drop") %>%
  mutate(value = log10(mean_abundance + 0.01)) %>%
  pivot_wider(names_from = group, values_from = value) %>%
  as.data.frame()
rownames(species_group_mean) <- make.unique(short_species(species_group_mean$species))
species_group_mean$species <- NULL

pdf(file.path(outdir, "03_top_species_group_mean_heatmap.pdf"), width = 6.5, height = 9)
pheatmap(as.matrix(species_group_mean), color = heat_cols, border_color = NA,
         main = "Top species group mean abundance\nlog10(relative abundance + 0.01)",
         cluster_cols = FALSE, fontsize_row = 7, fontsize_col = 10)
dev.off()
png(file.path(outdir, "03_top_species_group_mean_heatmap.png"), width = 6.5, height = 9, units = "in", res = 320)
pheatmap(as.matrix(species_group_mean), color = heat_cols, border_color = NA,
         main = "Top species group mean abundance\nlog10(relative abundance + 0.01)",
         cluster_cols = FALSE, fontsize_row = 7, fontsize_col = 10)
dev.off()

bray <- vegdist(t(species_mat), method = "bray")
pcoa <- cmdscale(bray, eig = TRUE, k = 2)
variance <- round(100 * pcoa$eig[1:2] / sum(pcoa$eig[pcoa$eig > 0]), 1)
pcoa_df <- data.frame(sample_id = rownames(pcoa$points), PC1 = pcoa$points[, 1], PC2 = pcoa$points[, 2]) %>%
  inner_join(metadata, by = "sample_id")
set.seed(20260512)
perm <- adonis2(bray ~ group, data = metadata %>% filter(sample_id %in% rownames(as.matrix(bray))), permutations = 999)
perm_label <- paste0("PERMANOVA R2 = ", sprintf("%.3f", perm$R2[1]), ", p = ", sprintf("%.3f", perm$`Pr(>F)`[1]))

fig2b <- ggplot(pcoa_df, aes(PC1, PC2, color = group, fill = group)) +
  stat_ellipse(geom = "polygon", alpha = 0.12, linewidth = 0.6, type = "norm") +
  geom_point(size = 2.1, alpha = 0.82) +
  scale_color_manual(values = group_cols) +
  scale_fill_manual(values = group_cols) +
  labs(title = "Species-level Bray-Curtis PCoA", subtitle = perm_label,
       x = paste0("PCoA1 (", variance[1], "%)"), y = paste0("PCoA2 (", variance[2], "%)"), color = NULL, fill = NULL) +
  theme_atlas(10)
save_plot(fig2b, "04_species_bray_curtis_pcoa", 6.6, 5.4)

# Figure 3: pathway abundance atlas
pathway <- read_tsv(paths$path_unstrat, show_col_types = FALSE)
path_cols <- setdiff(names(pathway), "# Pathway")

pathway_long <- pathway %>%
  rename(pathway = `# Pathway`) %>%
  filter(!pathway %in% c("UNMAPPED", "UNINTEGRATED")) %>%
  pivot_longer(all_of(path_cols), names_to = "sample_column", values_to = "cpm") %>%
  mutate(sample_id = sub("_Abundance$", "", sample_column), cpm = as.numeric(cpm)) %>%
  inner_join(metadata, by = "sample_id")

top_pathways <- pathway_long %>%
  group_by(pathway) %>%
  summarise(mean_cpm = mean(cpm), sd_cpm = sd(cpm), prevalence = mean(cpm > 0), .groups = "drop") %>%
  filter(prevalence >= 0.10) %>%
  arrange(desc(sd_cpm), desc(mean_cpm)) %>%
  slice_head(n = 40) %>%
  pull(pathway)

path_mat <- pathway_long %>%
  filter(pathway %in% top_pathways) %>%
  select(pathway, sample_id, cpm) %>%
  pivot_wider(names_from = sample_id, values_from = cpm, values_fill = 0) %>%
  as.data.frame()
rownames(path_mat) <- make.unique(short_pathway(path_mat$pathway, 48))
path_mat$pathway <- NULL
path_mat <- log10(as.matrix(path_mat[, metadata$sample_id, drop = FALSE]) + 1)
path_z <- zscore_rows(path_mat)
path_z[is.na(path_z)] <- 0
ann_col <- data.frame(group = metadata$group)
rownames(ann_col) <- metadata$sample_id
ann_colors <- list(group = group_cols)

pdf(file.path(outdir, "05_variable_pathway_sample_heatmap.pdf"), width = 12, height = 9)
pheatmap(path_z, color = heat_cols, border_color = NA, show_colnames = FALSE,
         annotation_col = ann_col, annotation_colors = ann_colors,
         main = "Variable MetaCyc pathways across samples\nrow z-score of log10(CPM + 1)",
         fontsize_row = 7)
dev.off()
png(file.path(outdir, "05_variable_pathway_sample_heatmap.png"), width = 12, height = 9, units = "in", res = 320)
pheatmap(path_z, color = heat_cols, border_color = NA, show_colnames = FALSE,
         annotation_col = ann_col, annotation_colors = ann_colors,
         main = "Variable MetaCyc pathways across samples\nrow z-score of log10(CPM + 1)",
         fontsize_row = 7)
dev.off()

path_group <- pathway_long %>%
  group_by(pathway, group) %>%
  summarise(mean_cpm = mean(cpm), .groups = "drop") %>%
  group_by(pathway) %>%
  mutate(delta = mean_cpm[group == "Centenarian"][1] - mean_cpm[group == "Elderly"][1]) %>%
  ungroup() %>%
  filter(pathway %in% top_pathways) %>%
  mutate(pathway_label = factor(short_pathway(pathway, 44), levels = rev(short_pathway(top_pathways, 44))))

fig3b <- ggplot(path_group, aes(group, pathway_label, fill = log10(mean_cpm + 1))) +
  geom_tile(color = "white", linewidth = 0.35) +
  scale_fill_gradientn(colors = colorRampPalette(c("#F7FBFF", "#9ECAE1", "#3182BD", "#08306B"))(100), name = "log10 mean\nCPM + 1") +
  labs(title = "Group mean pathway abundance", x = NULL, y = NULL) +
  theme_atlas(9) +
  theme(panel.grid = element_blank(), axis.text.y = element_text(size = 6.6))
save_plot(fig3b, "06_pathway_group_mean_heatmap", 7.2, 9)

# Figure 4: functional streamlining and carrier axes
if (file.exists(paths$main_scores)) {
  metric_set <- c("MeanContributorRichness", "MeanFRI", "MeanTopContributorFraction",
                  "FunctionalStreamliningScore", "BA_Carrier_Balance",
                  "ButyrateDepletionBalance", "BA_to_Butyrate_Balance",
                  "log1p_BA_Carrier_TaxonStratifiedGeneFamilyCPMSum")
  metric_long <- read_tsv(paths$main_scores, show_col_types = FALSE) %>%
    mutate(group = factor(group, levels = c("Elderly", "Centenarian"))) %>%
    select(sample_id, group, any_of(metric_set)) %>%
    pivot_longer(-c(sample_id, group), names_to = "metric", values_to = "value") %>%
    mutate(metric = factor(metric, levels = metric_set))

  fig4a <- ggplot(metric_long, aes(group, value, fill = group, color = group)) +
    geom_violin(width = 0.82, alpha = 0.20, trim = FALSE, linewidth = 0, color = NA) +
    geom_boxplot(width = 0.28, outlier.shape = NA, alpha = 0.75, color = "#23272F") +
    geom_point(position = position_jitter(width = 0.12, height = 0), size = 1.1, alpha = 0.52, stroke = 0) +
    facet_wrap(~metric, scales = "free_y", ncol = 4) +
    scale_fill_manual(values = group_cols) +
    scale_color_manual(values = group_cols) +
    labs(title = "Functional streamlining and targeted carrier ecology", x = NULL, y = NULL) +
    theme_atlas(9) +
    theme(legend.position = "none", axis.text.x = element_text(angle = 25, hjust = 1))
  save_plot(fig4a, "07_streamlining_carrier_metrics_violin", 13, 7)

  score_df <- read_tsv(paths$main_scores, show_col_types = FALSE) %>%
    mutate(group = factor(group, levels = c("Elderly", "Centenarian")))
  fig4b <- ggplot(score_df, aes(SpeciesSimplificationIndex, BACarrierEcologyIndex, color = group)) +
    geom_hline(yintercept = 0, color = "#CCCCCC") +
    geom_vline(xintercept = 0, color = "#CCCCCC") +
    geom_point(size = 2.0, alpha = 0.78) +
    stat_ellipse(linewidth = 0.65, type = "norm") +
    scale_color_manual(values = group_cols) +
    labs(title = "Integrated ecological state space",
         subtitle = "Samples positioned by simplification and BA carrier ecology indices",
         x = "Species simplification index", y = "BA carrier ecology index", color = NULL) +
    theme_atlas(10)
  save_plot(fig4b, "08_integrated_species_simplification_vs_ba_carrier", 6.6, 5.4)
}

# Figure 5: Pathway|species contribution examples
if (file.exists(paths$contrib_edges)) {
  edges <- read_tsv(paths$contrib_edges, show_col_types = FALSE) %>%
    inner_join(metadata, by = "sample_id")
  top_edges <- edges %>%
    group_by(pathway, contributor) %>%
    summarise(mean_fraction = mean(relative_to_unstratified, na.rm = TRUE),
              mean_cpm = mean(stratified_cpm, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(mean_fraction), desc(mean_cpm)) %>%
    slice_head(n = 60)

  edge_group <- edges %>%
    semi_join(top_edges, by = c("pathway", "contributor")) %>%
    group_by(pathway, contributor, group) %>%
    summarise(mean_fraction = mean(relative_to_unstratified, na.rm = TRUE), .groups = "drop") %>%
    mutate(
      label = paste(short_pathway(pathway, 26), short_species(contributor), sep = " | "),
      label = factor(label, levels = rev(unique(paste(short_pathway(top_edges$pathway, 26), short_species(top_edges$contributor), sep = " | "))))
    )

  fig5 <- ggplot(edge_group, aes(group, label, fill = mean_fraction)) +
    geom_tile(color = "white", linewidth = 0.3) +
    scale_fill_gradientn(colors = colorRampPalette(c("#F7FBFF", "#6BAED6", "#08519C"))(100),
                         labels = percent_format(accuracy = 1), name = "Mean pathway\nfraction") +
    labs(title = "Dominant Pathway|Species contribution edges", x = NULL, y = NULL) +
    theme_atlas(8) +
    theme(panel.grid = element_blank(), axis.text.y = element_text(size = 5.6))
  save_plot(fig5, "09_pathway_species_contribution_edges_heatmap", 8, 11)
}

writeLines(c(
  paste0("Exploratory atlas generated: ", Sys.time()),
  paste0("Root: ", root),
  paste0("Output: ", outdir),
  "Figures:",
  "01 species composition stacked bar",
  "02 species alpha diversity violin",
  "03 top species group mean heatmap",
  "04 species Bray-Curtis PCoA",
  "05 variable pathway sample heatmap",
  "06 pathway group mean heatmap",
  "07 streamlining/carrier metric violin",
  "08 integrated ecological state space",
  "09 Pathway|Species contribution edge heatmap"
), con = file.path(outdir, "run_info.txt"))

message("Done. Figures written to: ", outdir)
