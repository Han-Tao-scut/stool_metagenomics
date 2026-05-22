#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(openxlsx)
})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[[1]] else getwd()
root <- normalizePath(root, mustWork = TRUE)

analysis_root <- file.path(root, "results", "down_analyse")
figure_root <- file.path(root, "results", "figures")
outdir <- file.path(root, "results", "supplementary_tables")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

rel <- function(...) file.path(...)
abs_path <- function(path) file.path(root, path)

read_tsv_checked <- function(path) {
  full <- abs_path(path)
  if (!file.exists(full)) {
    stop("Missing required supplementary table source: ", full, call. = FALSE)
  }
  read_tsv(full, show_col_types = FALSE, progress = FALSE)
}

sanitize_sheet <- function(x) {
  x <- gsub("[\\[\\]\\*\\?/\\\\:]", "_", x)
  substr(x, 1, 31)
}

write_readme <- function(wb, title, sheet_map) {
  addWorksheet(wb, "README")
  readme <- tibble(
    field = c("supplementary_table", "generated_from", "generated_on", "note"),
    value = c(
      title,
      root,
      as.character(Sys.Date()),
      "Each subsequent sheet contains one source-derived table. The source_file column records the workspace-relative source TSV when applicable."
    )
  )
  writeData(wb, "README", readme)
  addStyle(wb, "README", createStyle(textDecoration = "bold"), rows = 1, cols = 1:2, gridExpand = TRUE)
  setColWidths(wb, "README", cols = 1:2, widths = c(24, 110))

  start_row <- nrow(readme) + 4
  writeData(wb, "README", tibble(sheet = names(sheet_map), source_file = unname(sheet_map)), startRow = start_row)
  addStyle(wb, "README", createStyle(textDecoration = "bold"), rows = start_row, cols = 1:2, gridExpand = TRUE)
  freezePane(wb, "README", firstActiveRow = start_row + 1)
}

add_sheet <- function(wb, sheet, data, source_file = NA_character_) {
  sheet <- sanitize_sheet(sheet)
  if (!is.na(source_file)) {
    data <- data %>% mutate(source_file = source_file, .before = 1)
  }
  addWorksheet(wb, sheet)
  writeData(wb, sheet, data, withFilter = TRUE)
  addStyle(
    wb,
    sheet,
    createStyle(textDecoration = "bold", fgFill = "#EAECEF", border = "bottom"),
    rows = 1,
    cols = seq_len(ncol(data)),
    gridExpand = TRUE
  )
  freezePane(wb, sheet, firstActiveRow = 2)
  widths <- pmin(pmax(nchar(names(data)) + 2, 10), 34)
  setColWidths(wb, sheet, cols = seq_len(ncol(data)), widths = widths)
}

write_workbook <- function(filename, title, sheets) {
  wb <- createWorkbook(creator = "stool_metagenomics")
  sheet_map <- vapply(sheets, function(x) x$source %||% "generated", character(1))
  write_readme(wb, title, sheet_map)

  for (sheet in sheets) {
    data <- if (!is.null(sheet$data)) sheet$data else read_tsv_checked(sheet$source)
    add_sheet(wb, sheet$name, data, sheet$source %||% NA_character_)
  }

  saveWorkbook(wb, file.path(outdir, filename), overwrite = TRUE)
  message("Wrote ", file.path(outdir, filename))
}

`%||%` <- function(a, b) if (!is.null(a)) a else b

combined_qc <- read_tsv_checked(rel("results", "down_analyse", "00_manifest_qc", "combined_qc_metrics.tsv"))
metadata <- read_tsv_checked(rel("protocol", "resource", "sample_metadata.tsv"))

final_manifest <- combined_qc %>%
  transmute(
    sample_id,
    group,
    inclusion_status = "retained_in_final_locked_analysis",
    Has_metaphlan_species,
    Has_path_unstratified,
    Has_path_stratified,
    Has_path_coverage,
    Has_genefamilies
  ) %>%
  arrange(group, sample_id)

write_workbook(
  "Supplementary_Table_1.xlsx",
  "Supplementary Table 1 | Final sample manifest and group assignment",
  list(
    list(name = "Final_manifest", data = final_manifest, source = rel("results", "down_analyse", "00_manifest_qc", "combined_qc_metrics.tsv")),
    list(name = "Sample_metadata", data = metadata, source = rel("protocol", "resource", "sample_metadata.tsv")),
    list(name = "Group_counts", source = rel("results", "down_analyse", "00_manifest_qc", "group_counts.tsv")),
    list(name = "Sample_overlap_report", source = rel("results", "down_analyse", "00_manifest_qc", "sample_overlap_report.tsv")),
    list(name = "Sample_column_map", source = rel("results", "down_analyse", "00_manifest_qc", "sample_column_name_map.tsv"))
  )
)

qc_metrics <- combined_qc %>%
  select(
    sample_id,
    group,
    GeneFamily_UNMAPPED_CPM,
    Pathway_UNINTEGRATED_CPM,
    SpeciesDetected,
    PathwayDetected,
    PathCoverageDetected,
    PathCoverageGE0_5,
    DetectedUniRef90UnstratifiedCount,
    DetectedUniRef90StratifiedCount,
    GeneFamilyDetected,
    log1p_GeneFamily_UNMAPPED_CPM
  )

write_workbook(
  "Supplementary_Table_2.xlsx",
  "Supplementary Table 2 | Table-derived quality-control metrics",
  list(
    list(name = "QC_metrics", data = qc_metrics, source = rel("results", "down_analyse", "00_manifest_qc", "combined_qc_metrics.tsv")),
    list(name = "QC_group_comparison", source = rel("results", "down_analyse", "00_manifest_qc", "qc_group_comparison.tsv")),
    list(name = "QC_spearman_report", source = rel("results", "down_analyse", "00_manifest_qc", "qc_spearman_report.tsv"))
  )
)

write_workbook(
  "Supplementary_Table_3.xlsx",
  "Supplementary Table 3 | Species-level ecological metrics and models",
  list(
    list(name = "Species_ecology_scores", source = rel("results", "down_analyse", "01_species_simplification", "species_ecology_scores.tsv")),
    list(name = "Species_ecology_models", source = rel("results", "down_analyse", "01_species_simplification", "species_ecology_models.tsv")),
    list(name = "Species_group_summary", source = rel("results", "down_analyse", "01_species_simplification", "species_ecology_group_summary.tsv")),
    list(name = "Species_topline", source = rel("results", "down_analyse", "01_species_simplification", "species_ecology_topline.tsv")),
    list(name = "Top_species_by_group", source = rel("results", "down_analyse", "01_species_simplification", "top_species_by_group.tsv"))
  )
)

write_workbook(
  "Supplementary_Table_4.xlsx",
  "Supplementary Table 4 | Coverage-qualified pathway universe",
  list(
    list(name = "Global_pathway_universe", source = rel("results", "down_analyse", "02_pathway_universe", "global_pathway_universe.tsv")),
    list(name = "Universe_diagnostic", source = rel("results", "down_analyse", "02_pathway_universe", "pathway_universe_diagnostic.tsv")),
    list(name = "Sample_universe_summary", source = rel("results", "down_analyse", "02_pathway_universe", "sample_pathway_universe_summary.tsv")),
    list(name = "Universe_group_summary", source = rel("results", "down_analyse", "02_pathway_universe", "sample_pathway_universe_group_summary.tsv")),
    list(name = "Technical_rows", source = rel("results", "down_analyse", "02_pathway_universe", "technical_rows_diagnostic.tsv"))
  )
)

write_workbook(
  "Supplementary_Table_5.xlsx",
  "Supplementary Table 5 | Species-pathway contribution architecture metrics",
  list(
    list(name = "Effective_edges", source = rel("results", "down_analyse", "03_contribution_architecture", "effective_species_pathway_edges.tsv")),
    list(name = "Sample_pathway_metrics", source = rel("results", "down_analyse", "03_contribution_architecture", "sample_pathway_contribution_metrics.tsv")),
    list(name = "Attributed_fraction", source = rel("results", "down_analyse", "03_contribution_architecture", "sample_pathway_attributed_fraction.tsv")),
    list(name = "Sample_summary_by_AF", source = rel("results", "down_analyse", "03_contribution_architecture", "sample_contribution_architecture_summary_by_attr_threshold.tsv")),
    list(name = "Sample_models_by_AF", source = rel("results", "down_analyse", "03_contribution_architecture", "contribution_architecture_sample_models_by_attr_threshold.tsv")),
    list(name = "Threshold_summary", source = rel("results", "down_analyse", "03_contribution_architecture", "contribution_architecture_threshold_summary.tsv")),
    list(name = "Pathway_models_by_AF", source = rel("results", "down_analyse", "03_contribution_architecture", "pathway_contribution_models_by_attr_threshold.tsv"))
  )
)

write_workbook(
  "Supplementary_Table_6.xlsx",
  "Supplementary Table 6 | Candidate BA carrier and butyrate-producer taxa metrics",
  list(
    list(name = "BA_butyrate_scores", source = rel("results", "down_analyse", "04_bile_acid_butyrate_taxa", "ba_butyrate_taxa_scores.tsv")),
    list(name = "BA_butyrate_models", source = rel("results", "down_analyse", "04_bile_acid_butyrate_taxa", "ba_butyrate_taxa_models.tsv")),
    list(name = "BA_butyrate_summary", source = rel("results", "down_analyse", "04_bile_acid_butyrate_taxa", "ba_butyrate_taxa_group_summary.tsv")),
    list(name = "BA_candidate_breakdown", source = rel("results", "down_analyse", "04_bile_acid_butyrate_taxa", "ba_candidate_taxa_breakdown.tsv")),
    list(name = "Butyrate_candidate_breakdown", source = rel("results", "down_analyse", "04_bile_acid_butyrate_taxa", "butyrate_candidate_taxa_breakdown.tsv")),
    list(name = "Candidate_detection_summary", source = rel("results", "down_analyse", "04_bile_acid_butyrate_taxa", "candidate_taxa_detection_summary.tsv")),
    list(name = "Candidate_taxa_models", source = rel("results", "down_analyse", "04_bile_acid_butyrate_taxa", "candidate_taxa_models.tsv"))
  )
)

write_workbook(
  "Supplementary_Table_7.xlsx",
  "Supplementary Table 7 | BA carrier taxon-stratified gene-family proxy",
  list(
    list(name = "BA_genefamily_proxy", source = rel("results", "down_analyse", "05_ba_carrier_genefamily_proxy", "ba_carrier_taxon_stratified_genefamily_proxy.tsv")),
    list(name = "BA_genefamily_models", source = rel("results", "down_analyse", "05_ba_carrier_genefamily_proxy", "ba_carrier_genefamily_proxy_models.tsv")),
    list(name = "BA_genefamily_summary", source = rel("results", "down_analyse", "05_ba_carrier_genefamily_proxy", "ba_carrier_genefamily_proxy_group_summary.tsv")),
    list(name = "Taxon_genefamily_breakdown", source = rel("results", "down_analyse", "05_ba_carrier_genefamily_proxy", "ba_carrier_taxon_genefamily_breakdown.tsv")),
    list(name = "Taxon_genefamily_summary", source = rel("results", "down_analyse", "05_ba_carrier_genefamily_proxy", "ba_carrier_taxon_genefamily_group_summary.tsv")),
    list(name = "Detected_BA_taxa", source = rel("results", "down_analyse", "05_ba_carrier_genefamily_proxy", "ba_carrier_taxa_detected_in_genefamilies.tsv")),
    list(name = "Top_genefamilies", source = rel("results", "down_analyse", "05_ba_carrier_genefamily_proxy", "ba_carrier_top_genefamilies.tsv"))
  )
)

write_workbook(
  "Supplementary_Table_8.xlsx",
  "Supplementary Table 8 | Integrated indices and correlation network edges",
  list(
    list(name = "Integrated_indices", source = rel("results", "down_analyse", "06_integrated_summary", "integrated_indices.tsv")),
    list(name = "Integrated_index_models", source = rel("results", "down_analyse", "06_integrated_summary", "integrated_index_models.tsv")),
    list(name = "Core_metric_group_summary", source = rel("results", "down_analyse", "06_integrated_summary", "integrated_core_metric_group_summary.tsv")),
    list(name = "Core_metric_models", source = rel("results", "down_analyse", "06_integrated_summary", "integrated_core_metric_models.tsv")),
    list(name = "Core_metric_topline", source = rel("results", "down_analyse", "06_integrated_summary", "integrated_core_metric_topline.tsv")),
    list(name = "Spearman_correlations", source = rel("results", "down_analyse", "06_integrated_summary", "integrated_spearman_correlation.tsv")),
    list(name = "Network_edges", source = rel("results", "figures", "figure6_integrated_longevity_ecology_model", "Figure6_panel_B_network_edges.tsv")),
    list(name = "Metric_dictionary", source = rel("results", "down_analyse", "06_integrated_summary", "core_metric_dictionary.tsv"))
  )
)

message("Supplementary table workbooks are in: ", outdir)
