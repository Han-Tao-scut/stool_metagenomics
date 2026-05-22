# Methods validation table

Generated from code and output tables in `/spaces/stool_metagenomics` on 2026-05-13.

## High-priority corrections

| Methods item | Current Methods statement | Code / output evidence | Validation | Recommended revision |
|---|---|---|---|---|
| BA carrier balance formula | Balance is written as mean log abundance of carrier taxa minus mean log abundance of comparator non-carrier taxa. | `protocol/script/06_ba_carrier_butyrate_taxa.py`, `calculate_scores()`: `BA_Carrier_Balance = log((ba_sum + pseudocount) / (non_ba_sum + pseudocount))`. Run info: `pseudocount: 1e-06`. | Needs correction | Replace formula with `log((BA_Carrier_SumAbundance + 1e-6) / (Non_BA_Species_SumAbundance + 1e-6))`. Comparator is all non-candidate BA carrier species in the retained species table, not a selected common-species set. |
| Butyrate depletion balance formula | Says same log-ratio framework as BA carrier balance, replacing numerator with predefined butyrate-producer taxa. | Code uses `log((but_sum + 1e-6) / (non_but_sum + 1e-6))`. | Needs clarification | Define explicitly as `log((ButyrateProducer_SumAbundance + 1e-6) / (Non_ButyrateProducer_Species_SumAbundance + 1e-6))`. Lower values indicate depletion of butyrate-producer-associated taxa. |
| Effective species-pathway edge relative threshold | States species contributed at least 1% of total stratified contribution to that pathway. | `protocol/script/05_contribution_architecture.py`, `build_effective_edges()`: `relative_to_unstratified = vals / unstratified_pathway_cpm`; edge retained if `relative_to_unstratified >= 0.01`. | Needs correction | Replace with: a contributor edge was retained if the stratified contributor CPM was at least 1% of the HUMAnN unstratified pathway CPM for that sample-pathway. |
| BA carrier gene-family fraction | Methods defines `BA_Carrier_GeneFamilyFraction`. | `protocol/script/07_ba_carrier_genefamily_proxy.py` outputs CPM sum, detected count, distinct detected gene-family count and log1p CPM sum. No total gene-family fraction is computed. | Not implemented | Remove this metric from Methods, or implement it before submission. Current completed metrics are `BA_Carrier_TaxonStratifiedGeneFamilyCPMSum`, `BA_Carrier_TaxonStratifiedGeneFamilyDetectedCount`, and `BA_Carrier_DistinctGeneFamilyDetectedCount`. |
| Permutation analyses | Methods says permutation analyses used 1,000 permutations and may be repeated with 10,000. | No permutation code or output found by searching `protocol/script` and `results/down_analyse`. | Not implemented | Remove from Methods unless permutation scripts/results are added. |
| Software versions | Methods gives exact versions for fastp, KneadData, Bowtie2, MetaPhlAn, HUMAnN, Python, R. | `log/install/software_versions.txt` is absent. Current scripts do not record these versions in downstream outputs. | Not verifiable from current workspace | Keep only if independently verified, or add a reproducible software-version log before submission. |

## Parameter and formula checks

| Section | Parameter / formula | Verified value or implementation | Source | Status |
|---|---|---|---|---|
| Study design | BioProject | PRJNA675598 | User-provided Methods; not encoded in downstream scripts | Not code-verifiable |
| Study design | Final analytical dataset | 208 samples: 103 Centenarian, 105 Elderly | `results/down_analyse/00_manifest_qc/group_counts.tsv` | OK |
| Sample inclusion | Locked table intersection | 208 samples present across metadata, MetaPhlAn, pathway unstratified, pathway stratified, pathway coverage and gene-family tables | `results/down_analyse/00_manifest_qc/sample_overlap_report.tsv` | OK |
| Sample inclusion | Metadata covariates | Metadata contains only `sample_id` and `group` | `protocol/resource/sample_metadata.tsv` | OK |
| QC proxies | GeneFamily_UNMAPPED_CPM, Pathway_UNINTEGRATED_CPM, detected species/pathways/gene families | Present in `combined_qc_metrics.tsv`; `log1p_GeneFamily_UNMAPPED_CPM` computed | `results/down_analyse/00_manifest_qc/combined_qc_metrics.tsv` | OK |
| Species metrics | Species detection threshold | Raw MetaPhlAn abundance > 0 | `03_species_simplification.py`; default `--presence-threshold 0.0` | OK |
| Species metrics | Species richness | Number of species rows with abundance > threshold | `calculate_species_metrics()` | OK |
| Species metrics | Shannon diversity | `-sum(p * log(p))` after sample profile normalization over detected species | `calculate_species_metrics()` | OK |
| Species metrics | Effective species number | `exp(ShannonDiversity)` | `calculate_species_metrics()` | OK |
| Species metrics | Dominance | Maximum normalized species proportion per sample | `calculate_species_metrics()` | OK |
| Species metrics | Top-five species fraction | Sum of five largest normalized species proportions | `calculate_species_metrics()` | OK |
| Species metrics | SpeciesContractionScore | `z(Dominance) + z(Top5SpeciesFraction) - z(SpeciesRichness) - z(EffectiveSpeciesNumber)` with population SD (`ddof=0`) | `calculate_species_metrics()` | OK |
| Pathway universe | Technical rows excluded | UNMAPPED, UNINTEGRATED, UNGROUPED; stratified rows containing `|` excluded | `04_build_pathway_universe.py` | OK |
| Pathway universe | Coverage threshold | `pathcoverage >= 0.5` | `02_pathway_universe/run_info.txt` | OK |
| Pathway universe | Abundance threshold | unstratified pathway CPM > 0.0 | `02_pathway_universe/run_info.txt` | OK |
| Pathway universe | Joint prevalence threshold | 20% of locked samples | `02_pathway_universe/run_info.txt` | OK |
| Pathway universe | Number of pathways | 88 global universe pathways | `02_pathway_universe/run_info.txt` | OK |
| Contribution architecture | Attributed fraction | Sum of all stratified pathway contributions divided by unstratified pathway CPM, computed before effective-edge filtering | `scan_stratified_for_attribution_and_abs_threshold()` and `make_attributed_fraction_long()` | OK |
| Contribution architecture | Effective edge absolute threshold | First percentile of non-zero stratified CPM values; value `0.18531327` CPM | `03_contribution_architecture/run_info.txt` | OK |
| Contribution architecture | Effective edge relative threshold | `stratified contributor CPM / unstratified pathway CPM >= 0.01` | `build_effective_edges()` | Needs Methods correction |
| Contribution architecture | Effective edge coverage and abundance filters | Pathway in universe, pathcoverage >= 0.5, unstratified pathway CPM > 0 | `build_effective_edges()` | OK |
| Contribution architecture | FRI | `1 - sum(p_i^2)`, where `p_i` is the effective contributor share among retained effective contributors | `compute_sample_pathway_metrics()` | OK; clarify effective-edge basis |
| Contribution architecture | Primary AttributedFraction threshold | 0.5 | `08_integrated_summary.py`; `primary_attr_threshold: 0.5` | OK |
| Contribution architecture | Sensitivity thresholds | 0.0, 0.5, 0.7 | `03_contribution_architecture/run_info.txt` | OK |
| Functional streamlining score | Formula | `z(MeanTopContributorFraction) - z(MeanFRI) - z(MeanContributorRichness)` | `summarize_by_sample()` | OK |
| BA carrier taxa | Candidate rule | Genera `Alistipes`, `Odoribacter`, `Parabacteroides`; exact species `Clostridium scindens`, `Eggerthella lenta` | `06_ba_carrier_butyrate_taxa.py`; `07_ba_carrier_genefamily_proxy.py` | OK |
| BA carrier taxa | Detected candidate BA carrier taxa in MetaPhlAn table | 24 species-level taxa | `04_bile_acid_butyrate_taxa/run_info.txt` | Filled |
| BA carrier taxa | Pseudocount | `1e-6` | `04_bile_acid_butyrate_taxa/run_info.txt` | Filled |
| BA carrier taxa | BA_Carrier_Richness detection threshold | abundance > 0 | `04_bile_acid_butyrate_taxa/run_info.txt` | OK |
| BA carrier taxa | BA_Carrier_Balance | `log((BA_Carrier_SumAbundance + 1e-6) / (non_BA_sum + 1e-6))` | `calculate_scores()` | Needs Methods correction |
| Butyrate taxa | Candidate set | `Faecalibacterium prausnitzii`, `Eubacterium rectale`, `Roseburia intestinalis` | `06_ba_carrier_butyrate_taxa.py`; run info | OK |
| Butyrate taxa | Detected butyrate-producer taxa | 3 species-level taxa | `04_bile_acid_butyrate_taxa/run_info.txt` | Filled |
| Butyrate taxa | ButyrateDepletionBalance | `log((ButyrateProducer_SumAbundance + 1e-6) / (non_butyrate_sum + 1e-6))` | `calculate_scores()` | Needs Methods clarification |
| Gene-family proxy | Candidate carrier matching rule | Same BA carrier genera plus exact species; matched from HUMAnN stratified gene-family contributor strings | `classify_ba_carrier_contributor()` | OK |
| Gene-family proxy | Detection threshold | CPM > 0 | `05_ba_carrier_genefamily_proxy/run_info.txt` | OK |
| Gene-family proxy | Chunk size | 50,000 rows | `05_ba_carrier_genefamily_proxy/run_info.txt` | Filled |
| Gene-family proxy | Total gene-family rows scanned | 6,753,518 rows | `05_ba_carrier_genefamily_proxy/run_info.txt` | Filled |
| Gene-family proxy | Stratified gene-family rows | 4,074,907 rows | `05_ba_carrier_genefamily_proxy/run_info.txt` | Filled |
| Gene-family proxy | BA carrier-matched stratified rows | 90,989 rows | `05_ba_carrier_genefamily_proxy/run_info.txt` | Filled |
| Gene-family proxy | Detected BA taxa in gene-family table | 24 taxa | `05_ba_carrier_genefamily_proxy/run_info.txt` | Filled |
| Gene-family proxy | BA_Carrier_TaxonStratifiedGeneFamilyCPMSum | Sum of carrier-matched stratified gene-family CPM rows per sample | `scan_ba_carrier_genefamilies()` | OK |
| Gene-family proxy | BA_Carrier_TaxonStratifiedGeneFamilyDetectedCount | Number of carrier-matched stratified gene-family rows with CPM > 0 per sample | `scan_ba_carrier_genefamilies()` | OK |
| Gene-family proxy | BA_Carrier_DistinctGeneFamilyDetectedCount | Number of distinct UniRef90 gene-family IDs among detected carrier-matched rows per sample | `scan_ba_carrier_genefamilies()` | OK; Extended Data if not main |
| Integrated indices | SpeciesSimplificationIndex | `-z(SpeciesRichness) - z(EffectiveSpeciesNumber)` | `08_integrated_summary.py` | Filled |
| Integrated indices | BACarrierEcologyIndex | `z(BA_Carrier_Balance) + z(BA_Carrier_Richness) + z(log1p_BA_Carrier_TaxonStratifiedGeneFamilyCPMSum)` | `08_integrated_summary.py` | Filled |
| Integrated indices | ButyrateDepletionIndex | `-z(ButyrateDepletionBalance) - z(ButyrateProducer_SumAbundance) - z(ButyrateProducer_Richness)` | `08_integrated_summary.py` | Filled |
| Integrated indices | IntegratedLongevityEcologyScore | `z(SpeciesSimplificationIndex) + z(FunctionalStreamliningScore) + z(BACarrierEcologyIndex) + z(ButyrateDepletionIndex)` | `08_integrated_summary.py` | Filled |
| Statistical analysis | Main model | `Score ~ Group`; coefficient is Centenarian minus Elderly | `fit_models()` in analysis scripts | OK |
| Statistical analysis | Adjusted model | `Score ~ Group + log1p(GeneFamily_UNMAPPED_CPM)` | `fit_models()` in analysis scripts | OK |
| Statistical analysis | Robust SE | HC3 robust standard errors implemented manually | `ols_hc3()` | OK |
| Statistical analysis | Tests | Two-sided t tests for coefficients | `ols_hc3()` | OK |
| Statistical analysis | FDR correction | Benjamini-Hochberg applied within model families / grouped endpoint sets | `bh_fdr()` calls | OK |
| Statistical analysis | Permutations | Not present in current scripts/results | repository search | Remove or implement |

## Suggested Methods replacements for corrected items

### BA carrier and butyrate balance

```text
The BA carrier balance was calculated as log((BA_Carrier_SumAbundance + 1e-6) / (Non_BA_Carrier_Species_SumAbundance + 1e-6)), where BA_Carrier_SumAbundance is the summed MetaPhlAn relative abundance of predefined candidate BA carrier taxa and Non_BA_Carrier_Species_SumAbundance is the summed abundance of all remaining detected species in the retained species table. The same pseudocount, 1e-6, was applied uniformly.

The butyrate depletion balance was calculated analogously as log((ButyrateProducer_SumAbundance + 1e-6) / (Non_ButyrateProducer_Species_SumAbundance + 1e-6)).
```

### Effective species-pathway edge definition

```text
For each sample, pathway and contributor species, an effective species-pathway edge was retained if the pathway belonged to the global pathway universe, sample-level pathway coverage was at least 0.5, the unstratified pathway abundance was greater than 0 CPM, the stratified contributor CPM exceeded 0.18531327 CPM, and the stratified contributor CPM represented at least 1% of the corresponding HUMAnN unstratified pathway CPM.
```

### Gene-family proxy

```text
For each sample, we calculated the summed CPM of candidate BA carrier-stratified gene-family rows, the number of detected candidate BA carrier-stratified gene-family rows, and the number of distinct detected UniRef90 gene-family IDs among those rows. Detection was defined as CPM > 0.
```

### Integrated indices

```text
Supportive integrated indices were calculated using z-standardized sample-level metrics. SpeciesSimplificationIndex was defined as -z(SpeciesRichness) - z(EffectiveSpeciesNumber). BACarrierEcologyIndex was defined as z(BA_Carrier_Balance) + z(BA_Carrier_Richness) + z(log1p(BA_Carrier_TaxonStratifiedGeneFamilyCPMSum)). ButyrateDepletionIndex was defined as -z(ButyrateDepletionBalance) - z(ButyrateProducer_SumAbundance) - z(ButyrateProducer_Richness). IntegratedLongevityEcologyScore was defined as z(SpeciesSimplificationIndex) + z(FunctionalStreamliningScore) + z(BACarrierEcologyIndex) + z(ButyrateDepletionIndex).
```

