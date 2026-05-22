# 实验结果记录：百岁老人肠道微生态的功能精简化与胆汁酸相关 carrier 生态位选择性增强

生成日期：2026-05-10  
项目目录：`/spaces/stool_metagenomics`  
Protocol 来源：`protocol/notes/finallProtocol.md`  
当前结果目录：`results/down_analyse/`  

## 1. 研究问题与结果主线

本项目比较日本百岁老人与 85-89 岁老人对照的 shotgun metagenomic profiles，核心问题是：极端长寿相关肠道微生态是全局扩张/冗余增强，还是发生物种与功能承载结构的精简化，并伴随特定生态位的选择性保留。

当前结果支持第二条主线：

```text
Centenarian gut microbiome
-> species richness decreases
-> pathway functions are carried by fewer dominant contributors
-> global contribution architecture is more streamlined
-> bile-acid-associated candidate carrier ecology is selectively enriched
-> butyrate-producer-associated balance is depleted
```

简要结论：百岁老人组并不表现为更高的全局功能冗余；相反，其物种丰富度下降，pathway contributor richness 和 FRI 降低，top contributor dominance 升高。在这种全局精简化背景下，胆汁酸相关候选 carrier taxa 及其 taxon-stratified gene-family proxy 显著增强，而丁酸产生菌相关指标显著下降。

## 2. 样本与输入数据

主分析样本：

| Group | n |
|---|---:|
| Centenarian | 103 |
| Elderly | 105 |
| Total | 208 |

实际使用的 metadata：

- `protocol/resource/sample_metadata.tsv`
- 字段：`sample_id`, `group`
- group 已统一为 `Centenarian` 和 `Elderly`

核心 joined tables：

- `results/joined_tables/merged_metaphlan_species.tsv`
- `results/joined_tables/all_samples_pathabundance_cpm_unstratified.tsv`
- `results/joined_tables/all_samples_pathabundance_cpm_stratified.tsv`
- `results/joined_tables/all_samples_pathcoverage.tsv`
- `results/joined_tables/all_samples_genefamilies_cpm.tsv`

joined tables 文件体量：

| File | Size |
|---|---:|
| `all_samples_genefamilies_cpm.tsv` | 3.5G |
| `all_samples_pathabundance_cpm_stratified.tsv` | 16M |
| `all_samples_pathabundance_cpm_unstratified.tsv` | 654K |
| `all_samples_pathcoverage.tsv` | 19M |
| `merged_metaphlan_species.tsv` | 499K |

## 3. 运行流程记录

本次 downstream analysis 依次运行：

| Stage | Script | Output directory | Run status |
|---|---|---|---|
| Manifest/QC | `protocol/script/02_build_manifest_qc.py` | `results/down_analyse/00_manifest_qc/` | finished |
| Species simplification | `protocol/script/03_species_simplification.py` | `results/down_analyse/01_species_simplification/` | finished |
| Pathway universe | `protocol/script/04_build_pathway_universe.py` | `results/down_analyse/02_pathway_universe/` | finished |
| Contribution architecture | `protocol/script/05_contribution_architecture.py` | `results/down_analyse/03_contribution_architecture/` | finished |
| BA carrier / butyrate taxa | `protocol/script/06_ba_carrier_butyrate_taxa.py` | `results/down_analyse/04_bile_acid_butyrate_taxa/` | finished |
| BA carrier gene-family proxy | `protocol/script/07_ba_carrier_genefamily_proxy.py` | `results/down_analyse/05_ba_carrier_genefamily_proxy/` | finished |
| Integrated summary | `protocol/script/08_integrated_summary.py` | `results/down_analyse/06_integrated_summary/` | finished |

每一步的完整命令、阈值和样本数记录在对应目录的 `run_info.txt`。

## 4. Stage 0：Manifest 与 QC

输出文件：

- `results/down_analyse/00_manifest_qc/group_counts.tsv`
- `results/down_analyse/00_manifest_qc/sample_overlap_report.tsv`
- `results/down_analyse/00_manifest_qc/combined_qc_metrics.tsv`
- `results/down_analyse/00_manifest_qc/qc_group_comparison.tsv`
- `results/down_analyse/00_manifest_qc/qc_spearman_report.tsv`
- `results/down_analyse/00_manifest_qc/sample_column_name_map.tsv`

样本交集结果：

- metadata 中 208 个样本全部进入 locked intersection。
- MetaPhlAn species table 有 1 个额外列/条目 `NCBI_tax_id`，不属于样本；metadata 样本无缺失。
- path unstratified、path stratified、path coverage 和 gene families 均覆盖 208 个 metadata 样本。

QC 重要观察：

- `GeneFamily_UNMAPPED_CPM` 在 Centenarian 组更高：223450.59 vs 186011.55 CPM，Welch p = 1.09e-4。
- `Pathway_UNINTEGRATED_CPM` 在 Centenarian 组更低：724201.55 vs 757964.26 CPM，Welch p = 1.50e-4。
- 因此主结果均应同时报告基础模型和 `log1p(GeneFamily_UNMAPPED_CPM)` 校正模型。
- 当前 downstream 结果树未发现 `sample_exclusion_log.tsv`；就当前可见结果而言，主分析保留 locked intersection 的全部 208 个样本。

## 5. Stage 1：Species simplification

主要输出：

- `results/down_analyse/01_species_simplification/species_ecology_scores.tsv`
- `results/down_analyse/01_species_simplification/species_ecology_group_summary.tsv`
- `results/down_analyse/01_species_simplification/species_ecology_models.tsv`
- `results/down_analyse/01_species_simplification/species_ecology_topline.tsv`
- `results/down_analyse/01_species_simplification/top_species_by_group.tsv`
- figures: `results/down_analyse/01_species_simplification/figures/`

核心结果：

| Metric | Centenarian mean / median | Elderly mean / median | Main beta, Centenarian vs Elderly | Main p | Interpretation |
|---|---:|---:|---:|---:|---|
| SpeciesRichness | 87.43 / 85.00 | 98.68 / 98.00 | -11.25 | 6.51e-4 | Centenarian lower |
| EffectiveSpeciesNumber | 21.78 / 21.58 | 23.40 / 22.19 | -1.62 | 0.149 | weak/supportive; adjusted model significant |
| Dominance | 0.220 / 0.183 | 0.213 / 0.190 | 0.007 | 0.629 | not significant |
| Top5SpeciesFraction | 0.547 / 0.539 | 0.539 / 0.548 | 0.008 | 0.580 | not significant |
| SpeciesContractionScore | 0.412 / -0.161 | -0.405 / -0.398 | 0.817 | 0.0898 | supportive; adjusted model significant |

`log1p(GeneFamily_UNMAPPED_CPM)` 校正后：

- `SpeciesRichness` 仍显著降低：beta = -12.34，95% CI = -19.04 to -5.65，p = 3.49e-4。
- `EffectiveSpeciesNumber` 降低：beta = -2.83，95% CI = -5.08 to -0.59，p = 0.0134。
- `SpeciesContractionScore` 升高：beta = 1.27，95% CI = 0.30 to 2.24，p = 0.0103。

解释：最稳健的一阶结论是 species richness 明确下降；effective species number 与 contraction score 是支持性证据，且在 UNMAPPED 校正后更清晰。

Top species 观察：

- Centenarian 组平均丰度前列包括 `Bacteroides_uniformis`, `Escherichia_coli`, `Bifidobacterium_pseudocatenulatum`, `Alistipes_putredinis`, `Alistipes_finegoldii`, `Parabacteroides_distasonis`。
- Elderly 组平均丰度前列包括 `Streptococcus_salivarius`, `Bifidobacterium_adolescentis`, `Faecalibacterium_prausnitzii`, `Bacteroides_uniformis`, `Ruminococcus_bromii`, `Eubacterium_rectale`。

## 6. Stage 2：Pathway universe

主要输出：

- `results/down_analyse/02_pathway_universe/global_pathway_universe.tsv`
- `results/down_analyse/02_pathway_universe/pathway_universe_diagnostic.tsv`
- `results/down_analyse/02_pathway_universe/sample_pathway_universe_summary.tsv`
- `results/down_analyse/02_pathway_universe/sample_pathway_universe_group_summary.tsv`
- `results/down_analyse/02_pathway_universe/technical_rows_diagnostic.tsv`

主 universe 过滤标准：

```text
pathcoverage >= 0.5
unstratified pathway CPM > 0
joint prevalence >= 20%
exclude technical rows: UNMAPPED, UNINTEGRATED, UNGROUPED
```

Universe 结果：

- abundance rows: 523
- coverage rows: 25615
- shared features: 523
- global universe pathways: 88
- excluded as technical rows: 2
- excluded as low joint prevalence: 433

Sample-level universe summary：

| Group | mean_n_universe_joint_pass | median_n_universe_joint_pass | mean_fraction_universe_joint_pass | mean_total_universe_abundance_cpm |
|---|---:|---:|---:|---:|
| Centenarian | 69.27 | 71.00 | 0.787 | 31309.41 |
| Elderly | 71.13 | 72.00 | 0.808 | 35771.51 |

解释：后续 contribution architecture 基于 88 个 coverage-qualified pathways。Centenarian 组可用 universe pathway 数略低，但主贡献结构结论在 contribution metrics 中通过阈值敏感性进一步确认。

## 7. Stage 3：Species-pathway contribution architecture

主要输出：

- `results/down_analyse/03_contribution_architecture/effective_species_pathway_edges.tsv`
- `results/down_analyse/03_contribution_architecture/sample_pathway_contribution_metrics.tsv`
- `results/down_analyse/03_contribution_architecture/sample_contribution_architecture_summary_by_attr_threshold.tsv`
- `results/down_analyse/03_contribution_architecture/contribution_architecture_threshold_summary.tsv`
- `results/down_analyse/03_contribution_architecture/contribution_architecture_sample_models_by_attr_threshold.tsv`
- `results/down_analyse/03_contribution_architecture/pathway_contribution_models_by_attr_threshold.tsv`
- `results/down_analyse/03_contribution_architecture/sample_pathway_attributed_fraction.tsv`

主参数：

```text
coverage_threshold = 0.5
relative contribution threshold = 0.01
absolute threshold mode = p1
absolute threshold value = 0.18531327
AttributedFraction thresholds = 0, 0.5, 0.7
primary AttributedFraction threshold = 0.5
```

运行规模：

- universe pathways: 88
- nonzero stratified CPM values used for absolute threshold: 379410
- effective species-pathway edges: 175849
- sample-pathway contribution metric rows: 14594

主结果，AttributedFraction >= 0.5：

| Metric | Centenarian mean / median | Elderly mean / median | Main beta | Main p | Direction |
|---|---:|---:|---:|---:|---|
| MeanContributorRichness | 12.52 / 12.53 | 13.76 / 14.20 | -1.24 | 4.40e-4 | lower in Centenarian |
| MeanFRI | 0.770 / 0.797 | 0.830 / 0.858 | -0.060 | 2.19e-5 | lower in Centenarian |
| MeanTopContributorFraction | 0.371 / 0.359 | 0.289 / 0.259 | 0.0815 | 2.57e-6 | higher in Centenarian |
| FunctionalStreamliningScore | 0.865 / 0.394 | -0.848 / -1.552 | 1.713 | 1.42e-5 | higher in Centenarian |
| NPathwaysWithContributionMetrics | 58.40 / 59.00 | 57.82 / 59.00 | 0.579 | 0.546 | diagnostic, no main difference |

UNMAPPED 校正后方向保持一致：

- `MeanContributorRichness`: beta = -1.33，p = 2.92e-4。
- `MeanFRI`: beta = -0.0630，p = 4.69e-5。
- `MeanTopContributorFraction`: beta = 0.0815，p = 1.06e-5。
- `FunctionalStreamliningScore`: beta = 1.776，p = 2.74e-5。

AttributedFraction 敏感性：

- threshold 0.0、0.5、0.7 下，`MeanContributorRichness` 均 lower in Centenarian。
- threshold 0.0、0.5、0.7 下，`MeanFRI` 均 lower in Centenarian。
- threshold 0.0、0.5、0.7 下，`MeanTopContributorFraction` 均 higher in Centenarian。
- threshold 0.0、0.5、0.7 下，`FunctionalStreamliningScore` 均 higher in Centenarian。

解释：百岁老人组 pathway contribution architecture 更集中，由更少 contributors 承载，且 top contributor 占比更高。这应写作 functional streamlining 或 contribution architecture streamlining，而不是直接写成真实生态补偿能力下降。

## 8. Stage 4：胆汁酸相关 carrier taxa 与丁酸产生菌轴

主要输出：

- `results/down_analyse/04_bile_acid_butyrate_taxa/ba_butyrate_taxa_scores.tsv`
- `results/down_analyse/04_bile_acid_butyrate_taxa/ba_butyrate_taxa_group_summary.tsv`
- `results/down_analyse/04_bile_acid_butyrate_taxa/ba_butyrate_taxa_models.tsv`
- `results/down_analyse/04_bile_acid_butyrate_taxa/ba_candidate_taxa_breakdown.tsv`
- `results/down_analyse/04_bile_acid_butyrate_taxa/butyrate_candidate_taxa_breakdown.tsv`
- `results/down_analyse/04_bile_acid_butyrate_taxa/candidate_taxa_models.tsv`
- `results/down_analyse/04_bile_acid_butyrate_taxa/candidate_taxa_detection_summary.tsv`
- figures: `results/down_analyse/04_bile_acid_butyrate_taxa/figures/`

候选 taxa：

- BA carrier taxa detected in MetaPhlAn table: 24
- Butyrate-producer taxa detected in MetaPhlAn table: 3
- BA candidate rule: `Alistipes`, `Odoribacter`, `Parabacteroides`, plus exact species `Clostridium_scindens` and `Eggerthella_lenta`
- Butyrate-producer set: `Eubacterium_rectale`, `Faecalibacterium_prausnitzii`, `Roseburia_intestinalis`

BA carrier ecology 主结果：

| Metric | Centenarian mean / median | Elderly mean / median | Main beta | Main p | Direction |
|---|---:|---:|---:|---:|---|
| BA_Carrier_SumAbundance | 15.89 / 11.93 | 5.49 / 3.99 | 10.40 | 5.46e-13 | higher in Centenarian |
| BA_Carrier_Richness | 9.01 / 9.00 | 7.30 / 7.00 | 1.71 | 6.40e-6 | higher in Centenarian |
| BA_Carrier_Balance | -2.04 / -2.00 | -3.09 / -3.18 | 1.05 | 7.43e-13 | higher in Centenarian |

UNMAPPED 校正后仍显著：

- `BA_Carrier_SumAbundance`: beta = 8.83，p = 1.64e-11。
- `BA_Carrier_Richness`: beta = 1.27，p = 9.28e-4。
- `BA_Carrier_Balance`: beta = 0.896，p = 6.16e-10。

代表性 BA carrier taxa：

| Taxon | Centenarian mean abundance / detection | Elderly mean abundance / detection | Note |
|---|---:|---:|---|
| `s__Alistipes_finegoldii` | 3.407 / 0.854 | 0.543 / 0.629 | higher in Centenarian |
| `s__Alistipes_putredinis` | 3.677 / 0.806 | 1.591 / 0.714 | higher in Centenarian |
| `s__Clostridium_scindens` | 0.429 / 0.767 | 0.0047 / 0.181 | strong carrier signal |
| `s__Eggerthella_lenta` | 0.843 / 0.932 | 0.390 / 0.714 | higher in Centenarian |
| `s__Parabacteroides_distasonis` | 2.866 / 0.893 | 0.906 / 0.781 | higher in Centenarian |
| `s__Parabacteroides_merdae` | 1.771 / 0.816 | 0.732 / 0.800 | higher in Centenarian |

Butyrate axis 主结果：

| Metric | Centenarian mean / median | Elderly mean / median | Main beta | Main p | Direction |
|---|---:|---:|---:|---:|---|
| ButyrateProducer_SumAbundance | 3.26 / 1.24 | 8.36 / 6.61 | -5.10 | 5.51e-9 | lower in Centenarian |
| ButyrateProducer_Richness | 1.41 / 1.00 | 2.14 / 2.00 | -0.735 | 4.17e-9 | lower in Centenarian |
| ButyrateDepletionBalance | -6.42 / -4.38 | -3.31 / -2.65 | -3.11 | 7.67e-7 | lower in Centenarian |
| BA_to_Butyrate_Balance | 4.22 / 2.25 | 0.246 / -0.322 | 3.98 | 2.71e-9 | higher in Centenarian |

代表性 butyrate producers：

| Taxon | Centenarian mean abundance / detection | Elderly mean abundance / detection | Note |
|---|---:|---:|---|
| `s__Eubacterium_rectale` | 1.043 / 0.282 | 3.153 / 0.619 | lower in Centenarian |
| `s__Faecalibacterium_prausnitzii` | 2.051 / 0.786 | 4.862 / 0.924 | lower in Centenarian |
| `s__Roseburia_intestinalis` | 0.166 / 0.340 | 0.348 / 0.600 | lower trend |

解释：可写作 butyrate-producer-associated balance is depleted in centenarians。不能写作 fecal butyrate concentration is lower，除非补充 SCFA/代谢组数据。

## 9. Stage 5：BA carrier taxon-stratified gene-family proxy

主要输出：

- `results/down_analyse/05_ba_carrier_genefamily_proxy/ba_carrier_taxon_stratified_genefamily_proxy.tsv`
- `results/down_analyse/05_ba_carrier_genefamily_proxy/ba_carrier_genefamily_proxy_group_summary.tsv`
- `results/down_analyse/05_ba_carrier_genefamily_proxy/ba_carrier_genefamily_proxy_models.tsv`
- `results/down_analyse/05_ba_carrier_genefamily_proxy/ba_carrier_taxon_genefamily_breakdown.tsv`
- `results/down_analyse/05_ba_carrier_genefamily_proxy/ba_carrier_taxon_genefamily_group_summary.tsv`
- `results/down_analyse/05_ba_carrier_genefamily_proxy/ba_carrier_top_genefamilies.tsv`
- `results/down_analyse/05_ba_carrier_genefamily_proxy/ba_carrier_taxa_detected_in_genefamilies.tsv`
- figures: `results/down_analyse/05_ba_carrier_genefamily_proxy/figures/`

运行规模：

- gene-family rows total: 6753518
- stratified rows: 4074907
- BA carrier matched rows: 90989
- detected BA taxa in gene families: 24

主结果：

| Metric | Centenarian mean / median | Elderly mean / median | Main beta | Main p | Direction |
|---|---:|---:|---:|---:|---|
| BA_Carrier_TaxonStratifiedGeneFamilyCPMSum | 80437.08 / 68411.87 | 36733.49 / 30782.65 | 43703.59 | 1.16e-12 | higher in Centenarian |
| log1p_BA_Carrier_TaxonStratifiedGeneFamilyCPMSum | 11.01 / 11.13 | 10.33 / 10.33 | 0.678 | 1.90e-9 | higher in Centenarian |
| BA_Carrier_TaxonStratifiedGeneFamilyDetectedCount | 20542.92 / 20300.00 | 14932.01 / 15373.00 | 5610.91 | 3.84e-8 | higher in Centenarian |
| BA_Carrier_DistinctGeneFamilyDetectedCount | 18042.88 / 17864.00 | 13455.68 / 13747.00 | 4587.21 | 1.94e-7 | higher in Centenarian |

UNMAPPED 校正后仍显著：

- `BA_Carrier_TaxonStratifiedGeneFamilyCPMSum`: beta = 40218.17，p = 2.50e-11。
- `BA_Carrier_TaxonStratifiedGeneFamilyDetectedCount`: beta = 5232.29，p = 5.76e-7。
- `BA_Carrier_DistinctGeneFamilyDetectedCount`: beta = 4361.82，p = 1.51e-6。

代表性 taxon-level gene-family proxy：

| Taxon | Centenarian mean CPM sum | Elderly mean CPM sum | Note |
|---|---:|---:|---|
| `s__Parabacteroides_distasonis` | 19771.73 | 11068.09 | high contribution in both, higher in Centenarian |
| `s__Alistipes_finegoldii` | 13398.50 | 2999.55 | strongly higher in Centenarian |
| `s__Parabacteroides_merdae` | 11846.15 | 6583.87 | higher in Centenarian |
| `s__Alistipes_putredinis` | 11399.96 | 6072.94 | higher in Centenarian |
| `s__Clostridium_scindens` | 4763.21 | 222.06 | strong carrier-specific signal |
| `s__Eggerthella_lenta` | 2489.99 | 1728.44 | higher in Centenarian |

解释边界：这些指标代表 candidate carrier taxa 的 taxon-stratified gene-family contribution signal，不等同于胆汁酸酶基因丰度，也不能直接证明 isoalloLCA 合成能力增强。若要写成机制候选，需要独立 targeted homolog screen。

## 10. Stage 6：Integrated summary

主要输出：

- `results/down_analyse/06_integrated_summary/main_sample_scores.tsv`
- `results/down_analyse/06_integrated_summary/main_sample_scores_long.tsv`
- `results/down_analyse/06_integrated_summary/integrated_core_metric_group_summary.tsv`
- `results/down_analyse/06_integrated_summary/integrated_core_metric_topline.tsv`
- `results/down_analyse/06_integrated_summary/integrated_core_metric_models.tsv`
- `results/down_analyse/06_integrated_summary/integrated_index_models.tsv`
- `results/down_analyse/06_integrated_summary/integrated_indices.tsv`
- `results/down_analyse/06_integrated_summary/integrated_spearman_correlation.tsv`
- `results/down_analyse/06_integrated_summary/all_step_model_outputs_combined.tsv`
- `results/down_analyse/06_integrated_summary/core_metric_dictionary.tsv`
- `results/down_analyse/06_integrated_summary/figure_input_*.tsv`

Integrated indices：

| Index | Centenarian mean / median | Elderly mean / median | Main beta | Main p | Interpretation |
|---|---:|---:|---:|---:|---|
| SpeciesSimplificationIndex | 0.339 / 0.355 | -0.333 / -0.091 | 0.671 | 0.00772 | higher in Centenarian |
| BACarrierEcologyIndex | 1.198 / 1.531 | -1.175 / -0.979 | 2.373 | 1.91e-12 | higher in Centenarian |
| ButyrateDepletionIndex | 1.135 / 1.199 | -1.113 / -0.944 | 2.248 | 5.80e-11 | higher in Centenarian |
| IntegratedLongevityEcologyScore | 1.398 / 1.272 | -1.371 / -1.526 | 2.770 | 9.62e-17 | higher in Centenarian |

UNMAPPED 校正后 integrated indices 均保持显著：

- `SpeciesSimplificationIndex`: beta = 0.868，p = 9.45e-4。
- `BACarrierEcologyIndex`: beta = 1.988，p = 2.16e-9。
- `ButyrateDepletionIndex`: beta = 1.987，p = 1.15e-9。
- `IntegratedLongevityEcologyScore`: beta = 2.647，p = 8.06e-15。

相关性要点：

- `SpeciesRichness` 与 `MeanContributorRichness` 正相关：rho = 0.298，p = 1.27e-5。
- `SpeciesRichness` 与 `FunctionalStreamliningScore` 负相关：rho = -0.255，p = 1.96e-4。
- `BA_Carrier_Balance` 与 `BA_Carrier_TaxonStratifiedGeneFamilyCPMSum` 强正相关：rho = 0.919，p = 2.40e-85。
- `BA_Carrier_Balance` 与 `ButyrateDepletionBalance` 负相关：rho = -0.359，p = 1.03e-7。

解释：整合评分支持“物种简化 + 功能承载集中 + BA carrier 选择性增强 + 丁酸产生菌轴下降”的统一模型。

## 11. 后续写作优先引用的结果文件

主表格：

- `results/down_analyse/06_integrated_summary/integrated_core_metric_group_summary.tsv`  
  用于报告 group mean、median、IQR、min/max。
- `results/down_analyse/06_integrated_summary/integrated_core_metric_topline.tsv`  
  用于报告核心 endpoint 的 beta、95% CI、p、q、方向。
- `results/down_analyse/06_integrated_summary/all_step_model_outputs_combined.tsv`  
  用于整合所有 step 的模型输出。
- `results/down_analyse/06_integrated_summary/main_sample_scores.tsv`  
  用于后续重画图、补充模型和相关分析。

分模块表格：

- Species ecology: `results/down_analyse/01_species_simplification/species_ecology_*`
- Pathway universe: `results/down_analyse/02_pathway_universe/global_pathway_universe.tsv`
- Contribution architecture: `results/down_analyse/03_contribution_architecture/contribution_architecture_threshold_summary.tsv`
- BA/butyrate taxa: `results/down_analyse/04_bile_acid_butyrate_taxa/ba_butyrate_taxa_models.tsv`
- Candidate taxa breakdown: `results/down_analyse/04_bile_acid_butyrate_taxa/ba_candidate_taxa_breakdown.tsv`
- Butyrate taxa breakdown: `results/down_analyse/04_bile_acid_butyrate_taxa/butyrate_candidate_taxa_breakdown.tsv`
- BA gene-family proxy: `results/down_analyse/05_ba_carrier_genefamily_proxy/ba_carrier_genefamily_proxy_models.tsv`
- BA taxon gene-family summary: `results/down_analyse/05_ba_carrier_genefamily_proxy/ba_carrier_taxon_genefamily_group_summary.tsv`

绘图输入：

- `results/down_analyse/06_integrated_summary/figure_input_main_long.tsv`
- `results/down_analyse/06_integrated_summary/figure_input_species_simplification.tsv`
- `results/down_analyse/06_integrated_summary/figure_input_functional_streamlining.tsv`
- `results/down_analyse/06_integrated_summary/figure_input_ba_butyrate_taxa.tsv`
- `results/down_analyse/06_integrated_summary/figure_input_ba_genefamily_proxy.tsv`

已生成单指标图：

- Species simplification figures: `results/down_analyse/01_species_simplification/figures/`
- BA/butyrate taxa figures: `results/down_analyse/04_bile_acid_butyrate_taxa/figures/`
- BA gene-family proxy figures: `results/down_analyse/05_ba_carrier_genefamily_proxy/figures/`

## 12. 建议论文图表组织

Figure 1：Study design and conceptual model  
展示 FASTQ/MetaPhlAn/HUMAnN 到 species ecology、contribution architecture、BA carrier proxy、butyrate axis、integrated model 的流程。

Figure 2：Species simplification  
Panels: `SpeciesRichness`, `EffectiveSpeciesNumber`, `Dominance`, `Top5SpeciesFraction`, `SpeciesContractionScore`。

Figure 3：Functional streamlining  
Panels: `MeanContributorRichness`, `MeanFRI`, `MeanTopContributorFraction`, `FunctionalStreamliningScore`，另加 AttributedFraction threshold sensitivity。

Figure 4：BA carrier ecology and butyrate axis  
Panels: `BA_Carrier_Balance`, `BA_Carrier_Richness`, `BA_Carrier_TaxonStratifiedGeneFamilyCPMSum`, `BA_Carrier_TaxonStratifiedGeneFamilyDetectedCount`, `ButyrateDepletionBalance`。

Figure 5：Integrated ecological model  
展示 `SpeciesSimplificationIndex`, `FunctionalStreamliningScore`, `BACarrierEcologyIndex`, `ButyrateDepletionIndex`, `IntegratedLongevityEcologyScore`。

Supplementary figures：

- QC metrics and UNMAPPED adjustment
- AttributedFraction thresholds 0.0 / 0.5 / 0.7
- Candidate BA taxa breakdown
- Candidate butyrate taxa breakdown
- BA carrier taxon-stratified gene-family breakdown

## 13. 当前结果尚不支持的表述

可以写：

- Centenarian gut microbiomes showed reduced species richness.
- Centenarians showed functional streamlining of pathway contribution architecture.
- Pathway contribution architecture was carried by fewer contributors with higher top-contributor dominance.
- Bile-acid-associated candidate carrier taxa and their taxon-stratified gene-family signals were selectively enriched.
- Butyrate-producer-associated balance was depleted.
- These findings are consistent with selective preservation or enrichment of candidate defensive carrier niches under global ecological streamlining.

不能写：

- Centenarians have higher global functional redundancy.
- Centenarian microbiomes are globally more robust.
- isoalloLCA biosynthesis capacity is increased.
- 5AR / 3 beta-HSDH / bai genes are increased.
- BA carrier ecology causes longevity.
- Butyrate concentration is lower.
- Total bacterial biomass is lower.

原因：

- 当前没有胆汁酸代谢组数据，不能证明 isoalloLCA 或其他胆汁酸实际浓度升高。
- 当前没有 targeted bile-acid enzyme homolog screen，不能证明特定胆汁酸代谢酶基因升高。
- 当前 shotgun relative abundance 不能证明 total bacterial biomass 或 absolute microbial load 下降。
- 当前为横断面 association analysis，不能证明因果关系。

## 14. 当前结果树中未见或可后续补强的模块

以下模块在 protocol 中提到，但当前 `results/down_analyse/` 可见结果中未作为独立结果目录出现：

- `GlobalSurvivalAUC` / ASTP species-loss simulation。
- standalone `GlobalFRI` legacy table；当前可用 `MeanFRI` 作为 contribution diversity / redundancy-like architecture 指标。
- `05_protected_niche/` 中的 pathway-level streamlined-preserved classification。
- `06b_targeted_bile_acid_homologs/` targeted homolog screen。
- 胆汁酸代谢组、SCFA 代谢组、qPCR/flow cytometry/spike-in 绝对定量。

如果后续要把文章从 ecological proxy 推进到机制候选，最优先补强：

1. targeted homolog screen：5AR-like genes、3 beta-HSDH-I/II、5BR/baiCD、bai operon。
2. bile acid metabolomics：isoLCA、3-oxoLCA、alloLCA、3-oxoalloLCA、isoalloLCA。
3. fecal SCFA or butyrate quantification。
4. external cohort validation。

## 15. 可直接用于论文结果段的中文草稿

在 208 个 shotgun metagenomic 样本中，百岁老人组包含 103 个样本，85-89 岁老人对照组包含 105 个样本。所有主分析均基于 metadata、MetaPhlAn species table、HUMAnN pathway abundance、pathway coverage 和 gene-family table 的 locked intersection。与老人对照相比，百岁老人组的 species richness 显著降低，基础模型估计差异为 -11.25 species，95% CI 为 -17.65 至 -4.84，p = 6.51e-4；在校正 `log1p(GeneFamily_UNMAPPED_CPM)` 后该差异仍然存在，beta = -12.34，p = 3.49e-4。

在 coverage-qualified pathway universe 中，共纳入 88 条 pathways。基于 species-stratified pathway contribution 的分析显示，百岁老人组具有更低的 mean contributor richness 和 mean FRI，以及更高的 top contributor fraction。以 AttributedFraction >= 0.5 为主阈值，百岁老人组的 `MeanContributorRichness` 降低 1.24，`MeanFRI` 降低 0.060，`MeanTopContributorFraction` 升高 0.0815，`FunctionalStreamliningScore` 升高 1.71，且这些方向在 AttributedFraction 0.0、0.5、0.7 的敏感性分析中保持一致。这表明百岁老人菌群的 pathway contribution architecture 更加集中，而非表现为全局冗余增强。

在这种全局精简化背景下，胆汁酸相关候选 carrier taxa 显著增强。百岁老人组具有更高的 `BA_Carrier_SumAbundance`、`BA_Carrier_Richness` 和 `BA_Carrier_Balance`，其中 `BA_Carrier_Balance` 的基础模型 beta = 1.05，p = 7.43e-13，校正 UNMAPPED 后 beta = 0.896，p = 6.16e-10。同时，候选 BA carrier taxa 的 taxon-stratified gene-family proxy 也显著升高，`BA_Carrier_TaxonStratifiedGeneFamilyCPMSum` 在百岁老人组的均值为 80437.08，而老人对照组为 36733.49，基础模型 beta = 43703.59，p = 1.16e-12。与此相反，丁酸产生菌相关指标在百岁老人组降低，`ButyrateProducer_SumAbundance` 和 `ButyrateProducer_Richness` 均显著下降，`ButyrateDepletionBalance` 更低。

整体上，这些结果支持“全局生态精简化与功能承载集中化，同时胆汁酸相关候选 carrier 生态位选择性增强”的极端长寿相关肠道微生态模型。需要强调的是，本研究中的胆汁酸结果为 candidate carrier ecology proxy 和 taxon-stratified gene-family proxy，不能直接解释为 isoalloLCA 生成能力增强；丁酸产生菌结果也不能直接解释为粪便丁酸浓度下降。

