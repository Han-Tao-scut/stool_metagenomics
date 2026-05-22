## **Functional streamlining and selective preservation of bile-acid-associated carrier ecology in the centenarian gut microbiome**

> 百岁老人肠道微生态的功能精简化与胆汁酸相关 carrier 生态位选择性增强

---

## 一、核心科学故事

### 1.1 起始问题

> 极端长寿人群的肠道微生态是全局扩张、冗余增强，还是物种与功能承载结构发生精简化？

### 1.2 分叉逻辑

若百岁老人表现为物种丰富度升高、贡献物种数升高、FRI 升高、模拟物种丢失生存能力升高，则进入“全局冗余增强 / 网络稳健性增强”故事线。

若百岁老人表现为 species richness 下降、ContributorRichness 下降、FRI 下降、TopContributorFraction 升高，则进入“生态精简化 / 功能特化 / 特定生态位保护”故事线。

根据目前两轮结果，本数据应采用第二条主线：

```text
Centenarian gut microbiome
→ species richness decreases
→ pathway functions are carried by fewer dominant contributors
→ global functional redundancy-like architecture does not increase
→ global simulated species-loss survival decreases
→ against this streamlined background, bile-acid-associated carrier ecology is selectively enriched
→ butyrate-producer-associated balance is depleted
```

### 1.3 最终解释模型

本研究最终要证明的不是“百岁老人所有功能都更强”，而是一个更符合数据的生态学模型：

> 百岁老人肠道微生态不是年轻态菌群的简单延续，也不是全局更复杂的高冗余系统，而是一种高龄背景下的“精简化但选择性保留”的生态状态。大量普通物种和广义冗余下降，但部分与胆汁酸代谢和病原菌抵抗相关的候选 carrier 生态位被选择性增强。

---

## 二、研究假说

### 2.1 中心假说

极端长寿相关肠道微生态表现为全局生态精简化和功能承载集中化，但在这种全局收缩背景下，胆汁酸相关候选 carrier taxa 及其 taxon-stratified gene-family signal 被选择性保留或增强，提示百岁老人菌群可能代表一种“全局简化 + 特定防御生态位增强”的高龄适应型生态状态。

### 2.2 可检验命题

1. 百岁老人相较于 85–89 岁老人对照具有更低的 species richness，并可能伴随 dominance 或 Top5SpeciesFraction 升高。
2. 百岁老人 pathway contribution architecture 更集中，表现为 ContributorRichness 和 FRI 降低、TopContributorFraction 和 FunctionalStreamliningScore 升高。
3. 百岁老人全局 GlobalFRI 和 GlobalSurvivalAUC 不升高；若降低，应解释为 global redundancy-like architecture 减弱，而不是网络稳健性增强。
4. 在全局精简化背景下，胆汁酸相关候选 carrier taxa 的 balance、richness 及其 stratified gene-family proxy 升高。
5. 丁酸产生菌相关 balance 下降，提示极端长寿菌群不同于传统“丁酸菌更多”的年轻健康型模式。
6. 胆汁酸 carrier 结果若未做 targeted homolog screening 或代谢组验证，只能解释为生态学 proxy，不得直接声称 isoalloLCA 合成能力增强。

---

## 三、研究对象与输入数据

### 3.1 样本定义

主分析比较两组：

```text
Centenarian: ≥100 岁，n = 103
Elderly: 85–89 岁，n = 105
Total: n = 208
```

元数据文件为 `sample_208_200MB.csv`。该文件虽然扩展名为 csv，但实际更接近空白符分隔表，建议读取时使用 `sep='\\s+'`。

### 3.2 必需输入文件

从 FASTQ 从头重跑后应生成以下 joined tables：

```text
metadata.tsv
merged_metaphlan_species.tsv
all_samples_pathabundance_cpm_unstratified.tsv
all_samples_pathabundance_cpm_stratified.tsv
all_samples_pathcoverage.tsv
all_samples_genefamilies_cpm.tsv
```

### 3.3 文件用途

`merged_metaphlan_species.tsv` 用于 species richness、effective species number、dominance、Top5SpeciesFraction、BA_Carrier_Balance、BA_Carrier_Richness 和 ButyrateDepletionBalance。

`all_samples_pathabundance_cpm_unstratified.tsv` 用于 pathway 总丰度、coverage-qualified universe、pathway-level abundance models 和 AttributedFraction 分母。

`all_samples_pathabundance_cpm_stratified.tsv` 用于 Pathway|Species contribution architecture，包括 ContributorRichness、FRI、TopContributorFraction、FunctionalStreamliningScore 和 ASTP。

`all_samples_pathcoverage.tsv` 用于过滤低覆盖 pathway，定义主 pathway universe。

`all_samples_genefamilies_cpm.tsv` 用于 GeneFamily_UNMAPPED_CPM、DetectedUniRef90 count、BA carrier taxon-stratified gene-family proxy，以及可选 targeted enzyme homolog screening。

---

## 四、从头重跑上游流程

### 4.1 软件和数据库

建议固定版本：

```text
fastp
KneadData
Bowtie2
MetaPhlAn 3
HUMAnN 3
pigz
SRA-tools
```

数据库：

```text
KneadData human genome Bowtie2 database
MetaPhlAn Bowtie2 database
HUMAnN ChocoPhlAn database
HUMAnN UniRef90 database
```

### 4.2 FASTQ 处理流程

```text
SRA download
→ fasterq-dump
→ pigz compression
→ fastp QC and adapter trimming
→ KneadData host decontamination
→ concatenate paired clean reads for MetaPhlAn/HUMAnN
→ MetaPhlAn species profiling
→ HUMAnN functional profiling
→ humann_renorm_table to CPM
→ humann_split_stratified_table
→ humann_join_tables
```

### 4.3 上游 QC

每个样本记录：

```text
raw reads
trimmed reads
host-removed reads
host contamination fraction
MetaPhlAn classified fraction if available
HUMAnN UNMAPPED
HUMAnN UNINTEGRATED
GeneFamily_UNMAPPED_CPM
number of detected species
number of detected UniRef90 gene families
number of detected pathways
```

剔除建议：

1. 严重低测序深度样本。
2. host contamination 极端异常样本。
3. HUMAnN UNMAPPED 或 UNINTEGRATED 极端异常样本。
4. metadata 缺失 group 的样本。

所有剔除必须预先记录，输出 `sample_exclusion_log.tsv`。

---

## 五、Stage 0：元数据与样本清单 QC

### 5.1 Group 映射

统一映射：

```text
centenarian / Centenarian / CE → Centenarian
elderly / older / Elderly / Older → Elderly
```

输出：

```text
00_manifest_qc/metadata_clean.tsv
00_manifest_qc/group_counts.tsv
00_manifest_qc/sample_overlap_report.tsv
```

### 5.2 样本交集

所有主分析只使用以下文件共有样本：

```text
metadata
MetaPhlAn species table
HUMAnN unstratified pathway table
HUMAnN stratified pathway table
HUMAnN pathcoverage table
HUMAnN gene family table
```

---

## 六、Stage 1：第一个问题——百岁老人菌群是扩张还是简化？

### 6.1 注意“丰度”的定义

shotgun metagenomics 通常不能直接证明粪便中总菌量或 absolute microbial load 下降，除非有 spike-in、qPCR、flow cytometry 或每克粪便 DNA/菌量校正。因此本 protocol 将“丰度下降”具体拆成：

1. species richness 下降；
2. effective species number 下降；
3. dominance / Top5SpeciesFraction 上升；
4. effective contributor species pool 下降；
5. pathway contributor richness 下降。

若需要证明绝对菌量下降，必须增加 qPCR 16S copy number、细菌总 DNA、flow cytometry 或 spike-in 定量模块。

### 6.2 Species-level metrics

对每个样本计算：

```text
SpeciesRichness = number of detected species
ShannonDiversity
EffectiveSpeciesNumber = exp(ShannonDiversity)
Dominance = max species relative abundance
Top5SpeciesFraction = sum of top 5 species relative abundance
SpeciesContractionScore = z(Dominance) + z(Top5SpeciesFraction) - z(SpeciesRichness) - z(EffectiveSpeciesNumber)
```

检测阈值：主分析可用 species abundance > 0；敏感性分析使用 > 1e-5、> 1e-4 或相对丰度 0.01%。

### 6.3 Primary model

```text
Score ~ Group
```

若有协变量：

```text
Score ~ Group + sex + BMI + batch + read_depth + medication + stool_consistency
```

最小敏感性模型：

```text
Score ~ Group + log1p(GeneFamily_UNMAPPED_CPM)
```

### 6.4 解释规则

若 `SpeciesRichness` 显著降低，则主线进入“物种简化”。

若 `SpeciesContractionScore` 只在 UNMAPPED 校正后显著，则写作“支持性证据”，不要把全局生态收缩夸大为唯一主结论。

---

## 七、Stage 2：Pathway 总丰度与 coverage-qualified universe

### 7.1 构建 pathway universe

主 universe：

```text
pathcoverage >= 0.5
unstratified pathway CPM > 0
at least 20% samples satisfy both conditions
exclude UNMAPPED, UNINTEGRATED, UNGROUPED
```

敏感性 universe：

```text
coverage >= 0.3
coverage >= 0.7
prevalence >= 10%
prevalence >= 30%
```

输出：

```text
01_pathway_universe/global_pathway_universe.tsv
01_pathway_universe/pathway_universe_diagnostic.tsv
```

### 7.2 Pathway-level abundance models

对每条 pathway 计算：

```text
prevalence by group
mean CPM by group
coverage by group
Group effect on log1p(CPM)
Group effect on detection/coverage if needed
```

模型：

```text
log1p(Pathway_CPM) ~ Group + optional covariates
```

多重检验使用 BH-FDR。

目的不是单纯寻找差异 pathway，而是为后续判断“哪些功能在全局简化背景下仍被保留或升高”。

---

## 八、Stage 3：Species–pathway contribution architecture

### 8.1 Effective species–pathway edge

对每个 sample-pathway-species edge，定义有效贡献边：

```text
pathway in global_pathway_universe
sample-level pathcoverage >= 0.5
unstratified pathway CPM > 0
species relative contribution >= 1%
stratified CPM contribution > nonzero stratified CPM P1
```

敏感性分析：

```text
relative contribution threshold = 0.005 / 0.01 / 0.02 / 0.05
absolute threshold = P1 / P5
coverage = 0.3 / 0.5 / 0.7
```

### 8.2 Sample-pathway metrics

对每个 sample-pathway：

```text
A_p = total attributed stratified contribution for pathway p
A_p,i = species i contribution to pathway p
p_i = A_p,i / sum_i A_p,i
ContributorRichness_p = count of effective contributor species
FRI_p = 1 - sum(p_i^2)
TopContributorFraction_p = max(p_i)
AttributedFraction_p = sum_i A_p,i / unstratified pathway abundance
```

注意：FRI 是 contribution diversity / redundancy-like architecture 指标，不等于真实生态补偿能力。

### 8.3 Sample-level summary metrics

对每个样本在 eligible pathways 上取均值或中位数：

```text
MeanContributorRichness
MeanFRI
MeanTopContributorFraction
NPathwaysWithContributionMetrics
FunctionalStreamliningScore = z(MeanTopContributorFraction) - z(MeanFRI) - z(MeanContributorRichness)
```

也可保留 pathway-level metrics 用于定位特定功能模块。

### 8.4 主模型

```text
MeanContributorRichness ~ Group + NPathwaysWithContributionMetrics
MeanFRI ~ Group + NPathwaysWithContributionMetrics
MeanTopContributorFraction ~ Group + NPathwaysWithContributionMetrics
FunctionalStreamliningScore ~ Group
```

敏感性：

```text
Score ~ Group + log1p(GeneFamily_UNMAPPED_CPM)
```

### 8.5 AttributedFraction 敏感性分析

重复计算 metrics：

```text
AttributedFraction >= 0.0
AttributedFraction >= 0.5
AttributedFraction >= 0.7
```

若三个阈值下均显示：

```text
ContributorRichness lower in Centenarian
FRI lower in Centenarian
TopContributorFraction higher in Centenarian
FunctionalStreamliningScore higher in Centenarian
```

则结论为：functional streamlining 不是 HUMAnN species attribution 不完整造成的假象。

---

## 九、Stage 4：老版 FRI / ASTP 结果的整合方式

### 9.1 GlobalFRI

GlobalFRI 按 Stage 3 的 sample-pathway FRI 聚合得到。旧结果中 Centenarian 低于 Elderly，应作为“全局冗余-like architecture 未增强”的证据。

报告：

```text
GlobalFRI group means
Group beta with 95% CI
HC3 robust p
permutation p
BH-FDR q
ContributorRichness attenuation percentage
threshold sensitivity
```

### 9.2 GlobalSurvivalAUC

ASTP 设置：

```text
random effective contributor species removal
n_repeats = 1000
removal step = 0.05
tau = 0.1 main; tau = 0.2 / 0.3 sensitivity
```

通路坍塌：

```text
remaining contribution / original contribution < tau
```

GlobalSurvivalAUC 只作为 species–pathway contribution architecture 的 simulation-based projection，不解释为真实生态扰动、抗生素响应或实际网络稳健性。

### 9.3 解释规则

若 GlobalFRI 和 GlobalSurvivalAUC 均 lower in Centenarian，则旧版网络稳健性假说被数据否定，但这不是失败；它恰好为新故事提供第一层逻辑：

> 百岁老人不是全局更冗余，而是全局 contribution architecture 更集中。

---

## 十、Stage 5：识别“被保护的特定功能生态位”

### 10.1 Protected niche 的定义

在全局精简化背景下，寻找满足以下条件的功能或生态位：

```text
Centenarian abundance/prevalence/coverage non-decreased or increased
AND global contribution architecture more streamlined
AND candidate carrier taxa or carrier gene-family proxy increased
```

这类功能不应称为“全局功能保护”，而应称为“selective preservation / selective enrichment”。

### 10.2 Pathway classification

对 pathway-level 结果分类：

```text
Class A: depleted pathways
Class B: preserved pathways: abundance not lower, prevalence not lower
Class C: enriched pathways: abundance higher in Centenarian
Class D: streamlined-preserved pathways: abundance preserved/enriched but contributor richness/FRI lower
Class E: carrier-associated pathways: BA carrier contribution fraction higher
```

输出：

```text
05_protected_niche/pathway_level_abundance_models.tsv
05_protected_niche/pathway_level_contribution_models.tsv
05_protected_niche/streamlined_preserved_pathways.tsv
05_protected_niche/carrier_associated_pathways.tsv
```

---

## 十一、Stage 6：胆汁酸相关 carrier ecology

### 11.1 背景锚点

既往日本百岁老人研究发现，百岁老人具有独特胆汁酸谱，包括 isoLCA、3-oxoLCA、alloLCA、3-oxoalloLCA 和 isoalloLCA 升高，并鉴定 Odoribacteraceae 等菌株参与 isoalloLCA 相关代谢；isoalloLCA 对多种革兰阳性病原菌具有强抑制作用。

本项目若没有直接测定胆汁酸代谢物，也没有 targeted homolog screen，则胆汁酸结果只能解释为 candidate carrier ecology proxy。

### 11.2 Candidate BA carrier taxa

主候选集合：

```text
Odoribacter
Alistipes
Parabacteroides
Clostridium scindens
Eggerthella lenta
```

可扩展候选：

```text
Odoribacteraceae
Bacteroides dorei
Bacteroides uniformis
Bacteroides thetaiotaomicron
Parabacteroides merdae
Parabacteroides distasonis
```

扩展集合必须做敏感性分析，不能事后选择显著结果。

### 11.3 BA_Carrier_Balance

使用 log-ratio balance：

```text
BA_Carrier_Balance = mean(log(carrier taxa + pseudo_count)) - mean(log(comparator taxa + pseudo_count))
```

Comparator 可以使用非 carrier 常见 species，需剔除过低检出 taxa 和明显技术噪音 taxa。

### 11.4 BA_Carrier_Richness

```text
BA_Carrier_Richness = number of detected candidate BA carrier taxa per sample
```

### 11.5 BA carrier taxon-stratified gene-family proxy

从 HUMAnN stratified gene-family table 中匹配由 candidate BA carrier taxa 贡献的 rows：

```text
BA_Carrier_TaxonStratifiedGeneFamilyCPMSum
BA_Carrier_TaxonStratifiedGeneFamilyDetectedCount
BA_Carrier_TaxonStratifiedGeneFamilyFraction
```

这些指标代表 carrier taxa 的 gene-family contribution signal，而不是具体胆汁酸酶基因丰度。

### 11.6 可选强化模块：targeted enzyme homolog screen

若希望把故事从 proxy 推进到机制候选，应单独增加 targeted homolog screen。目标包括：

```text
5AR-like genes
3β-HSDH-I / 3β-HSDH-II
5BR / baiCD
bai operon genes: baiA, baiB, baiCD, baiE, baiF, baiG, baiH, baiI
```

推荐方法：

```text
collect validated protein sequences from reference genomes/literature
DIAMOND blastx/blastp against predicted genes or UniRef mappings
identity >= 40%
coverage >= 70–80%
E-value <= 1e-5
species-stratified assignment if possible
```

输出应单独命名为：

```text
06b_targeted_bile_acid_homologs/
```

只有完成该模块后，才能写“bile-acid enzyme homolog signal”；仍不能直接写“isoalloLCA 生成量升高”，除非有代谢组数据。

---

## 十二、Stage 7：丁酸产生菌轴下降

### 12.1 Candidate butyrate producers

主集合：

```text
Faecalibacterium prausnitzii
Eubacterium rectale
Roseburia intestinalis
```

可扩展集合：

```text
Anaerobutyricum hallii / Eubacterium hallii
Roseburia hominis
Butyricicoccus pullicaecorum
Coprococcus spp.
```

### 12.2 ButyrateDepletionBalance

```text
ButyrateProducerBalance = mean(log(butyrate taxa + pseudo_count)) - mean(log(comparator taxa + pseudo_count))
```

若该值 lower in Centenarian，可写：

> butyrate-producer-associated balance is depleted in centenarians.

不要写：

> fecal butyrate concentration is lower

除非整合 SCFA 代谢组或粪便短链脂肪酸数据。

---

## 十三、Stage 8：整合评分与故事验证

### 13.1 三个核心维度

对每个样本构建三个维度：

```text
SpeciesSimplificationScore
FunctionalStreamliningScore
BA_DefenseCarrierScore
```

建议定义：

```text
SpeciesSimplificationScore = z(Dominance) + z(Top5SpeciesFraction) - z(SpeciesRichness) - z(EffectiveSpeciesNumber)

FunctionalStreamliningScore = z(MeanTopContributorFraction) - z(MeanFRI) - z(MeanContributorRichness)

BA_DefenseCarrierScore = z(BA_Carrier_Balance) + z(BA_Carrier_Richness) + z(BA_Carrier_TaxonStratifiedGeneFamilyCPMSum) + z(BA_Carrier_TaxonStratifiedGeneFamilyDetectedCount)
```

可选加入：

```text
ButyrateAxisShiftScore = - z(ButyrateProducerBalance)
```

### 13.2 组合模型

检验：

```text
BA_DefenseCarrierScore ~ Group + SpeciesSimplificationScore + FunctionalStreamliningScore + QC covariates
ButyrateAxisShiftScore ~ Group + QC covariates
FunctionalStreamliningScore ~ Group + SpeciesRichness + QC covariates
```

目的：区分“carrier 增强是否只是因为总体物种变化”与“在整体 streamlining 背景下仍有选择性增强”。

### 13.3 预期解释

若 Group 对 BA_DefenseCarrierScore 仍显著为正，即可写：

> 胆汁酸相关 carrier ecology 的增强不能完全由全局 species simplification 或技术 unmapped signal 解释。

---

## 十四、统计分析规范

### 14.1 主要模型

基础模型：

```text
Score ~ Group
```

主敏感性模型：

```text
Score ~ Group + log1p(GeneFamily_UNMAPPED_CPM)
```

若元数据可用，完整模型：

```text
Score ~ Group + sex + BMI + batch + sequencing_depth + medication + stool_consistency + residence + diet_proxy
```

### 14.2 Robust SE 与 permutation

连续指标使用 OLS + HC3 robust standard errors。

主要 sample-level endpoints 使用 group-label permutation：

```text
n_permutations = 1000 or 10000
seed fixed
```

### 14.3 多重检验

对以下 family 分别做 BH-FDR：

```text
species ecology endpoints
contribution architecture endpoints
BA carrier endpoints
butyrate endpoints
pathway-level models
targeted homolog models
```

### 14.4 效应量报告

每个 endpoint 必须报告：

```text
mean/median by group
difference or beta
95% CI
p value
BH-FDR q value
permutation p if applicable
sensitivity result direction
```

---

## 十五、主要终点和次要终点

### 15.1 Primary endpoints

```text
SpeciesRichness
MeanContributorRichness
MeanFRI
MeanTopContributorFraction
FunctionalStreamliningScore
BA_Carrier_Balance
BA_Carrier_TaxonStratifiedGeneFamilyCPMSum
ButyrateDepletionBalance
```

### 15.2 Secondary endpoints

```text
EffectiveSpeciesNumber
SpeciesContractionScore
GlobalFRI
GlobalSurvivalAUC
BA_Carrier_Richness
BA_Carrier_TaxonStratifiedGeneFamilyDetectedCount
NPathwaysWithContributionMetrics
AttributedFraction sensitivity endpoints
```

### 15.3 Exploratory endpoints

```text
pathway-level streamlined-preserved modules
targeted bile-acid homologs
carrier dependency simulation
external cohort validation
network FCAN topology, only if used as exploratory
```

---

## 十六、图表设计

### Figure 1. Study design and conceptual model

展示：

```text
FASTQ → MetaPhlAn/HUMAnN → species ecology → contribution architecture → BA carrier proxy → butyrate axis → final model
```

并画出分叉逻辑：

```text
Does centenarian microbiome expand or simplify?
If expand → redundancy branch
If simplify → streamlining + selective niche branch
```

### Figure 2. Species simplification

Panels：

```text
A. SpeciesRichness
B. EffectiveSpeciesNumber
C. Dominance
D. Top5SpeciesFraction
E. SpeciesContractionScore
```

### Figure 3. Functional streamlining

Panels：

```text
A. MeanContributorRichness
B. MeanFRI
C. MeanTopContributorFraction
D. FunctionalStreamliningScore
E. GlobalFRI as supporting legacy endpoint
```

### Figure 4. AttributedFraction sensitivity

Panels：

```text
ContributorRichness / FRI / TopContributorFraction / FunctionalStreamliningScore across thresholds 0.0, 0.5, 0.7
```

### Figure 5. BA carrier ecology and butyrate axis

Panels：

```text
A. BA_Carrier_Balance
B. BA_Carrier_Richness
C. BA_Carrier_TaxonStratifiedGeneFamilyCPMSum
D. BA_Carrier_TaxonStratifiedGeneFamilyDetectedCount
E. ButyrateDepletionBalance
```

### Figure 6. Integrated ecological model

展示：

```text
global species contraction
→ functional streamlining
→ selective BA carrier enrichment
→ butyrate-producer depletion
```

### Supplementary Figures

```text
S1. QC metrics and UNMAPPED adjustment
S2. threshold sensitivity for GlobalFRI
S3. tau sensitivity for GlobalSurvivalAUC
S4. pathway-level streamlined-preserved modules
S5. targeted homolog screen if performed
```

---

## 十七、结果解释边界

### 17.1 可以写

```text
Centenarian gut microbiomes showed reduced species richness.
Centenarians showed functional streamlining of pathway contribution architecture.
Global redundancy-like architecture was lower rather than higher in centenarians.
Bile-acid-associated candidate carrier taxa and their taxon-stratified gene-family signals were selectively enriched.
Butyrate-producer-associated balance was depleted.
These findings are consistent with selective preservation of candidate defensive metabolic niches under global ecological streamlining.
```

### 17.2 不能写

```text
Centenarians have higher global functional redundancy.
Centenarian microbiomes are globally more robust.
isoalloLCA biosynthesis capacity is increased.
5AR / 3β-HSDH / bai genes are increased.
BA carrier ecology causes longevity.
Butyrate concentration is lower.
Total bacterial biomass is lower.
```

除非增加相应的 targeted homolog、代谢组、绝对定量或纵向/实验验证。

---

## 十八、建议输出目录

```text
project_root/
  00_manifest_qc/
  01_species_ecology/
  02_pathway_universe/
  03_contribution_architecture/
  04_attributed_fraction_sensitivity/
  05_legacy_fri_astp/
  06_bile_acid_carrier_proxy/
  06b_targeted_bile_acid_homologs_optional/
  07_butyrate_axis/
  08_integrated_scores/
  09_statistics/
  10_figures/
  11_final_tables/
  logs/
  scripts/
```

---

## 十九、最终摘要模板

### 中文

本研究基于 208 个日本健康老人/百岁老人 shotgun metagenomic 样本，使用固定 MetaPhlAn3–HUMAnN3 注释体系，从物种组成、pathway contribution architecture、胆汁酸相关 carrier ecology 和丁酸产生菌轴四个层面系统重建极端长寿相关肠道微生态。结果显示，百岁老人组并未表现为更高的全局功能冗余或更高的模拟物种丢失生存能力；相反，其 species richness 下降，pathway contributor richness 和 FRI 降低，top contributor dominance 升高，提示全局功能承载结构发生精简化。在这种精简化背景下，胆汁酸相关候选 carrier taxa 及其 taxon-stratified gene-family signal 显著增强，而丁酸产生菌相关 balance 显著下降。整体结果支持“全局生态精简化 + 特定防御性 carrier 生态位选择性增强”的高龄适应型肠道微生态模型。

### English

Using 208 shotgun metagenomic profiles from Japanese centenarians and elderly controls, this study reconstructs centenarian-associated gut microbial ecology across species composition, species-stratified pathway contribution architecture, bile-acid-associated carrier ecology, and butyrate-producer balance. Centenarian microbiomes did not show globally increased functional redundancy or higher simulated species-loss survival. Instead, they exhibited reduced species richness, lower pathway contributor richness and FRI, and higher top-contributor dominance, indicating functional streamlining of pathway contribution architecture. Against this streamlined background, bile-acid-associated candidate carrier taxa and their taxon-stratified gene-family signals were selectively enriched, whereas butyrate-producer-associated balance was depleted. These findings support a model of global ecological streamlining coupled with selective preservation or enrichment of candidate defensive carrier niches in extreme longevity.