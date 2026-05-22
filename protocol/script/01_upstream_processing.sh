#!/usr/bin/env bash

###############################################################################
# 0. Project root and directory structure
###############################################################################

ROOT=/spaces/stool_metagenomics

mkdir -p ${ROOT}/{protocol,database,data,results,log,tmp}
mkdir -p ${ROOT}/protocol/{resource,script,notes}
mkdir -p ${ROOT}/database/{kneaddata_db,metaphlan,chocophlan,uniref}
mkdir -p ${ROOT}/data/{sra,fastq_raw,fastq_qc,fastp_report,kneaddata,metaphlan_input}
mkdir -p ${ROOT}/results/{metaphlan,humann,joined_tables,reboot_analysis,figures,reports}
mkdir -p ${ROOT}/log/{install,database,download,fasterq_dump,fastp,kneaddata,metaphlan,humann,join_tables}


###############################################################################
# 1. Micromamba environment
###############################################################################

micromamba create -n stool_metagenomics \
  -c bioconda -c conda-forge \
  fastp \
  kneaddata \
  bowtie2 \
  metaphlan=3 \
  humann=3 \
  pigz \
  sra-tools \
  wget \
  axel \
  -y

micromamba activate stool_metagenomics

# 记录软件版本
fastp --version              >  ${ROOT}/log/install/software_versions.txt 2>&1
kneaddata --version          >> ${ROOT}/log/install/software_versions.txt 2>&1
bowtie2 --version            >> ${ROOT}/log/install/software_versions.txt 2>&1
metaphlan --version          >> ${ROOT}/log/install/software_versions.txt 2>&1
humann --version             >> ${ROOT}/log/install/software_versions.txt 2>&1
prefetch --version           >> ${ROOT}/log/install/software_versions.txt 2>&1
fasterq-dump --version       >> ${ROOT}/log/install/software_versions.txt 2>&1
pigz --version               >> ${ROOT}/log/install/software_versions.txt 2>&1


###############################################################################
# 2. Database download
###############################################################################

# 2.1 KneadData human genome Bowtie2 database
kneaddata_database \
  --download human_genome bowtie2 ${ROOT}/database/kneaddata_db \
  > ${ROOT}/log/database/kneaddata_database.log 2>&1

# 2.2 MetaPhlAn database
metaphlan \
  --install \
  --bowtie2db ${ROOT}/database/metaphlan \
  > ${ROOT}/log/database/metaphlan_database.log 2>&1

# 2.3 HUMAnN ChocoPhlAn database
humann_databases \
  --download chocophlan full ${ROOT}/database/chocophlan \
  > ${ROOT}/log/database/humann_chocophlan.log 2>&1

# 2.4 HUMAnN UniRef90 diamond database
humann_databases \
  --download uniref uniref90_diamond ${ROOT}/database/uniref \
  > ${ROOT}/log/database/humann_uniref90.log 2>&1

# 2.5 备用下载源
# 如果 HUMAnN 官方数据库下载不稳定，可使用备用源下载后手动解压到对应目录。
#
# cd ${ROOT}/database
#
# wget -c ftp://download.nmdc.cn/tools/meta/humann3/full_chocophlan.v201901_v31.tar.gz \
#   > ${ROOT}/log/database/download_chocophlan_backup.log 2>&1
#
# wget -c ftp://download.nmdc.cn/tools/meta/humann3/uniref90_annotated_v201901b_full.tar.gz \
#   > ${ROOT}/log/database/download_uniref_backup.log 2>&1
#
# tar xvzf full_chocophlan.v201901_v31.tar.gz -C ${ROOT}/database/chocophlan/
# tar xvzf uniref90_annotated_v201901b_full.tar.gz -C ${ROOT}/database/uniref/


###############################################################################
# 3. Resource files
###############################################################################

# 需要准备两个核心 resource 文件：
#
# ${ROOT}/protocol/resource/sample_metadata.tsv
# ${ROOT}/protocol/resource/sra_accessions_208.txt
#
# sample_metadata.tsv 至少包含：
# sample_id    group
#
# group 统一为：
# Centenarian
# Elderly
#
# sra_accessions_208.txt 每行一个 SRR accession。


###############################################################################
# 4. SRA download
###############################################################################

# 根据 accession 列表下载 SRA 文件。
# 输出目录：${ROOT}/data/sra
# 日志：${ROOT}/log/download/prefetch.log

prefetch \
  --option-file ${ROOT}/protocol/resource/sra_accessions_208.txt \
  --output-directory ${ROOT}/data/sra \
  > ${ROOT}/log/download/prefetch.log 2>&1


###############################################################################
# 5. Convert SRA to FASTQ
###############################################################################

# 使用 fasterq-dump 将 .sra 转为 fastq。
# 输出目录：${ROOT}/data/fastq_raw
# 日志：${ROOT}/log/fasterq_dump/fasterq_dump.log

fasterq-dump \
  ${ROOT}/data/sra/*/*.sra \
  --threads 32 \
  --outdir ${ROOT}/data/fastq_raw \
  > ${ROOT}/log/fasterq_dump/fasterq_dump.log 2>&1

# 并行压缩 FASTQ。
pigz \
  -p 64 \
  ${ROOT}/data/fastq_raw/*.fastq \
  > ${ROOT}/log/fasterq_dump/pigz_fastq_raw.log 2>&1


###############################################################################
# 6. Read-level QC with fastp
###############################################################################

# 输入：
#   ${ROOT}/data/fastq_raw/${S}_1.fastq.gz
#   ${ROOT}/data/fastq_raw/${S}_2.fastq.gz
#
# 输出：
#   ${ROOT}/data/fastq_qc/${S}_1.trimmed.fastq.gz
#   ${ROOT}/data/fastq_qc/${S}_2.trimmed.fastq.gz
#
# QC report：
#   ${ROOT}/data/fastp_report/${S}.fastp.html
#   ${ROOT}/data/fastp_report/${S}.fastp.json

FASTQ_RAW_DIR=${ROOT}/data/fastq_raw
FASTQ_QC_DIR=${ROOT}/data/fastq_qc
FASTP_REPORT_DIR=${ROOT}/data/fastp_report
THREADS=32

# 示例：单个样本
S=SRR15051205

fastp \
  -i ${FASTQ_RAW_DIR}/${S}_1.fastq.gz \
  -I ${FASTQ_RAW_DIR}/${S}_2.fastq.gz \
  -o ${FASTQ_QC_DIR}/${S}_1.trimmed.fastq.gz \
  -O ${FASTQ_QC_DIR}/${S}_2.trimmed.fastq.gz \
  --detect_adapter_for_pe \
  --length_required 50 \
  -h ${FASTP_REPORT_DIR}/${S}.fastp.html \
  -j ${FASTP_REPORT_DIR}/${S}.fastp.json \
  -w ${THREADS} \
  > ${ROOT}/log/fastp/${S}.fastp.log 2>&1

# 批量运行时，可将 S 替换为 sample list 中的每个 SRR。


###############################################################################
# 7. Host read removal with KneadData
###############################################################################

# 输入：
#   fastp trimmed paired FASTQ
#
# 输出：
#   ${ROOT}/data/kneaddata/${S}/${S}_paired_1.fastq
#   ${ROOT}/data/kneaddata/${S}/${S}_paired_2.fastq
#
# 注意：
#   这里使用 --bypass-trim，因为前一步已经用 fastp 做过 trimming。

S=SRR15051205

kneaddata \
  --input1 ${ROOT}/data/fastq_qc/${S}_1.trimmed.fastq.gz \
  --input2 ${ROOT}/data/fastq_qc/${S}_2.trimmed.fastq.gz \
  --reference-db ${ROOT}/database/kneaddata_db \
  --output ${ROOT}/data/kneaddata/${S} \
  --output-prefix ${S} \
  --bypass-trim \
  --threads 48 \
  --processes 2 \
  > ${ROOT}/log/kneaddata/${S}.kneaddata.log 2>&1


###############################################################################
# 8. Prepare MetaPhlAn input
###############################################################################

# MetaPhlAn 可以使用合并后的 clean FASTQ。
# 将 KneadData 的 paired_1 和 paired_2 合并为一个 concat fastq。

S=SRR15051205

cat \
  ${ROOT}/data/kneaddata/${S}/${S}_paired_1.fastq \
  ${ROOT}/data/kneaddata/${S}/${S}_paired_2.fastq \
  > ${ROOT}/data/metaphlan_input/${S}.paired.clean.concat.fastq

pigz \
  -p 32 \
  ${ROOT}/data/metaphlan_input/${S}.paired.clean.concat.fastq \
  > ${ROOT}/log/metaphlan/${S}.concat_pigz.log 2>&1


###############################################################################
# 9. MetaPhlAn3 species profiling
###############################################################################

# 输入：
#   ${ROOT}/data/metaphlan_input/${S}.paired.clean.concat.fastq.gz
#
# 输出：
#   ${ROOT}/results/metaphlan/${S}/${S}_profile.tsv
#   ${ROOT}/results/metaphlan/${S}/${S}_bowtie2out.bz2

S=SRR15051205

mkdir -p ${ROOT}/results/metaphlan/${S}

metaphlan \
  ${ROOT}/data/metaphlan_input/${S}.paired.clean.concat.fastq.gz \
  --input_type fastq \
  --bowtie2db ${ROOT}/database/metaphlan \
  --nproc 16 \
  --bowtie2out ${ROOT}/results/metaphlan/${S}/${S}_bowtie2out.bz2 \
  -o ${ROOT}/results/metaphlan/${S}/${S}_profile.tsv \
  > ${ROOT}/log/metaphlan/${S}.metaphlan.log 2>&1


###############################################################################
# 10. Merge MetaPhlAn profiles
###############################################################################

# 合并所有样本的 MetaPhlAn profile。
# 最终物种表用于：
#   SpeciesRichness
#   EffectiveSpeciesNumber
#   Dominance
#   Top5SpeciesFraction
#   BA_Carrier_Balance
#   ButyrateDepletionBalance

merge_metaphlan_tables.py \
  ${ROOT}/results/metaphlan/*/*_profile.tsv \
  > ${ROOT}/results/joined_tables/merged_metaphlan.tsv

# 仅保留 species-level annotation。
grep -E "s__|clade_name" \
  ${ROOT}/results/joined_tables/merged_metaphlan.tsv \
  > ${ROOT}/results/joined_tables/merged_metaphlan_species.tsv


###############################################################################
# 11. HUMAnN3 functional profiling
###############################################################################

# 输入：
#   MetaPhlAn clean concat FASTQ
#   对应的 MetaPhlAn profile
#
# 输出：
#   genefamilies.tsv
#   pathabundance.tsv
#   pathcoverage.tsv
#
# 注意：
#   HUMAnN 结果必须保留 stratified 信息，因为后续 FRI / contributor richness /
#   top contributor fraction / functional streamlining 都依赖 Pathway|Species。

S=SRR15051205

mkdir -p ${ROOT}/results/humann/${S}

humann \
  --input ${ROOT}/data/metaphlan_input/${S}.paired.clean.concat.fastq.gz \
  --input-format fastq \
  --output ${ROOT}/results/humann/${S} \
  --output-basename ${S} \
  --taxonomic-profile ${ROOT}/results/metaphlan/${S}/${S}_profile.tsv \
  --nucleotide-database ${ROOT}/database/chocophlan \
  --protein-database ${ROOT}/database/uniref \
  --threads 32 \
  > ${ROOT}/log/humann/${S}.humann.log 2>&1

# 删除 HUMAnN 临时目录，节省空间。
rm -rf ${ROOT}/results/humann/${S}/${S}_humann_temp


###############################################################################
# 12. HUMAnN normalization and stratified split
###############################################################################

S=SRR15051205

mkdir -p ${ROOT}/results/humann/${S}/log

# Gene families CPM
humann_renorm_table \
  --input ${ROOT}/results/humann/${S}/${S}_genefamilies.tsv \
  --units cpm \
  --output ${ROOT}/results/humann/${S}/${S}_genefamilies_cpm.tsv \
  > ${ROOT}/results/humann/${S}/log/${S}_genefamilies_cpm.log 2>&1

# Pathway abundance CPM
humann_renorm_table \
  --input ${ROOT}/results/humann/${S}/${S}_pathabundance.tsv \
  --units cpm \
  --output ${ROOT}/results/humann/${S}/${S}_pathabundance_cpm.tsv \
  > ${ROOT}/results/humann/${S}/log/${S}_pathabundance_cpm.log 2>&1

# Split stratified / unstratified pathway abundance
humann_split_stratified_table \
  --input ${ROOT}/results/humann/${S}/${S}_pathabundance_cpm.tsv \
  --output ${ROOT}/results/humann/${S}/pathabundance_split \
  > ${ROOT}/results/humann/${S}/log/${S}_pathabundance_split.log 2>&1


###############################################################################
# 13. Join HUMAnN tables
###############################################################################

# 13.1 Join gene families CPM
humann_join_tables \
  --input ${ROOT}/results/humann/ \
  --output ${ROOT}/results/joined_tables/all_samples_genefamilies_cpm.tsv \
  --file_name genefamilies_cpm.tsv \
  --search-subdirectories \
  > ${ROOT}/log/join_tables/join_genefamilies_cpm.log 2>&1


# 13.2 Join stratified pathway abundance
mkdir -p ${ROOT}/tmp/join_input_pathabundance_stratified

cp ${ROOT}/results/humann/*/pathabundance_split/*_pathabundance_cpm_stratified.tsv \
   ${ROOT}/tmp/join_input_pathabundance_stratified/

humann_join_tables \
  --input ${ROOT}/tmp/join_input_pathabundance_stratified/ \
  --output ${ROOT}/results/joined_tables/all_samples_pathabundance_cpm_stratified.tsv \
  --file_name pathabundance_cpm_stratified.tsv \
  > ${ROOT}/log/join_tables/join_pathabundance_cpm_stratified.log 2>&1

rm -rf ${ROOT}/tmp/join_input_pathabundance_stratified


# 13.3 Join unstratified pathway abundance
mkdir -p ${ROOT}/tmp/join_input_pathabundance_unstratified

cp ${ROOT}/results/humann/*/pathabundance_split/*_pathabundance_cpm_unstratified.tsv \
   ${ROOT}/tmp/join_input_pathabundance_unstratified/

humann_join_tables \
  --input ${ROOT}/tmp/join_input_pathabundance_unstratified/ \
  --output ${ROOT}/results/joined_tables/all_samples_pathabundance_cpm_unstratified.tsv \
  --file_name pathabundance_cpm_unstratified.tsv \
  > ${ROOT}/log/join_tables/join_pathabundance_cpm_unstratified.log 2>&1

rm -rf ${ROOT}/tmp/join_input_pathabundance_unstratified


# 13.4 Join pathway coverage
mkdir -p ${ROOT}/tmp/join_input_pathcoverage

cp ${ROOT}/results/humann/*/*_pathcoverage.tsv \
   ${ROOT}/tmp/join_input_pathcoverage/

humann_join_tables \
  --input ${ROOT}/tmp/join_input_pathcoverage/ \
  --output ${ROOT}/results/joined_tables/all_samples_pathcoverage.tsv \
  --file_name pathcoverage.tsv \
  > ${ROOT}/log/join_tables/join_pathcoverage.log 2>&1

rm -rf ${ROOT}/tmp/join_input_pathcoverage


###############################################################################
# 14. Final expected joined tables
###############################################################################

# 后续新版 reboot 分析应从以下文件开始：
#
# ${ROOT}/protocol/resource/sample_metadata.tsv
#
# ${ROOT}/results/joined_tables/merged_metaphlan_species.tsv
#
# ${ROOT}/results/joined_tables/all_samples_pathabundance_cpm_unstratified.tsv
#
# ${ROOT}/results/joined_tables/all_samples_pathabundance_cpm_stratified.tsv
#
# ${ROOT}/results/joined_tables/all_samples_pathcoverage.tsv
#
# ${ROOT}/results/joined_tables/all_samples_genefamilies_cpm.tsv
#
# 这些文件分别对应：
#
# metadata:
#   分组信息，Centenarian vs Elderly
#
# merged_metaphlan_species.tsv:
#   物种生态结构、BA carrier taxa、butyrate taxa
#
# pathabundance unstratified:
#   pathway 总丰度、UNMAPPED / UNINTEGRATED 技术指标
#
# pathabundance stratified:
#   Pathway|Species contributor architecture
#
# pathcoverage:
#   pathway universe 过滤
#
# genefamilies CPM:
#   GeneFamily_UNMAPPED_CPM 和 BA carrier taxon-stratified gene-family proxy


###############################################################################
# 15. Minimal sanity checks
###############################################################################

# 样本数检查
wc -l ${ROOT}/protocol/resource/sra_accessions_208.txt

# SRA 文件数
find ${ROOT}/data/sra -name "*.sra" | wc -l

# raw FASTQ 文件数
ls ${ROOT}/data/fastq_raw/*.fastq.gz | wc -l

# fastp 输出文件数
ls ${ROOT}/data/fastq_qc/*.trimmed.fastq.gz | wc -l

# MetaPhlAn profile 数
ls ${ROOT}/results/metaphlan/*/*_profile.tsv | wc -l

# HUMAnN pathabundance 文件数
ls ${ROOT}/results/humann/*/*_pathabundance.tsv | wc -l

# joined tables 检查
ls -lh ${ROOT}/results/joined_tables/