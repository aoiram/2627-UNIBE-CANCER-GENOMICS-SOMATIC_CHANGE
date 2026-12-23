#!/usr/bin/env bash
# Central configuration for the somatic SV, CNV, purity/ploidy, and clonality pipeline.

# Project paths
PROJECT_DIR="${PROJECT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
WORK_DIR="${PROJECT_DIR}/work"
RESULTS_DIR="${PROJECT_DIR}/results"
LOGS_DIR="${PROJECT_DIR}/logs"
LOCAL_CONTAINERS_DIR="${PROJECT_DIR}/containers"

# Course and cluster shared paths
COURSE_DIR="/data/courses/cancergenomics/2026"
BAM_DIR="${COURSE_DIR}/bam"
FACETS_DATA_DIR="${COURSE_DIR}/facets"
COURSE_CONTAINERS_DIR="${COURSE_DIR}/containers"
IBU_CONTAINERS_DIR="/containers/apptainer"
SNV_VCF_DIR="${COURSE_DIR}/VEP/input/Panagiotis_Chouvardas_2026"

# Sample metadata (ERP147586: T2N0M0 primary tongue tumor and matched normal)
PATIENT_ID="ERP147586_tongue"
TUMOR_ID="AD2881"
NORMAL_ID="AD2882"
PAIR_ID="${TUMOR_ID}__${NORMAL_ID}"

# Input files
RAW_TUMOR_BAM="${BAM_DIR}/${TUMOR_ID}.recal.bam"
RAW_TUMOR_BAI="${BAM_DIR}/${TUMOR_ID}.recal.bai"
RAW_NORMAL_BAM="${BAM_DIR}/${NORMAL_ID}.recal.bam"
RAW_NORMAL_BAI="${BAM_DIR}/${NORMAL_ID}.recal.bai"
FACETS_PILEUP="${FACETS_DATA_DIR}/${PAIR_ID}.snp_pileup.gz"
# Leave SNV_VCF empty to auto-detect the VCF inside SNV_VCF_DIR (e.g. AD2881.PASS.vcf.gz), or set an explicit path
SNV_VCF=""

# Reference genome FASTA (must have a .fai index; auto-searched under COURSE_DIR if missing)
REF_FASTA="${COURSE_DIR}/references/Homo_sapiens_assembly38.fasta"
GENOME_BUILD="hg38"

# Execution backend for auxiliary tools (samtools, bcftools, R, pyclone-vi): "apptainer" or "module"
EXEC_BACKEND="apptainer"
APPTAINER_BIN="apptainer"
APPTAINER_BIND="/data,${PROJECT_DIR}"

# Course containers (Apptainer)
DELLY_SIF="${COURSE_CONTAINERS_DIR}/delly.sif"
MANTA_SIF="${COURSE_CONTAINERS_DIR}/manta_1.6.0.sif"
FACETS_SIF="${COURSE_CONTAINERS_DIR}/facets-suite-dev.img"
WALLY_SIF="${COURSE_CONTAINERS_DIR}/wally.sif"

# Auxiliary tool containers (used when EXEC_BACKEND="apptainer"; pulled into LOCAL_CONTAINERS_DIR if absent)
SAMTOOLS_SIF="${LOCAL_CONTAINERS_DIR}/samtools_1.20.sif"
SAMTOOLS_URI="docker://quay.io/biocontainers/samtools:1.20--h50ea8bc_0"
BCFTOOLS_SIF="${LOCAL_CONTAINERS_DIR}/bcftools_1.20.sif"
BCFTOOLS_URI="docker://quay.io/biocontainers/bcftools:1.20--h8b25389_0"
PYCLONE_SIF="${LOCAL_CONTAINERS_DIR}/pyclone-vi_0.1.6.sif"
PYCLONE_URI="docker://quay.io/biocontainers/pyclone-vi:0.1.6--pyhdfd78af_0"
R_SIF="${FACETS_SIF}"
PYTHON_SIF="${PYCLONE_SIF}"

# Environment module names (used when EXEC_BACKEND="module"; check versions via `module spider <tool>`)
SAMTOOLS_MODULE="SAMtools"
BCFTOOLS_MODULE="BCFtools"
R_MODULE="R"
PYTHON_MODULE="Python"

# SLURM defaults
SLURM_PARTITION="pibu_el8"
SLURM_ACCOUNT="class-407009-ws-2026"
# Set reservation only during active class window (e.g. "class-407009-2026-12-17"), otherwise leave empty
SLURM_RESERVATION=""
SLURM_NODES=1
SLURM_MAIL_USER="mario.amos@students.unibe.ch"
SLURM_MAIL_TYPE="BEGIN,END,FAIL"

# Per-step SLURM resources
CHECK_CPUS=2
CHECK_MEM="8G"
CHECK_TIME="00:30:00"

DELLY_CPUS=6
DELLY_MEM="48G"
DELLY_TIME="04:00:00"

MANTA_CPUS=6
MANTA_MEM="48G"
MANTA_TIME="03:00:00"

COMPARE_CPUS=4
COMPARE_MEM="16G"
COMPARE_TIME="01:00:00"

FACETS_CPUS=4
FACETS_MEM="32G"
FACETS_TIME="02:00:00"

CLONALITY_CPUS=4
CLONALITY_MEM="16G"
CLONALITY_TIME="01:30:00"

# Output directories per step
STAGED_BAM_DIR="${WORK_DIR}/bam"
DELLY_OUT_DIR="${RESULTS_DIR}/01_delly"
MANTA_OUT_DIR="${RESULTS_DIR}/02_manta"
SV_COMPARE_OUT_DIR="${RESULTS_DIR}/03_sv_comparison"
WALLY_OUT_DIR="${SV_COMPARE_OUT_DIR}/wally_plots"
FACETS_OUT_DIR="${RESULTS_DIR}/04_facets"
CLONALITY_OUT_DIR="${RESULTS_DIR}/05_clonality"

# Step 01: Delly parameters
DELLY_SUBCMD="sr"
# Optional exclude regions BED file (leave empty if none)
DELLY_EXCL_BED=""
DELLY_PASS_ONLY=true

# Step 02: Manta parameters
# Set true for WES/panels (--exome), false for WGS
MANTA_EXOME=false
MANTA_CLEAN_RUN=true
# Restrict Manta to primary chromosomes (chr1-22, chrX, chrY) to skip >3,000 GRCh38 alt/decoy/HLA contigs
MANTA_PRIMARY_CHROMS_ONLY=true

# Step 03: SV comparison & Wally visualization parameters
SV_MATCH_WINDOW_BP=500
SV_MIN_LEN_BP=50
WALLY_TOP_N=15
WALLY_PAD_BP=1000
WALLY_MAX_SPAN_BP=25000

# Step 04: FACETS parameters (WGS defaults: purity cval 1000, hisens cval 500; for WES use ~300 and ~150)
FACETS_SEED=42
FACETS_NDEPTH=35
FACETS_HET_THRESH=0.25
FACETS_SNP_NBHD=250
FACETS_PURITY_CVAL=1000
FACETS_HISENS_CVAL=500
FACETS_MIN_NHET=15
FACETS_RUN_SUITE_WRAPPER=true

# Step 05: Clonality / PyClone-VI parameters
CLONALITY_PASS_ONLY=true
CLONALITY_SNV_ONLY=true
CLONALITY_AUTOSOMES_ONLY=true
CLONALITY_MIN_DEPTH=20
CLONALITY_MIN_ALT=3
CLONALITY_MAX_CLUSTERS=10
CLONALITY_NUM_RESTARTS=50
CLONALITY_DIST="beta-binomial"
