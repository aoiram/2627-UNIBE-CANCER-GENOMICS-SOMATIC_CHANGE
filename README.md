# UNIBE - Cancer Genomics - Mario Amos - Somatic Structural Variation, CNV, Purity/Ploidy, and Clonality Analysis

Practical pipeline for the **Cancer Genomics** course at the University of Bern (PD Dr. Panagiotis Chouvardas).

## Context and Purpose

Solid tumors exhibit chromosomal instability ranging from focal structural rearrangements to aneuploidy, confounded in bulk sequencing by normal stromal/immune admixture (tumor purity), baseline genome state (ploidy), and subclonal heterogeneity.

This repository analyzes paired tumor-normal whole-genome sequencing data from a clinically early-stage (`T2N0M0`) tongue squamous cell carcinoma patient (ENA accession `ERP147586`):

| Sample ID | Tissue | Role | Course Data Path |
| :--- | :--- | :--- | :--- |
| `AD2881` | Primary tongue tumor | Tumor | `/data/courses/cancergenomics/2026/bam/AD2881.recal.bam` |
| `AD2882` | Paired adjacent tongue tissue | Matched normal | `/data/courses/cancergenomics/2026/bam/AD2882.recal.bam` |

The workflow addresses four analytical objectives:
1. **Somatic SV discovery**: Paired-end and split-read structural variant calling with **Delly** and **Manta**, followed by somatic filtering and caller concordance analysis.
2. **Breakpoint visualization**: Automated read-level paired tumor/normal alignment plots with **Wally** and candidate BED tracks for **IGV**.
3. **Purity, ploidy, and allele-specific CNVs**: Joint bivariate segmentation of read-depth log-ratio (`Log2R`) and B-allele log-odds ratio (`logOR`) with **FACETS** / **facets-suite**.
4. **Tumor heterogeneity and clonality (bonus)**: Integration of somatic SNV read counts with FACETS allele-specific copy numbers (`major_cn`, `minor_cn`) and tumor purity to infer Cancer Cell Fractions (CCF) and subclonal clusters via **PyClone-VI**.

## Repository Structure

```text
.
├── data/pptx/             # Course lecture and practical slides
├── src/                   # Pipeline configuration, SLURM jobs, and analysis scripts
│   ├── config.sh          # Single configuration file for all paths, containers, and parameters
│   ├── submit_pipeline.sh # Master launcher (SLURM dependency graph or local execution)
│   ├── lib/utils.sh       # Shared execution, BAM staging, and validation helpers
│   ├── jobs/              # Numbered SLURM batch scripts (00 to 05)
│   ├── scripts/           # R and Python post-processing, FACETS, and clonality scripts
│   └── README.md          # Detailed step-by-step code and output documentation
├── containers/            # Auto-pulled auxiliary Apptainer images (gitignored)
├── work/                  # Staged BAM/BAI symlinks and scratch files (gitignored)
├── results/               # Structured outputs per pipeline step (gitignored)
├── logs/                  # SLURM stdout/stderr job logs
└── report/                # LaTeX report source and figures
```

## Installation and Environment (IBU Cluster)

All heavy computation runs on the IBU SLURM cluster (`pibu_el8` partition, account `class-407009-ws-2026`). No manual compilation is required.

### Apptainer Mode (Recommended Default)

`EXEC_BACKEND="apptainer"` in `src/config.sh` uses:
- Course containers in `/data/courses/cancergenomics/2026/containers/`: `delly.sif`, `manta_1.6.0.sif`, `facets-suite-dev.img`, `wally.sif`.
- Shared IBU containers in `/containers/apptainer/` when present, or automatic one-time `apptainer pull` into `./containers/` for auxiliary tools (`samtools`, `bcftools`, `pyclone-vi`).

Run the environment check once on the IBU login node so any missing auxiliary `.sif` images are cached before compute jobs run:

```bash
./src/submit_pipeline.sh --local check
```

### Environment Module Alternative

To use cluster modules for auxiliary tools (`samtools`, `bcftools`, `R`, `python3`) instead of Apptainer images:

1. Check available module versions on IBU:
   ```bash
   module spider samtools
   module spider bcftools
   module spider R
   ```
2. Set `EXEC_BACKEND="module"` and update `SAMTOOLS_MODULE`, `BCFTOOLS_MODULE`, `R_MODULE`, and `PYTHON_MODULE` in `src/config.sh`. Course-provided `.sif` images are still used for Delly, Manta, Wally, and FACETS.

### Optional Local Tools

- **IGV Desktop**: Download `results/01_delly/*.pass.vcf.gz`, `results/02_manta/*.pass.vcf.gz`, and `results/03_sv_comparison/*.igv_regions.bed` to inspect breakpoints interactively.
- **RStudio (local)**: Load `results/04_facets/AD2881__AD2882.facets_fits.rds` (`readRDS(...)`) to inspect FACETS fits interactively (`remotes::install_github("mskcc/facets")`).

## Usage

1. Review and adjust paths, SLURM parameters, or thresholds in `src/config.sh` (set `REF_FASTA` if auto-detection under `/data/courses/cancergenomics/2026` reports multiple FASTA files, and set `SLURM_RESERVATION` only during active class reservations).
2. Validate inputs and containers on the login node:
   ```bash
   ./src/submit_pipeline.sh --local check
   ```
3. Submit the full pipeline to SLURM (runs Delly, Manta, and FACETS in parallel, then chains SV comparison/Wally and PyClone-VI clonality automatically via `afterok` dependencies):
   ```bash
   ./src/submit_pipeline.sh all
   ```
   Or submit only core steps (excluding the bonus clonality step):
   ```bash
   ./src/submit_pipeline.sh core
   ```
   Or submit individual steps (`delly`, `manta`, `compare`, `facets`, `clonality`):
   ```bash
   ./src/submit_pipeline.sh delly manta
   ```

See [`src/README.md`](src/README.md) for full parameter, script, and output documentation.

## Report Compilation

Once SLURM jobs complete and `results/` is synced locally, populate the report metrics and copy generated figures into `report/figures/`:

```bash
python3 src/scripts/update_report_metrics.py
```

Then compile from `report/` (or via the IntelliJ TeXiFy `report` run configuration; set `\isdraftfalse` in `report/report.tex` for final submission):

```bash
pdflatex report.tex && bibtex report && pdflatex report.tex && pdflatex report.tex
```

# AI Notice
Hey, suprised you read this far. But since you're there, I think you deserve to know that AI was indeed used for this projet. Conversations and artifacts may be provided on-demand.