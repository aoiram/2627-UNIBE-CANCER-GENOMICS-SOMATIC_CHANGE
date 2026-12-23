# Pipeline Scripts and Step Documentation (`src/`)

All scripts read settings exclusively from [`config.sh`](config.sh). No paths, sample names, container locations, or thresholds are hardcoded inside job scripts.

## Directory Layout

```text
src/
├── config.sh                      # Central configuration (paths, containers, SLURM, tool parameters)
├── submit_pipeline.sh             # Master SLURM / local execution wrapper
├── lib/
│   └── utils.sh                   # Apptainer/module wrappers, BAM symlink staging, FASTA/VCF resolvers
├── jobs/
│   ├── 00_check_env.sh            # Tool check, container pull, BAM index staging, reference FASTA discovery
│   ├── 01_sv_delly.sh             # Delly short-read SV discovery and somatic filtering
│   ├── 02_sv_manta.sh             # Manta paired tumor-normal somatic SV workflow
│   ├── 03_sv_compare_wally.sh     # Delly vs Manta comparison, BED region selection, Wally plots
│   ├── 04_cnv_facets.sh           # Two-pass FACETS purity, ploidy, and allele-specific CNV calling
│   └── 05_clonality_bonus.sh      # Somatic SNV + FACETS CNV integration and PyClone-VI clustering
└── scripts/
    ├── compare_svs.R              # Parse somatic VCFs, match breakpoints, export summary plots & BEDs
    ├── run_facets.R               # Run two-pass FACETS segmentation, classify CN states, render figures
    ├── prepare_pyclone_input.py   # Intersect somatic SNV VCF with FACETS segments for PyClone-VI
    └── plot_clonality.R           # VAF-to-CCF transformation, pigeonhole check, 3-panel clonality figure
```

## Configuration (`config.sh`)

Key sections in `src/config.sh`:

- **Paths & Samples**:
  - `COURSE_DIR`: Base course directory (`/data/courses/cancergenomics/2026`).
  - `TUMOR_ID` (`AD2881`), `NORMAL_ID` (`AD2882`), `RAW_TUMOR_BAM`, `RAW_NORMAL_BAM`, `FACETS_PILEUP`, `SNV_VCF_DIR` / `SNV_VCF`.
  - `REF_FASTA`: Indexed reference genome FASTA. If missing at the configured path, `resolve_ref_fasta` inspects the BAM `@SQ` `UR:` header tag and searches `COURSE_DIR` for an indexed `.fa`/`.fasta`.
- **Containers & Modules**:
  - `EXEC_BACKEND`: `"apptainer"` (default) or `"module"`.
  - `APPTAINER_BIND`: Comma-separated bind mounts passed to `apptainer exec` (`/data,${PROJECT_DIR}`).
  - `DELLY_SIF`, `MANTA_SIF`, `FACETS_SIF`, `WALLY_SIF`: Provided course containers.
  - `SAMTOOLS_SIF`, `BCFTOOLS_SIF`, `PYCLONE_SIF` (and corresponding `*_URI` Biocontainers tags) or `*_MODULE` names.
- **SLURM Resources**:
  - `SLURM_PARTITION` (`pibu_el8`), `SLURM_ACCOUNT` (`class-407009-ws-2026`), optional `SLURM_RESERVATION` (leave empty outside scheduled class reservations).
  - `SLURM_MAIL_USER` (`mario.amos@students.unibe.ch`) and `SLURM_MAIL_TYPE` (`BEGIN,END,FAIL`) for start, completion, and failure notifications.
  - Per-step CPU, memory, and walltime variables (`DELLY_CPUS=6`, `DELLY_MEM="48G"`, `MANTA_CPUS=6`, `MANTA_MEM="48G"`, `FACETS_MEM="32G"`, etc.).
- **Analysis Parameters**:
  - SV comparison & Wally: `SV_MATCH_WINDOW_BP=500`, `SV_MIN_LEN_BP=50`, `WALLY_TOP_N=15`, `WALLY_PAD_BP=1000`, `WALLY_MAX_SPAN_BP=25000`.
  - FACETS: `FACETS_PURITY_CVAL=1000`, `FACETS_HISENS_CVAL=500`, `FACETS_NDEPTH=35`, `FACETS_HET_THRESH=0.25`, `FACETS_SNP_NBHD=250`.
  - Clonality: `CLONALITY_MIN_DEPTH=20`, `CLONALITY_MIN_ALT=3`, `CLONALITY_MAX_CLUSTERS=10`, `CLONALITY_NUM_RESTARTS=50`.

## Pipeline Execution (`submit_pipeline.sh`)

```bash
# 1. Run environment check directly on login node (stages BAM links and pulls missing auxiliary .sif files)
./src/submit_pipeline.sh --local check

# 2. Preview SLURM submission commands without queuing jobs
./src/submit_pipeline.sh --dry-run all

# 3. Submit full pipeline with automatic SLURM afterok dependencies:
#    01_delly ─┐
#              ├──> 03_sv_viz
#    02_manta ─┘
#    04_facets ───> 05_clonality
./src/submit_pipeline.sh all

# 4. Submit individual step(s)
./src/submit_pipeline.sh delly
./src/submit_pipeline.sh manta
./src/submit_pipeline.sh compare
./src/submit_pipeline.sh facets
./src/submit_pipeline.sh clonality
```

Logs are written to `logs/cg_<step>_<jobid>.{out,err}`. Each job script in `src/jobs/` can also be submitted standalone from the repository root (`sbatch src/jobs/01_sv_delly.sh`).

## Step-by-Step Reference

### Step 00: Environment Check and BAM Staging (`jobs/00_check_env.sh`)

- Verifies all four course containers (`--version` / `--help`) and pulls `samtools`, `bcftools`, and `pyclone-vi` into `containers/` if absent.
- Stages zero-copy symlinks in `work/bam/` exposing both `.recal.bai` and `.recal.bam.bai` index names so Manta, Delly, Wally, and Samtools all locate indices without modifying read-only course folders.
- Checks BAM `@RG` `SM` sample names, `@SQ` contig naming, reference FASTA `.fai`, FACETS pileup, and bonus SNV VCF.
- **Output**: `results/00_env_report.txt`.

### Step 01: Somatic SV Calling with Delly (`jobs/01_sv_delly.sh`)

- Runs `delly sr` (multi-threaded via `OMP_NUM_THREADS`) on staged tumor (`AD2881`) and normal (`AD2882`) BAMs against `REF_FASTA`.
- Reads the exact BCF sample IDs via `bcftools query -l` to build `samples.tsv` (`<tumor_sm>\ttumor`, `<normal_sm>\tcontrol`).
- Applies `delly filter -f somatic` (unfiltered candidates and `-p` PASS somatic SVs) and converts outputs to indexed `.vcf.gz` + `.tbi` for IGV compatibility.
- **Resources**: 6 CPUs, 48 GB RAM (~2.5–3 h).
- **Outputs** (`results/01_delly/`):
  - `AD2881__AD2882.delly.raw.bcf`
  - `AD2881__AD2882.samples.tsv`
  - `AD2881__AD2882.delly.somatic.all.vcf.gz` (+ `.tbi`)
  - `AD2881__AD2882.delly.somatic.pass.vcf.gz` (+ `.tbi`)
  - `AD2881__AD2882.delly_summary.txt`

### Step 02: Somatic SV Calling with Manta (`jobs/02_sv_manta.sh`)

- Configures the tumor-normal workflow with `configManta.py --normalBam ... --tumorBam ... --referenceFasta ... --runDir ...` inside `manta_1.6.0.sif`.
- Executes `python2 runWorkflow.py -m local -j <cores>`.
- Extracts `PASS` variants from `results/variants/somaticSV.vcf.gz` and indexes with `bcftools`.
- **Resources**: 6 CPUs, 48 GB RAM (~1–2 h).
- **Outputs** (`results/02_manta/`):
  - `run/` (full Manta workflow directory including `diploidSV.vcf.gz` and `candidateSmallIndels.vcf.gz`)
  - `AD2881__AD2882.manta.somatic.all.vcf.gz` (+ `.tbi`)
  - `AD2881__AD2882.manta.somatic.pass.vcf.gz` (+ `.tbi`)
  - `AD2881__AD2882.manta_summary.txt`

### Step 03: Caller Comparison and Breakpoint Visualization (`jobs/03_sv_compare_wally.sh`, `scripts/compare_svs.R`)

- Parses Delly and Manta `PASS` somatic VCFs, canonicalizes breakend (`BND`) mate coordinates, deduplicates Manta reciprocal `MATEID` records, and filters intrachromosomal events `< 50 bp`.
- Identifies consensus somatic SVs matching SV class, chromosomes, and both breakpoints within `±SV_MATCH_WINDOW_BP` (500 bp).
- Prioritizes top `WALLY_TOP_N` events (consensus calls first, ranked by total tumor paired-end + split-read support). Events spanning `<= WALLY_MAX_SPAN_BP` (25 kb) are plotted as a single padded window; larger intrachromosomal SVs and interchromosomal `BND`s are split into two `±WALLY_PAD_BP` breakpoint windows clamped to `.fai` chromosome bounds.
- Runs `wally region -R ... -c -p -g <ref.fa> <tumor.bam> <normal.bam>` to generate paired alignment PNG screenshots highlighting clipped reads (`-c`) and discordant read pairs (`-p`).
- Note: Can also run after only one SV caller has finished to inspect single-caller results early.
- **Outputs** (`results/03_sv_comparison/`):
  - `AD2881__AD2882.sv_summary_by_type.tsv`
  - `AD2881__AD2882.consensus_somatic_svs.tsv`
  - `AD2881__AD2882.{delly,manta}_somatic_svs.tsv`
  - `AD2881__AD2882.sv_caller_comparison.{pdf,png}`
  - `AD2881__AD2882.{wally,igv}_regions.bed`
  - `wally_plots/*.png`

### Step 04: Purity, Ploidy, and Allele-Specific CNVs (`jobs/04_cnv_facets.sh`, `scripts/run_facets.R`)

- Reads `AD2881__AD2882.snp_pileup.gz` inside `facets-suite-dev.img` and verifies coordinate compatibility with `GENOME_BUILD` (`hg38` vs `hg19`).
- Executes a two-pass FACETS fit:
  1. **Purity pass** (`cval = 1000`): broad segmentation to find the global optimum for tumor purity, ploidy, and diploid baseline `dipLogR`.
  2. **High-sensitivity pass** (`cval = 500`): finer segmentation anchored to Pass 1 `dipLogR` to capture focal amplifications, deletions, and copy-neutral LOH (`tcn.em = 2, lcn.em = 0`).
- Optionally runs `facets-suite`'s `run-facets-wrapper.R --everything` into `results/04_facets/facets_suite/` when available in the container.
- **Outputs** (`results/04_facets/`):
  - `AD2881__AD2882.purity_ploidy_summary.tsv` (purity, ploidy, `dipLogR`, fraction genome altered, LOH fraction, QC flags)
  - `AD2881__AD2882.facets_{purity,hisens,altered}_segments.tsv`
  - `AD2881__AD2882.facets_genome_{purity,hisens}.{pdf,png}`
  - `AD2881__AD2882.facets_spider_diagnostic.{pdf,png}` (`LogR` vs `logOR` theoretical fit check)
  - `AD2881__AD2882.facets_cn_state_summary.{pdf,png}`
  - `AD2881__AD2882.facets_fits.rds` (for interactive local RStudio analysis)

### Step 05 (Bonus): Tumor Heterogeneity and Clonality (`jobs/05_clonality_bonus.sh`, `scripts/prepare_pyclone_input.py`, `scripts/plot_clonality.R`)

- `prepare_pyclone_input.py` extracts `PASS` autosomal biallelic SNV `ref_counts` and `alt_counts` from the somatic VCF in `/data/courses/cancergenomics/2026/VEP/input/Panagiotis_Chouvardas_2026/` (extracting VEP `CSQ` gene symbols if annotated) and intersects each locus with FACETS high-sensitivity allele-specific copy numbers (`major_cn`, `minor_cn`, `tcn`) and tumor purity.
- Runs **PyClone-VI** (`pyclone-vi fit` with beta-binomial likelihood and 50 random restarts, followed by `pyclone-vi write-results-file`) to infer subclonal clusters and cellular prevalences. If PyClone-VI is unavailable offline, `plot_clonality.R` falls back to a BIC-selected 1D Gaussian EM mixture over analytical CCFs.
- `plot_clonality.R` computes maximum-likelihood allele multiplicity $m \in \{1, \dots, \text{major\_cn}\}$ and analytical Cancer Cell Fraction:
  $$\text{CCF} = \frac{\text{VAF}}{p} \cdot \frac{p \cdot \text{CN}_t + 2(1 - p)}{m}$$
  classifies clusters into `Clonal_Trunk` vs `Subclone`, evaluates branching vs linear phylogenetic constraints via the pigeonhole principle, and renders a 3-panel summary figure.
- **Outputs** (`results/05_clonality/`):
  - `AD2881__AD2882.pyclone_input.tsv` and `AD2881__AD2882.mutations_with_cn.tsv`
  - `AD2881__AD2882.pyclone.h5` and `AD2881__AD2882.pyclone_results.tsv`
  - `AD2881__AD2882.clonality_mutations_ccf.tsv`
  - `AD2881__AD2882.clonality_clusters_summary.tsv`
  - `AD2881__AD2882.clonality_overview.{pdf,png}`
