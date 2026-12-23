#!/usr/bin/env bash
#SBATCH --job-name=cg_00_check
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --account=class-407009-ws-2026
#SBATCH --mail-user=mario.amos@students.unibe.ch
#SBATCH --mail-type=BEGIN,END,FAIL

set -euo pipefail

if [[ -n "${PROJECT_DIR:-}" && -f "${PROJECT_DIR}/src/config.sh" ]]; then
    ROOT_DIR="${PROJECT_DIR}"
elif [[ -n "${SLURM_SUBMIT_DIR:-}" && -f "${SLURM_SUBMIT_DIR}/src/config.sh" ]]; then
    ROOT_DIR="${SLURM_SUBMIT_DIR}"
else
    ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
fi

source "${ROOT_DIR}/src/config.sh"
source "${ROOT_DIR}/src/lib/utils.sh"

ensure_dirs
REPORT_FILE="${RESULTS_DIR}/00_env_report.txt"
exec > >(tee "${REPORT_FILE}") 2>&1

log "Checking environment and inputs for ${PAIR_ID}"
log "Project directory: ${ROOT_DIR}"
log "Execution backend: ${EXEC_BACKEND}"

# 1. Auxiliary tools (pulls missing containers on login node when EXEC_BACKEND=apptainer)
log "--- Auxiliary tools ---"
run_samtools --version | awk 'NR<=2'
run_bcftools --version | awk 'NR<=2'
run_rscript --version

if [[ "${EXEC_BACKEND}" == "apptainer" ]]; then
    PYCLONE_RESOLVED="$(find_or_pull_sif "${PYCLONE_SIF}" "${PYCLONE_URI}" "*pyclone*.sif" || true)"
    if [[ -n "${PYCLONE_RESOLVED}" && -f "${PYCLONE_RESOLVED}" ]]; then
        apptainer_exec "${PYCLONE_RESOLVED}" pyclone-vi --help | awk 'NR<=3'
    else
        log "WARNING: PyClone-VI container could not be pulled automatically; R fallback remains available."
    fi
fi

# 2. Course containers
log "--- Course containers ---"
for sif in "${DELLY_SIF}" "${MANTA_SIF}" "${FACETS_SIF}" "${WALLY_SIF}"; do
    if [[ -f "${sif}" ]]; then
        log "OK: ${sif}"
    else
        log "MISSING: ${sif}"
    fi
done

[[ -f "${DELLY_SIF}" ]] && apptainer_exec "${DELLY_SIF}" delly --version || true
[[ -f "${MANTA_SIF}" ]] && apptainer_exec "${MANTA_SIF}" bash -c '
    cfg=$(command -v configManta.py || find /opt /usr -name configManta.py -print -quit 2>/dev/null)
    "$cfg" --version
' || true
[[ -f "${WALLY_SIF}" ]] && apptainer_exec "${WALLY_SIF}" wally --version || true
[[ -f "${FACETS_SIF}" ]] && apptainer_exec "${FACETS_SIF}" Rscript -e '
    cat("facets:", as.character(packageVersion("facets")), "\n")
    if (requireNamespace("facetsSuite", quietly = TRUE)) {
        cat("facetsSuite:", as.character(packageVersion("facetsSuite")), "\n")
    }
' || true

# 3. Input BAMs, reference FASTA, FACETS pileup, and bonus VCF
log "--- Input datasets ---"
stage_bam_links
log "Staged Tumor BAM:  ${TUMOR_BAM}"
log "Staged Normal BAM: ${NORMAL_BAM}"

TUMOR_SM="$(get_bam_sample_name "${TUMOR_BAM}" "${TUMOR_ID}")"
NORMAL_SM="$(get_bam_sample_name "${NORMAL_BAM}" "${NORMAL_ID}")"
log "BAM @RG SM tags -> Tumor: ${TUMOR_SM} | Normal: ${NORMAL_SM}"

log "First 3 BAM @SQ contigs:"
run_samtools view -H "${TUMOR_BAM}" | awk '/^@SQ/ && ++c <= 3 {print}'

REF_RESOLVED="$(resolve_ref_fasta)"
log "Reference FASTA: ${REF_RESOLVED}"
head -n 3 "${REF_RESOLVED}.fai"

if [[ -f "${FACETS_PILEUP}" ]]; then
    log "OK FACETS pileup: ${FACETS_PILEUP}"
else
    log "MISSING FACETS pileup: ${FACETS_PILEUP}"
fi

if VCF_RESOLVED="$(resolve_snv_vcf 2>/dev/null)"; then
    log "OK Bonus SNV VCF: ${VCF_RESOLVED}"
else
    log "WARNING: Bonus SNV VCF not found under ${SNV_VCF_DIR}"
fi

log "Environment check complete. Report saved to ${REPORT_FILE}"
