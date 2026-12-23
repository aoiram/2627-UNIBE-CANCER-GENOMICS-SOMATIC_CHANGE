#!/usr/bin/env bash
#SBATCH --job-name=cg_03_sv_viz
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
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

mkdir -p "${SV_COMPARE_OUT_DIR}" "${WALLY_OUT_DIR}"
stage_bam_links
REF_RESOLVED="$(resolve_ref_fasta)"

DELLY_VCF="${DELLY_OUT_DIR}/${PAIR_ID}.delly.somatic.pass.vcf.gz"
MANTA_VCF="${MANTA_OUT_DIR}/${PAIR_ID}.manta.somatic.pass.vcf.gz"

if [[ ! -f "${DELLY_VCF}" && ! -f "${MANTA_VCF}" ]]; then
    die "Neither Delly (${DELLY_VCF}) nor Manta (${MANTA_VCF}) PASS VCF found. Run step 01 and/or 02 first."
fi

TUMOR_SM="$(get_bam_sample_name "${TUMOR_BAM}" "${TUMOR_ID}")"
NORMAL_SM="$(get_bam_sample_name "${NORMAL_BAM}" "${NORMAL_ID}")"

log "Comparing somatic SV calls and selecting top regions for visualization"
run_rscript "${ROOT_DIR}/src/scripts/compare_svs.R" \
    "${DELLY_VCF}" \
    "${MANTA_VCF}" \
    "${SV_COMPARE_OUT_DIR}" \
    "${PAIR_ID}" \
    "${TUMOR_SM}" \
    "${NORMAL_SM}" \
    "${SV_MATCH_WINDOW_BP}" \
    "${SV_MIN_LEN_BP}" \
    "${WALLY_TOP_N}" \
    "${WALLY_PAD_BP}" \
    "${WALLY_MAX_SPAN_BP}" \
    "${REF_RESOLVED}.fai"

WALLY_BED="${SV_COMPARE_OUT_DIR}/${PAIR_ID}.wally_regions.bed"
if [[ -s "${WALLY_BED}" ]]; then
    log "Rendering paired tumor/normal alignment plots with Wally into ${WALLY_OUT_DIR}"
    (
        cd "${WALLY_OUT_DIR}"
        apptainer_exec "${WALLY_SIF}" wally region \
            -R "${WALLY_BED}" \
            -c -p \
            -g "${REF_RESOLVED}" \
            "${TUMOR_BAM}" "${NORMAL_BAM}"
    )
    log "Generated $(find "${WALLY_OUT_DIR}" -maxdepth 1 -name '*.png' | wc -l) Wally PNG plot(s)"
else
    log "WARNING: No candidate regions written to ${WALLY_BED}; skipping Wally plot generation."
fi
