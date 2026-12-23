#!/usr/bin/env bash
#SBATCH --job-name=cg_04_facets
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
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
mkdir -p "${FACETS_OUT_DIR}"
[[ -f "${FACETS_PILEUP}" ]] || die "FACETS SNP pileup not found: ${FACETS_PILEUP}"

log "Running two-pass FACETS analysis on ${FACETS_PILEUP}"
apptainer_exec "${FACETS_SIF}" Rscript "${ROOT_DIR}/src/scripts/run_facets.R" \
    "${FACETS_PILEUP}" \
    "${FACETS_OUT_DIR}" \
    "${PAIR_ID}" \
    "${GENOME_BUILD}" \
    "${FACETS_PURITY_CVAL}" \
    "${FACETS_HISENS_CVAL}" \
    "${FACETS_NDEPTH}" \
    "${FACETS_HET_THRESH}" \
    "${FACETS_SNP_NBHD}" \
    "${FACETS_MIN_NHET}" \
    "${FACETS_SEED}"

if [[ "${FACETS_RUN_SUITE_WRAPPER}" == "true" ]]; then
    SUITE_DIR="${FACETS_OUT_DIR}/facets_suite"
    mkdir -p "${SUITE_DIR}"
    apptainer_exec "${FACETS_SIF}" bash -c '
        wrapper="$(command -v run-facets-wrapper.R || find / -maxdepth 4 -name run-facets-wrapper.R 2>/dev/null | head -n 1 || true)"
        if [[ -n "${wrapper}" ]]; then
            Rscript "${wrapper}" \
                --counts-file "$1" \
                --sample-id "$2" \
                --directory "$3" \
                --genome "$4" \
                --purity-cval "$5" \
                --cval "$6" \
                --seed "$7" \
                --everything || echo "Note: run-facets-wrapper.R exited non-zero; primary FACETS outputs already saved." >&2
        fi
    ' _ "${FACETS_PILEUP}" "${PAIR_ID}" "${SUITE_DIR}" "${GENOME_BUILD}" \
        "${FACETS_PURITY_CVAL}" "${FACETS_HISENS_CVAL}" "${FACETS_SEED}"
fi

log "FACETS complete. Results in ${FACETS_OUT_DIR}"
