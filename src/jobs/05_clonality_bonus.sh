#!/usr/bin/env bash
#SBATCH --job-name=cg_05_clonality
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:30:00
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
mkdir -p "${CLONALITY_OUT_DIR}"

FACETS_SEGMENTS="${FACETS_OUT_DIR}/${PAIR_ID}.facets_hisens_segments.tsv"
FACETS_SUMMARY="${FACETS_OUT_DIR}/${PAIR_ID}.purity_ploidy_summary.tsv"
[[ -f "${FACETS_SEGMENTS}" ]] || die "FACETS segments missing: ${FACETS_SEGMENTS} (run step 04 first)"
[[ -f "${FACETS_SUMMARY}" ]] || die "FACETS summary missing: ${FACETS_SUMMARY} (run step 04 first)"

VCF_FILE="$(resolve_snv_vcf)"
log "Using somatic SNV VCF: ${VCF_FILE}"

PYCLONE_INPUT="${CLONALITY_OUT_DIR}/${PAIR_ID}.pyclone_input.tsv"
MUTATIONS_ANNOT="${CLONALITY_OUT_DIR}/${PAIR_ID}.mutations_with_cn.tsv"
PYCLONE_H5="${CLONALITY_OUT_DIR}/${PAIR_ID}.pyclone.h5"
PYCLONE_RESULTS="${CLONALITY_OUT_DIR}/${PAIR_ID}.pyclone_results.tsv"

log "Preparing allele-specific SNV + CNV input table for clonality inference"
run_python "${ROOT_DIR}/src/scripts/prepare_pyclone_input.py" \
    --vcf "${VCF_FILE}" \
    --segments "${FACETS_SEGMENTS}" \
    --summary "${FACETS_SUMMARY}" \
    --tumor-id "${TUMOR_ID}" \
    --normal-id "${NORMAL_ID}" \
    --pass-only "${CLONALITY_PASS_ONLY}" \
    --snv-only "${CLONALITY_SNV_ONLY}" \
    --autosomes-only "${CLONALITY_AUTOSOMES_ONLY}" \
    --min-depth "${CLONALITY_MIN_DEPTH}" \
    --min-alt "${CLONALITY_MIN_ALT}" \
    --out-pyclone "${PYCLONE_INPUT}" \
    --out-annotated "${MUTATIONS_ANNOT}"

RAN_PYCLONE="false"
THREADS="$(get_threads "${CLONALITY_CPUS}")"
rm -f "${PYCLONE_H5}" "${PYCLONE_RESULTS}"

if [[ "${EXEC_BACKEND}" == "apptainer" ]]; then
    PYCLONE_RESOLVED="$(find_or_pull_sif "${PYCLONE_SIF}" "${PYCLONE_URI}" "*pyclone*.sif" || true)"
    if [[ -n "${PYCLONE_RESOLVED}" && -f "${PYCLONE_RESOLVED}" ]]; then
        FIT_HELP="$(apptainer_exec "${PYCLONE_RESOLVED}" pyclone-vi fit --help 2>&1 || true)"
        EXTRA_FIT_ARGS=()
        grep -q -- '--seed' <<< "${FIT_HELP}" && EXTRA_FIT_ARGS+=(--seed "${FACETS_SEED}")
        grep -q -- '--num-threads' <<< "${FIT_HELP}" && EXTRA_FIT_ARGS+=(--num-threads "${THREADS}")

        log "Running PyClone-VI (${CLONALITY_DIST}, max_clusters=${CLONALITY_MAX_CLUSTERS}, restarts=${CLONALITY_NUM_RESTARTS})"
        apptainer_exec "${PYCLONE_RESOLVED}" pyclone-vi fit \
            -i "${PYCLONE_INPUT}" \
            -o "${PYCLONE_H5}" \
            -c "${CLONALITY_MAX_CLUSTERS}" \
            -d "${CLONALITY_DIST}" \
            -r "${CLONALITY_NUM_RESTARTS}" \
            "${EXTRA_FIT_ARGS[@]}"

        apptainer_exec "${PYCLONE_RESOLVED}" pyclone-vi write-results-file \
            -i "${PYCLONE_H5}" \
            -o "${PYCLONE_RESULTS}"
        RAN_PYCLONE="true"
    fi
elif command -v pyclone-vi >/dev/null 2>&1; then
    FIT_HELP="$(pyclone-vi fit --help 2>&1 || true)"
    EXTRA_FIT_ARGS=()
    grep -q -- '--seed' <<< "${FIT_HELP}" && EXTRA_FIT_ARGS+=(--seed "${FACETS_SEED}")
    grep -q -- '--num-threads' <<< "${FIT_HELP}" && EXTRA_FIT_ARGS+=(--num-threads "${THREADS}")

    pyclone-vi fit \
        -i "${PYCLONE_INPUT}" \
        -o "${PYCLONE_H5}" \
        -c "${CLONALITY_MAX_CLUSTERS}" \
        -d "${CLONALITY_DIST}" \
        -r "${CLONALITY_NUM_RESTARTS}" \
        "${EXTRA_FIT_ARGS[@]}"
    pyclone-vi write-results-file -i "${PYCLONE_H5}" -o "${PYCLONE_RESULTS}"
    RAN_PYCLONE="true"
fi

if [[ "${RAN_PYCLONE}" != "true" ]]; then
    log "WARNING: PyClone-VI binary/container unavailable; plot_clonality.R will run CCF EM clustering fallback."
fi

log "Generating clonality summary tables and CCF figures"
run_rscript "${ROOT_DIR}/src/scripts/plot_clonality.R" \
    "${MUTATIONS_ANNOT}" \
    "${PYCLONE_RESULTS}" \
    "${FACETS_SUMMARY}" \
    "${CLONALITY_OUT_DIR}" \
    "${PAIR_ID}" \
    "${FACETS_SEED}"

log "Clonality analysis complete. Results in ${CLONALITY_OUT_DIR}"
