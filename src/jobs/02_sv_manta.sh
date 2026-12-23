#!/usr/bin/env bash
#SBATCH --job-name=cg_02_manta
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --mem=48G
#SBATCH --time=03:00:00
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

mkdir -p "${MANTA_OUT_DIR}"
stage_bam_links
REF_RESOLVED="$(resolve_ref_fasta)"
THREADS="$(get_threads "${MANTA_CPUS}")"

RUN_DIR="${MANTA_OUT_DIR}/run"
if [[ "${MANTA_CLEAN_RUN}" == "true" && -d "${RUN_DIR}" ]]; then
    log "Removing previous Manta run directory: ${RUN_DIR}"
    rm -rf "${RUN_DIR}"
fi

EXOME_ARG=""
if [[ "${MANTA_EXOME}" == "true" ]]; then
    EXOME_ARG="--exome"
fi

CALL_REGIONS_BED_GZ=""
if [[ "${MANTA_PRIMARY_CHROMS_ONLY:-true}" == "true" ]]; then
    RAW_BED="${MANTA_OUT_DIR}/primary_chroms.bed"
    awk '$1 ~ /^(chr)?([1-9]|1[0-9]|2[0-2]|X|Y)$/ {printf "%s\t0\t%s\n", $1, $2}' "${REF_RESOLVED}.fai" > "${RAW_BED}"
    if [[ -s "${RAW_BED}" ]] && apptainer_exec "${MANTA_SIF}" bash -c '
        bgz="$(command -v bgzip || find /opt /usr -name bgzip -print -quit 2>/dev/null)"
        tbx="$(command -v tabix || find /opt /usr -name tabix -print -quit 2>/dev/null)"
        [[ -n "${bgz}" && -n "${tbx}" ]] || exit 1
        "${bgz}" -f "$1" && "${tbx}" -f -p bed "$1.gz"
    ' _ "${RAW_BED}" 2>/dev/null; then
        CALL_REGIONS_BED_GZ="${RAW_BED}.gz"
        log "Using primary chromosomes callRegions BED: ${CALL_REGIONS_BED_GZ}"
    fi
fi

if [[ ! -f "${RUN_DIR}/runWorkflow.py" ]]; then
    log "Configuring Manta workflow in ${RUN_DIR}"
    apptainer_exec "${MANTA_SIF}" bash -c '
        set -euo pipefail
        cfg="$(command -v configManta.py || find /opt /usr -name configManta.py -print -quit 2>/dev/null)"
        [[ -n "${cfg}" ]] || { echo "configManta.py not found in container" >&2; exit 1; }
        extra=()
        [[ -n "${5:-}" ]] && extra+=("$5")
        [[ -n "${6:-}" ]] && extra+=(--callRegions "$6")
        "${cfg}" \
            --normalBam "$1" \
            --tumorBam "$2" \
            --referenceFasta "$3" \
            --runDir "$4" \
            "${extra[@]}"
    ' _ "${NORMAL_BAM}" "${TUMOR_BAM}" "${REF_RESOLVED}" "${RUN_DIR}" "${EXOME_ARG}" "${CALL_REGIONS_BED_GZ}"
fi

log "Executing Manta workflow with ${THREADS} cores"
apptainer_exec "${MANTA_SIF}" bash -c '
    set -euo pipefail
    py="$(command -v python2 || command -v python)"
    "${py}" "$1/runWorkflow.py" -m local -j "$2"
' _ "${RUN_DIR}" "${THREADS}"

RAW_SOMATIC_VCF="${RUN_DIR}/results/variants/somaticSV.vcf.gz"
[[ -f "${RAW_SOMATIC_VCF}" ]] || die "Expected Manta output missing: ${RAW_SOMATIC_VCF}"

ALL_VCF="${MANTA_OUT_DIR}/${PAIR_ID}.manta.somatic.all.vcf.gz"
PASS_VCF="${MANTA_OUT_DIR}/${PAIR_ID}.manta.somatic.pass.vcf.gz"
SUMMARY_TXT="${MANTA_OUT_DIR}/${PAIR_ID}.manta_summary.txt"

cp -f "${RAW_SOMATIC_VCF}" "${ALL_VCF}"
cp -f "${RAW_SOMATIC_VCF}.tbi" "${ALL_VCF}.tbi"

run_bcftools view -f PASS -Oz -o "${PASS_VCF}" "${RAW_SOMATIC_VCF}"
run_bcftools index -f -t "${PASS_VCF}"

{
    echo "Manta somatic SV summary (${PAIR_ID})"
    echo "All somatic candidates: $(run_bcftools view -H "${ALL_VCF}" | wc -l)"
    echo "PASS somatic SVs:       $(run_bcftools view -H "${PASS_VCF}" | wc -l)"
    echo ""
    echo "PASS counts by SVTYPE:"
    run_bcftools query -f '%INFO/SVTYPE\n' "${PASS_VCF}" | sort | uniq -c | awk '{printf "  %-6s %s\n", $2, $1}'
} > "${SUMMARY_TXT}"

cat "${SUMMARY_TXT}"
log "Manta finished: ${PASS_VCF}"
