#!/usr/bin/env bash
#SBATCH --job-name=cg_01_delly
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --mem=48G
#SBATCH --time=04:00:00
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

mkdir -p "${DELLY_OUT_DIR}"
stage_bam_links
REF_RESOLVED="$(resolve_ref_fasta)"

THREADS="$(get_threads "${DELLY_CPUS}")"
export OMP_NUM_THREADS="${THREADS}"

RAW_BCF="${DELLY_OUT_DIR}/${PAIR_ID}.delly.raw.bcf"
SAMPLES_TSV="${DELLY_OUT_DIR}/${PAIR_ID}.samples.tsv"
SOMATIC_ALL_BCF="${DELLY_OUT_DIR}/${PAIR_ID}.delly.somatic.all.bcf"
SOMATIC_PASS_BCF="${DELLY_OUT_DIR}/${PAIR_ID}.delly.somatic.pass.bcf"
SOMATIC_ALL_VCF="${DELLY_OUT_DIR}/${PAIR_ID}.delly.somatic.all.vcf.gz"
SOMATIC_PASS_VCF="${DELLY_OUT_DIR}/${PAIR_ID}.delly.somatic.pass.vcf.gz"
SUMMARY_TXT="${DELLY_OUT_DIR}/${PAIR_ID}.delly_summary.txt"

# Select subcommand ('sr' in Delly >= 1.2 / 2.x as shown in slides; fallback to 'call' for older builds)
SUBCMD="${DELLY_SUBCMD}"
DELLY_HELP="$(apptainer_exec "${DELLY_SIF}" delly --help 2>&1 || true)"
if ! grep -qw "${SUBCMD}" <<< "${DELLY_HELP}"; then
    SUBCMD="call"
fi

EXCL_ARGS=()
if [[ -n "${DELLY_EXCL_BED:-}" ]]; then
    [[ -f "${DELLY_EXCL_BED}" ]] || die "DELLY_EXCL_BED not found: ${DELLY_EXCL_BED}"
    EXCL_ARGS=(-x "${DELLY_EXCL_BED}")
fi

log "Running Delly (${SUBCMD}) with OMP_NUM_THREADS=${OMP_NUM_THREADS}"
apptainer_exec "${DELLY_SIF}" delly "${SUBCMD}" \
    "${EXCL_ARGS[@]}" \
    -g "${REF_RESOLVED}" \
    -o "${RAW_BCF}" \
    "${TUMOR_BAM}" "${NORMAL_BAM}"

# Build samples.tsv matching exact sample IDs stored in BCF header
TUMOR_SM="$(get_bam_sample_name "${TUMOR_BAM}" "${TUMOR_ID}")"
NORMAL_SM="$(get_bam_sample_name "${NORMAL_BAM}" "${NORMAL_ID}")"
mapfile -t BCF_SAMPLES < <(run_bcftools query -l "${RAW_BCF}")
[[ "${#BCF_SAMPLES[@]}" -eq 2 ]] || die "Expected 2 samples in ${RAW_BCF}, found ${#BCF_SAMPLES[@]}"

if [[ "${BCF_SAMPLES[0]}" == "${TUMOR_SM}" && "${BCF_SAMPLES[1]}" == "${NORMAL_SM}" ]]; then
    T_BCF="${BCF_SAMPLES[0]}"
    N_BCF="${BCF_SAMPLES[1]}"
elif [[ "${BCF_SAMPLES[1]}" == "${TUMOR_SM}" && "${BCF_SAMPLES[0]}" == "${NORMAL_SM}" ]]; then
    T_BCF="${BCF_SAMPLES[1]}"
    N_BCF="${BCF_SAMPLES[0]}"
else
    T_BCF="${BCF_SAMPLES[0]}"
    N_BCF="${BCF_SAMPLES[1]}"
fi

printf '%s\ttumor\n%s\tcontrol\n' "${T_BCF}" "${N_BCF}" > "${SAMPLES_TSV}"
log "Created Delly sample map (${SAMPLES_TSV}): tumor=${T_BCF}, control=${N_BCF}"

log "Filtering somatic SVs with Delly"
apptainer_exec "${DELLY_SIF}" delly filter \
    -f somatic \
    -s "${SAMPLES_TSV}" \
    -o "${SOMATIC_ALL_BCF}" \
    "${RAW_BCF}"

apptainer_exec "${DELLY_SIF}" delly filter \
    -f somatic \
    -p \
    -s "${SAMPLES_TSV}" \
    -o "${SOMATIC_PASS_BCF}" \
    "${RAW_BCF}"

# Convert to bgzipped VCF + TBI index for IGV and downstream comparison
run_bcftools view -Oz -o "${SOMATIC_ALL_VCF}" "${SOMATIC_ALL_BCF}"
run_bcftools index -f -t "${SOMATIC_ALL_VCF}"

run_bcftools view -f PASS -Oz -o "${SOMATIC_PASS_VCF}" "${SOMATIC_PASS_BCF}"
run_bcftools index -f -t "${SOMATIC_PASS_VCF}"

{
    echo "Delly somatic SV summary (${PAIR_ID})"
    echo "All somatic candidates: $(run_bcftools view -H "${SOMATIC_ALL_VCF}" | wc -l)"
    echo "PASS somatic SVs:       $(run_bcftools view -H "${SOMATIC_PASS_VCF}" | wc -l)"
    echo ""
    echo "PASS counts by SVTYPE:"
    run_bcftools query -f '%INFO/SVTYPE\n' "${SOMATIC_PASS_VCF}" | sort | uniq -c | awk '{printf "  %-6s %s\n", $2, $1}'
} > "${SUMMARY_TXT}"

cat "${SUMMARY_TXT}"
log "Delly finished: ${SOMATIC_PASS_VCF}"
