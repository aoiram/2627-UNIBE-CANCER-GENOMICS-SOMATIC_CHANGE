#!/usr/bin/env bash
# Submit or run pipeline steps using parameters from src/config.sh, automatically chaining dependencies.

set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${ROOT_DIR}/src/config.sh"
mkdir -p "${LOGS_DIR}"

MODE="slurm"
DRY_RUN=false
TARGETS=()

declare -A SUBMITTED_JIDS=()
LAST_JID=""

usage() {
    cat <<'EOF'
Usage:
  ./src/submit_pipeline.sh [--local] [--dry-run] <step...>

Steps:
  all          Run full pipeline with SLURM dependencies (01, 02, 04 -> 03, 05)
  core         Run required practical steps (01, 02, 04 -> 03)
  00|check     Verify containers, reference FASTA, BAM indices, and inputs
  01|delly     Run Delly somatic SV calling
  02|manta     Run Manta somatic SV calling
  03|compare   Compare Delly & Manta SVs and render Wally plots (waits for 01 & 02)
  04|facets    Run FACETS purity, ploidy, and allele-specific CNV analysis
  05|clonality Run optional bonus clonality step (waits for 04)

Options:
  --local      Execute step(s) directly in current shell instead of sbatch
  --dry-run    Print commands without executing
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --local)   MODE="local"; shift ;;
        --dry-run) DRY_RUN=true; shift ;;
        -h|--help) usage; exit 0 ;;
        *)         TARGETS+=("$1"); shift ;;
    esac
done

[[ "${#TARGETS[@]}" -gt 0 ]] || { usage; exit 1; }

active_slurm_jids() {
    local step_name="$1"
    if [[ "${MODE}" == "slurm" ]] && command -v squeue >/dev/null 2>&1; then
        squeue -h -u "${USER:-$(id -un)}" -n "cg_${step_name}" -o "%A" 2>/dev/null | paste -sd: - || true
    fi
}

join_deps() {
    local out=()
    local seen=":"
    local item p
    for item in "$@"; do
        IFS=':' read -r -a parts <<< "${item}"
        for p in "${parts[@]}"; do
            if [[ -n "${p}" && "${seen}" != *":${p}:"* ]]; then
                out+=("${p}")
                seen="${seen}${p}:"
            fi
        done
    done
    local IFS=':'
    echo "${out[*]}"
}

submit_step() {
    local name="$1"
    local script="$2"
    local cpus="$3"
    local mem="$4"
    local walltime="$5"
    local dep="${6:-}"

    if [[ -n "${SUBMITTED_JIDS[${name}]:-}" ]]; then
        LAST_JID="${SUBMITTED_JIDS[${name}]}"
        return 0
    fi

    if [[ "${MODE}" == "local" ]]; then
        if [[ "${DRY_RUN}" == "true" ]]; then
            echo "[dry-run] PROJECT_DIR=${ROOT_DIR} bash ${script}" >&2
        else
            echo "Running ${name} locally (${script})..." >&2
            PROJECT_DIR="${ROOT_DIR}" bash "${script}" >&2
        fi
        SUBMITTED_JIDS["${name}"]="local_${name}"
        LAST_JID="local_${name}"
        return 0
    fi

    local cmd=(
        sbatch
        --parsable
        --job-name="cg_${name}"
        --partition="${SLURM_PARTITION}"
        --account="${SLURM_ACCOUNT}"
        --nodes="${SLURM_NODES}"
        --ntasks=1
        --cpus-per-task="${cpus}"
        --mem="${mem}"
        --time="${walltime}"
        --output="${LOGS_DIR}/%x_%j.out"
        --error="${LOGS_DIR}/%x_%j.err"
        --export="ALL,PROJECT_DIR=${ROOT_DIR}"
    )
    [[ -n "${SLURM_MAIL_USER:-}" ]] && cmd+=(--mail-user="${SLURM_MAIL_USER}")
    [[ -n "${SLURM_MAIL_TYPE:-}" ]] && cmd+=(--mail-type="${SLURM_MAIL_TYPE}")
    [[ -n "${SLURM_RESERVATION:-}" ]] && cmd+=(--reservation="${SLURM_RESERVATION}")
    [[ -n "${dep}" ]] && cmd+=(--dependency="afterok:${dep}")
    cmd+=("${script}")

    if [[ "${DRY_RUN}" == "true" ]]; then
        printf '[dry-run] ' >&2
        printf '%q ' "${cmd[@]}" >&2
        printf '\n' >&2
        SUBMITTED_JIDS["${name}"]="dry_${name}"
    else
        local jid
        jid="$("${cmd[@]}")"
        jid="${jid%%;*}"
        if [[ -n "${dep}" ]]; then
            echo "Submitted ${name}: job ${jid} (waiting on afterok:${dep})" >&2
        else
            echo "Submitted ${name}: job ${jid}" >&2
        fi
        SUBMITTED_JIDS["${name}"]="${jid}"
    fi
    LAST_JID="${SUBMITTED_JIDS[${name}]}"
}

# Resolve dependency for a prerequisite step without running in a subshell:
# 1) job submitted in this run, 2) job currently active in squeue, or 3) auto-submit if output file is absent.
ensure_prereq() {
    local step_name="$1"
    local expected_output="$2"
    local submit_fn="$3"

    if [[ -n "${SUBMITTED_JIDS[${step_name}]:-}" ]]; then
        LAST_JID="${SUBMITTED_JIDS[${step_name}]}"
        return 0
    fi

    local running_jid
    running_jid="$(active_slurm_jids "${step_name}")"
    if [[ -n "${running_jid}" ]]; then
        echo "Detected active SLURM job(s) for ${step_name} (${running_jid}); chaining afterok dependency." >&2
        LAST_JID="${running_jid}"
        return 0
    fi

    if [[ ! -f "${expected_output}" ]]; then
        echo "Prerequisite output missing (${expected_output}); queueing ${step_name} first." >&2
        "${submit_fn}"
        return 0
    fi

    LAST_JID=""
}

queue_check() {
    submit_step "00_check" "${ROOT_DIR}/src/jobs/00_check_env.sh" "${CHECK_CPUS}" "${CHECK_MEM}" "${CHECK_TIME}"
}

queue_delly() {
    local dep_check
    dep_check="$(join_deps "${SUBMITTED_JIDS[00_check]:-}" "$(active_slurm_jids "00_check")")"
    submit_step "01_delly" "${ROOT_DIR}/src/jobs/01_sv_delly.sh" "${DELLY_CPUS}" "${DELLY_MEM}" "${DELLY_TIME}" "${dep_check}"
}

queue_manta() {
    local dep_check
    dep_check="$(join_deps "${SUBMITTED_JIDS[00_check]:-}" "$(active_slurm_jids "00_check")")"
    submit_step "02_manta" "${ROOT_DIR}/src/jobs/02_sv_manta.sh" "${MANTA_CPUS}" "${MANTA_MEM}" "${MANTA_TIME}" "${dep_check}"
}

queue_facets() {
    local dep_check
    dep_check="$(join_deps "${SUBMITTED_JIDS[00_check]:-}" "$(active_slurm_jids "00_check")")"
    submit_step "04_facets" "${ROOT_DIR}/src/jobs/04_cnv_facets.sh" "${FACETS_CPUS}" "${FACETS_MEM}" "${FACETS_TIME}" "${dep_check}"
}

queue_compare() {
    ensure_prereq "01_delly" "${DELLY_OUT_DIR}/${PAIR_ID}.delly.somatic.pass.vcf.gz" queue_delly
    local d1="${LAST_JID}"
    ensure_prereq "02_manta" "${MANTA_OUT_DIR}/${PAIR_ID}.manta.somatic.pass.vcf.gz" queue_manta
    local d2="${LAST_JID}"
    local dep_sv=""
    [[ "${MODE}" == "slurm" ]] && dep_sv="$(join_deps "${d1}" "${d2}")"
    submit_step "03_sv_viz" "${ROOT_DIR}/src/jobs/03_sv_compare_wally.sh" "${COMPARE_CPUS}" "${COMPARE_MEM}" "${COMPARE_TIME}" "${dep_sv}"
}

queue_clonality() {
    ensure_prereq "04_facets" "${FACETS_OUT_DIR}/${PAIR_ID}.facets_hisens_segments.tsv" queue_facets
    local d4="${LAST_JID}"
    local dep_cn=""
    [[ "${MODE}" == "slurm" ]] && dep_cn="$(join_deps "${d4}")"
    submit_step "05_clonality" "${ROOT_DIR}/src/jobs/05_clonality_bonus.sh" "${CLONALITY_CPUS}" "${CLONALITY_MEM}" "${CLONALITY_TIME}" "${dep_cn}"
}

run_target() {
    case "$1" in
        00|check)            queue_check ;;
        01|delly)            queue_delly ;;
        02|manta)            queue_manta ;;
        03|compare|wally)    queue_compare ;;
        04|facets)           queue_facets ;;
        05|clonality|bonus)  queue_clonality ;;
        core)
            queue_delly
            queue_manta
            queue_facets
            queue_compare
            ;;
        all)
            queue_delly
            queue_manta
            queue_facets
            queue_compare
            queue_clonality
            ;;
        *)
            echo "Unknown target: $1" >&2
            usage
            exit 1
            ;;
    esac
}

for target in "${TARGETS[@]}"; do
    run_target "${target}"
done
