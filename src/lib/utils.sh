#!/usr/bin/env bash
# Shared shell helpers for container/module execution, BAM staging, and input validation.

set -euo pipefail

log() {
    printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*" >&2
}

die() {
    log "ERROR: $*"
    exit 1
}

get_threads() {
    local fallback="${1:-4}"
    echo "${SLURM_CPUS_PER_TASK:-${SLURM_NTASKS:-${fallback}}}"
}

ensure_dirs() {
    mkdir -p "${WORK_DIR}" "${RESULTS_DIR}" "${LOGS_DIR}" "${LOCAL_CONTAINERS_DIR}" "${STAGED_BAM_DIR}"
}

apptainer_exec() {
    local sif="$1"
    shift
    [[ -f "${sif}" ]] || die "Container not found: ${sif}"
    local bind_args=()
    if [[ -n "${APPTAINER_BIND:-}" ]]; then
        IFS=',' read -r -a raw_binds <<< "${APPTAINER_BIND}"
        for b in "${raw_binds[@]}"; do
            b="${b#"${b%%[![:space:]]*}"}"
            b="${b%"${b##*[![:space:]]}"}"
            local host_path="${b%%:*}"
            if [[ -n "${host_path}" && -e "${host_path}" ]]; then
                bind_args+=(--bind "${b}")
            fi
        done
    fi
    "${APPTAINER_BIN}" exec "${bind_args[@]}" "${sif}" "$@"
}

find_or_pull_sif() {
    local target_sif="$1"
    local uri="$2"
    local glob_pattern="${3:-}"

    if [[ -f "${target_sif}" ]]; then
        echo "${target_sif}"
        return 0
    fi

    if [[ -n "${glob_pattern}" && -d "${IBU_CONTAINERS_DIR}" ]]; then
        local shared_match
        shared_match="$(find "${IBU_CONTAINERS_DIR}" -maxdepth 1 -type f -iname "${glob_pattern}" 2>/dev/null | sort | tail -n 1 || true)"
        if [[ -n "${shared_match}" ]]; then
            echo "${shared_match}"
            return 0
        fi
    fi

    mkdir -p "$(dirname "${target_sif}")"
    log "Pulling container ${uri} -> ${target_sif}"
    "${APPTAINER_BIN}" pull "${target_sif}" "${uri}" >&2
    echo "${target_sif}"
}

run_samtools() {
    if [[ "${EXEC_BACKEND}" == "apptainer" ]]; then
        local sif
        sif="$(find_or_pull_sif "${SAMTOOLS_SIF}" "${SAMTOOLS_URI}" "*samtools*.sif")"
        apptainer_exec "${sif}" samtools "$@"
    elif [[ "${EXEC_BACKEND}" == "module" ]]; then
        module load "${SAMTOOLS_MODULE}" >/dev/null 2>&1 || true
        samtools "$@"
    else
        die "Unsupported EXEC_BACKEND: ${EXEC_BACKEND}"
    fi
}

run_bcftools() {
    if [[ "${EXEC_BACKEND}" == "apptainer" ]]; then
        local sif
        sif="$(find_or_pull_sif "${BCFTOOLS_SIF}" "${BCFTOOLS_URI}" "*bcftools*.sif")"
        apptainer_exec "${sif}" bcftools "$@"
    elif [[ "${EXEC_BACKEND}" == "module" ]]; then
        module load "${BCFTOOLS_MODULE}" >/dev/null 2>&1 || true
        bcftools "$@"
    else
        die "Unsupported EXEC_BACKEND: ${EXEC_BACKEND}"
    fi
}

run_rscript() {
    if [[ "${EXEC_BACKEND}" == "apptainer" ]]; then
        apptainer_exec "${R_SIF}" Rscript "$@"
    elif [[ "${EXEC_BACKEND}" == "module" ]]; then
        module load "${R_MODULE}" >/dev/null 2>&1 || true
        Rscript "$@"
    else
        die "Unsupported EXEC_BACKEND: ${EXEC_BACKEND}"
    fi
}

run_python() {
    if [[ "${EXEC_BACKEND}" == "apptainer" ]]; then
        if [[ -f "${PYTHON_SIF}" ]]; then
            apptainer_exec "${PYTHON_SIF}" python3 "$@"
        elif [[ "${PYTHON_SIF}" == "${PYCLONE_SIF}" ]]; then
            local sif
            sif="$(find_or_pull_sif "${PYCLONE_SIF}" "${PYCLONE_URI}" "*pyclone*.sif" || true)"
            if [[ -n "${sif}" && -f "${sif}" ]]; then
                apptainer_exec "${sif}" python3 "$@"
            else
                python3 "$@"
            fi
        else
            python3 "$@"
        fi
    elif [[ "${EXEC_BACKEND}" == "module" ]]; then
        module load "${PYTHON_MODULE}" >/dev/null 2>&1 || true
        python3 "$@"
    else
        python3 "$@"
    fi
}

# Stage symlinks with both .bam.bai and .bai names so Manta, Delly, Wally, and Samtools all locate indices.
stage_bam_links() {
    ensure_dirs
    [[ -f "${RAW_TUMOR_BAM}" ]] || die "Tumor BAM missing: ${RAW_TUMOR_BAM}"
    [[ -f "${RAW_NORMAL_BAM}" ]] || die "Normal BAM missing: ${RAW_NORMAL_BAM}"

    local t_bai="${RAW_TUMOR_BAI}"
    [[ -f "${t_bai}" ]] || t_bai="${RAW_TUMOR_BAM}.bai"
    [[ -f "${t_bai}" ]] || die "Tumor BAM index missing: checked ${RAW_TUMOR_BAI} and ${RAW_TUMOR_BAM}.bai"

    local n_bai="${RAW_NORMAL_BAI}"
    [[ -f "${n_bai}" ]] || n_bai="${RAW_NORMAL_BAM}.bai"
    [[ -f "${n_bai}" ]] || die "Normal BAM index missing: checked ${RAW_NORMAL_BAI} and ${RAW_NORMAL_BAM}.bai"

    TUMOR_BAM="${STAGED_BAM_DIR}/${TUMOR_ID}.recal.bam"
    NORMAL_BAM="${STAGED_BAM_DIR}/${NORMAL_ID}.recal.bam"

    ln -sfn "${RAW_TUMOR_BAM}" "${TUMOR_BAM}"
    ln -sfn "${t_bai}" "${TUMOR_BAM}.bai"
    ln -sfn "${t_bai}" "${STAGED_BAM_DIR}/${TUMOR_ID}.recal.bai"

    ln -sfn "${RAW_NORMAL_BAM}" "${NORMAL_BAM}"
    ln -sfn "${n_bai}" "${NORMAL_BAM}.bai"
    ln -sfn "${n_bai}" "${STAGED_BAM_DIR}/${NORMAL_ID}.recal.bai"

    export TUMOR_BAM NORMAL_BAM
}

resolve_ref_fasta() {
    if [[ -f "${REF_FASTA}" && -f "${REF_FASTA}.fai" ]]; then
        echo "${REF_FASTA}"
        return 0
    fi

    local bam_chr="" bam_len=""
    if [[ -f "${RAW_TUMOR_BAM}" ]]; then
        local bam_hdr
        bam_hdr="$(run_samtools view -H "${RAW_TUMOR_BAM}" 2>/dev/null || true)"

        # 1. Check BAM @SQ UR tag
        local ur_ref
        ur_ref="$(awk -F'\t' '/^@SQ/{for(i=1;i<=NF;i++) if($i~/^UR:/){sub(/^UR:(file:)?/,"",$i); print $i; exit}}' <<< "${bam_hdr}")"
        if [[ -n "${ur_ref}" && -f "${ur_ref}" && -f "${ur_ref}.fai" ]]; then
            log "Resolved reference FASTA from BAM @SQ UR tag: ${ur_ref}"
            echo "${ur_ref}"
            return 0
        fi

        # 2. Check BAM @PG command lines (BWA / GATK -R or .fa/.fasta argument)
        local pg_ref
        while IFS= read -r pg_ref; do
            if [[ -n "${pg_ref}" && -f "${pg_ref}" && -f "${pg_ref}.fai" ]]; then
                log "Resolved reference FASTA from BAM @PG header: ${pg_ref}"
                echo "${pg_ref}"
                return 0
            fi
        done < <(grep -oE '/[^[:space:]"]+\.(fa|fasta|fna)' <<< "${bam_hdr}" | sort -u || true)

        read -r bam_chr bam_len < <(awk -F'\t' '/^@SQ/{
            sn=""; ln="";
            for(i=1;i<=NF;i++){
                if($i~/^SN:/){sub(/^SN:/,"",$i); sn=$i}
                if($i~/^LN:/){sub(/^LN:/,"",$i); ln=$i}
            }
            if(sn!="" && ln!=""){print sn, ln; exit}
        }' <<< "${bam_hdr}") || true
    fi

    # 3. Search course and cluster reference directories for an indexed FASTA matching BAM @SQ contig 1
    local search_dirs=()
    [[ -d "${COURSE_DIR}" ]] && search_dirs+=("${COURSE_DIR}")
    [[ -d "$(dirname "${COURSE_DIR}")" ]] && search_dirs+=("$(dirname "${COURSE_DIR}")")
    [[ -d "/data/references" ]] && search_dirs+=("/data/references")

    if [[ "${#search_dirs[@]}" -gt 0 ]]; then
        local all_matches=() compat_matches=()
        while IFS= read -r fa; do
            [[ -f "${fa}.fai" ]] || continue
            all_matches+=("${fa}")
            if [[ -n "${bam_chr}" && -n "${bam_len}" ]]; then
                if awk -v c="${bam_chr}" -v l="${bam_len}" '$1==c && $2==l {found=1; exit} END{exit !found}' "${fa}.fai"; then
                    compat_matches+=("${fa}")
                fi
            fi
        done < <(find "${search_dirs[@]}" -maxdepth 4 -type f \( -name "*.fa" -o -name "*.fasta" -o -name "*.fna" \) 2>/dev/null | sort -u)

        if [[ "${#compat_matches[@]}" -ge 1 ]]; then
            log "Auto-detected compatible reference FASTA (${bam_chr}:${bam_len}): ${compat_matches[0]}"
            echo "${compat_matches[0]}"
            return 0
        elif [[ "${#all_matches[@]}" -eq 1 ]]; then
            log "Auto-detected reference FASTA: ${all_matches[0]}"
            echo "${all_matches[0]}"
            return 0
        elif [[ "${#all_matches[@]}" -gt 1 ]]; then
            log "Multiple indexed FASTA files found (none matched ${bam_chr}:${bam_len} or BAM header unavailable):"
            printf '  %s\n' "${all_matches[@]}" >&2
            die "Set REF_FASTA explicitly in src/config.sh"
        fi
    fi

    die "Indexed reference FASTA not found at REF_FASTA=${REF_FASTA}. Set REF_FASTA in src/config.sh."
}

get_bam_sample_name() {
    local bam="$1"
    local fallback="$2"
    local sm
    sm="$(run_samtools view -H "${bam}" \
        | awk -F'\t' '/^@RG/{for(i=1;i<=NF;i++) if($i~/^SM:/){sub(/^SM:/,"",$i); print $i; exit}}' || true)"
    if [[ -n "${sm}" ]]; then
        echo "${sm}"
    else
        echo "${fallback}"
    fi
}

resolve_snv_vcf() {
    if [[ -n "${SNV_VCF:-}" ]]; then
        [[ -f "${SNV_VCF}" ]] || die "Configured SNV_VCF does not exist: ${SNV_VCF}"
        echo "${SNV_VCF}"
        return 0
    fi

    [[ -d "${SNV_VCF_DIR}" ]] || die "SNV_VCF_DIR does not exist: ${SNV_VCF_DIR}"

    local matches=()
    while IFS= read -r vcf; do
        matches+=("${vcf}")
    done < <(find "${SNV_VCF_DIR}" -maxdepth 2 -type f \( -name "*.vcf.gz" -o -name "*.vcf" \) 2>/dev/null | sort)

    [[ "${#matches[@]}" -gt 0 ]] || die "No VCF found in ${SNV_VCF_DIR}. Set SNV_VCF in src/config.sh."

    # Prefer file matching TUMOR_ID if multiple VCFs exist
    for vcf in "${matches[@]}"; do
        if [[ "$(basename "${vcf}")" == *"${TUMOR_ID}"* ]]; then
            echo "${vcf}"
            return 0
        fi
    done

    if [[ "${#matches[@]}" -eq 1 ]]; then
        echo "${matches[0]}"
        return 0
    fi

    log "Multiple VCFs found in ${SNV_VCF_DIR}; using first match: ${matches[0]} (set SNV_VCF in src/config.sh to override)"
    echo "${matches[0]}"
}
