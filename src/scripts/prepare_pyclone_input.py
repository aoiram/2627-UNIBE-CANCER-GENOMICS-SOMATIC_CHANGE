#!/usr/bin/env python3
"""Intersect somatic SNV VCF read counts with FACETS allele-specific copy numbers for PyClone-VI.
Compatible with Python 3.5+ (no f-strings or variable type annotations).
"""

import argparse
import csv
import gzip
import re
import sys


def str2bool(val):
    return val.strip().lower() in ("1", "true", "yes", "y")


def norm_chrom(chrom):
    c = chrom.strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    if c == "23":
        return "X"
    if c == "24":
        return "Y"
    return c


def open_maybe_gz(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def load_purity(summary_tsv):
    with open(summary_tsv, "r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        row = next(reader, None)
        if not row:
            raise ValueError("Empty FACETS summary table: {}".format(summary_tsv))
        for col in ("purity", "purity_hisens_fit"):
            val = row.get(col, "NA")
            if val not in ("", "NA", "NaN", None):
                p = float(val)
                if 0.01 <= p <= 1.0:
                    return p
    sys.stderr.write("WARNING: FACETS purity was NA; defaulting to 0.50 for CCF scaling\n")
    return 0.50


def load_segments(segments_tsv):
    segs_by_chr = {}
    with open(segments_tsv, "r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            tcn_raw = row.get("tcn.em", "NA")
            lcn_raw = row.get("lcn.em", "NA")
            if tcn_raw in ("", "NA", None):
                continue
            tcn = int(float(tcn_raw))
            if tcn <= 0:
                continue
            if lcn_raw in ("", "NA", None):
                if tcn == 1:
                    lcn = 0
                elif tcn == 2:
                    lcn = 1
                else:
                    continue
            else:
                lcn = int(float(lcn_raw))

            minor_cn = min(lcn, tcn - lcn)
            major_cn = max(lcn, tcn - lcn)
            if major_cn <= 0 or minor_cn < 0:
                continue

            chrom = norm_chrom(row["chrom"])
            start = int(float(row["start"]))
            end = int(float(row["end"]))
            segs_by_chr.setdefault(chrom, []).append((start, end, tcn, major_cn, minor_cn))

    for chrom in segs_by_chr:
        segs_by_chr[chrom].sort(key=lambda x: x[0])
    return segs_by_chr


def find_overlapping_cn(segs_by_chr, chrom, pos):
    for start, end, tcn, major_cn, minor_cn in segs_by_chr.get(chrom, ()):
        if start <= pos <= end:
            return tcn, major_cn, minor_cn
    return None


def extract_gene(info_str, csq_gene_idx):
    for field in info_str.split(";"):
        if field.startswith("CSQ=") and csq_gene_idx >= 0:
            first_tx = field[4:].split(",")[0].split("|")
            if csq_gene_idx < len(first_tx) and first_tx[csq_gene_idx]:
                return first_tx[csq_gene_idx]
        elif field.startswith("ANN="):
            parts = field[4:].split(",")[0].split("|")
            if len(parts) > 3 and parts[3]:
                return parts[3]
        elif field.startswith("GENE="):
            return field[5:]
    return "."


def parse_af_float(raw_str):
    s = raw_str.split(",")[0].strip()
    if s.endswith("%"):
        return float(s[:-1]) / 100.0
    return float(s)


def extract_counts_from_info(info_str):
    info_kv = {}
    for item in info_str.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            info_kv[k] = v
    if "DP4" in info_kv:
        p = info_kv["DP4"].split(",")
        if len(p) == 4 and all(x.isdigit() for x in p):
            return int(p[0]) + int(p[1]), int(p[2]) + int(p[3])
    if "AD" in info_kv:
        p = info_kv["AD"].split(",")
        if len(p) >= 2 and p[0].isdigit() and p[1].isdigit():
            return int(p[0]), int(p[1])
    if "DP" in info_kv and ("AF" in info_kv or "VAF" in info_kv):
        try:
            dp = int(info_kv["DP"])
            af = parse_af_float(info_kv.get("AF") or info_kv.get("VAF"))
            alt_c = int(round(dp * af))
            return max(0, dp - alt_c), alt_c
        except ValueError:
            pass
    return None


def extract_counts(fmt_keys, sample_vals, ref_base, alt_base, info_str):
    if fmt_keys and sample_vals:
        kv = dict(zip(fmt_keys, sample_vals))

        # GATK Mutect2 / BCFtools / VarDict: AD=ref,alt
        if "AD" in kv and kv["AD"] not in (".", ""):
            parts = kv["AD"].split(",")
            if len(parts) >= 2 and parts[0].isdigit() and parts[1].isdigit():
                return int(parts[0]), int(parts[1])
            # VarScan2: RD=ref, AD=alt (single integer)
            if len(parts) == 1 and parts[0].isdigit() and "RD" in kv and kv["RD"].isdigit():
                return int(kv["RD"]), int(parts[0])

        # FreeBayes: RO=ref, AO=alt
        if "RO" in kv and "AO" in kv:
            ao_first = kv["AO"].split(",")[0]
            if kv["RO"].isdigit() and ao_first.isdigit():
                return int(kv["RO"]), int(ao_first)

        # Platypus / Caveman: NR=total, NV=variant
        if "NR" in kv and "NV" in kv:
            nr_first = kv["NR"].split(",")[0]
            nv_first = kv["NV"].split(",")[0]
            if nr_first.isdigit() and nv_first.isdigit():
                nv = int(nv_first)
                return max(0, int(nr_first) - nv), nv

        # Strelka2 somatic SNV tier1 counts (AU, CU, GU, TU)
        r_tag = "{}U".format(ref_base.upper())
        a_tag = "{}U".format(alt_base.upper())
        if r_tag in kv and a_tag in kv:
            try:
                r_cnt = int(kv[r_tag].split(",")[0])
                a_cnt = int(kv[a_tag].split(",")[0])
                return r_cnt, a_cnt
            except ValueError:
                pass

        # Generic DP + AF / VAF / FREQ
        if "DP" in kv and any(k in kv for k in ("AF", "VAF", "FREQ")):
            try:
                dp = int(kv["DP"])
                af_raw = kv.get("AF") or kv.get("VAF") or kv.get("FREQ")
                af = parse_af_float(af_raw)
                alt_c = int(round(dp * af))
                ref_c = max(0, dp - alt_c)
                return ref_c, alt_c
            except ValueError:
                pass

    return extract_counts_from_info(info_str)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--segments", required=True)
    ap.add_argument("--summary", required=True)
    ap.add_argument("--tumor-id", required=True)
    ap.add_argument("--normal-id", required=True)
    ap.add_argument("--pass-only", default="true")
    ap.add_argument("--snv-only", default="true")
    ap.add_argument("--autosomes-only", default="true")
    ap.add_argument("--min-depth", type=int, default=20)
    ap.add_argument("--min-alt", type=int, default=3)
    ap.add_argument("--out-pyclone", required=True)
    ap.add_argument("--out-annotated", required=True)
    args = ap.parse_args()

    pass_only = str2bool(args.pass_only)
    snv_only = str2bool(args.snv_only)
    autosomes_only = str2bool(args.autosomes_only)
    autosome_set = set(str(i) for i in range(1, 23))

    purity = load_purity(args.summary)
    segs_by_chr = load_segments(args.segments)

    csq_gene_idx = -1
    has_header = False
    tumor_col_idx = None
    pyclone_rows = []
    annot_rows = []
    seen_ids = set()
    first_record_preview = None

    with open_maybe_gz(args.vcf) as fh:
        for line in fh:
            if line.startswith("##"):
                if "ID=CSQ" in line and "Format:" in line:
                    m = re.search(r"Format:\s*([^\">]+)", line)
                    if m:
                        cols = [c.strip() for c in m.group(1).split("|")]
                        if "SYMBOL" in cols:
                            csq_gene_idx = cols.index("SYMBOL")
                continue

            if line.startswith("#CHROM"):
                has_header = True
                hdr = line.rstrip("\r\n").lstrip("#").split("\t")
                if len(hdr) >= 10:
                    samples = hdr[9:]
                    if args.tumor_id in samples:
                        tumor_col_idx = 9 + samples.index(args.tumor_id)
                    else:
                        upper_s = [s.upper() for s in samples]
                        if "TUMOR" in upper_s:
                            tumor_col_idx = 9 + upper_s.index("TUMOR")
                        elif args.normal_id in samples and len(samples) >= 2:
                            other = [i for i, s in enumerate(samples) if s != args.normal_id][0]
                            tumor_col_idx = 9 + other
                        else:
                            tumor_col_idx = 9
                    sys.stderr.write(
                        "Selected tumor sample column: {} (purity={:.4f})\n".format(
                            hdr[tumor_col_idx], purity
                        )
                    )
                else:
                    sys.stderr.write(
                        "Site-only VCF header (8 columns); extracting allele counts from INFO (purity={:.4f})\n".format(
                            purity
                        )
                    )
                continue

            if not line.strip() or not has_header:
                continue

            parts = line.rstrip("\r\n").split("\t")
            if first_record_preview is None:
                first_record_preview = " | ".join(parts[: min(len(parts), 11)])

            chrom_raw, pos_str, _, ref, alt, _, filt, info = parts[:8]

            if pass_only and filt not in ("PASS", "."):
                continue

            if "," in alt:
                continue
            if snv_only and (len(ref) != 1 or len(alt) != 1):
                continue

            chrom = norm_chrom(chrom_raw)
            if autosomes_only and chrom not in autosome_set:
                continue

            pos = int(pos_str)
            cn_hit = find_overlapping_cn(segs_by_chr, chrom, pos)
            if cn_hit is None:
                continue
            tcn, major_cn, minor_cn = cn_hit

            fmt_keys = parts[8].split(":") if len(parts) >= 9 else []
            sample_vals = (
                parts[tumor_col_idx].split(":")
                if (tumor_col_idx is not None and tumor_col_idx < len(parts))
                else []
            )
            counts = extract_counts(fmt_keys, sample_vals, ref, alt, info)
            if counts is None:
                continue
            ref_c, alt_c = counts
            depth = ref_c + alt_c
            if depth < args.min_depth or alt_c < args.min_alt:
                continue

            gene = extract_gene(info, csq_gene_idx)
            mut_id = "chr{}:{}:{}>{}".format(chrom, pos, ref, alt)
            if gene != ".":
                mut_id = "{}:{}".format(mut_id, gene)
            if mut_id in seen_ids:
                continue
            seen_ids.add(mut_id)

            normal_cn = 2 if (chrom in autosome_set or chrom == "X") else 1
            vaf = float(alt_c) / float(depth)
            cn_genotype = "{}/{}".format(major_cn, minor_cn)

            pyclone_rows.append({
                "mutation_id": mut_id,
                "sample_id": args.tumor_id,
                "ref_counts": ref_c,
                "alt_counts": alt_c,
                "normal_cn": normal_cn,
                "major_cn": major_cn,
                "minor_cn": minor_cn,
                "tumour_content": "{:.4f}".format(purity),
            })
            annot_rows.append({
                "mutation_id": mut_id,
                "chrom": chrom,
                "pos": pos,
                "ref": ref,
                "alt": alt,
                "gene": gene,
                "ref_counts": ref_c,
                "alt_counts": alt_c,
                "depth": depth,
                "vaf": "{:.4f}".format(vaf),
                "tcn": tcn,
                "major_cn": major_cn,
                "minor_cn": minor_cn,
                "cn_genotype": cn_genotype,
                "purity": "{:.4f}".format(purity),
            })

    if not pyclone_rows:
        raise RuntimeError(
            "No mutations remained after filtering and CNV segment intersection. First VCF row preview: {}".format(
                first_record_preview
            )
        )

    with open(args.out_pyclone, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["mutation_id", "sample_id", "ref_counts", "alt_counts",
                        "normal_cn", "major_cn", "minor_cn", "tumour_content"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(pyclone_rows)

    with open(args.out_annotated, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["mutation_id", "chrom", "pos", "ref", "alt", "gene",
                        "ref_counts", "alt_counts", "depth", "vaf", "tcn",
                        "major_cn", "minor_cn", "cn_genotype", "purity"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(annot_rows)

    sys.stderr.write(
        "Prepared {} mutations for PyClone-VI -> {}\n".format(len(pyclone_rows), args.out_pyclone)
    )


if __name__ == "__main__":
    main()
