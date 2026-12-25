#!/usr/bin/env python3
"""Populate report/results_macros.tex and report/figures/ from completed pipeline outputs in results/."""

import csv
import glob
import gzip
import os
import re
import shutil
from pathlib import Path


def tex_escape(text):
    repl = {
        "\\": r"\textbackslash{}",
        "_": r"\_",
        "%": r"\%",
        "&": r"\&",
        "#": r"\#",
    }
    return "".join(repl.get(ch, ch) for ch in str(text))


def parse_summary_count(txt_path, label_prefix):
    if not txt_path.exists():
        return None
    for line in txt_path.read_text(encoding="utf-8").splitlines():
        if line.strip().startswith(label_prefix):
            parts = line.split(":")
            if len(parts) >= 2 and parts[1].strip().isdigit():
                return parts[1].strip()
    return None


def save_paired_wally(src_path, dst_path):
    """Arrange Wally vertical Tumor/Normal stack side-by-side (Tumor left, Normal right) with shared ruler."""
    try:
        from PIL import Image
        import numpy as np
    except ImportError:
        shutil.copy2(src_path, dst_path)
        return

    arr = np.array(Image.open(src_path).convert("RGB"))
    h, _, _ = arr.shape
    full_lines = [
        y for y in range(10, h - 10)
        if np.all(arr[y, :, :].max(axis=1) < 190) and np.std(arr[y, :, :]) < 10
    ]
    if not full_lines:
        shutil.copy2(src_path, dst_path)
        return

    ruler_end = full_lines[0] + 1
    div_y = next((y for y in full_lines if y > max(150, h // 4)), None)
    if div_y is None:
        shutil.copy2(src_path, dst_path)
        return

    border_rgb = arr[ruler_end - 1, 0, :]
    ruler = arr[:ruler_end, :, :]
    track1 = np.vstack([ruler, arr[ruler_end:div_y, :, :]])
    track2 = np.vstack([ruler, arr[div_y + 1 :, :, :]])
    max_h = max(track1.shape[0], track2.shape[0])

    def pad_panel(panel, target_h):
        out = panel.copy()
        if out.shape[0] < target_h:
            pad = np.full((target_h - out.shape[0], out.shape[1], 3), 255, dtype=np.uint8)
            pad[:, 0, :] = border_rgb
            pad[:, -1, :] = border_rgb
            out = np.vstack([out, pad])
        out[-1, :, :] = border_rgb
        return out

    p1 = pad_panel(track1, max_h)
    p2 = pad_panel(track2, max_h)
    gap = np.full((max_h, 28, 3), 255, dtype=np.uint8)
    Image.fromarray(np.hstack([p1, gap, p2])).save(dst_path)


def find_manta_bnd_inversions(manta_vcf_gz):
    """Return set of Manta BND IDs that represent intrachromosomal inversions ([p[s or s]p] VCF 4.2 notation)."""
    inv_ids = set()
    if not manta_vcf_gz.exists():
        return inv_ids
    with gzip.open(str(manta_vcf_gz), "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\r\n").split("\t")
            chrom, _, sv_id, _, alt = parts[:5]
            m = re.search(r"[\[\]]([^:\[\]]+):([0-9]+)[\[\]]", alt)
            if not m or m.group(1) != chrom:
                continue
            if re.match(r"^\[[^\[\]]+\[[A-Za-z]+$", alt) or re.match(r"^[A-Za-z]+\][^\[\]]+\]$", alt):
                inv_ids.add(sv_id)
    return inv_ids


def main():
    root = Path(__file__).resolve().parents[2]
    results = root / "results"
    if not (results / "04_facets").exists() and (results / "results").is_dir():
        results = results / "results"

    report_dir = root / "report"
    figs_dir = report_dir / "figures"
    figs_dir.mkdir(parents=True, exist_ok=True)

    pair_id = os.environ.get("PAIR_ID", "AD2881__AD2882")

    macros = {
        "dellyAllTotal": r"\pending{TBD}",
        "dellyPassTotal": r"\pending{TBD}",
        "mantaAllTotal": r"\pending{TBD}",
        "mantaPassTotal": r"\pending{TBD}",
        "consensusSvTotal": r"\pending{TBD}",
        "dellyOnlyTotal": r"\pending{TBD}",
        "mantaOnlyTotal": r"\pending{TBD}",
        "svDelDelly": r"\pending{TBD}",
        "svDelManta": r"\pending{TBD}",
        "svDelConsensus": r"\pending{TBD}",
        "svDupDelly": r"\pending{TBD}",
        "svDupManta": r"\pending{TBD}",
        "svDupConsensus": r"\pending{TBD}",
        "svInvDelly": r"\pending{TBD}",
        "svInvManta": r"\pending{TBD}",
        "svInvConsensus": r"\pending{TBD}",
        "svBndDelly": r"\pending{TBD}",
        "svBndManta": r"\pending{TBD}",
        "svBndConsensus": r"\pending{TBD}",
        "svInsDelly": r"\pending{TBD}",
        "svInsManta": r"\pending{TBD}",
        "svInsConsensus": r"\pending{TBD}",
        "topSvOneLocus": r"\pending{top SV \#1}",
        "topSvOneType": r"\pending{SVTYPE}",
        "topSvOneSupport": r"\pending{PE+SR}",
        "topSvTwoLocus": r"\pending{top SV \#2}",
        "topSvTwoType": r"\pending{SVTYPE}",
        "topSvTwoSupport": r"\pending{PE+SR}",
        "facetsPurity": r"\pending{TBD}",
        "facetsPloidy": r"\pending{TBD}",
        "facetsDipLogR": r"\pending{TBD}",
        "facetsSegsPurity": r"\pending{TBD}",
        "facetsSegsHisens": r"\pending{TBD}",
        "facetsFga": r"\pending{TBD\%}",
        "facetsFracLoh": r"\pending{TBD\%}",
        "facetsFlags": r"\pending{TBD}",
        "clonalityMethod": r"\texttt{PyClone-VI}",
        "clonalityNumSnvs": r"\pending{TBD}",
        "clonalityNumClusters": r"\pending{TBD}",
        "clonalityTrunkCcf": r"\pending{TBD}",
        "clonalityTrunkSnvs": r"\pending{TBD}",
        "clonalitySubcloneSummary": r"\pending{TBD}",
        "clonalityPhylogenyNote": r"\pending{TBD}",
    }

    # 1. Delly & Manta raw candidate counts
    d_all = parse_summary_count(results / "01_delly" / f"{pair_id}.delly_summary.txt", "All somatic candidates")
    if d_all is not None:
        macros["dellyAllTotal"] = d_all
    m_all = parse_summary_count(results / "02_manta" / f"{pair_id}.manta_summary.txt", "All somatic candidates")
    if m_all is not None:
        macros["mantaAllTotal"] = m_all

    # 2. SV comparison summary & top somatic candidates (handling VCF 4.2 BND-encoded inversions from Manta)
    delly_tsv = results / "03_sv_comparison" / f"{pair_id}.delly_somatic_svs.tsv"
    manta_tsv = results / "03_sv_comparison" / f"{pair_id}.manta_somatic_svs.tsv"
    manta_pass_vcf = results / "02_manta" / f"{pair_id}.manta.somatic.pass.vcf.gz"

    if delly_tsv.exists() and manta_tsv.exists():
        manta_inv_ids = find_manta_bnd_inversions(manta_pass_vcf)
        with delly_tsv.open("r", encoding="utf-8") as fh:
            d_rows = list(csv.DictReader(fh, delimiter="\t"))
        with manta_tsv.open("r", encoding="utf-8") as fh:
            m_rows = list(csv.DictReader(fh, delimiter="\t"))

        for r in m_rows:
            if r["svtype"] == "BND" and (r["sv_id"] in manta_inv_ids):
                r["svtype"] = "INV"

        window_bp = 500
        used_m = set()
        matched_pairs = []
        matched_d = set()
        for di, dr in enumerate(d_rows):
            best_mi = None
            best_dist = None
            for mi, mr in enumerate(m_rows):
                if mi in used_m:
                    continue
                if mr["svtype"] != dr["svtype"] or mr["chrom1"] != dr["chrom1"] or mr["chrom2"] != dr["chrom2"]:
                    continue
                d1 = abs(int(mr["pos1"]) - int(dr["pos1"]))
                d2 = abs(int(mr["pos2"]) - int(dr["pos2"]))
                if d1 <= window_bp and d2 <= window_bp:
                    if best_dist is None or (d1 + d2) < best_dist:
                        best_dist = d1 + d2
                        best_mi = mi
            if best_mi is not None:
                used_m.add(best_mi)
                matched_d.add(di)
                matched_pairs.append((dr, m_rows[best_mi]))

        type_map = {"DEL": "Del", "DUP": "Dup", "INV": "Inv", "BND": "Bnd", "INS": "Ins"}
        for st, tag in type_map.items():
            dn = sum(1 for r in d_rows if r["svtype"] == st)
            mn = sum(1 for r in m_rows if r["svtype"] == st)
            cn = sum(1 for dr, _ in matched_pairs if dr["svtype"] == st)
            macros[f"sv{tag}Delly"] = str(dn)
            macros[f"sv{tag}Manta"] = str(mn)
            macros[f"sv{tag}Consensus"] = str(cn)

        macros["dellyPassTotal"] = str(len(d_rows))
        macros["mantaPassTotal"] = str(len(m_rows))
        macros["consensusSvTotal"] = str(len(matched_pairs))
        macros["dellyOnlyTotal"] = str(max(0, len(d_rows) - len(matched_pairs)))
        macros["mantaOnlyTotal"] = str(max(0, len(m_rows) - len(matched_pairs)))

        # Build prioritized top somatic SV list:
        # 1) PASS consensus SVs, 2) highest-support clean somatic calls (norm_alt == 0)
        ranked_top = []
        for dr, mr in sorted(
            matched_pairs,
            key=lambda pm: -(int(pm[0]["tum_alt"]) + int(pm[1]["tum_alt"])),
        ):
            c1, p1, c2, p2 = mr["chrom1"], mr["pos1"], mr["chrom2"], mr["pos2"]
            locus = f"{c1}:{p1}-{p2}" if c1 == c2 else f"{c1}:{p1} / {c2}:{p2}"
            sup = f"Consensus: DELLY {dr['tum_alt']} + Manta {mr['tum_alt']} reads (0 normal)"
            ranked_top.append((locus, mr["svtype"], sup, c1, int(p1)))

        singles = []
        for mi, mr in enumerate(m_rows):
            if mi not in used_m and int(mr["norm_alt"]) == 0:
                singles.append(("Manta", mr))
        for di, dr in enumerate(d_rows):
            if di not in matched_d and int(dr["norm_alt"]) == 0:
                singles.append(("DELLY", dr))
        # Prefer split-read-validated precise somatic calls (tum_sr > 0) first, then total tumor read support
        singles.sort(key=lambda x: (0 if int(x[1]["tum_sr"]) > 0 else 1, -int(x[1]["tum_alt"])))

        for caller_lbl, sr in singles:
            c1, p1, c2, p2 = sr["chrom1"], sr["pos1"], sr["chrom2"], sr["pos2"]
            if "alt" in c1 or "random" in c1 or "alt" in c2 or "random" in c2:
                continue
            locus = f"{c1}:{p1}-{p2}" if c1 == c2 else f"{c1}:{p1} / {c2}:{p2}"
            sup = f"{caller_lbl} PASS: {sr['tum_alt']} tumor reads ({sr['tum_pe']} PE + {sr['tum_sr']} SR, 0 normal)"
            ranked_top.append((locus, sr["svtype"], sup, c1, int(p1)))

        for idx, prefix in ((0, "topSvOne"), (1, "topSvTwo")):
            if idx < len(ranked_top):
                locus, svt, sup, _, _ = ranked_top[idx]
                macros[f"{prefix}Locus"] = " / ".join(rf"\texttt{{{tex_escape(part)}}}" for part in locus.split(" / "))
                macros[f"{prefix}Type"] = rf"\texttt{{{tex_escape(svt)}}}"
                macros[f"{prefix}Support"] = tex_escape(sup)

    # 3. FACETS summary
    fac_tsv = results / "04_facets" / f"{pair_id}.purity_ploidy_summary.tsv"
    if fac_tsv.exists():
        with fac_tsv.open("r", encoding="utf-8") as fh:
            row = next(csv.DictReader(fh, delimiter="\t"), None)
        if row:
            macros["facetsPurity"] = tex_escape(row["purity"])
            macros["facetsPloidy"] = tex_escape(row["ploidy"])
            macros["facetsDipLogR"] = tex_escape(row["dipLogR"])
            macros["facetsSegsPurity"] = tex_escape(row["n_segments_purity"])
            macros["facetsSegsHisens"] = tex_escape(row["n_segments_hisens"])
            try:
                macros["facetsFga"] = f"{100.0 * float(row['fraction_genome_altered']):.1f}\\%"
            except ValueError:
                macros["facetsFga"] = tex_escape(row["fraction_genome_altered"])
            try:
                macros["facetsFracLoh"] = f"{100.0 * float(row['fraction_loh']):.2f}\\%"
            except ValueError:
                macros["facetsFracLoh"] = tex_escape(row["fraction_loh"])
            macros["facetsFlags"] = tex_escape(row["flags"])

    # 4. Clonality summary
    cl_tsv = results / "05_clonality" / f"{pair_id}.clonality_clusters_summary.tsv"
    if cl_tsv.exists():
        with cl_tsv.open("r", encoding="utf-8") as fh:
            c_rows = list(csv.DictReader(fh, delimiter="\t"))
        if c_rows:
            total_muts = sum(int(r["n_mutations"]) for r in c_rows)
            macros["clonalityMethod"] = rf"\texttt{{{tex_escape(c_rows[0]['method'])}}}"
            macros["clonalityNumSnvs"] = str(total_muts)
            macros["clonalityNumClusters"] = str(len(c_rows))
            macros["clonalityTrunkCcf"] = tex_escape(c_rows[0]["mean_cellular_prevalence"])
            macros["clonalityTrunkSnvs"] = tex_escape(c_rows[0]["n_mutations"])

            if len(c_rows) == 1:
                macros["clonalitySubcloneSummary"] = "No distinct subclonal cluster resolved (monoclonal fit)"
                macros["clonalityPhylogenyNote"] = "Monoclonal (single dominant clonal population)"
            else:
                macros["clonalityPhylogenyNote"] = tex_escape(c_rows[0]["phylogeny_note"])
                subs = [r for r in c_rows[1:]]
                desc = "; ".join(
                    f"C{r['cluster_id']}: CP={r['mean_cellular_prevalence']} ({r['n_mutations']} SNVs)"
                    for r in subs
                )
                macros["clonalitySubcloneSummary"] = tex_escape(desc)

    # 5. Copy available PNG figures into report/figures/
    fig_copies = [
        (results / "03_sv_comparison" / f"{pair_id}.sv_caller_comparison.png", figs_dir / f"{pair_id}.sv_caller_comparison.png"),
        (results / "04_facets" / f"{pair_id}.facets_genome_purity.png", figs_dir / f"{pair_id}.facets_genome_purity.png"),
        (results / "04_facets" / f"{pair_id}.facets_genome_hisens.png", figs_dir / f"{pair_id}.facets_genome_hisens.png"),
        (results / "04_facets" / f"{pair_id}.facets_spider_diagnostic.png", figs_dir / f"{pair_id}.facets_spider_diagnostic.png"),
        (results / "04_facets" / f"{pair_id}.facets_cn_state_summary.png", figs_dir / f"{pair_id}.facets_cn_state_summary.png"),
        (results / "05_clonality" / f"{pair_id}.clonality_overview.png", figs_dir / f"{pair_id}.clonality_overview.png"),
    ]
    copied = 0
    for src, dst in fig_copies:
        if src.exists():
            shutil.copy2(src, dst)
            copied += 1

    wally_pngs = sorted(glob.glob(str(results / "03_sv_comparison" / "wally_plots" / "*.png")))
    if wally_pngs:
        def find_wally_near(chrom, pos_int):
            prefix = str(pos_int)[:6]
            chr_clean = re.sub(r"[^A-Za-z0-9]", "", chrom)
            return next(
                (p for p in wally_pngs if f"_{chr_clean}_" in os.path.basename(p) and prefix in os.path.basename(p)),
                None,
            )

        w1 = find_wally_near(ranked_top[0][3], ranked_top[0][4]) if len(ranked_top) >= 1 else None
        w2 = find_wally_near(ranked_top[1][3], ranked_top[1][4]) if len(ranked_top) >= 2 else None
        w1 = w1 or wally_pngs[0]
        if w2 is None and len(wally_pngs) >= 2:
            w2 = next((p for p in wally_pngs if p != w1), None)
        if w1:
            save_paired_wally(w1, figs_dir / "wally_top1_paired.png")
            copied += 1
        if w2:
            save_paired_wally(w2, figs_dir / "wally_top2_paired.png")
            copied += 1

        w_del_true = find_wally_near("chr1", 227894537)
        w_del_germ = find_wally_near("chr18", 75858051)
        if w_del_true:
            save_paired_wally(w_del_true, figs_dir / "wally_del_true_paired.png")
            copied += 1
        if w_del_germ:
            save_paired_wally(w_del_germ, figs_dir / "wally_del_germline_paired.png")
            copied += 1

    # Re-render vector-clean 300-DPI report figures when inkscape + TSVs are available
    try:
        import shutil as _sh
        if _sh.which("inkscape"):
            import render_report_figures
            render_report_figures.render_all(root)
    except Exception as exc:
        print("Note: skipped vector figure re-render ({})".format(exc))

    # Write report/results_macros.tex
    out_tex = report_dir / "results_macros.tex"
    lines = [
        "% Auto-generated by src/scripts/update_report_metrics.py from results/",
        "",
    ]
    for k, v in macros.items():
        lines.append(f"\\newcommand{{\\{k}}}{{{v}}}")
    out_tex.write_text("\n".join(lines) + "\n", encoding="utf-8")

    resolved = sum(1 for v in macros.values() if r"\pending" not in v)
    print(f"Updated {out_tex} ({resolved}/{len(macros)} macros populated; {copied} figure(s) copied to {figs_dir})")


if __name__ == "__main__":
    main()
