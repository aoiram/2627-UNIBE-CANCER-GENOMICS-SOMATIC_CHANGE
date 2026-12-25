#!/usr/bin/env python3
"""Render publication-grade 300-DPI figures from completed pipeline TSVs using vector SVG + Inkscape."""

import csv
import gzip
import math
import os
import re
import subprocess
import tempfile
from pathlib import Path


def xml_esc(s):
    return (
        str(s)
        .replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def svg_to_png(svg_str, out_png, dpi=300):
    with tempfile.NamedTemporaryFile("w", suffix=".svg", delete=False, encoding="utf-8") as tf:
        tf.write(svg_str)
        svg_path = tf.name
    try:
        subprocess.run(
            ["inkscape", svg_path, "--export-type=png", "--export-dpi={}".format(dpi),
             "--export-background=#ffffff", "--export-background-opacity=1.0",
             "--export-filename={}".format(out_png)],
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
    finally:
        if os.path.exists(svg_path):
            os.remove(svg_path)


def find_manta_bnd_inversions(manta_vcf_gz):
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


def render_sv_comparison(results_dir, out_png):
    delly_tsv = results_dir / "03_sv_comparison" / "AD2881__AD2882.delly_somatic_svs.tsv"
    manta_tsv = results_dir / "03_sv_comparison" / "AD2881__AD2882.manta_somatic_svs.tsv"
    manta_vcf = results_dir / "02_manta" / "AD2881__AD2882.manta.somatic.pass.vcf.gz"

    inv_ids = find_manta_bnd_inversions(manta_vcf)
    with delly_tsv.open("r", encoding="utf-8") as f:
        d_rows = list(csv.DictReader(f, delimiter="\t"))
    with manta_tsv.open("r", encoding="utf-8") as f:
        m_rows = list(csv.DictReader(f, delimiter="\t"))

    for r in m_rows:
        if r["svtype"] == "BND" and r["sv_id"] in inv_ids:
            r["svtype"] = "INV"
            r["svlen"] = str(abs(int(r["pos2"]) - int(r["pos1"])))

    used_m = set()
    matched_pairs = []
    for dr in d_rows:
        for mi, mr in enumerate(m_rows):
            if mi in used_m:
                continue
            if mr["svtype"] == dr["svtype"] and mr["chrom1"] == dr["chrom1"] and mr["chrom2"] == dr["chrom2"]:
                if abs(int(mr["pos1"]) - int(dr["pos1"])) <= 500 and abs(int(mr["pos2"]) - int(dr["pos2"])) <= 500:
                    used_m.add(mi)
                    matched_pairs.append((dr, mr))
                    break

    classes = ["DEL", "DUP", "INV", "BND", "INS"]
    d_counts = [sum(1 for r in d_rows if r["svtype"] == c) for c in classes]
    m_counts = [sum(1 for r in m_rows if r["svtype"] == c) for c in classes]
    c_counts = [sum(1 for dr, _ in matched_pairs if dr["svtype"] == c) for c in classes]

    W, H = 1100, 460
    el = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="{}" height="{}" viewBox="0 0 {} {}">'.format(W, H, W, H),
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<style>text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #1f2933; }</style>',
    ]

    # Panel A: Normalized SV counts
    ax_x, ax_y, ax_w, ax_h = 85, 65, 425, 315
    ymax = 6
    el.append('<text x="{}" y="34" text-anchor="middle" font-size="15" font-weight="bold">A. Normalized PASS somatic SVs by class</text>'.format(ax_x + ax_w / 2))

    for yv in range(0, ymax + 1):
        yp = ax_y + ax_h - (yv / ymax) * ax_h
        el.append('<line x1="{}" y1="{:.1f}" x2="{}" y2="{:.1f}" stroke="#e5e7eb" stroke-width="1"/>'.format(ax_x, yp, ax_x + ax_w, yp))
        el.append('<text x="{}" y="{:.1f}" text-anchor="end" font-size="12">{}</text>'.format(ax_x - 10, yp + 4, yv))

    el.append('<line x1="{}" y1="{}" x2="{}" y2="{}" stroke="#374151" stroke-width="1.4"/>'.format(ax_x, ax_y, ax_x, ax_y + ax_h))
    el.append('<line x1="{}" y1="{}" x2="{}" y2="{}" stroke="#374151" stroke-width="1.4"/>'.format(ax_x, ax_y + ax_h, ax_x + ax_w, ax_y + ax_h))
    el.append('<text x="26" y="{}" text-anchor="middle" font-size="13" transform="rotate(-90 26 {})">PASS somatic SV count</text>'.format(ax_y + ax_h / 2, ax_y + ax_h / 2))
    el.append('<text x="{}" y="432" text-anchor="middle" font-size="13">Normalized SV class</text>'.format(ax_x + ax_w / 2))

    cols = ["#2b6cb0", "#d95f02", "#1b9e77"]
    labels = ["DELLY", "Manta", "Consensus"]
    grp_w = ax_w / len(classes)
    bar_w = 19
    for gi, cl in enumerate(classes):
        gx = ax_x + gi * grp_w + grp_w / 2
        vals = [d_counts[gi], m_counts[gi], c_counts[gi]]
        for bi, val in enumerate(vals):
            bx = gx + (bi - 1.5) * (bar_w + 2) + 1
            bh = (val / ymax) * ax_h
            by = ax_y + ax_h - bh
            if val > 0:
                el.append('<rect x="{:.1f}" y="{:.1f}" width="{}" height="{:.1f}" fill="{}" rx="1.5"/>'.format(bx, by, bar_w, bh, cols[bi]))
                el.append('<text x="{:.1f}" y="{:.1f}" text-anchor="middle" font-size="10.5" font-weight="bold">{}</text>'.format(bx + bar_w / 2, by - 5, val))
        el.append('<text x="{:.1f}" y="{}" text-anchor="middle" font-size="12.5">{}</text>'.format(gx, ax_y + ax_h + 22, cl))

    # Legend Panel A
    lx, ly = ax_x + ax_w - 115, ax_y + 10
    el.append('<rect x="{}" y="{}" width="110" height="72" fill="#ffffff" stroke="#d1d5db" rx="4"/>'.format(lx, ly))
    for bi, lbl in enumerate(labels):
        yy = ly + 16 + bi * 20
        el.append('<rect x="{}" y="{}" width="12" height="12" fill="{}"/>'.format(lx + 10, yy - 10, cols[bi]))
        el.append('<text x="{}" y="{}" font-size="12">{}</text>'.format(lx + 28, yy, lbl))

    # Panel B: Intrachromosomal length distribution
    bx_x, bx_y, bx_w, bx_h = 615, 65, 435, 315
    el.append('<text x="{}" y="34" text-anchor="middle" font-size="15" font-weight="bold">B. Intrachromosomal SV size distribution</text>'.format(bx_x + bx_w / 2))

    d_lens = [math.log10(int(r["svlen"])) for r in d_rows if r["svlen"] not in ("NA", "", "0") and int(r["svlen"]) > 0]
    m_lens = [math.log10(int(r["svlen"])) for r in m_rows if r["svlen"] not in ("NA", "", "0") and int(r["svlen"]) > 0]

    xmin, xmax = 1.5, 6.5
    bins = [1.5 + 0.5 * k for k in range(11)]
    d_hist = [sum(1 for v in d_lens if bins[k] <= v < bins[k + 1]) for k in range(len(bins) - 1)]
    m_hist = [sum(1 for v in m_lens if bins[k] <= v < bins[k + 1]) for k in range(len(bins) - 1)]
    ym_b = 4

    for yv in range(0, ym_b + 1):
        yp = bx_y + bx_h - (yv / ym_b) * bx_h
        el.append('<line x1="{}" y1="{:.1f}" x2="{}" y2="{:.1f}" stroke="#e5e7eb" stroke-width="1"/>'.format(bx_x, yp, bx_x + bx_w, yp))
        el.append('<text x="{}" y="{:.1f}" text-anchor="end" font-size="12">{}</text>'.format(bx_x - 10, yp + 4, yv))

    el.append('<line x1="{}" y1="{}" x2="{}" y2="{}" stroke="#374151" stroke-width="1.4"/>'.format(bx_x, bx_y, bx_x, bx_y + bx_h))
    el.append('<line x1="{}" y1="{}" x2="{}" y2="{}" stroke="#374151" stroke-width="1.4"/>'.format(bx_x, bx_y + bx_h, bx_x + bx_w, bx_y + bx_h))
    el.append('<text x="562" y="{}" text-anchor="middle" font-size="13" transform="rotate(-90 562 {})">SV count</text>'.format(bx_y + bx_h / 2, bx_y + bx_h / 2))
    el.append('<text x="{}" y="432" text-anchor="middle" font-size="13">log10(SV length in bp)</text>'.format(bx_x + bx_w / 2))

    for xv in [2, 3, 4, 5, 6]:
        xp = bx_x + ((xv - xmin) / (xmax - xmin)) * bx_w
        el.append('<line x1="{:.1f}" y1="{}" x2="{:.1f}" y2="{}" stroke="#374151" stroke-width="1.2"/>'.format(xp, bx_y + bx_h, xp, bx_y + bx_h + 5))
        el.append('<text x="{:.1f}" y="{}" text-anchor="middle" font-size="12">{}</text>'.format(xp, bx_y + bx_h + 21, xv))

    bw_px = bx_w / (len(bins) - 1)
    for k in range(len(bins) - 1):
        x0 = bx_x + k * bw_px + 3
        hw = (bw_px - 8) / 2
        if d_hist[k] > 0:
            dh = (d_hist[k] / ym_b) * bx_h
            el.append('<rect x="{:.1f}" y="{:.1f}" width="{:.1f}" height="{:.1f}" fill="#2b6cb0" fill-opacity="0.88" rx="1"/>'.format(x0, bx_y + bx_h - dh, hw, dh))
        if m_hist[k] > 0:
            mh = (m_hist[k] / ym_b) * bx_h
            el.append('<rect x="{:.1f}" y="{:.1f}" width="{:.1f}" height="{:.1f}" fill="#d95f02" fill-opacity="0.88" rx="1"/>'.format(x0 + hw + 2, bx_y + bx_h - mh, hw, mh))

    lx2, ly2 = bx_x + bx_w - 105, bx_y + 10
    el.append('<rect x="{}" y="{}" width="100" height="52" fill="#ffffff" stroke="#d1d5db" rx="4"/>'.format(lx2, ly2))
    el.append('<rect x="{}" y="{}" width="12" height="12" fill="#2b6cb0"/>'.format(lx2 + 10, ly2 + 8))
    el.append('<text x="{}" y="{}" font-size="12">DELLY</text>'.format(lx2 + 28, ly2 + 18))
    el.append('<rect x="{}" y="{}" width="12" height="12" fill="#d95f02"/>'.format(lx2 + 10, ly2 + 28))
    el.append('<text x="{}" y="{}" font-size="12">Manta</text>'.format(lx2 + 28, ly2 + 38))

    el.append("</svg>")
    svg_to_png("\n".join(el), out_png)


def render_facets_spider(results_dir, out_png):
    seg_tsv = results_dir / "04_facets" / "AD2881__AD2882.facets_hisens_segments.tsv"
    sum_tsv = results_dir / "04_facets" / "AD2881__AD2882.purity_ploidy_summary.tsv"
    with sum_tsv.open("r", encoding="utf-8") as f:
        srow = next(csv.DictReader(f, delimiter="\t"))
    dip = float(srow["dipLogR"])
    pur = float(srow["purity"])

    with seg_tsv.open("r", encoding="utf-8") as f:
        segs = list(csv.DictReader(f, delimiter="\t"))

    pts = []
    for s in segs:
        chrom = int(s["chrom"])
        if chrom > 22:
            continue
        nhet = int(s["nhet"])
        if nhet < 15:
            continue
        mafr = s["mafR"]
        if mafr in ("NA", ""):
            continue
        x = float(s["cnlr.median"]) - dip
        y = math.sqrt(max(0.0, float(mafr)))
        nmark = int(s["num.mark"])
        st = s["cn_state"]
        tcn = s["tcn.em"]
        lcn = s["lcn.em"]
        pts.append((x, y, nmark, chrom, st, "{}-{}".format(tcn, lcn)))

    # Theoretical curves (M, P, label, color, dash)
    curves = [
        (1, 0, "1-0", "#b2182b", ""),
        (2, 0, "2-0", "#d95f02", "5,3"),
        (3, 1, "3-1", "#2b6cb0", ""),
        (4, 2, "4-2", "#1b9e77", ""),
        (4, 1, "4-1", "#6a51a3", "4,3"),
        (5, 1, "5-1", "#08519c", "2,2"),
        (3, 0, "3-0", "#7f7f7f", "5,4"),
    ]

    def curve_xy(M, P, rho):
        x = math.log((rho * (M + P) + 2.0 * (1.0 - rho)) / 2.0, 2)
        y = abs(math.log((rho * M + (1.0 - rho)) / (rho * P + (1.0 - rho))))
        return x, y

    W, H = 1120, 490
    el = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="{}" height="{}" viewBox="0 0 {} {}">'.format(W, H, W, H),
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<style>text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #1f2933; }</style>',
    ]

    state_fill = {
        "DIPLOID": "#9ca3af",
        "GAIN": "#3b82f6",
        "AMP": "#1d4ed8",
        "HETLOSS_LOH": "#dc2626",
        "CN_LOH": "#f59e0b",
    }

    def draw_panel(px, py, pw, ph, xlim, ylim, title, clip_id, is_zoom):
        el.append('<defs><clipPath id="{}"><rect x="{}" y="{}" width="{}" height="{}"/></clipPath></defs>'.format(clip_id, px, py, pw, ph))
        el.append('<text x="{:.1f}" y="34" text-anchor="middle" font-size="15" font-weight="bold">{}</text>'.format(px + pw / 2, xml_esc(title)))

        def map_x(xv):
            return px + ((xv - xlim[0]) / (xlim[1] - xlim[0])) * pw

        def map_y(yv):
            return py + ph - ((yv - ylim[0]) / (ylim[1] - ylim[0])) * ph

        # Grid & ticks
        xticks = [-1.0, -0.5, 0.0, 0.5, 1.0, 1.5] if not is_zoom else [-0.4, -0.2, 0.0, 0.2, 0.4, 0.6]
        yticks = [0, 1, 2, 3, 4] if not is_zoom else [0.0, 0.2, 0.4, 0.6, 0.8]
        for yt in yticks:
            yy = map_y(yt)
            el.append('<line x1="{}" y1="{:.1f}" x2="{}" y2="{:.1f}" stroke="#e5e7eb" stroke-width="1"/>'.format(px, yy, px + pw, yy))
            el.append('<text x="{}" y="{:.1f}" text-anchor="end" font-size="11.5">{}</text>'.format(px - 8, yy + 4, "{:.1f}".format(yt) if is_zoom else yt))
        for xt in xticks:
            xx = map_x(xt)
            el.append('<line x1="{:.1f}" y1="{}" x2="{:.1f}" y2="{}" stroke="#f3f4f6" stroke-width="1"/>'.format(xx, py, xx, py + ph))
            el.append('<line x1="{:.1f}" y1="{}" x2="{:.1f}" y2="{}" stroke="#374151" stroke-width="1.2"/>'.format(xx, py + ph, xx, py + ph + 5))
            el.append('<text x="{:.1f}" y="{}" text-anchor="middle" font-size="11.5">{:.1f}</text>'.format(xx, py + ph + 20, xt))

        el.append('<rect x="{}" y="{}" width="{}" height="{}" fill="none" stroke="#374151" stroke-width="1.4"/>'.format(px, py, pw, ph))
        el.append('<text x="{:.1f}" y="452" text-anchor="middle" font-size="13">Log2R - dipLogR</text>'.format(px + pw / 2))
        el.append('<text x="{}" y="{:.1f}" text-anchor="middle" font-size="13" transform="rotate(-90 {} {:.1f})">|logOR| (sqrt mafR)</text>'.format(px - 46, py + ph / 2, px - 46, py + ph / 2))

        el.append('<g clip-path="url(#{})">'.format(clip_id))
        rhos = [0.01 * k for k in range(1, 96)]
        for M, P, lbl, col, dash in curves:
            coords = [curve_xy(M, P, r) for r in rhos]
            pts_str = " ".join("{:.1f},{:.1f}".format(map_x(cx), map_y(cy)) for cx, cy in coords)
            dash_attr = ' stroke-dasharray="{}"'.format(dash) if dash else ""
            el.append('<polyline fill="none" stroke="{}" stroke-width="1.8"{} points="{}"/>'.format(col, dash_attr, pts_str))
            if not is_zoom:
                ex, ey = coords[-1]
                el.append('<text x="{:.1f}" y="{:.1f}" font-size="11" font-weight="bold" fill="{}">{}</text>'.format(map_x(ex) + 3, map_y(ey) + 3, col, lbl))
            else:
                # Place expected diamond marker at rho = 0.30 and non-overlapping curve labels
                px30, py30 = curve_xy(M, P, pur)
                el.append('<rect x="{:.1f}" y="{:.1f}" width="6.5" height="6.5" fill="{}" stroke="#ffffff" stroke-width="0.8" transform="rotate(45 {:.1f} {:.1f})"/>'.format(
                    map_x(px30) - 3.25, map_y(py30) - 3.25, col, map_x(px30), map_y(py30)))
                if lbl == "1-0":
                    el.append('<text x="{:.1f}" y="{:.1f}" font-size="11" font-weight="bold" fill="{}">1-0</text>'.format(map_x(-0.33) + 7, map_y(curve_xy(1, 0, 0.40)[1]) + 3, col))
                elif lbl == "2-0":
                    el.append('<text x="{:.1f}" y="{:.1f}" font-size="11" font-weight="bold" fill="{}">2-0</text>'.format(map_x(0.0) + 5, map_y(0.78), col))
                elif lbl == "3-0":
                    el.append('<text x="{:.1f}" y="{:.1f}" font-size="11" font-weight="bold" fill="{}">3-0</text>'.format(map_x(0.19) + 6, map_y(0.78), col))
                elif lbl == "5-1":
                    el.append('<text x="{:.1f}" y="{:.1f}" text-anchor="end" font-size="10.5" font-weight="bold" fill="{}">3-1 / 4-1 / 5-1</text>'.format(map_x(0.60), map_y(0.73), col))
                elif lbl == "4-2":
                    el.append('<text x="{:.1f}" y="{:.1f}" text-anchor="end" font-size="11" font-weight="bold" fill="{}">4-2</text>'.format(map_x(0.60), map_y(0.32), col))

        # Plot observed segments
        for x, y, nmark, chrom, st, gt in sorted(pts, key=lambda z: 0 if z[4] == "DIPLOID" else 1):
            r_px = max(3.5, min(10.5, 2.2 * math.log10(max(10, nmark))))
            cfill = state_fill.get(st, "#6b7280")
            alpha = "0.42" if st == "DIPLOID" else "0.85"
            el.append('<circle cx="{:.1f}" cy="{:.1f}" r="{:.1f}" fill="{}" fill-opacity="{}" stroke="#111827" stroke-width="0.7"/>'.format(
                map_x(x), map_y(y), r_px, cfill, alpha))

        # Annotate notable altered segments in zoom panel without crossing lines
        if is_zoom:
            for x, y, nmark, chrom, st, gt in pts:
                if chrom == 12 and st == "AMP":
                    el.append('<text x="{:.1f}" y="{:.1f}" text-anchor="end" font-size="10.5" font-weight="bold">chr12p12.3 (5-1)</text>'.format(map_x(x) - 10, map_y(y) - 6))
                elif chrom == 17 and st == "AMP":
                    el.append('<text x="{:.1f}" y="{:.1f}" font-size="10.5" font-weight="bold">chr17p (subclonal)</text>'.format(map_x(x) + 12, map_y(y) - 5))
                elif chrom == 14 and st == "HETLOSS_LOH":
                    el.append('<text x="{:.1f}" y="{:.1f}" text-anchor="start" font-size="10.5" font-weight="bold">chr14q11.2 (1-0)</text>'.format(map_x(x) - 6, map_y(y) + 21))
                elif chrom == 8 and gt == "4-2":
                    el.append('<text x="{:.1f}" y="{:.1f}" font-size="10.5" font-weight="bold">chr8q11 (4-2)</text>'.format(map_x(x) + 12, map_y(y) + 4))
                elif chrom == 3 and st == "GAIN":
                    el.append('<text x="{:.1f}" y="{:.1f}" font-size="10.5" font-weight="bold">chr3q/5p/8q (3-1)</text>'.format(map_x(0.22), map_y(0.22)))

        if not is_zoom:
            # Draw dashed zoom indicator box
            zx0, zy1 = map_x(-0.45), map_y(0.85)
            zx1, zy0 = map_x(0.62), map_y(0.0)
            el.append('<rect x="{:.1f}" y="{:.1f}" width="{:.1f}" height="{:.1f}" fill="none" stroke="#111827" stroke-width="1.2" stroke-dasharray="4,3"/>'.format(
                zx0, zy1, zx1 - zx0, zy0 - zy1))
        el.append("</g>")

    draw_panel(80, 62, 430, 345, (-1.05, 1.75), (0.0, 4.3), "A. Full LogR vs. |logOR| surface", "clipA", False)
    draw_panel(615, 62, 465, 345, (-0.45, 0.62), (0.0, 0.85), "B. Zoomed region around origin (diamonds: p = 0.30)", "clipB", True)

    # Legend in Panel B top-left
    lx, ly = 626, 73
    el.append('<rect x="{}" y="{}" width="138" height="88" fill="#ffffff" fill-opacity="0.92" stroke="#d1d5db" rx="4"/>'.format(lx, ly))
    leg_items = [("Diploid (2-1)", "#9ca3af"), ("Gain (3-1 / 4-2)", "#3b82f6"), ("Amp (5-1)", "#1d4ed8"), ("Loss/LOH (1-0)", "#dc2626")]
    for idx, (lbl, col) in enumerate(leg_items):
        yy = ly + 17 + idx * 19
        el.append('<circle cx="{}" cy="{}" r="5" fill="{}" stroke="#111827" stroke-width="0.6"/>'.format(lx + 13, yy - 4, col))
        el.append('<text x="{}" y="{}" font-size="11">{}</text>'.format(lx + 25, yy, lbl))

    el.append("</svg>")
    svg_to_png("\n".join(el), out_png)


def render_facets_cn_span(results_dir, out_png):
    seg_tsv = results_dir / "04_facets" / "AD2881__AD2882.facets_hisens_segments.tsv"
    with seg_tsv.open("r", encoding="utf-8") as f:
        segs = [s for s in csv.DictReader(f, delimiter="\t") if int(s["chrom"]) <= 22]

    states = [
        ("HOMDEL", "HOMDEL (0)", "#b2182b"),
        ("HETLOSS_LOH", "LOSS / LOH (1/0)", "#ef8a62"),
        ("CN_LOH", "CN-LOH (2/0)", "#fdb863"),
        ("DIPLOID", "DIPLOID (2/1)", "#d1d5db"),
        ("GAIN", "GAIN (3-4N)", "#67a9cf"),
        ("AMP", "AMP (5N)", "#2166ac"),
    ]
    mbs = [sum(int(s["length_bp"]) for s in segs if s["cn_state"] == code) / 1e6 for code, _, _ in states]

    W, H = 840, 440
    px, py, pw, ph = 92, 62, 708, 285
    ymax = 2800.0
    el = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="{}" height="{}" viewBox="0 0 {} {}">'.format(W, H, W, H),
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<style>text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #1f2933; }</style>',
        '<text x="{:.1f}" y="34" text-anchor="middle" font-size="15.5" font-weight="bold">Autosomal genomic span by allele-specific CN state (chr1-22, FGA = 10.1%)</text>'.format(W / 2),
    ]

    for yv in [0, 500, 1000, 1500, 2000, 2500]:
        yy = py + ph - (yv / ymax) * ph
        el.append('<line x1="{}" y1="{:.1f}" x2="{}" y2="{:.1f}" stroke="#e5e7eb" stroke-width="1"/>'.format(px, yy, px + pw, yy))
        el.append('<text x="{}" y="{:.1f}" text-anchor="end" font-size="12">{}</text>'.format(px - 10, yy + 4, yv))

    el.append('<line x1="{}" y1="{}" x2="{}" y2="{}" stroke="#374151" stroke-width="1.4"/>'.format(px, py, px, py + ph))
    el.append('<line x1="{}" y1="{}" x2="{}" y2="{}" stroke="#374151" stroke-width="1.4"/>'.format(px, py + ph, px + pw, py + ph))
    el.append('<text x="26" y="{:.1f}" text-anchor="middle" font-size="13" transform="rotate(-90 26 {:.1f})">Autosomal span (Mb)</text>'.format(py + ph / 2, py + ph / 2))

    slot_w = pw / len(states)
    bar_w = 68
    for idx, ((_, lbl, col), val) in enumerate(zip(states, mbs)):
        cx = px + idx * slot_w + slot_w / 2
        bh = max(1.5 if val > 0 else 0.0, (val / ymax) * ph)
        by = py + ph - bh
        if bh > 0:
            el.append('<rect x="{:.1f}" y="{:.1f}" width="{}" height="{:.1f}" fill="{}" rx="2"/>'.format(cx - bar_w / 2, by, bar_w, bh, col))
        val_txt = "{:.2f} Mb".format(val) if (0 < val < 1.0) else "{:.1f} Mb".format(val)
        if 0 < val < 0.02:
            val_txt = "4.8 kb"
        el.append('<text x="{:.1f}" y="{:.1f}" text-anchor="middle" font-size="11.5" font-weight="bold">{}</text>'.format(cx, by - 7, val_txt))
        el.append('<text x="{:.1f}" y="{}" text-anchor="middle" font-size="12">{}</text>'.format(cx, py + ph + 26, xml_esc(lbl)))

    el.append("</svg>")
    svg_to_png("\n".join(el), out_png)


def render_clonality_overview(results_dir, out_png):
    mut_tsv = results_dir / "05_clonality" / "AD2881__AD2882.clonality_mutations_ccf.tsv"
    sum_tsv = results_dir / "05_clonality" / "AD2881__AD2882.clonality_clusters_summary.tsv"
    with mut_tsv.open("r", encoding="utf-8") as f:
        muts = list(csv.DictReader(f, delimiter="\t"))
    with sum_tsv.open("r", encoding="utf-8") as f:
        csum = next(csv.DictReader(f, delimiter="\t"))

    purity = float(muts[0]["purity"])
    cp_center = float(csum["mean_cellular_prevalence"])
    n_muts = len(muts)

    W, H = 1420, 470
    el = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="{}" height="{}" viewBox="0 0 {} {}">'.format(W, H, W, H),
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<style>text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #1f2933; }</style>',
    ]

    # Panel A: Raw VAF by CN state
    ax_x, ax_y, ax_w, ax_h = 72, 58, 345, 325
    el.append('<text x="{:.1f}" y="32" text-anchor="middle" font-size="14.5" font-weight="bold">A. Raw VAF by CN state (p = {:.2f})</text>'.format(ax_x + ax_w / 2, purity))

    for yv in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        yy = ax_y + ax_h - yv * ax_h
        el.append('<line x1="{}" y1="{:.1f}" x2="{}" y2="{:.1f}" stroke="#e5e7eb" stroke-width="1"/>'.format(ax_x, yy, ax_x + ax_w, yy))
        el.append('<text x="{}" y="{:.1f}" text-anchor="end" font-size="11.5">{:.1f}</text>'.format(ax_x - 8, yy + 4, yv))

    el.append('<rect x="{}" y="{}" width="{}" height="{}" fill="none" stroke="#374151" stroke-width="1.3"/>'.format(ax_x, ax_y, ax_w, ax_h))
    el.append('<text x="22" y="{:.1f}" text-anchor="middle" font-size="12.5" transform="rotate(-90 22 {:.1f})">Raw Variant Allele Frequency (VAF)</text>'.format(ax_y + ax_h / 2, ax_y + ax_h / 2))

    # Expected diploid clonal VAF line p/2
    y_exp = ax_y + ax_h - (purity / 2.0) * ax_h
    el.append('<line x1="{}" y1="{:.1f}" x2="{}" y2="{:.1f}" stroke="#4b5563" stroke-width="1.3" stroke-dasharray="5,4"/>'.format(ax_x, y_exp, ax_x + ax_w, y_exp))
    el.append('<text x="{:.1f}" y="{:.1f}" text-anchor="middle" font-size="10.5" fill="#374151">p/2 = 0.15</text>'.format(ax_x + ax_w * 0.50, y_exp - 7))

    groups = [("Diploid (2/1)", "#93c5fd"), ("Loss (1/0)", "#fca5a5"), ("Gain (3+)", "#86efac")]
    grp_vals = {"Diploid (2/1)": [], "Loss (1/0)": [], "Gain (3+)": []}
    for m in muts:
        tcn, min_cn, vaf = int(m["tcn"]), int(m["minor_cn"]), float(m["vaf"])
        if tcn == 2 and min_cn == 1:
            grp_vals["Diploid (2/1)"].append(vaf)
        elif tcn == 1:
            grp_vals["Loss (1/0)"].append(vaf)
        elif tcn >= 3:
            grp_vals["Gain (3+)"].append(vaf)

    gw = ax_w / len(groups)
    for gi, (glbl, gcol) in enumerate(groups):
        vals = sorted(grp_vals[glbl])
        cx = ax_x + gi * gw + gw / 2
        el.append('<text x="{:.1f}" y="{}" text-anchor="middle" font-size="12">{}</text>'.format(cx, ax_y + ax_h + 24, glbl))
        el.append('<text x="{:.1f}" y="{}" text-anchor="middle" font-size="10.5" fill="#6b7280">(n={})</text>'.format(cx, ax_y + ax_h + 40, len(vals)))
        if not vals:
            continue
        q1 = vals[int(0.25 * (len(vals) - 1))]
        med = vals[int(0.50 * (len(vals) - 1))]
        q3 = vals[int(0.75 * (len(vals) - 1))]
        iqr = q3 - q1
        lo_w = min([v for v in vals if v >= q1 - 1.5 * iqr] or [q1])
        hi_w = max([v for v in vals if v <= q3 + 1.5 * iqr] or [q3])

        def vy(v):
            return ax_y + ax_h - v * ax_h

        bw = 48
        el.append('<line x1="{:.1f}" y1="{:.1f}" x2="{:.1f}" y2="{:.1f}" stroke="#1f2937" stroke-width="1.2"/>'.format(cx, vy(lo_w), cx, vy(q1)))
        el.append('<line x1="{:.1f}" y1="{:.1f}" x2="{:.1f}" y2="{:.1f}" stroke="#1f2937" stroke-width="1.2"/>'.format(cx, vy(q3), cx, vy(hi_w)))
        el.append('<line x1="{:.1f}" y1="{:.1f}" x2="{:.1f}" y2="{:.1f}" stroke="#1f2937" stroke-width="1.2"/>'.format(cx - 14, vy(lo_w), cx + 14, vy(lo_w)))
        el.append('<line x1="{:.1f}" y1="{:.1f}" x2="{:.1f}" y2="{:.1f}" stroke="#1f2937" stroke-width="1.2"/>'.format(cx - 14, vy(hi_w), cx + 14, vy(hi_w)))
        box_h = max(2.0, vy(q1) - vy(q3))
        el.append('<rect x="{:.1f}" y="{:.1f}" width="{}" height="{:.1f}" fill="{}" stroke="#1f2937" stroke-width="1.2"/>'.format(cx - bw / 2, vy(q3), bw, box_h, gcol))
        el.append('<line x1="{:.1f}" y1="{:.1f}" x2="{:.1f}" y2="{:.1f}" stroke="#111827" stroke-width="2.2"/>'.format(cx - bw / 2, vy(med), cx + bw / 2, vy(med)))
        for ov in vals:
            if ov < lo_w or ov > hi_w:
                el.append('<circle cx="{:.1f}" cy="{:.1f}" r="2.1" fill="none" stroke="#374151" stroke-width="0.9"/>'.format(cx, vy(ov)))

    # Shared unclamped CCF axis [0, 2.0] for Panel B and Panel C
    ccf_max = 2.0
    xticks_ccf = [0.0, 0.4, 0.8, 1.2, 1.6, 2.0]

    # Panel B: Unclamped Analytical CCF vs Raw VAF colored by multiplicity
    bx_x, bx_y, bx_w, bx_h = 500, 58, 405, 325
    el.append('<defs><clipPath id="clipCcfB"><rect x="{}" y="{}" width="{}" height="{}"/></clipPath></defs>'.format(bx_x, bx_y, bx_w, bx_h))
    el.append('<text x="{:.1f}" y="32" text-anchor="middle" font-size="14.5" font-weight="bold">B. VAF-to-CCF transformation (unclamped)</text>'.format(bx_x + bx_w / 2))

    for yv in [0.0, 0.2, 0.4, 0.6]:
        yy = bx_y + bx_h - (yv / 0.6) * bx_h
        el.append('<line x1="{}" y1="{:.1f}" x2="{}" y2="{:.1f}" stroke="#e5e7eb" stroke-width="1"/>'.format(bx_x, yy, bx_x + bx_w, yy))
        el.append('<text x="{}" y="{:.1f}" text-anchor="end" font-size="11.5">{:.1f}</text>'.format(bx_x - 8, yy + 4, yv))
    for xt in xticks_ccf:
        xx = bx_x + (xt / ccf_max) * bx_w
        el.append('<line x1="{:.1f}" y1="{}" x2="{:.1f}" y2="{}" stroke="#f3f4f6" stroke-width="1"/>'.format(xx, bx_y, xx, bx_y + bx_h))
        el.append('<line x1="{:.1f}" y1="{}" x2="{:.1f}" y2="{}" stroke="#374151" stroke-width="1.2"/>'.format(xx, bx_y + bx_h, xx, bx_y + bx_h + 5))
        el.append('<text x="{:.1f}" y="{}" text-anchor="middle" font-size="11.5">{:.1f}</text>'.format(xx, bx_y + bx_h + 20, xt))

    el.append('<rect x="{}" y="{}" width="{}" height="{}" fill="none" stroke="#374151" stroke-width="1.3"/>'.format(bx_x, bx_y, bx_w, bx_h))
    el.append('<text x="454" y="{:.1f}" text-anchor="middle" font-size="12.5" transform="rotate(-90 454 {:.1f})">Raw VAF</text>'.format(bx_y + bx_h / 2, bx_y + bx_h / 2))
    el.append('<text x="{:.1f}" y="426" text-anchor="middle" font-size="12.5">Analytical Cancer Cell Fraction (CCF)</text>'.format(bx_x + bx_w / 2))

    el.append('<g clip-path="url(#clipCcfB)">')
    x_one_b = bx_x + (1.0 / ccf_max) * bx_w
    x_cp_b = bx_x + (cp_center / ccf_max) * bx_w
    el.append('<line x1="{:.1f}" y1="{}" x2="{:.1f}" y2="{}" stroke="#9ca3af" stroke-width="1.3" stroke-dasharray="4,3"/>'.format(x_one_b, bx_y, x_one_b, bx_y + bx_h))
    el.append('<line x1="{:.1f}" y1="{}" x2="{:.1f}" y2="{}" stroke="#1b365d" stroke-width="1.8" stroke-dasharray="6,4"/>'.format(x_cp_b, bx_y, x_cp_b, bx_y + bx_h))

    for m in muts:
        ccf_v = float(m["ccf_analytical"])
        vaf_v = float(m["vaf"])
        mult = int(m["multiplicity"])
        xx = bx_x + (ccf_v / ccf_max) * bx_w
        yy = bx_y + bx_h - (vaf_v / 0.6) * bx_h
        col = "#1d4ed8" if mult == 1 else "#d95f02"
        el.append('<circle cx="{:.1f}" cy="{:.1f}" r="2.2" fill="{}" fill-opacity="0.55"/>'.format(xx, yy, col))
    el.append("</g>")

    lx_b, ly_b = bx_x + 10, bx_y + 10
    el.append('<rect x="{}" y="{}" width="212" height="66" fill="#ffffff" fill-opacity="0.93" stroke="#d1d5db" rx="4"/>'.format(lx_b, ly_b))
    el.append('<circle cx="{}" cy="{}" r="4" fill="#1d4ed8" fill-opacity="0.8"/>'.format(lx_b + 12, ly_b + 14))
    el.append('<text x="{}" y="{}" font-size="11">Single-copy (m = 1)</text>'.format(lx_b + 24, ly_b + 18))
    el.append('<circle cx="{}" cy="{}" r="4" fill="#d95f02" fill-opacity="0.85"/>'.format(lx_b + 12, ly_b + 33))
    el.append('<text x="{}" y="{}" font-size="11">Amplified allele (m &gt;= 2)</text>'.format(lx_b + 24, ly_b + 37))
    el.append('<line x1="{}" y1="{}" x2="{}" y2="{}" stroke="#1b365d" stroke-width="1.8" stroke-dasharray="5,3"/>'.format(lx_b + 6, ly_b + 52, lx_b + 20, ly_b + 52))
    el.append('<text x="{}" y="{}" font-size="11">PyClone-VI C1 (n={}, CP={:.2f})</text>'.format(lx_b + 24, ly_b + 56, n_muts, cp_center))

    # Panel C: Unclamped CCF histogram + Gaussian KDE on identical [0, 2.0] x-axis
    cx_x, cx_y, cx_w, cx_h = 985, 58, 405, 325
    el.append('<defs><clipPath id="clipCcfC"><rect x="{}" y="{}" width="{}" height="{}"/></clipPath></defs>'.format(cx_x, cx_y, cx_w, cx_h))
    el.append('<text x="{:.1f}" y="32" text-anchor="middle" font-size="14.5" font-weight="bold">C. Subclonal CCF density (PyClone-VI)</text>'.format(cx_x + cx_w / 2))

    raw_ccfs = [float(m["ccf_analytical"]) for m in muts]
    bin_w = 0.08
    nbins = int(round(ccf_max / bin_w))
    counts = [0] * nbins
    for v in raw_ccfs:
        bi = int(v / bin_w)
        if 0 <= bi < nbins:
            counts[bi] += 1
    dens_bars = [c / (n_muts * bin_w) for c in counts]

    # Unclamped Silverman/nrd0 Gaussian KDE over full raw_ccfs
    mean_c = sum(raw_ccfs) / n_muts
    sd_c = math.sqrt(sum((v - mean_c) ** 2 for v in raw_ccfs) / (n_muts - 1))
    s_sorted = sorted(raw_ccfs)
    iqr_c = s_sorted[int(0.75 * n_muts)] - s_sorted[int(0.25 * n_muts)]
    bw_kde = 0.9 * min(sd_c, iqr_c / 1.34) * (n_muts ** (-0.2))
    grid_x = [0.02 * k for k in range(int(ccf_max / 0.02) + 1)]
    inv_norm = 1.0 / (n_muts * bw_kde * math.sqrt(2.0 * math.pi))
    grid_y = [
        inv_norm * sum(math.exp(-0.5 * ((gx - v) / bw_kde) ** 2) for v in raw_ccfs)
        for gx in grid_x
    ]
    ym_c = 1.8

    for yv in [0.0, 0.5, 1.0, 1.5]:
        yy = cx_y + cx_h - (yv / ym_c) * cx_h
        el.append('<line x1="{}" y1="{:.1f}" x2="{}" y2="{:.1f}" stroke="#e5e7eb" stroke-width="1"/>'.format(cx_x, yy, cx_x + cx_w, yy))
        el.append('<text x="{}" y="{:.1f}" text-anchor="end" font-size="11.5">{:.1f}</text>'.format(cx_x - 8, yy + 4, yv))
    for xt in xticks_ccf:
        xx = cx_x + (xt / ccf_max) * cx_w
        el.append('<line x1="{:.1f}" y1="{}" x2="{:.1f}" y2="{}" stroke="#374151" stroke-width="1.2"/>'.format(xx, cx_y + cx_h, xx, cx_y + cx_h + 5))
        el.append('<text x="{:.1f}" y="{}" text-anchor="middle" font-size="11.5">{:.1f}</text>'.format(xx, cx_y + cx_h + 20, xt))

    el.append('<g clip-path="url(#clipCcfC)">')
    bw_c_px = cx_w / nbins
    for bi, db in enumerate(dens_bars):
        if db <= 0:
            continue
        bh = (db / ym_c) * cx_h
        el.append('<rect x="{:.1f}" y="{:.1f}" width="{:.1f}" height="{:.1f}" fill="#e5e7eb" stroke="#ffffff" stroke-width="0.8"/>'.format(
            cx_x + bi * bw_c_px, cx_y + cx_h - bh, bw_c_px, bh))

    kde_pts = " ".join(
        "{:.1f},{:.1f}".format(cx_x + (gx / ccf_max) * cx_w, cx_y + cx_h - (gy / ym_c) * cx_h)
        for gx, gy in zip(grid_x, grid_y)
    )
    el.append('<polyline fill="none" stroke="#1f2937" stroke-width="2.2" points="{}"/>'.format(kde_pts))

    x_one_c = cx_x + (1.0 / ccf_max) * cx_w
    x_cp_c = cx_x + (cp_center / ccf_max) * cx_w
    el.append('<line x1="{:.1f}" y1="{}" x2="{:.1f}" y2="{}" stroke="#9ca3af" stroke-width="1.4" stroke-dasharray="4,3"/>'.format(x_one_c, cx_y, x_one_c, cx_y + cx_h))
    el.append('<line x1="{:.1f}" y1="{}" x2="{:.1f}" y2="{}" stroke="#1b365d" stroke-width="2.4" stroke-dasharray="7,4"/>'.format(x_cp_c, cx_y, x_cp_c, cx_y + cx_h))
    el.append("</g>")

    el.append('<rect x="{}" y="{}" width="{}" height="{}" fill="none" stroke="#374151" stroke-width="1.3"/>'.format(cx_x, cx_y, cx_w, cx_h))
    el.append('<text x="941" y="{:.1f}" text-anchor="middle" font-size="12.5" transform="rotate(-90 941 {:.1f})">Density</text>'.format(cx_y + cx_h / 2, cx_y + cx_h / 2))
    el.append('<text x="{:.1f}" y="426" text-anchor="middle" font-size="12.5">Analytical Cancer Cell Fraction (CCF)</text>'.format(cx_x + cx_w / 2))
    el.append('<text x="{:.1f}" y="{}" text-anchor="end" font-size="10.5" font-weight="bold" fill="#1b365d">CP = {:.2f}</text>'.format(x_cp_c - 6, cx_y + 18, cp_center))
    el.append('<text x="{:.1f}" y="{}" font-size="10.5" fill="#6b7280">CCF = 1.0</text>'.format(x_one_c + 5, cx_y + 18))

    el.append("</svg>")
    svg_to_png("\n".join(el), out_png)


def clean_facets_genome_header(src_png, dst_png):
    """Replace raw AD2881__AD2882 top title strip on genome plot with a clean formatted header."""
    from PIL import Image, ImageDraw, ImageFont

    im = Image.open(src_png).convert("RGB")
    w, h = im.size
    draw = ImageDraw.Draw(im)
    # Top title sits in y = 0..42 above the top plot border (~y=45)
    draw.rectangle([0, 0, w, 41], fill=(255, 255, 255))
    title = "Genome-wide FACETS allele-specific profile: AD2881 vs. AD2882 (cval = 500 | purity = 0.30 | ploidy = 2.14)"
    font = None
    for fp in (
        "/usr/share/fonts/TTF/DejaVuSans-Bold.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
        "/usr/share/fonts/liberation/LiberationSans-Bold.ttf",
    ):
        if os.path.exists(fp):
            font = ImageFont.truetype(fp, 24)
            break
    if font is None:
        font = ImageFont.load_default()
    bbox = draw.textbbox((0, 0), title, font=font)
    tw = bbox[2] - bbox[0]
    draw.text(((w - tw) / 2, 10), title, fill=(31, 41, 51), font=font)
    im.save(dst_png)


def render_all(root_dir=None):
    root = Path(root_dir) if root_dir else Path(__file__).resolve().parents[2]
    results = root / "results"
    if not (results / "04_facets").exists() and (results / "results").is_dir():
        results = results / "results"
    figs = root / "report" / "figures"
    figs.mkdir(parents=True, exist_ok=True)

    render_sv_comparison(results, figs / "AD2881__AD2882.sv_caller_comparison.png")
    render_facets_spider(results, figs / "AD2881__AD2882.facets_spider_diagnostic.png")
    render_facets_cn_span(results, figs / "AD2881__AD2882.facets_cn_state_summary.png")
    render_clonality_overview(results, figs / "AD2881__AD2882.clonality_overview.png")
    hisens_src = results / "04_facets" / "AD2881__AD2882.facets_genome_hisens.png"
    if hisens_src.exists():
        clean_facets_genome_header(hisens_src, figs / "AD2881__AD2882.facets_genome_hisens.png")
    print("Rendered 300-DPI report figures into {}".format(figs))


if __name__ == "__main__":
    render_all()
