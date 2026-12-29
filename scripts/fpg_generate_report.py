#!/usr/bin/env python3
"""Generate a self-contained, offline HTML run report for FungiPhyloGen v2.0.0.

Uses only the Python standard library (zero external packages, zero CDN calls).
"""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import html
import json
from pathlib import Path
import statistics
from typing import Any

VERSION = "1.1.0"

CLADE_PALETTE = [
    "#00A3B4",  # Teal
    "#F07A28",  # Orange
    "#7C3AED",  # Purple
    "#22C55E",  # Green
    "#1E3A5F",  # Slate navy
    "#E11D48",  # Rose
]


def read_tsv(path: Path | None) -> tuple[list[str], list[dict[str, str]]]:
    if path is None or not path.is_file():
        return [], []
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            return [], []
        return list(reader.fieldnames), list(reader)


def read_json(path: Path | None) -> dict:
    if path is None or not path.is_file():
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def esc(value: object) -> str:
    return html.escape("" if value is None else str(value), quote=True)


def parse_float(value: object, default: float = 0.0) -> float:
    try:
        return float(str(value).strip().replace(",", "."))
    except (ValueError, TypeError):
        return default


def parse_int(value: object, default: int = 0) -> int:
    try:
        return int(float(str(value).strip().replace(",", ".")))
    except (ValueError, TypeError):
        return default


def load_distance_matrix(path: Path | None) -> tuple[list[str], dict[str, dict[str, int]]]:
    if path is None or not path.is_file():
        return [], {}
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    if len(rows) < 2:
        return [], {}
    taxa = [t.strip() for t in rows[0][1:]]
    data: dict[str, dict[str, int]] = {}
    for row in rows[1:]:
        if not row:
            continue
        r_name = row[0].strip()
        data[r_name] = {taxa[j]: parse_int(row[j + 1]) for j in range(min(len(taxa), len(row) - 1))}
    return taxa, data


def depth_badge(mean_depth: float) -> str:
    if mean_depth >= 30:
        return '<span class="pill pill-green">Good</span>'
    if mean_depth >= 15:
        return '<span class="pill pill-amber">Low</span>'
    return '<span class="pill pill-red">Very Low</span>'


def amr_status_badge(status: str) -> str:
    mapping = {
        "catalogued_marker": ("pill-orange", "Catalogued marker"),
        "high_impact_review_required": ("pill-red", "High-impact review"),
        "observed_uncatalogued": ("pill-slate", "Uncatalogued"),
    }
    cls, label = mapping.get(status, ("pill-slate", status or "unknown"))
    return f'<span class="pill {cls}">{esc(label)}</span>'


def clade_status_badge(status: str, reason: str) -> str:
    if status == "provisional":
        return '<span class="pill pill-teal">Provisional</span>'
    if reason.startswith("singleton_control_excluded"):
        return '<span class="pill pill-amber">Singleton control</span>'
    if status == "control_diagnostic":
        return '<span class="pill pill-purple">Control diagnostic</span>'
    return f'<span class="pill pill-slate">{esc(status or "unassigned")}</span>'


def render_table(headers: list[str], rows: list[list[str]], table_id: str, sortable: bool = True) -> str:
    if not rows:
        return '<p class="muted">No records.</p>'
    cls = "data-table sortable" if sortable else "data-table"
    parts = [f'<div class="table-wrap"><table id="{esc(table_id)}" class="{cls}"><thead><tr>']
    for idx, h in enumerate(headers):
        click = f' onclick="sortTable(\'{esc(table_id)}\', {idx})"' if sortable else ""
        parts.append(f"<th{click}>{esc(h)}</th>")
    parts.append("</tr></thead><tbody>")
    for r in rows:
        parts.append("<tr>" + "".join(f"<td>{cell}</td>" for cell in r) + "</tr>")
    parts.append("</tbody></table></div>")
    return "".join(parts)


def build_depth_svg(cov_rows: list[dict[str, str]]) -> str:
    if not cov_rows:
        return ""
    sample_key = next((k for k in ("sampleID", "sample_id") if k in cov_rows[0]), next(iter(cov_rows[0].keys())))
    depth_key = next(
        (k for k in ("mean_depth_x", "mean_depth", "meandepth", "avg_depth") if k in cov_rows[0]),
        None,
    )
    if depth_key is None:
        return ""

    items = [(r.get(sample_key, ""), parse_float(r.get(depth_key, 0))) for r in cov_rows]
    items.sort(key=lambda x: x[1])
    max_d = max((d for _, d in items), default=1.0) or 1.0

    bar_h, gap = 20, 6
    label_w, chart_w, right_pad = 210, 460, 65
    width = label_w + chart_w + right_pad
    height = len(items) * (bar_h + gap) + 34

    bars = []
    for idx, (sid, depth) in enumerate(items):
        y = 10 + idx * (bar_h + gap)
        bw = max(2, int((depth / max_d) * chart_w))
        color = "#22C55E" if depth >= 30 else ("#F07A28" if depth >= 15 else "#DC2626")
        short_id = sid if len(sid) <= 28 else sid[:25] + "..."
        bars.append(
            f'<text x="{label_w - 8}" y="{y + 14}" text-anchor="end" class="svg-label">{esc(short_id)}</text>'
            f'<rect x="{label_w}" y="{y}" width="{bw}" height="{bar_h}" rx="3" fill="{color}" />'
            f'<text x="{label_w + bw + 6}" y="{y + 14}" class="svg-val">{depth:.1f}x</text>'
        )

    guide = ""
    if 30.0 <= max_d:
        gx = label_w + int((30.0 / max_d) * chart_w)
        guide = (
            f'<line x1="{gx}" y1="4" x2="{gx}" y2="{height - 20}" '
            f'stroke="#1E3A5F" stroke-dasharray="4,3" stroke-width="1" opacity="0.6" />'
            f'<text x="{gx}" y="{height - 6}" text-anchor="middle" class="svg-guide">30x</text>'
        )

    return (
        f'<div class="svg-wrap">'
        f'<svg viewBox="0 0 {width} {height}" width="100%" style="max-width:{width}px">'
        f'{"".join(bars)}{guide}</svg></div>'
    )


def build_distance_section(taxa: list[str], dist: dict[str, dict[str, int]], dist_name: str, max_taxa: int = 40) -> str:
    if len(taxa) < 2:
        return '<p class="muted">SNP distance matrix not provided or has fewer than 2 taxa.</p>'

    upper_vals = [dist[a][b] for i, a in enumerate(taxa) for b in taxa[i + 1 :]]
    min_d, med_d, max_d = min(upper_vals), statistics.median(upper_vals), max(upper_vals)
    summary_html = (
        f'<div class="mini-kpis">'
        f'<div><span>Taxa (incl. reference)</span><strong>{len(taxa)}</strong></div>'
        f'<div><span>Min pairwise SNPs</span><strong>{min_d:,}</strong></div>'
        f'<div><span>Median pairwise SNPs</span><strong>{med_d:,.1f}</strong></div>'
        f'<div><span>Max pairwise SNPs</span><strong>{max_d:,}</strong></div>'
        f'</div>'
    )

    bio_taxa = [t for t in taxa if t != "reference"]
    nn_html = ""
    if len(bio_taxa) >= 2:
        nn_rows = []
        for a in bio_taxa:
            best_d, best_b = min((dist[a][b], b) for b in bio_taxa if b != a)
            ref_d = dist[a].get("reference", "")
            nn_rows.append((
                best_d,
                [esc(a), esc(best_b), f"{best_d:,}", f"{ref_d:,}" if isinstance(ref_d, int) else ""],
            ))
        nn_rows.sort(key=lambda x: x[0])
        nn_html = (
            "<h3>Nearest-Neighbor Summary (Biological Isolates)</h3>"
            + render_table(
                ["Isolate", "Nearest isolate", "SNPs to nearest", "SNPs to reference"],
                [r for _, r in nn_rows],
                "nn-table",
            )
        )

    if len(taxa) > max_taxa:
        return (
            summary_html
            + f'<p class="muted">Pairwise heatmap omitted for cohorts &gt; {max_taxa} taxa '
            f'to keep the HTML lightweight. Full matrix: <code>{esc(dist_name)}</code>.</p>'
            + nn_html
        )

    cell_html = ['<div class="table-wrap"><table class="heatmap"><thead><tr><th></th>']
    for t in taxa:
        label = t if len(t) <= 14 else t[:12] + "…"
        cell_html.append(f'<th title="{esc(t)}">{esc(label)}</th>')
    cell_html.append("</tr></thead><tbody>")

    denom = max_d if max_d > 0 else 1
    for i, a in enumerate(taxa):
        cell_html.append(f'<tr><th class="hm-row" title="{esc(a)}">{esc(a)}</th>')
        for j, b in enumerate(taxa):
            val = dist[a][b]
            if i == j:
                bg, fg = "#F1F5F9", "#94A3B8"
            else:
                ratio = min(1.0, val / denom)
                r = int(13 * ratio)
                g = int(163 + (27 - 163) * ratio)
                b_c = int(180 + (42 - 180) * ratio)
                bg = f"rgba({r},{g},{b_c},{0.15 + 0.72 * ratio:.2f})"
                fg = "#FFFFFF" if ratio > 0.55 else "#0D1B2A"
            cell_html.append(
                f'<td style="background:{bg};color:{fg}" title="{esc(a)} vs {esc(b)}: {val} SNPs">{val}</td>'
            )
        cell_html.append("</tr>")
    cell_html.append("</tbody></table></div>")
    return summary_html + "".join(cell_html) + nn_html


def parse_newick(text: str) -> dict[str, Any] | None:
    s = text.strip()
    if s.endswith(";"):
        s = s[:-1].strip()
    if not s:
        return None
    pos, n = 0, len(s)

    def skip_ws() -> None:
        nonlocal pos
        while pos < n and s[pos].isspace():
            pos += 1

    def read_label() -> str:
        nonlocal pos
        skip_ws()
        if pos >= n:
            return ""
        if s[pos] in ("'", '"'):
            q = s[pos]
            pos += 1
            start = pos
            while pos < n and s[pos] != q:
                pos += 1
            val = s[start:pos]
            if pos < n:
                pos += 1
            return val
        start = pos
        while pos < n and s[pos] not in ",():;":
            pos += 1
        return s[start:pos].strip()

    def parse_node() -> dict[str, Any]:
        nonlocal pos
        skip_ws()
        children: list[dict[str, Any]] = []
        if pos < n and s[pos] == "(":
            pos += 1
            while True:
                children.append(parse_node())
                skip_ws()
                if pos < n and s[pos] == ",":
                    pos += 1
                elif pos < n and s[pos] == ")":
                    pos += 1
                    break
                else:
                    break
        name = read_label()
        length = 0.0
        skip_ws()
        if pos < n and s[pos] == ":":
            pos += 1
            length = max(0.0, parse_float(read_label(), 0.0))
        return {"name": name, "length": length, "children": children}

    return parse_node()


def build_tree_svg(tree_path: Path | None, clade_map: dict[str, str]) -> str:
    if tree_path is None or not tree_path.is_file():
        return '<p class="muted">IQ-TREE Newick treefile not provided for this report.</p>'
    root = parse_newick(tree_path.read_text(encoding="utf-8", errors="replace"))
    if not root:
        return '<p class="muted">Could not parse Newick treefile.</p>'

    leaves: list[dict[str, Any]] = []
    has_lengths = False

    def walk(node: dict[str, Any]) -> None:
        nonlocal has_lengths
        if node["length"] > 0:
            has_lengths = True
        if not node["children"]:
            leaves.append(node)
        else:
            for ch in node["children"]:
                walk(ch)

    walk(root)
    if len(leaves) < 2:
        return '<p class="muted">Tree has fewer than 2 tips.</p>'

    row_h = 20 if len(leaves) <= 45 else 15
    top_pad, left_pad, tree_w, label_w, bottom_pad = 18, 24, 520, 260, 42
    width = left_pad + tree_w + label_w
    height = top_pad + len(leaves) * row_h + bottom_pad

    def assign_x(node: dict[str, Any], cur: float) -> float:
        node["x_raw"] = cur
        if not node["children"]:
            return cur
        return max(assign_x(ch, cur + (ch["length"] if has_lengths else 1.0)) for ch in node["children"])

    max_x = assign_x(root, 0.0) or 1.0
    leaf_idx = 0

    def assign_y(node: dict[str, Any]) -> float:
        nonlocal leaf_idx
        if not node["children"]:
            node["y"] = top_pad + leaf_idx * row_h
            leaf_idx += 1
            return node["y"]
        ys = [assign_y(ch) for ch in node["children"]]
        node["y"] = (ys[0] + ys[-1]) / 2.0
        return node["y"]

    assign_y(root)
    unique_clades = sorted({c for c in clade_map.values() if c})
    clade_colors = {c: CLADE_PALETTE[i % len(CLADE_PALETTE)] for i, c in enumerate(unique_clades)}
    elems: list[str] = []

    def draw(node: dict[str, Any]) -> None:
        nx = left_pad + (node["x_raw"] / max_x) * tree_w
        ny = node["y"]
        if node["children"]:
            ys = [ch["y"] for ch in node["children"]]
            elems.append(f'<line x1="{nx:.1f}" y1="{ys[0]:.1f}" x2="{nx:.1f}" y2="{ys[-1]:.1f}" stroke="#1E3A5F" stroke-width="1.5" />')
            for ch in node["children"]:
                cx = left_pad + (ch["x_raw"] / max_x) * tree_w
                cy = ch["y"]
                elems.append(f'<line x1="{nx:.1f}" y1="{cy:.1f}" x2="{cx:.1f}" y2="{cy:.1f}" stroke="#1E3A5F" stroke-width="1.5" />')
                draw(ch)
            if node["name"] and len(leaves) <= 60:
                elems.append(f'<text x="{nx - 4:.1f}" y="{ny - 3:.1f}" text-anchor="end" class="tree-support">{esc(node["name"])}</text>')
        else:
            name = node["name"]
            clade = clade_map.get(name, "")
            dot_color = "#64748B" if name == "reference" else clade_colors.get(clade, "#00A3B4")
            short_name = name if len(name) <= 36 else name[:33] + "..."
            suffix = f" ({clade})" if clade else ""
            elems.append(
                f'<circle cx="{nx:.1f}" cy="{ny:.1f}" r="3.2" fill="{dot_color}" />'
                f'<text x="{nx + 7:.1f}" y="{ny + 3.5:.1f}" class="tree-tip">{esc(short_name)}{esc(suffix)}</text>'
            )

    draw(root)
    scale_y = height - 18
    if has_lengths:
        bar_val = max_x / 5.0
        bar_px = (bar_val / max_x) * tree_w
        elems.append(
            f'<line x1="{left_pad}" y1="{scale_y}" x2="{left_pad + bar_px:.1f}" y2="{scale_y}" stroke="#0D1B2A" stroke-width="2" />'
            f'<text x="{left_pad + bar_px / 2:.1f}" y="{scale_y + 13}" text-anchor="middle" class="svg-guide">{bar_val:.4g} subst/site</text>'
        )

    legend = ""
    if unique_clades:
        items = "".join(f'<span class="legend-item"><i style="background:{clade_colors[c]}"></i>{esc(c)}</span>' for c in unique_clades)
        legend = f'<div class="tree-legend">{items}</div>'

    return f'{legend}<div class="svg-wrap"><svg viewBox="0 0 {width} {height}" width="100%" style="max-width:{width}px">{"".join(elems)}</svg></div>'


def build_clade_snp_stats(
    clade_rows: list[dict[str, str]],
    dist: dict[str, dict[str, int]],
) -> tuple[str, dict[str, str]]:
    groups: dict[str, list[str]] = {}
    ctrl_counts: dict[str, int] = {}
    nonctrl_counts: dict[str, int] = {}
    clade_map: dict[str, str] = {}

    for r in clade_rows:
        sid = r.get("matrix_id", "").strip()
        if not sid or sid == "reference":
            continue
        known = r.get("known_control_clade", "").strip()
        status = r.get("status", "").strip()
        cand = r.get("candidate_clade", "").strip()
        if known:
            clade = known
            ctrl_counts[clade] = ctrl_counts.get(clade, 0) + 1
        elif status == "provisional" and cand:
            clade = cand
            nonctrl_counts[clade] = nonctrl_counts.get(clade, 0) + 1
        else:
            continue
        groups.setdefault(clade, []).append(sid)
        clade_map[sid] = clade

    if not groups:
        return "", clade_map

    sorted_clades = sorted(groups.keys())
    count_rows = [
        [esc(c), str(len(groups[c])), str(ctrl_counts.get(c, 0)), str(nonctrl_counts.get(c, 0))]
        for c in sorted_clades
    ]

    within_rows = []
    for c in sorted_clades:
        members = [m for m in groups[c] if m in dist]
        vals = [dist[members[i]][members[j]] for i in range(len(members)) for j in range(i + 1, len(members)) if members[j] in dist[members[i]]]
        if vals:
            within_rows.append([esc(c), str(len(members)), f"{len(vals):,}", f"{min(vals):,}", f"{statistics.median(vals):,.1f}", f"{max(vals):,}"])
        else:
            within_rows.append([esc(c), str(len(members)), "0", "—", "—", "—"])

    between_rows = []
    for idx_a, ca in enumerate(sorted_clades):
        ma = [m for m in groups[ca] if m in dist]
        for cb in sorted_clades[idx_a + 1 :]:
            mb = [m for m in groups[cb] if m in dist]
            vals = [dist[a][b] for a in ma for b in mb if b in dist[a]]
            if vals:
                between_rows.append([esc(ca), esc(cb), f"{len(vals):,}", f"{min(vals):,}", f"{statistics.median(vals):,.1f}", f"{max(vals):,}"])

    stats_html = (
        "<h3>Clade Group Counts (Controls Grouped by Documented Clade)</h3>"
        + render_table(["Clade", "Total taxa", "Known controls", "Non-control samples"], count_rows, "clade-counts-table")
        + "<h3>Within-Clade Pairwise SNP Statistics</h3>"
        + render_table(["Clade", "Taxa", "Pairs", "Min SNPs", "Median SNPs", "Max SNPs"], within_rows, "within-clade-table")
    )
    if between_rows:
        stats_html += (
            "<h3>Between-Clade Pairwise SNP Statistics</h3>"
            + render_table(["Clade A", "Clade B", "Pairs", "Min SNPs", "Median SNPs", "Max SNPs"], between_rows, "between-clade-table")
        )
    return stats_html, clade_map


def build_html(args: argparse.Namespace) -> str:
    prov = read_json(args.provenance_json)
    snp_manifest = read_json(args.snp_manifest)
    amr_manifest = read_json(args.amr_manifest)
    clade_manifest = read_json(args.clade_manifest)

    cov_headers, cov_rows = read_tsv(args.coverage_qc)
    _aln_headers, aln_qc_rows = read_tsv(args.alignment_qc)
    ver_headers, ver_rows = read_tsv(args.versions_tsv)
    _amr_headers, amr_rows = read_tsv(args.amr_mutations)
    amr_mat_headers, amr_mat_rows = read_tsv(args.amr_matrix)
    _clade_headers, clade_rows = read_tsv(args.clades_tsv)

    taxa, dist = load_distance_matrix(args.distances_tsv)
    clade_stats_html, clade_map = build_clade_snp_stats(clade_rows, dist) if clade_rows else ("", {})

    fpg_meta = prov.get("fungiphylogen") or prov.get("pipeline") or {}
    fpg_ver = fpg_meta.get("version") or snp_manifest.get("fungiphylogen", {}).get("version", "2.0.0-dev")
    git_commit = fpg_meta.get("git_commit") or snp_manifest.get("fungiphylogen", {}).get("git_commit", "unknown")
    filter_expr = prov.get("effective_filter") or prov.get("filter_expression") or "see run_provenance.json"
    exec_profile = prov.get("nextflow", {}).get("profile") or prov.get("profile") or args.profile or "standard"
    filter_profile = prov.get("filter_profile") or args.filter_profile or "general"

    n_samples = len(cov_rows) or snp_manifest.get("alignment", {}).get("sample_count", 0)
    depth_key = next((k for k in ("mean_depth_x", "mean_depth", "meandepth", "avg_depth") if k in (cov_headers or [])), None)
    depths = [parse_float(r.get(depth_key, 0)) for r in cov_rows] if depth_key else []
    med_depth = f"{statistics.median(depths):.1f}x" if depths else "N/A"
    min_depth = f"{min(depths):.1f}x" if depths else "N/A"
    snp_cols = snp_manifest.get("alignment", {}).get("columns", "N/A")
    split_sites = snp_manifest.get("alignment", {}).get("split_multiallelic_positions", 0)

    amr_summary = amr_manifest.get("summary", {})
    amr_total = len(amr_rows) if args.amr_mutations else None
    amr_cat = amr_summary.get("catalogued_matches", 0)
    amr_hi = amr_summary.get("high_impact_review_required", 0)

    clade_counts: dict[str, int] = {}
    for r in clade_rows:
        if r.get("status") == "provisional" and r.get("candidate_clade"):
            c = r["candidate_clade"]
            clade_counts[c] = clade_counts.get(c, 0) + 1
    clade_kpi = (
        ", ".join(f"{k}: {v}" for k, v in sorted(clade_counts.items()))
        if clade_counts
        else ("Skipped" if not clade_rows else "Diagnostics only")
    )

    cov_table_rows = []
    for r in cov_rows:
        sid = r.get("sampleID") or r.get("sample_id") or r.get(cov_headers[0], "")
        md = parse_float(r.get(depth_key, 0)) if depth_key else 0.0
        cov_table_rows.append([esc(sid), depth_badge(md)] + [esc(r.get(h, "")) for h in cov_headers[1:]])
    cov_disp_headers = ["Sample ID", "Status"] + [h.replace("_", " ").title() for h in cov_headers[1:]] if cov_headers else []

    amb_rows = []
    for r in aln_qc_rows:
        metric = r.get("metric", "")
        if metric.startswith("ambiguous_bases["):
            amb_rows.append([esc(metric[len("ambiguous_bases[") : -1]), f"{parse_int(r.get('value', 0)):,}"])

    amr_section_html = ""
    if args.amr_mutations and args.amr_mutations.is_file():
        mut_rows = [
            [
                esc(r.get("gene", "")),
                f'<code>{esc(r.get("locus_tag", ""))}</code>',
                esc(r.get("drug_class", "")),
                f'<code>{esc(r.get("aa_change") or r.get("hgvs_p", ""))}</code>',
                f'<code>{esc(r.get("hgvs_c", ""))}</code>',
                amr_status_badge(r.get("review_status", "")),
                esc(r.get("evidence_level", "")),
                esc(r.get("n_samples_alt", "0")),
                esc(r.get("n_samples_het", "0")),
                esc(r.get("samples_carrying_alt", "")),
            ]
            for r in amr_rows
        ]
        disclaimer = amr_manifest.get("disclaimer", "Genotype detection does not replace antifungal susceptibility testing (AST/MIC).")
        mat_html = ""
        if amr_mat_headers and amr_mat_rows:
            sample_cols = amr_mat_headers[7:]
            m_rows = []
            for r in amr_mat_rows:
                cells = [f'<code>{esc(r.get("mutation_label", ""))}</code>']
                for sc in sample_cols:
                    st = r.get(sc, "")
                    cls = {"ALT": "gt-alt", "HET": "gt-het", "MISSING": "gt-miss", "OTHER_ALT": "gt-other"}.get(st, "gt-ref")
                    cells.append(f'<span class="gt {cls}">{esc(st)}</span>')
                m_rows.append(cells)
            mat_html = "<h3>Sample × Mutation Matrix</h3>" + render_table(["Mutation", *sample_cols], m_rows, "amr-matrix-table", sortable=False)
        amr_section_html = f"""
        <section class="card">
          <h2>5. Targeted Antifungal Resistance (<code>TARGETED_AMR</code>)</h2>
          <div class="callout callout-amber">{esc(disclaimer)}</div>
          <div class="mini-kpis">
            <div><span>Matched variants</span><strong>{len(amr_rows)}</strong></div>
            <div><span>Catalogued markers</span><strong>{amr_cat}</strong></div>
            <div><span>High-impact review</span><strong>{amr_hi}</strong></div>
            <div><span>Uncatalogued</span><strong>{amr_summary.get("observed_uncatalogued", len(amr_rows))}</strong></div>
          </div>
          {render_table(["Gene", "Locus tag", "Drug class", "AA change", "HGVS.c", "Status", "Evidence", "ALT", "HET", "Carriers"], mut_rows, "amr-table")}
          {mat_html}
        </section>"""

    clade_section_html = ""
    if args.clades_tsv and args.clades_tsv.is_file() and clade_rows:
        af_warn = ""
        if clade_manifest.get("af_filter_warning"):
            af_warn = '<div class="callout callout-amber"><strong>Note:</strong> Cohort allele-frequency filtering (<code>INFO/AF</code>) was active and may remove minority-clade markers in imbalanced cohorts. Consider <code>--filter_profile cauris_all</code>.</div>'
        c_rows = [
            [
                esc(r.get("matrix_id", "")), esc(r.get("known_control_clade", "")),
                clade_status_badge(r.get("status", ""), r.get("reason", "")),
                esc(r.get("candidate_clade", "")), esc(r.get("nearest_control", "")),
                esc(r.get("snps", "")), esc(r.get("runner_up_clade", "")),
                esc(r.get("runner_up_snps", "")), f'<code>{esc(r.get("reason", ""))}</code>',
            ]
            for r in clade_rows
        ]
        clade_section_html = f"""
        <section class="card">
          <h2>6. Provisional <em>C. auris</em> Clade Assignment &amp; Cluster SNP Statistics</h2>
          {af_warn}
          {clade_stats_html}
          <h3>Per-Sample Assignment &amp; Control Diagnostics</h3>
          <div class="callout" style="font-size:0.82rem"><strong>Status definitions:</strong> <strong>Provisional</strong> = non-control isolate assigned to its nearest control clade; <strong>Control diagnostic</strong> = documented control cross-checked against a same-clade peer control; <strong>Singleton control</strong> = sole control for its clade (excluded from self-selection by design, retained in its documented clade for statistics); <strong>Unassigned</strong> = insufficient comparable sites or cross-clade tie.</div>
          {render_table(["Sample ID", "Known control", "Status", "Candidate clade", "Nearest control", "SNPs", "Runner-up", "Runner-up SNPs", "Reason"], c_rows, "clade-table")}
        </section>"""

    v_rows = [[esc(r.get(h, "")) for h in ver_headers] for r in ver_rows] if ver_headers else []
    generated_utc = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    short_commit = git_commit[:10] if git_commit and git_commit != "unknown" else "unknown"

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>{esc(args.project_name)} — FungiPhyloGen v{esc(fpg_ver)} Report</title>
<style>
  :root {{ --navy:#0D1B2A; --slate:#1E3A5F; --orange:#F07A28; --teal:#00A3B4; --green:#22C55E; --purple:#7C3AED; --bg:#F8FAFC; --border:#E2E8F0; --text:#0F172A; --muted:#64748B; }}
  * {{ box-sizing:border-box; }}
  body {{ margin:0; font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif; background:var(--bg); color:var(--text); line-height:1.45; }}
  header {{ background:var(--navy); color:#FFF; padding:24px 32px; border-bottom:4px solid var(--orange); }}
  header h1 {{ margin:0 0 6px; font-size:1.55rem; }}
  header .meta {{ color:#CBD5E1; font-size:0.88rem; display:flex; flex-wrap:wrap; gap:16px; }}
  header code {{ background:rgba(255,255,255,0.12); padding:1px 6px; border-radius:4px; color:#F8FAFC; }}
  main {{ max-width:1220px; margin:22px auto; padding:0 20px 40px; }}
  .kpi-grid {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(190px,1fr)); gap:14px; margin-bottom:18px; }}
  .kpi {{ background:#FFF; border:1px solid var(--border); border-top:3px solid var(--teal); border-radius:8px; padding:14px 16px; }}
  .kpi.orange {{ border-top-color:var(--orange); }} .kpi.purple {{ border-top-color:var(--purple); }} .kpi.navy {{ border-top-color:var(--slate); }}
  .kpi .label {{ font-size:0.78rem; text-transform:uppercase; letter-spacing:0.04em; color:var(--muted); }}
  .kpi .value {{ font-size:1.4rem; font-weight:700; color:var(--navy); margin-top:4px; }}
  .kpi .sub {{ font-size:0.8rem; color:var(--muted); margin-top:2px; }}
  .card {{ background:#FFF; border:1px solid var(--border); border-radius:8px; padding:20px 22px; margin-bottom:18px; }}
  h2 {{ margin:0 0 12px; font-size:1.12rem; color:var(--navy); border-bottom:1px solid var(--border); padding-bottom:8px; }}
  h3 {{ margin:16px 0 8px; font-size:0.96rem; color:var(--slate); }}
  .callout {{ padding:10px 14px; border-radius:6px; font-size:0.88rem; margin-bottom:14px; border-left:4px solid var(--teal); background:#F0FDFA; color:#134E4A; }}
  .callout-amber {{ border-left-color:var(--orange); background:#FFF7ED; color:#7C2D12; }}
  .mini-kpis {{ display:flex; flex-wrap:wrap; gap:18px; margin-bottom:12px; }}
  .mini-kpis > div {{ background:#F8FAFC; border:1px solid var(--border); border-radius:6px; padding:8px 14px; }}
  .mini-kpis span {{ display:block; font-size:0.75rem; color:var(--muted); }}
  .mini-kpis strong {{ font-size:1.05rem; color:var(--navy); }}
  .table-wrap {{ overflow-x:auto; }}
  table.data-table {{ width:100%; border-collapse:collapse; font-size:0.85rem; }}
  table.data-table th {{ background:var(--navy); color:#FFF; text-align:left; padding:8px 10px; white-space:nowrap; }}
  table.sortable th {{ cursor:pointer; }} table.sortable th:hover {{ background:var(--slate); }}
  table.data-table td {{ padding:7px 10px; border-bottom:1px solid var(--border); vertical-align:top; }}
  table.data-table tbody tr:nth-child(even) {{ background:#F8FAFC; }}
  table.heatmap {{ border-collapse:collapse; font-size:0.76rem; margin-top:8px; }}
  table.heatmap th, table.heatmap td {{ border:1px solid #FFF; padding:5px 7px; text-align:center; white-space:nowrap; }}
  table.heatmap th {{ background:#F1F5F9; color:var(--navy); }} table.heatmap th.hm-row {{ text-align:left; }}
  .pill {{ display:inline-block; padding:2px 8px; border-radius:999px; font-size:0.74rem; font-weight:600; white-space:nowrap; }}
  .pill-green {{ background:#DCFCE7; color:#166534; }} .pill-amber {{ background:#FEF3C7; color:#92400E; }}
  .pill-orange {{ background:#FFEDD5; color:#9A3412; }} .pill-red {{ background:#FEE2E2; color:#991B1B; }}
  .pill-teal {{ background:#CCFBF1; color:#115E59; }} .pill-purple {{ background:#EDE9FE; color:#5B21B6; }} .pill-slate {{ background:#E2E8F0; color:#334155; }}
  .gt {{ display:inline-block; padding:1px 6px; border-radius:4px; font-size:0.72rem; font-weight:600; }}
  .gt-alt {{ background:#F07A28; color:#FFF; }} .gt-het {{ background:#7C3AED; color:#FFF; }} .gt-miss {{ background:#CBD5E1; color:#334155; }} .gt-other {{ background:#00A3B4; color:#FFF; }} .gt-ref {{ background:#F1F5F9; color:#64748B; }}
  .svg-wrap {{ margin:12px 0; overflow-x:auto; }}
  .svg-label {{ font-size:11px; fill:#0F172A; font-family:monospace; }}
  .svg-val {{ font-size:11px; fill:#334155; font-weight:600; }}
  .svg-guide {{ font-size:10px; fill:#1E3A5F; font-weight:600; }}
  .tree-tip {{ font-size:11px; fill:#0F172A; font-family:ui-monospace,SFMono-Regular,Menlo,monospace; }}
  .tree-support {{ font-size:9px; fill:#64748B; }}
  .tree-legend {{ display:flex; flex-wrap:wrap; gap:12px; margin-bottom:8px; font-size:0.82rem; }}
  .legend-item {{ display:inline-flex; align-items:center; gap:6px; }}
  .legend-item i {{ display:inline-block; width:10px; height:10px; border-radius:50%; }}
  .muted {{ color:var(--muted); font-size:0.88rem; }}
  code {{ font-family:ui-monospace,SFMono-Regular,Menlo,monospace; font-size:0.84em; background:#F1F5F9; padding:1px 5px; border-radius:3px; }}
  details summary {{ cursor:pointer; font-weight:600; color:var(--slate); padding:6px 0; }}
  footer {{ text-align:center; color:var(--muted); font-size:0.8rem; padding-top:10px; }}
</style>
</head>
<body>
<header>
  <h1>FungiPhyloGen v{esc(fpg_ver)} — Run Summary Report</h1>
  <div class="meta">
    <span>Project: <strong>{esc(args.project_name)}</strong></span>
    <span>Profile: <code>{esc(exec_profile)}</code></span>
    <span>Filter profile: <code>{esc(filter_profile)}</code></span>
    <span>Commit: <code>{esc(short_commit)}</code></span>
    <span>Generated: {esc(generated_utc)}</span>
  </div>
</header>
<main>
  <div class="kpi-grid">
    <div class="kpi navy"><div class="label">Samples</div><div class="value">{esc(n_samples)}</div><div class="sub">Ploidy: {esc(args.ploidy)}</div></div>
    <div class="kpi"><div class="label">Median Depth</div><div class="value">{esc(med_depth)}</div><div class="sub">Min: {esc(min_depth)}</div></div>
    <div class="kpi navy"><div class="label">Core SNP Columns</div><div class="value">{esc(f"{snp_cols:,}" if isinstance(snp_cols, int) else snp_cols)}</div><div class="sub">Split multiallelic: {esc(split_sites)}</div></div>
    <div class="kpi orange"><div class="label">AMR Variants</div><div class="value">{esc("Skipped" if amr_total is None else amr_total)}</div><div class="sub">{esc(f"Catalogued: {amr_cat} · High-impact: {amr_hi}" if amr_total is not None else "Not run for this profile")}</div></div>
    <div class="kpi purple"><div class="label">Provisional Clades</div><div class="value" style="font-size:1.05rem">{esc(clade_kpi)}</div><div class="sub">Nearest-control panel</div></div>
  </div>
  <div class="callout">
    <strong>Active filter expression:</strong> <code>{esc(filter_expr)}</code><br>
    <span class="muted">Note: Variant merging uses <code>bcftools merge -0</code>; absent sample records are converted to reference genotypes prior to filtering.</span>
  </div>
  <section class="card"><h2>1. Alignment &amp; Coverage QC</h2>{build_depth_svg(cov_rows)}{render_table(cov_disp_headers, cov_table_rows, "cov-table")}</section>
  <section class="card"><h2>2. Core SNP Alignment QC</h2><div class="mini-kpis"><div><span>Alignment columns</span><strong>{esc(snp_cols)}</strong></div><div><span>Source VCF records</span><strong>{esc(snp_manifest.get("alignment", {}).get("source_vcf_records", "N/A"))}</strong></div><div><span>Split multiallelic positions</span><strong>{esc(split_sites)}</strong></div></div>{render_table(["Taxon", "Ambiguous bases (N)"], amb_rows, "amb-table")}</section>
  <section class="card"><h2>3. Pairwise SNP Distances &amp; Nearest Neighbors</h2>{build_distance_section(taxa, dist, args.distances_tsv.name if args.distances_tsv else "fpg_snp_distances.tsv")}</section>
  <section class="card"><h2>4. Maximum-Likelihood Phylogeny (IQ-TREE)</h2>{build_tree_svg(args.treefile, clade_map)}<p class="muted">Full tree &amp; QC artifacts: <code>phylogeny/iqtree/</code>, <code>phylogeny/rapidnj/</code>, <code>qc/multiqc/</code>, and <code>variants/msa/fpg_snp_aln.fa</code>.</p></section>
  {amr_section_html}
  {clade_section_html}
  <section class="card"><h2>7. Provenance &amp; Tool Versions</h2><details open><summary>Tool versions manifest ({len(ver_rows)} entries)</summary>{render_table([h.replace("_", " ").title() for h in ver_headers], v_rows, "ver-table")}</details></section>
  <footer>Generated by <code>fpg_generate_report.py</code> v{VERSION} (offline, zero external dependencies).</footer>
</main>
<script>
function sortTable(id, col) {{
  const table = document.getElementById(id), tbody = table.tBodies[0], rows = Array.from(tbody.rows);
  const asc = table.dataset.sortCol === String(col) && table.dataset.sortDir === "asc" ? false : true;
  rows.sort((a, b) => {{
    const x = a.cells[col].innerText.trim(), y = b.cells[col].innerText.trim();
    const nx = parseFloat(x.replace(/[,x%]/g, "")), ny = parseFloat(y.replace(/[,x%]/g, ""));
    return (!Number.isNaN(nx) && !Number.isNaN(ny)) ? (asc ? nx - ny : ny - nx) : (asc ? x.localeCompare(y) : y.localeCompare(x));
  }});
  rows.forEach(r => tbody.appendChild(r));
  table.dataset.sortCol = String(col); table.dataset.sortDir = asc ? "asc" : "desc";
}}
</script>
</body></html>"""


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-name", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--profile", default="standard")
    parser.add_argument("--filter-profile", default="general")
    parser.add_argument("--ploidy", default="1")
    parser.add_argument("--coverage-qc", type=Path, default=None)
    parser.add_argument("--alignment-qc", type=Path, default=None)
    parser.add_argument("--distances-tsv", type=Path, default=None)
    parser.add_argument("--snp-manifest", type=Path, default=None)
    parser.add_argument("--treefile", type=Path, default=None)
    parser.add_argument("--versions-tsv", type=Path, default=None)
    parser.add_argument("--provenance-json", type=Path, default=None)
    parser.add_argument("--amr-mutations", type=Path, default=None)
    parser.add_argument("--amr-matrix", type=Path, default=None)
    parser.add_argument("--amr-manifest", type=Path, default=None)
    parser.add_argument("--clades-tsv", type=Path, default=None)
    parser.add_argument("--clade-manifest", type=Path, default=None)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(build_html(args), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
