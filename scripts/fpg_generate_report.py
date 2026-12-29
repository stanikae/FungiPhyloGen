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
import sys

VERSION = "1.0.0"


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
        return int(float(str(value).strip()))
    except (ValueError, TypeError):
        return default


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

    bar_h = 20
    gap = 6
    label_w = 210
    chart_w = 460
    right_pad = 65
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

    # 30x guide line if within range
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


def build_distance_heatmap(dist_path: Path | None, max_taxa: int = 40) -> str:
    if dist_path is None or not dist_path.is_file():
        return '<p class="muted">SNP distance matrix not provided.</p>'
    with dist_path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    if len(rows) < 2:
        return '<p class="muted">SNP distance matrix is empty.</p>'

    taxa = rows[0][1:]
    matrix: list[list[int]] = []
    upper_vals: list[int] = []
    for i, row in enumerate(rows[1:]):
        vals = [parse_int(v) for v in row[1:]]
        matrix.append(vals)
        for j in range(i + 1, len(vals)):
            upper_vals.append(vals[j])

    if not upper_vals:
        return '<p class="muted">At least two taxa are required for pairwise SNP distances.</p>'

    min_d = min(upper_vals)
    med_d = statistics.median(upper_vals)
    max_d = max(upper_vals)
    summary_html = (
        f'<div class="mini-kpis">'
        f'<div><span>Taxa (incl. reference)</span><strong>{len(taxa)}</strong></div>'
        f'<div><span>Min pairwise SNPs</span><strong>{min_d:,}</strong></div>'
        f'<div><span>Median pairwise SNPs</span><strong>{med_d:,.1f}</strong></div>'
        f'<div><span>Max pairwise SNPs</span><strong>{max_d:,}</strong></div>'
        f'</div>'
    )

    if len(taxa) > max_taxa:
        return (
            summary_html
            + f'<p class="muted">Heatmap omitted for cohorts &gt; {max_taxa} taxa '
            f'to keep the HTML report lightweight. See <code>{esc(dist_path.name)}</code>.</p>'
        )

    cell_html = ['<div class="table-wrap"><table class="heatmap"><thead><tr><th></th>']
    for t in taxa:
        label = t if len(t) <= 14 else t[:12] + "…"
        cell_html.append(f'<th title="{esc(t)}">{esc(label)}</th>')
    cell_html.append("</tr></thead><tbody>")

    denom = max_d if max_d > 0 else 1
    for i, t in enumerate(taxa):
        cell_html.append(f'<tr><th class="hm-row" title="{esc(t)}">{esc(t)}</th>')
        for j, val in enumerate(matrix[i]):
            if i == j:
                bg = "#F1F5F9"
                fg = "#94A3B8"
            else:
                ratio = min(1.0, val / denom)
                # Teal (close) -> Navy (distant)
                r = int(0 + (13 - 0) * ratio)
                g = int(163 + (27 - 163) * ratio)
                b = int(180 + (42 - 180) * ratio)
                bg = f"rgba({r},{g},{b},{0.15 + 0.72 * ratio:.2f})"
                fg = "#FFFFFF" if ratio > 0.55 else "#0D1B2A"
            cell_html.append(
                f'<td style="background:{bg};color:{fg}" title="{esc(t)} vs {esc(taxa[j])}: {val} SNPs">{val}</td>'
            )
        cell_html.append("</tr>")
    cell_html.append("</tbody></table></div>")
    return summary_html + "".join(cell_html)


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


def build_html(args: argparse.Namespace) -> str:
    prov = read_json(args.provenance_json)
    snp_manifest = read_json(args.snp_manifest)
    amr_manifest = read_json(args.amr_manifest)
    clade_manifest = read_json(args.clade_manifest)

    cov_headers, cov_rows = read_tsv(args.coverage_qc)
    aln_qc_headers, aln_qc_rows = read_tsv(args.alignment_qc)
    ver_headers, ver_rows = read_tsv(args.versions_tsv)
    amr_headers, amr_rows = read_tsv(args.amr_mutations)
    amr_mat_headers, amr_mat_rows = read_tsv(args.amr_matrix)
    clade_headers, clade_rows = read_tsv(args.clades_tsv)

    # Extract run metadata
    fpg_meta = prov.get("fungiphylogen") or prov.get("pipeline") or {}
    fpg_ver = fpg_meta.get("version") or snp_manifest.get("fungiphylogen", {}).get("version", "2.0.0-dev")
    git_commit = fpg_meta.get("git_commit") or snp_manifest.get("fungiphylogen", {}).get("git_commit", "unknown")
    filter_expr = prov.get("effective_filter") or prov.get("filter_expression") or "see run_provenance.json"
    exec_profile = prov.get("nextflow", {}).get("profile") or prov.get("profile") or args.profile or "standard"
    filter_profile = prov.get("filter_profile") or args.filter_profile or "general"

    # Compute KPIs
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

    # Coverage QC section
    cov_table_rows = []
    for r in cov_rows:
        sid = r.get("sample_id") or r.get(cov_headers[0], "")
        md = parse_float(r.get(depth_key, 0)) if depth_key else 0.0
        row_cells = [esc(sid), depth_badge(md)]
        for h in cov_headers:
            if h == "sample_id" or h == cov_headers[0]:
                continue
            row_cells.append(esc(r.get(h, "")))
        cov_table_rows.append(row_cells)
    cov_disp_headers = ["Sample ID", "Status"] + [
        h.replace("_", " ").title() for h in cov_headers[1:]
    ] if cov_headers else []

    # Alignment ambiguous bases (N)
    amb_rows = []
    for r in aln_qc_rows:
        metric = r.get("metric", "")
        if metric.startswith("ambiguous_bases["):
            taxon = metric[len("ambiguous_bases[") : -1]
            n_val = parse_int(r.get("value", 0))
            amb_rows.append([esc(taxon), f"{n_val:,}"])

    # AMR section
    amr_section_html = ""
    if args.amr_mutations and args.amr_mutations.is_file():
        mut_rows = []
        for r in amr_rows:
            mut_rows.append([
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
            ])
        disclaimer = amr_manifest.get(
            "disclaimer",
            "Genotype detection does not replace antifungal susceptibility testing (AST/MIC).",
        )
        mat_html = ""
        if amr_mat_headers and amr_mat_rows:
            sample_cols = amr_mat_headers[7:]
            m_rows = []
            for r in amr_mat_rows:
                cells = [f'<code>{esc(r.get("mutation_label", ""))}</code>']
                for sc in sample_cols:
                    st = r.get(sc, "")
                    cls = {
                        "ALT": "gt-alt",
                        "HET": "gt-het",
                        "MISSING": "gt-miss",
                        "OTHER_ALT": "gt-other",
                    }.get(st, "gt-ref")
                    cells.append(f'<span class="gt {cls}">{esc(st)}</span>')
                m_rows.append(cells)
            mat_html = (
                "<h3>Sample × Mutation Matrix</h3>"
                + render_table(["Mutation", *sample_cols], m_rows, "amr-matrix-table", sortable=False)
            )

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
          {render_table(
              ["Gene", "Locus tag", "Drug class", "AA change", "HGVS.c", "Status", "Evidence", "ALT", "HET", "Carriers"],
              mut_rows,
              "amr-table",
          )}
          {mat_html}
        </section>
        """

    # Clade section
    clade_section_html = ""
    if args.clades_tsv and args.clades_tsv.is_file() and clade_rows:
        af_warn = ""
        if clade_manifest.get("af_filter_warning"):
            af_warn = (
                '<div class="callout callout-amber">'
                "<strong>Note:</strong> Cohort allele-frequency filtering (<code>INFO/AF</code>) "
                "was active for this run and may remove minority-clade markers in imbalanced cohorts. "
                "Consider <code>--filter_profile cauris_all</code> for multi-clade typing.</div>"
            )
        c_rows = []
        for r in clade_rows:
            c_rows.append([
                esc(r.get("matrix_id", "")),
                esc(r.get("known_control_clade", "")),
                clade_status_badge(r.get("status", ""), r.get("reason", "")),
                esc(r.get("candidate_clade", "")),
                esc(r.get("nearest_control", "")),
                esc(r.get("snps", "")),
                esc(r.get("runner_up_clade", "")),
                esc(r.get("runner_up_snps", "")),
                f'<code>{esc(r.get("reason", ""))}</code>',
            ])
        clade_section_html = f"""
        <section class="card">
          <h2>6. Provisional <em>C. auris</em> Clade Assignment</h2>
          {af_warn}
          {render_table(
              ["Sample ID", "Known control", "Status", "Candidate clade", "Nearest control", "SNPs", "Runner-up", "Runner-up SNPs", "Reason"],
              c_rows,
              "clade-table",
          )}
        </section>
        """

    # Tool versions provenance table
    v_rows = [[esc(r.get(h, "")) for h in ver_headers] for r in ver_rows] if ver_headers else []
    generated_utc = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    short_commit = git_commit[:10] if git_commit and git_commit != "unknown" else "unknown"

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{esc(args.project_name)} — FungiPhyloGen v{esc(fpg_ver)} Report</title>
<style>
  :root {{
    --navy: #0D1B2A;
    --slate: #1E3A5F;
    --orange: #F07A28;
    --teal: #00A3B4;
    --green: #22C55E;
    --purple: #7C3AED;
    --bg: #F8FAFC;
    --border: #E2E8F0;
    --text: #0F172A;
    --muted: #64748B;
  }}
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0; font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
    background: var(--bg); color: var(--text); line-height: 1.45;
  }}
  header {{
    background: var(--navy); color: #FFFFFF; padding: 24px 32px;
    border-bottom: 4px solid var(--orange);
  }}
  header h1 {{ margin: 0 0 6px; font-size: 1.55rem; font-weight: 700; }}
  header .meta {{ color: #CBD5E1; font-size: 0.88rem; display: flex; flex-wrap: wrap; gap: 16px; }}
  header code {{ background: rgba(255,255,255,0.12); padding: 1px 6px; border-radius: 4px; color: #F8FAFC; }}
  main {{ max-width: 1220px; margin: 22px auto; padding: 0 20px 40px; }}
  .kpi-grid {{
    display: grid; grid-template-columns: repeat(auto-fit, minmax(190px, 1fr));
    gap: 14px; margin-bottom: 18px;
  }}
  .kpi {{
    background: #FFFFFF; border: 1px solid var(--border); border-top: 3px solid var(--teal);
    border-radius: 8px; padding: 14px 16px;
  }}
  .kpi.orange {{ border-top-color: var(--orange); }}
  .kpi.purple {{ border-top-color: var(--purple); }}
  .kpi.navy {{ border-top-color: var(--slate); }}
  .kpi .label {{ font-size: 0.78rem; text-transform: uppercase; letter-spacing: 0.04em; color: var(--muted); }}
  .kpi .value {{ font-size: 1.4rem; font-weight: 700; color: var(--navy); margin-top: 4px; }}
  .kpi .sub {{ font-size: 0.8rem; color: var(--muted); margin-top: 2px; }}
  .card {{
    background: #FFFFFF; border: 1px solid var(--border); border-radius: 8px;
    padding: 20px 22px; margin-bottom: 18px;
  }}
  h2 {{ margin: 0 0 12px; font-size: 1.12rem; color: var(--navy); border-bottom: 1px solid var(--border); padding-bottom: 8px; }}
  h3 {{ margin: 16px 0 8px; font-size: 0.96rem; color: var(--slate); }}
  .callout {{
    padding: 10px 14px; border-radius: 6px; font-size: 0.88rem; margin-bottom: 14px;
    border-left: 4px solid var(--teal); background: #F0FDFA; color: #134E4A;
  }}
  .callout-amber {{ border-left-color: var(--orange); background: #FFF7ED; color: #7C2D12; }}
  .mini-kpis {{ display: flex; flex-wrap: wrap; gap: 18px; margin-bottom: 12px; }}
  .mini-kpis > div {{ background: #F8FAFC; border: 1px solid var(--border); border-radius: 6px; padding: 8px 14px; }}
  .mini-kpis span {{ display: block; font-size: 0.75rem; color: var(--muted); }}
  .mini-kpis strong {{ font-size: 1.05rem; color: var(--navy); }}
  .table-wrap {{ overflow-x: auto; }}
  table.data-table {{ width: 100%; border-collapse: collapse; font-size: 0.85rem; }}
  table.data-table th {{
    background: var(--navy); color: #FFFFFF; text-align: left; padding: 8px 10px;
    white-space: nowrap; font-weight: 600;
  }}
  table.sortable th {{ cursor: pointer; }}
  table.sortable th:hover {{ background: var(--slate); }}
  table.data-table td {{ padding: 7px 10px; border-bottom: 1px solid var(--border); vertical-align: top; }}
  table.data-table tbody tr:nth-child(even) {{ background: #F8FAFC; }}
  table.heatmap {{ border-collapse: collapse; font-size: 0.76rem; margin-top: 8px; }}
  table.heatmap th, table.heatmap td {{ border: 1px solid #FFFFFF; padding: 5px 7px; text-align: center; white-space: nowrap; }}
  table.heatmap th {{ background: #F1F5F9; color: var(--navy); font-weight: 600; }}
  table.heatmap th.hm-row {{ text-align: left; }}
  .pill {{ display: inline-block; padding: 2px 8px; border-radius: 999px; font-size: 0.74rem; font-weight: 600; white-space: nowrap; }}
  .pill-green {{ background: #DCFCE7; color: #166534; }}
  .pill-amber {{ background: #FEF3C7; color: #92400E; }}
  .pill-orange {{ background: #FFEDD5; color: #9A3412; }}
  .pill-red {{ background: #FEE2E2; color: #991B1B; }}
  .pill-teal {{ background: #CCFBF1; color: #115E59; }}
  .pill-purple {{ background: #EDE9FE; color: #5B21B6; }}
  .pill-slate {{ background: #E2E8F0; color: #334155; }}
  .gt {{ display: inline-block; padding: 1px 6px; border-radius: 4px; font-size: 0.72rem; font-weight: 600; }}
  .gt-alt {{ background: #F07A28; color: #FFFFFF; }}
  .gt-het {{ background: #7C3AED; color: #FFFFFF; }}
  .gt-miss {{ background: #CBD5E1; color: #334155; }}
  .gt-other {{ background: #00A3B4; color: #FFFFFF; }}
  .gt-ref {{ background: #F1F5F9; color: #64748B; }}
  .svg-wrap {{ margin: 12px 0; overflow-x: auto; }}
  .svg-label {{ font-size: 11px; fill: #0F172A; font-family: monospace; }}
  .svg-val {{ font-size: 11px; fill: #334155; font-weight: 600; }}
  .svg-guide {{ font-size: 10px; fill: #1E3A5F; font-weight: 600; }}
  .muted {{ color: var(--muted); font-size: 0.88rem; }}
  code {{ font-family: ui-monospace, SFMono-Regular, Menlo, monospace; font-size: 0.84em; background: #F1F5F9; padding: 1px 5px; border-radius: 3px; }}
  details summary {{ cursor: pointer; font-weight: 600; color: var(--slate); padding: 6px 0; }}
  footer {{ text-align: center; color: var(--muted); font-size: 0.8rem; padding-top: 10px; }}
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
    <span class="muted">Note: Variant merging uses <code>bcftools merge -0</code>; absent sample records are converted to reference genotypes prior to filtering. Interpret site callability alongside alignment coverage QC below.</span>
  </div>

  <section class="card">
    <h2>1. Alignment &amp; Coverage QC</h2>
    {build_depth_svg(cov_rows)}
    {render_table(cov_disp_headers, cov_table_rows, "cov-table")}
  </section>

  <section class="card">
    <h2>2. Core SNP Alignment QC</h2>
    <div class="mini-kpis">
      <div><span>Alignment columns</span><strong>{esc(snp_cols)}</strong></div>
      <div><span>Source VCF records</span><strong>{esc(snp_manifest.get("alignment", {}).get("source_vcf_records", "N/A"))}</strong></div>
      <div><span>Split multiallelic positions</span><strong>{esc(split_sites)}</strong></div>
    </div>
    {render_table(["Taxon", "Ambiguous bases (N)"], amb_rows, "amb-table")}
  </section>

  <section class="card">
    <h2>3. Pairwise SNP Distances</h2>
    {build_distance_heatmap(args.distances_tsv)}
  </section>

  <section class="card">
    <h2>4. Downstream Phylogenetic &amp; QC Artifacts</h2>
    <p class="muted">Check your results directory for interactive and machine-readable files:
      <code>qc/multiqc/raw/</code>, <code>qc/multiqc/clean/</code>,
      <code>variants/msa/fpg_snp_aln.fa</code>, <code>phylogeny/iqtree/</code>, and <code>phylogeny/rapidnj/</code>.
    </p>
  </section>

  {amr_section_html}
  {clade_section_html}

  <section class="card">
    <h2>7. Provenance &amp; Tool Versions</h2>
    <details open>
      <summary>Tool versions manifest ({len(ver_rows)} entries)</summary>
      {render_table([h.replace("_", " ").title() for h in ver_headers], v_rows, "ver-table")}
    </details>
  </section>

  <footer>Generated by <code>fpg_generate_report.py</code> v{VERSION} (offline, zero external dependencies).</footer>
</main>
<script>
function sortTable(id, col) {{
  const table = document.getElementById(id);
  const tbody = table.tBodies[0];
  const rows = Array.from(tbody.rows);
  const asc = table.dataset.sortCol === String(col) && table.dataset.sortDir === "asc" ? false : true;
  rows.sort((a, b) => {{
    const x = a.cells[col].innerText.trim();
    const y = b.cells[col].innerText.trim();
    const nx = parseFloat(x.replace(/[,x%]/g, ""));
    const ny = parseFloat(y.replace(/[,x%]/g, ""));
    if (!Number.isNaN(nx) && !Number.isNaN(ny)) return asc ? nx - ny : ny - nx;
    return asc ? x.localeCompare(y) : y.localeCompare(x);
  }});
  rows.forEach(r => tbody.appendChild(r));
  table.dataset.sortCol = String(col);
  table.dataset.sortDir = asc ? "asc" : "desc";
}}
</script>
</body>
</html>
"""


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
