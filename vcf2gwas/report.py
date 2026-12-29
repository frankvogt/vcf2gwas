from __future__ import annotations

import base64
import html
import json
import os
from collections.abc import Sequence
from typing import Any

import pandas as pd


def _encode_plot_tag(path: str, title: str, css_class: str = "plot-thumb") -> str:
    ext = os.path.splitext(path)[1].lower().lstrip(".")
    safe_title = html.escape(title)
    if ext == "png" and os.path.isfile(path):
        with open(path, "rb") as fh:
            b64 = base64.b64encode(fh.read()).decode("ascii")
        return (
            f'<figure class="{css_class}">'
            f'<img src="data:image/png;base64,{b64}" alt="{safe_title}" class="zoomable" />'
            f"<figcaption>{safe_title}</figcaption></figure>"
        )
    if ext == "svg" and os.path.isfile(path):
        with open(path, "rb") as fh:
            b64 = base64.b64encode(fh.read()).decode("ascii")
        return (
            f'<figure class="{css_class}">'
            f'<img src="data:image/svg+xml;base64,{b64}" alt="{safe_title}" class="zoomable" />'
            f"<figcaption>{safe_title}</figcaption></figure>"
        )
    safe_name = html.escape(os.path.basename(path))
    safe_href = html.escape(path)
    return f'<div class="plot-link">Plot file ({html.escape(ext.upper())}): <a href="{safe_href}">{safe_name}</a></div>'


def _load_summary_rows(summary_dir: str | None) -> tuple[list[str], list[list[str]], str]:
    """Load gene-annotated summary table if present, else summarized SNP CSV."""
    if not summary_dir or not os.path.isdir(summary_dir):
        return [], [], ""

    # Prefer gene-compared complete tables inside subdirectories
    compared_files: list[str] = []
    for root, _dirs, files in os.walk(summary_dir):
        for fn in sorted(files):
            if fn.startswith("compared_summarized_") and fn.endswith(".csv"):
                compared_files.append(os.path.join(root, fn))
    if compared_files:
        compared_files.sort(
            key=lambda p: (
                0 if "sig_SNPs_complete" in p else 1 if "merge_SNPs_complete" in p else 2 if "top_SNPs_complete" in p else 3,
                p,
            )
        )
        try:
            df = pd.read_csv(compared_files[0], header=[0, 1])
            cols = [
                (f"{c[0]}: {c[1]}" if (str(c[0]).strip() and not str(c[0]).startswith("Unnamed:")) else str(c[1]))
                for c in df.columns
            ]
            rows = [[("" if pd.isna(v) else str(v)) for v in row] for row in df.head(500).itertuples(index=False, name=None)]
            return cols, rows, os.path.basename(compared_files[0])
        except Exception:
            pass

    candidates = sorted(
        f for f in os.listdir(summary_dir) if f.startswith("summarized_") and f.endswith(".csv") and "complete" in f
    )
    if not candidates:
        candidates = sorted(f for f in os.listdir(summary_dir) if f.endswith(".csv"))
    if not candidates:
        return [], [], ""

    preferred = sorted(
        candidates,
        key=lambda n: (
            0 if "sig_SNPs_complete" in n else 1 if "merge_SNPs_complete" in n else 2 if "top_SNPs_complete" in n else 3,
            n,
        ),
    )
    df = pd.read_csv(os.path.join(summary_dir, preferred[0]))
    cols = [str(c) for c in df.columns]
    rows = [[("" if pd.isna(v) else str(v)) for v in row] for row in df.head(500).itertuples(index=False, name=None)]
    return cols, rows, preferred[0]


def _load_gene_overview_tables(summary_dir: str | None) -> list[tuple[str, pd.DataFrame]]:
    if not summary_dir or not os.path.isdir(summary_dir):
        return []
    found: list[tuple[str, pd.DataFrame]] = []
    for root, _dirs, files in os.walk(summary_dir):
        for fn in sorted(files):
            if fn.startswith("Overview_") and fn.endswith(".csv"):
                try:
                    gdf = pd.read_csv(os.path.join(root, fn))
                    if not gdf.empty:
                        found.append((fn, gdf.head(100)))
                except Exception:
                    pass
    return found


def _lambda_badge(val: float | None) -> str:
    if val is None:
        return '<span class="badge muted-badge">N/A</span>'
    if val > 1.15:
        cls = "badge badge-warn"
    elif val > 1.05:
        cls = "badge badge-mild"
    else:
        cls = "badge badge-ok"
    return f'<span class="{cls}">{val:.4f}</span>'


def _format_h2(h2_dict: dict[str, float | None] | None) -> str:
    if not h2_dict or h2_dict.get("pve") is None:
        return "-"
    pve = h2_dict["pve"]
    se = h2_dict.get("se")
    if pve is None:
        return "-"
    if se is not None:
        return f"{pve:.3f} &plusmn; {se:.3f}"
    return f"{pve:.3f}"


def generate_html_report(
    *,
    out_dir: str,
    version: str,
    engine: str,
    model: str | None,
    correction: str,
    snp_prefix: str,
    timestamp: str,
    snp_total: int | str,
    snp_sig: int | str,
    ind_count: int | str,
    runtime_seconds: float,
    lambda_gc: dict[str, float],
    plot_paths: Sequence[str],
    clump_files: Sequence[str],
    summary_dir: str | None,
    command_str: str = "",
    qc_funnel: Sequence[dict[str, Any]] | None = None,
    pheno_metrics: dict[str, dict[str, Any]] | None = None,
    heritability: dict[str, dict[str, float | None]] | None = None,
    locus_plots: Sequence[str] = (),
    qc_plots: Sequence[str] = (),
    ssf_files: Sequence[str] = (),
    failed_phenotypes: Sequence[str] = (),
    auto_clumped: Sequence[str] = (),
    run_params: dict[str, Any] | None = None,
) -> str:
    """Write a comprehensive, self-contained, offline interactive HTML GWAS report."""
    target_dir = summary_dir if (summary_dir and os.path.isdir(summary_dir)) else out_dir
    os.makedirs(target_dir, exist_ok=True)
    report_path = os.path.join(target_dir, f"report_{snp_prefix}_{timestamp}.html")

    cols, rows, source_label = _load_summary_rows(summary_dir)
    table_payload = json.dumps({"columns": cols, "rows": rows}).replace("</", "<\\/")

    # Diagnostics & warnings banner
    alerts: list[str] = []
    if failed_phenotypes:
        alerts.append(
            f'<div class="alert alert-danger"><strong>Failed phenotype(s):</strong> {html.escape(", ".join(failed_phenotypes))}</div>'
        )
    inflated = [(p, v) for p, v in sorted(lambda_gc.items()) if v > 1.15]
    if inflated:
        items = ", ".join(f"{html.escape(p)} ({v:.3f})" for p, v in inflated)
        alerts.append(
            f'<div class="alert alert-warn"><strong>Genomic inflation detected (&lambda;<sub>GC</sub> &gt; 1.15):</strong> '
            f"{items}. Consider adjusting with <code>--geno-pca</code> or using GEMMA <code>-lmm</code>.</div>"
        )
    if auto_clumped:
        alerts.append(
            f'<div class="alert alert-info"><strong>Automatic LD clumping triggered:</strong> '
            f"{html.escape(', '.join(auto_clumped))}. Pass <code>--no-clump</code> to disable.</div>"
        )
    if isinstance(ind_count, int) and 0 < ind_count < 30:
        alerts.append(
            f'<div class="alert alert-warn"><strong>Small sample size (N={ind_count}):</strong> '
            "Statistical power may be limited and p-value calibration can be noisy.</div>"
        )

    # Provenance / parameters card
    params_html = ""
    if run_params:
        kv_items = "".join(
            f'<div><span class="p-key">{html.escape(str(k))}</span>: <span class="p-val">{html.escape(str(v))}</span></div>'
            for k, v in run_params.items()
            if v is not None and v != ""
        )
        params_html = f'<div class="param-grid">{kv_items}</div>'
    cmd_html = f'<pre class="cmd-box">{html.escape(command_str)}</pre>' if command_str else ""

    # QC Attrition funnel
    funnel_html = ""
    if qc_funnel:
        f_rows = "".join(
            f"<tr><td>{html.escape(str(item.get('stage', '')))}</td>"
            f"<td>{html.escape(str(item.get('variants', '-')))}</td>"
            f"<td>{html.escape(str(item.get('samples', '-')))}</td></tr>"
            for item in qc_funnel
        )
        funnel_html = (
            '<div class="card"><h2>Sample &amp; Variant Filtering Funnel</h2>'
            '<div class="table-wrap"><table class="data-table">'
            "<thead><tr><th>Stage</th><th>Variants</th><th>Samples</th></tr></thead>"
            f"<tbody>{f_rows}</tbody></table></div></div>"
        )

    # Per-phenotype summary overview table
    h2_all = heritability or {}
    pm_rows: list[str] = []
    if pheno_metrics:
        for ph_name, pm in sorted(pheno_metrics.items()):
            top_s = pm.get("top_snp")
            if isinstance(top_s, dict) and top_s.get("rs"):
                p_str = f"{top_s['p_value']:.2e}" if isinstance(top_s.get("p_value"), (int, float)) else "-"
                top_disp = f"{html.escape(str(top_s['rs']))} ({p_str})"
            else:
                top_disp = "-"
            h2_str = _format_h2(pm.get("heritability") or h2_all.get(ph_name))
            loci_disp = str(pm.get("clump_loci_count", 0))
            if pm.get("auto_clumped"):
                loci_disp += " (auto)"
            pm_rows.append(
                f"<tr><td><strong>{html.escape(ph_name)}</strong></td>"
                f"<td>{html.escape(str(pm.get('n_samples') or '-'))}</td>"
                f"<td>{html.escape(str(pm.get('snp_total', '-')))}</td>"
                f"<td>{html.escape(str(pm.get('snp_sig', '-')))}</td>"
                f"<td>{html.escape(str(pm.get('sig_level', '-')))}</td>"
                f"<td>{_lambda_badge(pm.get('lambda_gc'))}</td>"
                f"<td>{h2_str}</td>"
                f"<td>{top_disp}</td>"
                f"<td>{html.escape(loci_disp)}</td></tr>"
            )
    pheno_table_html = ""
    if pm_rows:
        pheno_table_html = (
            '<div class="card"><h2>Per-Phenotype Summary</h2>'
            '<div class="table-wrap"><table class="data-table">'
            "<thead><tr><th>Phenotype</th><th>N</th><th>Total SNPs</th><th>Sig. SNPs</th>"
            "<th>Threshold</th><th>&lambda;<sub>GC</sub></th><th>h&sup2; / PVE (&plusmn; SE)</th>"
            "<th>Top Hit (p)</th><th>Clumped Loci</th></tr></thead>"
            f"<tbody>{''.join(pm_rows)}</tbody></table></div></div>"
        )

    # Lambda badges fallback when pheno_metrics not provided
    lambda_items = "".join(
        f'<span class="badge-pill">{html.escape(pheno)}: &lambda;<sub>GC</sub> = {val:.4f}</span>'
        for pheno, val in sorted(lambda_gc.items())
    )
    lambda_card = (
        f'<div class="card"><h2>Genomic Inflation Factors (&lambda;<sub>GC</sub>)</h2><div>{lambda_items or "<span class=muted>N/A</span>"}</div></div>'
        if not pm_rows
        else ""
    )

    # Tabbed visual explorer
    tab_buttons: list[str] = []
    tab_panels: list[str] = []
    if pheno_metrics:
        for idx, (ph_name, pm) in enumerate(sorted(pheno_metrics.items())):
            p_dict = pm.get("plots") or {}
            ph_plots = [
                *p_dict.get("manhattan", []),
                *p_dict.get("qq", []),
                *p_dict.get("locus", []),
                *p_dict.get("diagnostics", []),
            ]
            ph_plots = [p for p in ph_plots if os.path.isfile(p)]
            if not ph_plots:
                continue
            tid = f"tab-ph-{idx}"
            active = " active" if not tab_buttons else ""
            tab_buttons.append(f'<button class="tab-btn{active}" data-tab="{tid}" type="button">{html.escape(ph_name)}</button>')
            inner = "".join(_encode_plot_tag(p, os.path.basename(p)) for p in ph_plots)
            tab_panels.append(f'<div class="tab-panel{active}" id="{tid}"><div class="plots">{inner}</div></div>')

    valid_qc_plots = [p for p in qc_plots if os.path.isfile(p)]
    if valid_qc_plots:
        active = " active" if not tab_buttons else ""
        tab_buttons.append(f'<button class="tab-btn{active}" data-tab="tab-qc" type="button">QC Plots ({len(valid_qc_plots)})</button>')
        qc_inner = "".join(_encode_plot_tag(p, os.path.basename(p)) for p in valid_qc_plots)
        tab_panels.append(f'<div class="tab-panel{active}" id="tab-qc"><div class="plots">{qc_inner}</div></div>')

    if not tab_buttons:
        all_fallback = list(dict.fromkeys([*plot_paths, *locus_plots]))
        plots_html = "".join(_encode_plot_tag(p, os.path.basename(p)) for p in all_fallback if os.path.isfile(p))
        if not plots_html:
            plots_html = '<p class="muted">No plots generated (--noplot or plot files unavailable).</p>'
        visuals_html = f'<div class="card"><h2>Manhattan, QQ &amp; Regional Plots</h2><div class="plots">{plots_html}</div></div>'
    else:
        visuals_html = (
            '<div class="card"><h2>Plots &amp; Diagnostics Explorer</h2>'
            '<p class="muted small">Click any image to zoom full-screen.</p>'
            f'<div class="tabs">{"".join(tab_buttons)}</div>'
            f'{"".join(tab_panels)}</div>'
        )

    # Clumped loci tables
    clump_sections: list[str] = []
    for cf in clump_files:
        if os.path.isfile(cf):
            try:
                cdf = pd.read_csv(cf).head(150)
                clump_sections.append(
                    f"<h3>{html.escape(os.path.basename(cf))}</h3>"
                    f'<div class="table-wrap">{cdf.to_html(index=False, classes="data-table")}</div>'
                )
            except Exception:
                pass

    # Candidate gene overview tables
    gene_overviews = _load_gene_overview_tables(summary_dir)
    gene_html = ""
    if gene_overviews:
        g_parts = [
            f"<h3>{html.escape(name)}</h3>" + f'<div class="table-wrap">{gdf.to_html(index=False, classes="data-table")}</div>'
            for name, gdf in gene_overviews
        ]
        gene_html = f'<div class="card"><h2>Candidate Gene Overview</h2>{"".join(g_parts)}</div>'

    # SSF export links
    ssf_html = ""
    if ssf_files:
        li = "".join(
            f'<li><a href="{html.escape(p)}">{html.escape(os.path.basename(p))}</a> '
            f'(<a href="{html.escape(p + "-meta.yaml")}">metadata YAML</a>)</li>'
            for p in ssf_files
        )
        ssf_html = f'<div class="card"><h2>Exported GWAS-SSF Summary Statistics</h2><ul>{li}</ul></div>'

    table_note = f' <span class="muted small">(source: {html.escape(source_label)})</span>' if source_label else ""

    html_doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>vcf2gwas Report — {html.escape(snp_prefix)}</title>
<style>
  :root {{ --bg: #f8fafc; --card: #ffffff; --border: #e2e8f0; --text: #0f172a; --muted: #64748b; --accent: #2563eb; }}
  * {{ box-sizing: border-box; }}
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; margin: 0; padding: 24px; background: var(--bg); color: var(--text); line-height: 1.5; }}
  .container {{ max-width: 1280px; margin: 0 auto; }}
  header {{ display: flex; flex-wrap: wrap; justify-content: space-between; align-items: baseline; margin-bottom: 16px; border-bottom: 2px solid var(--border); padding-bottom: 12px; gap: 8px; }}
  h1 {{ margin: 0; font-size: 1.65rem; }}
  h2 {{ margin: 0 0 12px 0; font-size: 1.2rem; }}
  h3 {{ margin: 14px 0 6px 0; font-size: 1rem; color: #334155; }}
  .meta {{ color: var(--muted); font-size: 0.9rem; }}
  .small {{ font-size: 0.82rem; }}
  .muted {{ color: var(--muted); }}
  .kpi-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(170px, 1fr)); gap: 12px; margin-bottom: 18px; }}
  .kpi {{ background: var(--card); border: 1px solid var(--border); border-radius: 8px; padding: 14px; }}
  .kpi .label {{ font-size: 0.75rem; text-transform: uppercase; color: var(--muted); letter-spacing: 0.04em; }}
  .kpi .val {{ font-size: 1.35rem; font-weight: 700; margin-top: 4px; }}
  .card {{ background: var(--card); border: 1px solid var(--border); border-radius: 8px; padding: 18px; margin-bottom: 18px; }}
  .alert {{ padding: 10px 14px; border-radius: 6px; margin-bottom: 10px; font-size: 0.92rem; }}
  .alert-warn {{ background: #fffbeb; border: 1px solid #fcd34d; color: #92400e; }}
  .alert-danger {{ background: #fef2f2; border: 1px solid #fca5a5; color: #991b1b; }}
  .alert-info {{ background: #eff6ff; border: 1px solid #93c5fd; color: #1e40af; }}
  .badge, .badge-pill {{ display: inline-block; border-radius: 999px; padding: 3px 9px; font-size: 0.82rem; font-weight: 600; }}
  .badge-pill {{ background: #eff6ff; color: #1d4ed8; border: 1px solid #bfdbfe; margin: 4px 6px 4px 0; }}
  .badge-ok {{ background: #ecfdf5; color: #065f46; border: 1px solid #a7f3d0; }}
  .badge-mild {{ background: #fffbeb; color: #92400e; border: 1px solid #fde68a; }}
  .badge-warn {{ background: #fef2f2; color: #991b1b; border: 1px solid #fca5a5; }}
  .muted-badge {{ background: #f1f5f9; color: #64748b; }}
  .param-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(220px, 1fr)); gap: 6px 16px; font-size: 0.88rem; margin-top: 8px; }}
  .p-key {{ color: var(--muted); font-weight: 600; }}
  .cmd-box {{ background: #0f172a; color: #e2e8f0; padding: 10px 12px; border-radius: 6px; overflow-x: auto; font-size: 0.82rem; margin: 8px 0 0 0; }}
  .tabs {{ display: flex; flex-wrap: wrap; gap: 6px; border-bottom: 1px solid var(--border); padding-bottom: 8px; margin-bottom: 12px; }}
  .tab-btn {{ background: #f1f5f9; color: #334155; border: 1px solid var(--border); border-radius: 6px; padding: 6px 12px; cursor: pointer; font-weight: 600; font-size: 0.88rem; }}
  .tab-btn.active {{ background: var(--accent); color: #fff; border-color: var(--accent); }}
  .tab-panel {{ display: none; }}
  .tab-panel.active {{ display: block; }}
  .plots {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(420px, 1fr)); gap: 16px; }}
  figure {{ margin: 0; background: #fff; border: 1px solid var(--border); border-radius: 6px; padding: 8px; text-align: center; }}
  figure img {{ max-width: 100%; height: auto; cursor: zoom-in; }}
  figcaption {{ font-size: 0.82rem; color: var(--muted); margin-top: 6px; word-break: break-all; }}
  .controls {{ display: flex; gap: 10px; margin-bottom: 12px; flex-wrap: wrap; }}
  input[type="search"] {{ flex: 1; min-width: 220px; padding: 8px 12px; border: 1px solid var(--border); border-radius: 6px; }}
  button.btn {{ background: var(--accent); color: #fff; border: none; border-radius: 6px; padding: 8px 14px; cursor: pointer; font-weight: 600; }}
  .table-wrap {{ overflow-x: auto; max-height: 480px; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 0.86rem; }}
  th, td {{ text-align: left; padding: 7px 10px; border-bottom: 1px solid var(--border); white-space: nowrap; }}
  th {{ position: sticky; top: 0; background: #f1f5f9; cursor: pointer; }}
  .lightbox {{ display: none; position: fixed; inset: 0; background: rgba(15, 23, 42, 0.88); z-index: 9999; align-items: center; justify-content: center; padding: 24px; cursor: zoom-out; }}
  .lightbox.open {{ display: flex; }}
  .lightbox img {{ max-width: 96vw; max-height: 94vh; border-radius: 6px; background: #fff; padding: 6px; }}
  code {{ background: #f1f5f9; padding: 1px 5px; border-radius: 4px; font-size: 0.86em; }}
</style>
</head>
<body>
<div class="container">
  <header>
    <h1>vcf2gwas Report: {html.escape(snp_prefix)}</h1>
    <div class="meta">v{html.escape(version)} &middot; {html.escape(timestamp)} &middot; Engine: {html.escape(engine)} &middot; Model: {html.escape(str(model or "-"))} &middot; Correction: {html.escape(correction)}</div>
  </header>
  {"".join(alerts)}
  <div class="kpi-grid">
    <div class="kpi"><div class="label">Total SNPs</div><div class="val">{html.escape(str(snp_total))}</div></div>
    <div class="kpi"><div class="label">Significant SNPs</div><div class="val">{html.escape(str(snp_sig))}</div></div>
    <div class="kpi"><div class="label">Individuals</div><div class="val">{html.escape(str(ind_count))}</div></div>
    <div class="kpi"><div class="label">Runtime</div><div class="val">{runtime_seconds:.2f}s</div></div>
  </div>
  {f'<div class="card"><h2>Run Provenance &amp; Configuration</h2>{cmd_html}{params_html}</div>' if (cmd_html or params_html) else ""}
  {funnel_html}
  {pheno_table_html}
  {lambda_card}
  {visuals_html}
  {"".join(f'<div class="card"><h2>Independent Loci (LD Clumped)</h2>{sec}</div>' for sec in clump_sections)}
  <div class="card">
    <h2>Top &amp; Significant Variants{table_note}</h2>
    <div class="controls">
      <input id="filterInput" type="search" placeholder="Filter by SNP, chromosome, phenotype, or gene..." />
      <button id="downloadCsv" class="btn" type="button">Download CSV</button>
    </div>
    <div class="table-wrap"><table id="snpTable"></table></div>
  </div>
  {gene_html}
  {ssf_html}
</div>
<div id="lightbox" class="lightbox"><img id="lightboxImg" src="" alt="Zoomed plot" /></div>
<script>
(function() {{
  // Tabs
  document.querySelectorAll(".tab-btn").forEach(btn => {{
    btn.addEventListener("click", () => {{
      const target = btn.getAttribute("data-tab");
      const card = btn.closest(".card");
      card.querySelectorAll(".tab-btn").forEach(b => b.classList.remove("active"));
      card.querySelectorAll(".tab-panel").forEach(p => p.classList.remove("active"));
      btn.classList.add("active");
      const panel = document.getElementById(target);
      if (panel) panel.classList.add("active");
    }});
  }});

  // Lightbox zoom
  const lb = document.getElementById("lightbox");
  const lbImg = document.getElementById("lightboxImg");
  document.querySelectorAll("img.zoomable").forEach(img => {{
    img.addEventListener("click", () => {{
      lbImg.src = img.src;
      lbImg.alt = img.alt;
      lb.classList.add("open");
    }});
  }});
  lb.addEventListener("click", () => lb.classList.remove("open"));

  // Variant table
  const data = {table_payload};
  const table = document.getElementById("snpTable");
  const filterInput = document.getElementById("filterInput");
  const downloadBtn = document.getElementById("downloadCsv");
  let sortCol = -1, sortAsc = true;
  if (!data.columns.length) {{
    table.innerHTML = '<tbody><tr><td class="muted">No summarized SNP table available.</td></tr></tbody>';
    return;
  }}
  function escapeHtml(s) {{
    return String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
  }}
  function render(rows) {{
    let head = "<thead><tr>" + data.columns.map((c, idx) => `<th data-idx="${{idx}}">${{escapeHtml(c)}}</th>`).join("") + "</tr></thead>";
    let body = "<tbody>" + rows.map(r => "<tr>" + r.map(v => `<td>${{escapeHtml(v)}}</td>`).join("") + "</tr>").join("") + "</tbody>";
    table.innerHTML = head + body;
    table.querySelectorAll("th").forEach(th => th.addEventListener("click", () => {{
      const idx = Number(th.getAttribute("data-idx"));
      sortAsc = (sortCol === idx) ? !sortAsc : true;
      sortCol = idx;
      render(currentRows());
    }}));
  }}
  function currentRows() {{
    const q = filterInput.value.trim().toLowerCase();
    let rows = q ? data.rows.filter(r => r.some(cell => String(cell).toLowerCase().includes(q))) : data.rows.slice();
    if (sortCol >= 0) {{
      rows.sort((a, b) => {{
        const va = a[sortCol], vb = b[sortCol];
        const na = Number(va), nb = Number(vb);
        if (!Number.isNaN(na) && !Number.isNaN(nb) && va !== "" && vb !== "") return sortAsc ? na - nb : nb - na;
        return sortAsc ? String(va).localeCompare(String(vb)) : String(vb).localeCompare(String(va));
      }});
    }}
    return rows;
  }}
  filterInput.addEventListener("input", () => render(currentRows()));
  downloadBtn.addEventListener("click", () => {{
    const lines = [data.columns].concat(currentRows()).map(r => r.map(v => '"' + String(v).replace(/"/g, '""') + '"').join(","));
    const blob = new Blob([lines.join("\\n")], {{ type: "text/csv;charset=utf-8;" }});
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = "vcf2gwas_report_snps.csv";
    a.click();
    URL.revokeObjectURL(url);
  }});
  render(data.rows);
}})();
</script>
</body>
</html>
"""
    with open(report_path, "w", encoding="utf-8") as fh:
        fh.write(html_doc)
    return report_path
