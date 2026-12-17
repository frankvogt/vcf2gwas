from __future__ import annotations

import base64
import html
import json
import os
from collections.abc import Sequence

import pandas as pd


def _encode_plot_tag(path: str, title: str) -> str:
    ext = os.path.splitext(path)[1].lower().lstrip(".")
    safe_title = html.escape(title)
    if ext == "png" and os.path.isfile(path):
        with open(path, "rb") as fh:
            b64 = base64.b64encode(fh.read()).decode("ascii")
        return f'<figure><img src="data:image/png;base64,{b64}" alt="{safe_title}" /><figcaption>{safe_title}</figcaption></figure>'
    if ext == "svg" and os.path.isfile(path):
        with open(path, "rb") as fh:
            b64 = base64.b64encode(fh.read()).decode("ascii")
        return f'<figure><img src="data:image/svg+xml;base64,{b64}" alt="{safe_title}" /><figcaption>{safe_title}</figcaption></figure>'
    safe_name = html.escape(os.path.basename(path))
    safe_href = html.escape(path)
    return f'<div class="plot-link">Plot file ({html.escape(ext.upper())}): <a href="{safe_href}">{safe_name}</a></div>'


def _load_summary_rows(summary_dir: str | None) -> tuple[list[str], list[list[str]]]:
    if not summary_dir or not os.path.isdir(summary_dir):
        return [], []
    candidates = sorted(
        f
        for f in os.listdir(summary_dir)
        if f.startswith("summarized_") and f.endswith(".csv") and "complete" in f
    )
    if not candidates:
        candidates = sorted(f for f in os.listdir(summary_dir) if f.endswith(".csv"))
    if not candidates:
        return [], []

    # Prefer sig_SNPs complete, then merge_SNPs complete, then top_SNPs complete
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
    return cols, rows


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
) -> str:
    """Write a self-contained, offline interactive HTML GWAS summary report."""
    target_dir = summary_dir if (summary_dir and os.path.isdir(summary_dir)) else out_dir
    os.makedirs(target_dir, exist_ok=True)
    report_path = os.path.join(target_dir, f"report_{snp_prefix}_{timestamp}.html")

    cols, rows = _load_summary_rows(summary_dir)
    table_payload = json.dumps({"columns": cols, "rows": rows}).replace("</", "<\\/")

    clump_sections: list[str] = []
    for cf in clump_files:
        if os.path.isfile(cf):
            cdf = pd.read_csv(cf).head(100)
            clump_sections.append(
                f"<h3>{html.escape(os.path.basename(cf))}</h3>" + cdf.to_html(index=False, classes="data-table")
            )

    lambda_items = "".join(
        f'<span class="badge">{html.escape(pheno)}: &lambda;<sub>GC</sub> = {val:.4f}</span>'
        for pheno, val in sorted(lambda_gc.items())
    )
    if not lambda_items:
        lambda_items = '<span class="muted">N/A</span>'

    plots_html = "".join(_encode_plot_tag(p, os.path.basename(p)) for p in plot_paths if os.path.isfile(p))
    if not plots_html:
        plots_html = '<p class="muted">No plots generated (--noplot or plot files unavailable).</p>'

    html_doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>vcf2gwas Report — {html.escape(snp_prefix)}</title>
<style>
  :root {{ --bg: #f8fafc; --card: #ffffff; --border: #e2e8f0; --text: #0f172a; --muted: #64748b; --accent: #2563eb; }}
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; margin: 0; padding: 24px; background: var(--bg); color: var(--text); line-height: 1.5; }}
  .container {{ max-width: 1200px; margin: 0 auto; }}
  header {{ display: flex; flex-wrap: wrap; justify-content: space-between; align-items: baseline; margin-bottom: 20px; border-bottom: 2px solid var(--border); padding-bottom: 12px; }}
  h1 {{ margin: 0; font-size: 1.6rem; }}
  .meta {{ color: var(--muted); font-size: 0.9rem; }}
  .kpi-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(170px, 1fr)); gap: 12px; margin-bottom: 20px; }}
  .kpi {{ background: var(--card); border: 1px solid var(--border); border-radius: 8px; padding: 14px; }}
  .kpi .label {{ font-size: 0.78rem; text-transform: uppercase; color: var(--muted); letter-spacing: 0.04em; }}
  .kpi .val {{ font-size: 1.35rem; font-weight: 700; margin-top: 4px; }}
  .card {{ background: var(--card); border: 1px solid var(--border); border-radius: 8px; padding: 18px; margin-bottom: 20px; }}
  .badge {{ display: inline-block; background: #eff6ff; color: #1d4ed8; border: 1px solid #bfdbfe; border-radius: 999px; padding: 4px 10px; margin: 4px 6px 4px 0; font-size: 0.85rem; font-weight: 600; }}
  .plots {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(420px, 1fr)); gap: 16px; }}
  figure {{ margin: 0; background: #fff; border: 1px solid var(--border); border-radius: 6px; padding: 8px; text-align: center; }}
  figure img {{ max-width: 100%; height: auto; }}
  figcaption {{ font-size: 0.85rem; color: var(--muted); margin-top: 6px; }}
  .controls {{ display: flex; gap: 10px; margin-bottom: 12px; flex-wrap: wrap; }}
  input[type="search"] {{ flex: 1; min-width: 220px; padding: 8px 12px; border: 1px solid var(--border); border-radius: 6px; }}
  button {{ background: var(--accent); color: #fff; border: none; border-radius: 6px; padding: 8px 14px; cursor: pointer; font-weight: 600; }}
  .table-wrap {{ overflow-x: auto; max-height: 480px; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 0.88rem; }}
  th, td {{ text-align: left; padding: 8px 10px; border-bottom: 1px solid var(--border); white-space: nowrap; }}
  th {{ position: sticky; top: 0; background: #f1f5f9; cursor: pointer; }}
  .muted {{ color: var(--muted); }}
</style>
</head>
<body>
<div class="container">
  <header>
    <h1>vcf2gwas GWAS Report: {html.escape(snp_prefix)}</h1>
    <div class="meta">v{html.escape(version)} &middot; {html.escape(timestamp)} &middot; Engine: {html.escape(engine)} &middot; Model: {html.escape(str(model or "-"))} &middot; Correction: {html.escape(correction)}</div>
  </header>
  <div class="kpi-grid">
    <div class="kpi"><div class="label">Total SNPs</div><div class="val">{html.escape(str(snp_total))}</div></div>
    <div class="kpi"><div class="label">Significant SNPs</div><div class="val">{html.escape(str(snp_sig))}</div></div>
    <div class="kpi"><div class="label">Individuals</div><div class="val">{html.escape(str(ind_count))}</div></div>
    <div class="kpi"><div class="label">Runtime</div><div class="val">{runtime_seconds:.2f}s</div></div>
  </div>
  <div class="card">
    <h2>Genomic Inflation Factors (&lambda;<sub>GC</sub>)</h2>
    <div>{lambda_items}</div>
  </div>
  <div class="card">
    <h2>Manhattan &amp; QQ Plots</h2>
    <div class="plots">{plots_html}</div>
  </div>
  <div class="card">
    <h2>Top &amp; Significant Variants</h2>
    <div class="controls">
      <input id="filterInput" type="search" placeholder="Filter by SNP, chromosome, phenotype, or gene..." />
      <button id="downloadCsv" type="button">Download CSV</button>
    </div>
    <div class="table-wrap"><table id="snpTable"></table></div>
  </div>
  {"".join(f'<div class="card"><h2>LD Clumped Lead SNPs</h2>{sec}</div>' for sec in clump_sections)}
</div>
<script>
(function() {{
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
