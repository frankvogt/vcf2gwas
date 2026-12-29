from __future__ import annotations

import os
import re
import shutil
import subprocess
from typing import Any

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from vcf2gwas.io_utils import make_dir
from vcf2gwas.plotting import get_font_sizes

_LD_BINS: list[tuple[float, float, str, str]] = [
    (0.8, 1.01, "#d43f3a", "0.8 - 1.0"),
    (0.6, 0.8, "#f0ad4e", "0.6 - 0.8"),
    (0.4, 0.6, "#5cb85c", "0.4 - 0.6"),
    (0.2, 0.4, "#5bc0de", "0.2 - 0.4"),
    (0.0, 0.2, "#2c5aa0", "0.0 - 0.2"),
]


def _safe_filename_token(token: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(token)).strip("_") or "lead"


def compute_lead_ld_r2(
    bfile_prefix: str,
    lead_snp: str,
    window_kb: int,
    work_dir: str,
    memory: int = 2000,
    threads: int = 1,
    chrom: int = 1,
) -> dict[str, float]:
    """Compute pairwise LD r^2 around `lead_snp` using plink --r2; falls back to {lead_snp: 1.0}."""
    result: dict[str, float] = {str(lead_snp): 1.0}
    if not bfile_prefix or not os.path.isfile(f"{bfile_prefix}.bed") or shutil.which("plink") is None:
        return result

    os.makedirs(work_dir, exist_ok=True)
    out_prefix = os.path.join(work_dir, f"ld_{_safe_filename_token(lead_snp)}")
    cmd = [
        "plink",
        "--bfile",
        bfile_prefix,
        "--ld-snp",
        str(lead_snp),
        "--ld-window-kb",
        str(window_kb),
        "--ld-window",
        "99999",
        "--ld-window-r2",
        "0",
        "--r2",
        "--out",
        out_prefix,
        "--allow-no-sex",
        "--allow-extra-chr",
        "--memory",
        str(memory),
        "--threads",
        str(threads),
    ]
    if chrom > 24:
        cmd.extend(["--chr-set", str(min(chrom, 95))])

    try:
        proc = subprocess.run(cmd, capture_output=True, text=True)
        ld_path = f"{out_prefix}.ld"
        if proc.returncode == 0 and os.path.isfile(ld_path):
            ld_df = pd.read_csv(ld_path, sep=r"\s+")
            if "SNP_B" in ld_df.columns and "R2" in ld_df.columns:
                for snp_b, r2_val in zip(ld_df["SNP_B"].astype(str), pd.to_numeric(ld_df["R2"], errors="coerce")):
                    if np.isfinite(r2_val):
                        result[snp_b] = float(np.clip(r2_val, 0.0, 1.0))
    except Exception:
        pass
    finally:
        for ext in (".ld", ".log", ".nosex"):
            p = f"{out_prefix}{ext}"
            if os.path.exists(p):
                try:
                    os.remove(p)
                except OSError:
                    pass
    return result


def select_lead_snps(
    assoc_df: pd.DataFrame,
    pcol: str,
    clump_csv: str | None = None,
    sig_p_thresh: float | None = None,
    window_kb: int = 250,
    max_loci: int = 5,
) -> list[dict[str, Any]]:
    """Select up to `max_loci` independent lead SNPs from clumping output or greedy peak spacing."""
    if max_loci < 1:
        return []

    if clump_csv and os.path.isfile(clump_csv):
        cdf = pd.read_csv(clump_csv)
        if not cdf.empty and {"SNP", "CHR", "BP", "P"}.issubset(cdf.columns):
            cdf = cdf.copy()
            cdf["P"] = pd.to_numeric(cdf["P"], errors="coerce")
            cdf["BP"] = pd.to_numeric(cdf["BP"], errors="coerce")
            cdf = cdf.dropna(subset=["SNP", "CHR", "BP", "P"]).sort_values("P", ascending=True)
            leads: list[dict[str, Any]] = []
            for row in cdf.head(max_loci).itertuples(index=False):
                leads.append(
                    {
                        "rs": str(row.SNP),
                        "chr": str(row.CHR),
                        "ps": int(row.BP),
                        "p": float(row.P),
                    }
                )
            if leads:
                return leads

    if assoc_df.empty or not {"chr", "rs", "ps", pcol}.issubset(assoc_df.columns):
        return []

    work = assoc_df[["chr", "rs", "ps", pcol]].copy()
    work[pcol] = pd.to_numeric(work[pcol], errors="coerce")
    work["ps"] = pd.to_numeric(work["ps"], errors="coerce")
    work = work.dropna(subset=["chr", "rs", "ps", pcol])
    work = work[work[pcol] > 0].sort_values(pcol, ascending=True)
    if work.empty:
        return []

    if sig_p_thresh is not None and sig_p_thresh > 0:
        sig_subset = work[work[pcol] <= sig_p_thresh]
        candidates = sig_subset if not sig_subset.empty else work.head(1)
    else:
        candidates = work.head(max_loci * 10)

    win_bp = max(1, int(window_kb)) * 1000
    selected: list[dict[str, Any]] = []
    for row in candidates.itertuples(index=False):
        c_str = str(row[0])
        rs_str = str(row[1])
        pos_i = int(row[2])
        p_val = float(row[3])
        if any(s["chr"] == c_str and abs(s["ps"] - pos_i) <= win_bp for s in selected):
            continue
        selected.append({"rs": rs_str, "chr": c_str, "ps": pos_i, "p": p_val})
        if len(selected) >= max_loci:
            break
    return selected


def plot_locus_region(
    assoc_df: pd.DataFrame,
    pcol: str,
    lead_snp: str,
    lead_chr: str,
    lead_pos: int,
    out_dir: str,
    prefix: str,
    ld_r2: dict[str, float] | None = None,
    genes_df: pd.DataFrame | None = None,
    window_kb: int = 250,
    sig_log10p: float | None = None,
    suggestive_log10p: float | None = None,
    plot_format: str = "png",
) -> str | None:
    """Create a LocusZoom-style regional association plot with optional LD coloring and gene track."""
    if assoc_df.empty or not {"chr", "rs", "ps", pcol}.issubset(assoc_df.columns):
        return None

    win_bp = max(1, int(window_kb)) * 1000
    lo = max(0, int(lead_pos) - win_bp)
    hi = int(lead_pos) + win_bp

    work = assoc_df[["chr", "rs", "ps", pcol]].copy()
    work["chr_s"] = work["chr"].astype(str)
    work["ps_n"] = pd.to_numeric(work["ps"], errors="coerce")
    work["p_n"] = pd.to_numeric(work[pcol], errors="coerce")
    reg = work[
        (work["chr_s"] == str(lead_chr))
        & (work["ps_n"] >= lo)
        & (work["ps_n"] <= hi)
        & work["p_n"].notna()
        & (work["p_n"] > 0)
    ].copy()
    if reg.empty:
        return None

    clipped = np.clip(reg["p_n"].to_numpy(dtype=float), np.finfo(float).tiny, 1.0)
    reg["logp"] = -np.log10(clipped)
    reg["pos_mb"] = reg["ps_n"].to_numpy(dtype=float) / 1e6
    ld_map = ld_r2 or {}
    reg["r2"] = reg["rs"].astype(str).map(ld_map)

    region_genes = pd.DataFrame()
    if genes_df is not None and not genes_df.empty and {"chr", "start", "stop"}.issubset(genes_df.columns):
        g_chr = genes_df["chr"].astype(str)
        target_chr = str(lead_chr)
        g_match = g_chr == target_chr
        if not np.any(g_match):
            # Tolerate chr1 vs 1 prefix differences for display track
            stripped = target_chr.removeprefix("chr").removeprefix("Chr")
            g_match = g_chr.str.removeprefix("chr").str.removeprefix("Chr") == stripped
        g_sub = genes_df[g_match].copy()
        if not g_sub.empty:
            g_sub["start_n"] = pd.to_numeric(g_sub["start"], errors="coerce")
            g_sub["stop_n"] = pd.to_numeric(g_sub["stop"], errors="coerce")
            region_genes = g_sub[
                g_sub["start_n"].notna()
                & g_sub["stop_n"].notna()
                & (g_sub["stop_n"] >= lo)
                & (g_sub["start_n"] <= hi)
            ].copy()

    fs = get_font_sizes()
    has_genes = not region_genes.empty
    if has_genes:
        fig, (ax_top, ax_gene) = plt.subplots(
            2,
            1,
            figsize=(14, 9),
            sharex=True,
            gridspec_kw={"height_ratios": [3.2, 1.0], "hspace": 0.08},
        )
    else:
        fig, ax_top = plt.subplots(1, 1, figsize=(14, 7))
        ax_gene = None

    # Background variants without LD r^2
    na_df = reg[reg["r2"].isna()]
    if not na_df.empty:
        ax_top.scatter(na_df["pos_mb"], na_df["logp"], c="#a6a6a6", s=36, alpha=0.65, edgecolors="none", zorder=2, rasterized=True)

    # LD-colored bins (ascending so highest LD plots on top)
    legend_handles: list[mpatches.Patch] = []
    for lo_r2, hi_r2, color, lbl in reversed(_LD_BINS):
        sub = reg[(reg["r2"] >= lo_r2) & (reg["r2"] < hi_r2) & (reg["rs"].astype(str) != str(lead_snp))]
        if not sub.empty:
            ax_top.scatter(sub["pos_mb"], sub["logp"], c=color, s=44, alpha=0.85, edgecolors="black", linewidths=0.3, zorder=3, rasterized=True)
        legend_handles.append(mpatches.Patch(color=color, label=lbl))
    legend_handles.append(mpatches.Patch(color="#a6a6a6", label="No LD"))

    # Highlight lead SNP
    lead_rows = reg[reg["rs"].astype(str) == str(lead_snp)]
    if not lead_rows.empty:
        lr = lead_rows.iloc[0]
        ax_top.scatter([lr["pos_mb"]], [lr["logp"]], c="#7b2cbf", marker="D", s=110, edgecolors="black", linewidths=0.8, zorder=5)
        ax_top.annotate(
            f"{lead_snp} (p={lr['p_n']:.2e})",
            xy=(float(lr["pos_mb"]), float(lr["logp"])),
            xytext=(8, 8),
            textcoords="offset points",
            fontsize=max(9, int(fs["fontsize4"])),
            fontweight="bold",
            color="#3c096c",
        )

    ymax = float(reg["logp"].max())
    if sig_log10p is not None and sig_log10p > 0:
        ax_top.axhline(y=sig_log10p, color="black", linestyle="-", linewidth=1.2, alpha=0.8)
        ymax = max(ymax, sig_log10p)
    if suggestive_log10p is not None and suggestive_log10p > 0:
        ax_top.axhline(y=suggestive_log10p, color="#777777", linestyle="--", linewidth=1.0, alpha=0.8)
        ymax = max(ymax, suggestive_log10p)

    ax_top.set_xlim((lo / 1e6, hi / 1e6))
    ax_top.set_ylim((0.0, ymax * 1.18 + 0.5))
    ax_top.set_ylabel(rf"$-\log_{{10}}({pcol})$", fontsize=max(11, int(fs["fontsize3"])), fontweight="bold")
    ax_top.set_title(
        f"Regional Association: Chr {lead_chr}:{lead_pos:,} ({lead_snp}, ±{window_kb} kb)",
        fontsize=max(12, int(fs["fontsize2"])),
        fontweight="bold",
    )
    ax_top.legend(
        handles=list(reversed(legend_handles)),
        title=r"LD ($r^2$)",
        loc="upper right",
        frameon=True,
        fontsize=9,
        title_fontsize=10,
    )
    ax_top.spines["top"].set_visible(False)
    ax_top.spines["right"].set_visible(False)

    if ax_gene is not None and has_genes:
        region_genes = region_genes.sort_values("start_n").head(25)
        tracks_end: list[float] = []
        for g_row in region_genes.itertuples(index=False):
            g_start = max(lo, float(g_row.start_n)) / 1e6
            g_stop = min(hi, float(g_row.stop_n)) / 1e6
            is_overlap = float(g_row.start_n) <= lead_pos <= float(g_row.stop_n)
            row_idx = 0
            while row_idx < len(tracks_end) and tracks_end[row_idx] > g_start:
                row_idx += 1
            if row_idx == len(tracks_end):
                tracks_end.append(g_stop)
            else:
                tracks_end[row_idx] = g_stop
            color = "#d43f3a" if is_overlap else "#2b6cb0"
            ax_gene.plot([g_start, g_stop], [row_idx, row_idx], color=color, linewidth=4.5, solid_capstyle="butt")
            raw_lbl = getattr(g_row, "name", None)
            if pd.isna(raw_lbl) or not str(raw_lbl).strip():
                raw_lbl = getattr(g_row, "ID", "")
            lbl_str = str(raw_lbl) if not pd.isna(raw_lbl) else ""
            if lbl_str:
                ax_gene.text(
                    (g_start + g_stop) / 2.0,
                    row_idx + 0.25,
                    lbl_str,
                    ha="center",
                    va="bottom",
                    fontsize=7.5,
                    color=color,
                    fontweight="bold" if is_overlap else "normal",
                )
        ax_gene.set_ylim((-0.6, max(1.0, len(tracks_end)) + 0.4))
        ax_gene.set_yticks([])
        ax_gene.set_ylabel("Genes", fontsize=max(10, int(fs["fontsize3"])), fontweight="bold")
        ax_gene.set_xlabel(f"Chromosome {lead_chr} position (Mb)", fontsize=max(11, int(fs["fontsize3"])), fontweight="bold")
        ax_gene.spines["top"].set_visible(False)
        ax_gene.spines["right"].set_visible(False)
        ax_gene.spines["left"].set_visible(False)
    else:
        ax_top.set_xlabel(f"Chromosome {lead_chr} position (Mb)", fontsize=max(11, int(fs["fontsize3"])), fontweight="bold")

    locus_dir = os.path.join(out_dir, "locus_plots")
    make_dir(locus_dir)
    out_path = os.path.join(locus_dir, f"{pcol}_locus_{_safe_filename_token(lead_snp)}_{prefix}.{plot_format}")
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    return out_path
