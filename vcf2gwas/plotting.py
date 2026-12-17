from __future__ import annotations

import inspect
import os
import time
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from adjustText import adjust_text

from vcf2gwas.io_utils import make_dir
from vcf2gwas.logging_utils import runtime_format

sns.set_theme(style="white", palette="deep")

fontsize: float = 26
fontsize2: float = 26 - 26 * 0.1
fontsize3: float = 26 - 26 * 0.5
fontsize4: float = 26 - 26 * 0.7
fontsize5: float = 26 - 26 * 0.92
fontsize6: float = 26 - 26 * 0.94


def get_font_sizes() -> dict[str, float]:
    """Return current plot font/line size parameters."""
    return {
        "fontsize": fontsize,
        "fontsize2": fontsize2,
        "fontsize3": fontsize3,
        "fontsize4": fontsize4,
        "fontsize5": fontsize5,
        "fontsize6": fontsize6,
    }


def configure_plot_style(fs: int = 26) -> None:
    """Configure matplotlib rcParams and module-level font sizes."""
    global fontsize, fontsize2, fontsize3, fontsize4, fontsize5, fontsize6
    fontsize = fs
    fontsize2 = fontsize - fontsize * 0.1
    fontsize3 = fontsize - fontsize * 0.5
    fontsize4 = fontsize - fontsize * 0.7
    fontsize5 = fontsize - fontsize * 0.92
    fontsize6 = fontsize - fontsize * 0.94

    plt.rc("lines", linewidth=fontsize5, markersize=fontsize4)
    plt.rc("font", size=fontsize3)
    plt.rc("axes", labelweight="bold", titleweight="bold")
    plt.rc("axes", linewidth=fontsize5)
    plt.rc("xtick.major", width=fontsize5, size=fontsize4)
    plt.rc("ytick.major", width=fontsize5, size=fontsize4)


configure_plot_style(26)


def benjamini_hochberg(pvalues: Any) -> np.ndarray:
    """Compute Benjamini-Hochberg FDR-adjusted p-values for a 1D array of p-values."""
    p = np.asarray(pvalues, dtype=float)
    if p.size == 0:
        return p.copy()

    valid_mask = ~np.isnan(p)
    result = np.full_like(p, np.nan, dtype=float)
    valid_p = p[valid_mask]
    if valid_p.size == 0:
        return result

    try:
        from scipy.stats import false_discovery_control

        result[valid_mask] = false_discovery_control(np.clip(valid_p, 0.0, 1.0), method="bh")
        return result
    except ImportError:
        pass

    n = valid_p.size
    order = np.argsort(valid_p, kind="mergesort")
    ranked = valid_p[order]
    ranks = np.arange(1, n + 1, dtype=float)
    adjusted = ranked * (n / ranks)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.clip(adjusted, 0.0, 1.0)
    out = np.empty(n, dtype=float)
    out[order] = adjusted
    result[valid_mask] = out
    return result


def compute_lambda_gc(pvalues: Any) -> float | None:
    """Compute genomic inflation factor (lambda_GC) from 1-df chi-square medians."""
    p = np.asarray(pvalues, dtype=float)
    valid = p[np.isfinite(p) & (p > 0.0) & (p <= 1.0)]
    if valid.size == 0:
        return None
    from scipy.stats import chi2

    clipped = np.clip(valid, np.finfo(float).tiny, 1.0)
    chi2_vals = chi2.isf(clipped, df=1)
    median_expected = float(chi2.ppf(0.5, df=1))
    if median_expected <= 0.0:
        return None
    return float(np.median(chi2_vals) / median_expected)


def _adjust_plot_texts(texts: list[Any], x_vals: Any, y_vals: Any, **kwargs: Any) -> None:
    """Call adjust_text safely across adjustText 0.7 and >=0.8 APIs."""
    if not texts:
        return
    try:
        sig = inspect.signature(adjust_text)
        params = sig.parameters
        filtered_kwargs: dict[str, Any] = {}
        for key, value in kwargs.items():
            if key in params:
                filtered_kwargs[key] = value
            elif key == "expand_text" and "expand" in params:
                filtered_kwargs["expand"] = value
            elif key == "lim" and "iter_lim" in params and "time_lim" not in params:
                filtered_kwargs["iter_lim"] = value
        if "time_lim" in params and "time_lim" not in filtered_kwargs:
            filtered_kwargs["time_lim"] = 5
        if "x" in params and "y" in params:
            adjust_text(texts, x=x_vals, y=y_vals, **filtered_kwargs)
        else:
            adjust_text(texts, x_vals, y_vals, **filtered_kwargs)
    except Exception:
        pass


def ppoints(n: Any) -> list[float]:
    """Generate probability points matching R's stats::ppoints."""
    try:
        count = len(n)
    except TypeError:
        count = int(n)
    if count <= 0:
        return []
    a = 3.0 / 8.0 if count <= 10 else 0.5
    pts = (np.arange(1, count + 1, dtype=float) - a) / (count + 1.0 - 2.0 * a)
    return pts.tolist()


def format_data(
    prefix: str,
    case: str,
    pcol: str,
    path: str,
    sep: str = "\t",
    chromosome: str = "chr",
) -> tuple[pd.DataFrame, Any]:
    """Format GEMMA association output DataFrame for Manhattan plotting."""
    data = pd.read_table(os.path.join(path, f"{prefix}.{case}.txt"), sep=sep)
    data[pcol] = pd.to_numeric(data[pcol], errors="coerce")
    data = data.replace([np.inf, -np.inf], np.nan)
    data = data[data[pcol].notna() & (data[pcol] > 0)].copy()
    clipped = np.clip(data[pcol].to_numpy(dtype=float), np.finfo(float).tiny, None)
    data["-log10(p_value)"] = -np.log10(clipped)
    data = data[data["-log10(p_value)"].notna()].copy()
    data[chromosome] = data[chromosome].astype("category")
    data["ind"] = range(len(data))
    data_grouped = data.groupby(chromosome, observed=True)
    return data, data_grouped


def manh_plot(
    df: tuple[pd.DataFrame, Any],
    dir_temp: str | None,
    Log: Any,
    prefix: str,
    pcol: str,
    path: str,
    sigval: float | None,
    x: int,
    nolabel: bool,
    colors: list[str] | None = None,
    refSNP: str | bool = False,
    correction: str = "bonferroni",
    suggestive: float | None = None,
    plot_format: str = "png",
) -> int:
    """Create Manhattan plot from formatted GEMMA results and return significant SNP count."""
    if colors is None:
        colors = ["#4C72B0", "#C44E52"]
    Log.print_log(f"Creating Manhattan plot of {pcol}..")

    data = df[0]
    data_grouped = df[1]
    n = 0
    sig_level: float = 0.0
    if data.empty:
        Log.print_log("GEMMA couldn't calculate any meaningful values!")
    else:
        timer = time.perf_counter()
        fig = plt.figure(figsize=(16, 12))
        ax = fig.add_subplot(111)

        x_labels = []
        x_labels_pos = []
        texts = []

        for num, (name, group) in enumerate(data_grouped):
            if group.empty:
                continue
            ind_vals = group["ind"].to_numpy()
            logp_vals = group["-log10(p_value)"].to_numpy()
            ax.scatter(
                ind_vals,
                logp_vals,
                color=colors[num % len(colors)],
                s=fontsize3,
                rasterized=True,
            )
            x_labels.append(name)
            x_labels_pos.append(ind_vals[-1] - (ind_vals[-1] - ind_vals[0]) / 2.0)

        ax.set_xticks(x_labels_pos)
        ax.set_xticklabels(x_labels)
        ax.set_xlim((0, len(data)))
        max_logp = float(data["-log10(p_value)"].max())
        sugg_y: float | None = None
        if suggestive is not None and suggestive > 0:
            sugg_y = float(-np.log10(suggestive)) if suggestive < 1.0 else float(suggestive)
            max_logp = max(max_logp, sugg_y)
        ax.set_ylim((0.0, max_logp + 1.0))
        ax.set_xlabel("Chromosome", fontsize=fontsize, fontweight="bold")
        ax.set_title("Manhattan plot", fontsize=fontsize)
        ax.set_ylabel(f"-log10({pcol})", fontsize=fontsize, fontweight="bold")
        plt.xticks(fontsize=fontsize2, rotation=45, fontweight="bold")
        plt.yticks(fontsize=fontsize2, fontweight="bold")
        np.random.seed(0)

        if sigval is not None:
            sig_level = float(sigval)
            thresh = float(sigval)
        elif correction == "fdr" and pcol not in ("gamma", "eff"):
            raw_pvals = data[pcol].to_numpy(dtype=float)
            qvals = benjamini_hochberg(raw_pvals)
            data["FDR_corrected"] = qvals
            reject = qvals <= 0.05
            if np.any(reject):
                sig_level = float(np.max(raw_pvals[reject]))
                thresh = float(-np.log10(max(sig_level, np.finfo(float).tiny)))
                Log.print_log(
                    f"FDR (Benjamini-Hochberg) correction applied, threshold set at -log10(p) = {thresh:.2f} "
                    f"(p = {np.format_float_scientific(sig_level, precision=2)})"
                )
            else:
                sig_level = 0.0
                thresh = 0.0
                Log.print_log("FDR (Benjamini-Hochberg) correction applied: no SNPs passed FDR <= 0.05")
        elif x != 0:
            sig_level = 0.05 / x
            thresh = float(-np.log10(sig_level))
            if pcol not in ("gamma", "eff"):
                Log.print_log(
                    f"Bonferroni correction applied, threshold set at -log10(p) = {thresh:.2f} "
                    f"(p = {np.format_float_scientific(sig_level, precision=2)})"
                )
        else:
            thresh = 0.0

        if sugg_y is not None and sugg_y > 0:
            plt.axhline(y=sugg_y, color="#777777", linestyle="--", linewidth=fontsize6)

        if refSNP and thresh > 0:
            sig_rows = data[data["-log10(p_value)"] >= thresh]
            n = int(len(sig_rows))
            label_rows = sig_rows
            max_labels = 50
            if not nolabel and n > 0:
                if n > max_labels:
                    label_rows = sig_rows.nlargest(max_labels, "-log10(p_value)")
                    Log.print_log(f"Labeling top {max_labels} of {n} significant SNPs on Manhattan plot")
                for ind_val, y_val, label_val in zip(
                    label_rows["ind"], label_rows["-log10(p_value)"], label_rows[str(refSNP)]
                ):
                    texts.append(
                        plt.text(
                            ind_val,
                            y_val + np.random.random() / 100,
                            str(label_val),
                            fontsize="medium",
                            fontweight="bold",
                        )
                    )
            plt.axhline(y=thresh, color="black", linestyle="-", linewidth=fontsize6)
            Log.print_log(
                f"Number of significant SNPs: {n} \n"
                f"Level of significance: {np.format_float_scientific(sig_level, precision=2)} \n"
                f"Number of total SNPs: {x}"
            )
            if not nolabel and texts:
                _adjust_plot_texts(
                    texts,
                    label_rows["ind"].values,
                    label_rows["-log10(p_value)"].values,
                    autoalign="y",
                    ha="left",
                    only_move={"text": "y"},
                    expand_text=(1.02, 1.02),
                    expand_align=(1.02, 1.02),
                    force_text=(0, 0.7),
                    lim=100,
                    arrowprops=dict(arrowstyle="-", color="k", lw=0.5, alpha=0.6),
                )

        file_path = os.path.join(path, "manhattan")
        make_dir(file_path)
        out_name = f"{pcol}_manh_{prefix}.{plot_format}"
        plt.savefig(os.path.join(file_path, out_name))
        plt.close()
        timer_end = time.perf_counter()
        timer_total = round(timer_end - timer, 2)
        Log.print_log(
            f'Manhattan plot saved as "{out_name}" in {file_path} (Duration: {runtime_format(timer_total)})'
        )

    if dir_temp is not None:
        with open(os.path.join(dir_temp, "vcf2gwas_snpcount_sig.txt"), "a") as file:
            file.write(f"{n}\n")
        with open(os.path.join(dir_temp, "vcf2gwas_sig_level.txt"), "a") as file:
            file.write(f"{np.format_float_scientific(sig_level, precision=2)}\n")
    with open(os.path.join(path, f"Summary_{prefix}.txt"), "a") as file:
        file.write(f"Significant SNPs: {n}\n")
        file.write(f"Significance level: {np.format_float_scientific(sig_level, precision=2)}\n")

    return n


def qq_plot(
    df: pd.DataFrame,
    pcol: str,
    prefix: str,
    path: str,
    Log: Any,
    plot_format: str = "png",
    dir_temp: str | None = None,
) -> float | None:
    """Create QQ-plot from association DataFrame, annotate lambda_GC, and return lambda_GC."""
    Log.print_log("Creating QQ-plot..")
    df = df.copy()
    df[pcol] = pd.to_numeric(df[pcol], errors="coerce")
    df = df.replace([np.inf, -np.inf], np.nan)
    df = df[df[pcol].notna() & (df[pcol] > 0)].copy()
    clipped = np.clip(df[pcol].to_numpy(dtype=float), np.finfo(float).tiny, None)
    df["-log10(p_value)"] = -np.log10(clipped)
    df = df[df["-log10(p_value)"].notna()]
    if df.empty:
        Log.print_log("GEMMA couldn't calculate any meaningful values!")
        return None

    lam = compute_lambda_gc(df[pcol])

    timer = time.perf_counter()
    a = np.sort(df["-log10(p_value)"].to_numpy(dtype=float))[::-1]
    a_max = float(a[0]) + 0.5

    b_pts = np.asarray(ppoints(len(a)), dtype=float)
    b = np.sort(np.where(b_pts > 0, -np.log10(b_pts), 0.0))[::-1]
    b_max = float(np.nanmax(b)) + 0.5
    q = float(np.maximum(a_max, b_max))

    fig, ax = plt.subplots(figsize=(16, 12))
    ax.plot(b, a, ls="", marker="o", alpha=0.5, markeredgecolor="black", markeredgewidth=1, rasterized=True)
    ax.set(xlim=(0, b_max), ylim=(0, a_max))
    diag = np.linspace(0, q)
    ax.plot(diag, diag, color="k", ls="--")
    ax.set_title("QQ-Plot", fontsize=fontsize)
    ax.set_xlabel("Expected  " r"$-log_{10}(p)$", fontsize=fontsize, fontweight="bold")
    ax.set_ylabel("Observed  " r"$-log_{10}(p)$", fontsize=fontsize, fontweight="bold")
    plt.xticks(fontsize=fontsize2, fontweight="bold")
    plt.yticks(fontsize=fontsize2, fontweight="bold")
    if lam is not None:
        ax.text(
            0.03,
            0.95,
            rf"$\lambda_{{GC}} = {lam:.3f}$",
            transform=ax.transAxes,
            fontsize=fontsize2,
            fontweight="bold",
            verticalalignment="top",
            bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#cccccc", alpha=0.85),
        )
        Log.print_log(f"Genomic inflation factor (lambda_GC): {lam:.4f}")
        if os.path.isdir(path):
            with open(os.path.join(path, f"Summary_{prefix}.txt"), "a") as file:
                file.write(f"Genomic inflation factor (lambda_GC): {lam:.4f}\n")

    file_path = os.path.join(path, "QQ")
    make_dir(file_path)
    out_name = f"{pcol}_qq_{prefix}.{plot_format}"
    plt.savefig(os.path.join(file_path, out_name))
    plt.close(fig)
    timer_end = time.perf_counter()
    timer_total = round(timer_end - timer, 2)
    Log.print_log(f'QQ-plot saved as "{out_name}" in {file_path} (Duration: {runtime_format(timer_total)})')
    return lam


def bslmm_diagnostics(
    df: pd.DataFrame,
    a: Any,
    prefix: str,
    path: str,
    Log: Any,
    plot_format: str = "png",
) -> None:
    """Save trace and distribution diagnostic plots for BSLMM hyperparameters."""
    Log.print_log("Plotting traces and distributions of hyperparameters..")
    make_dir(os.path.join(path, "diagnostics"))
    for i in a:
        fig = plt.figure(figsize=(16, 12))
        grid = plt.GridSpec(2, 2, wspace=0.4, hspace=0.3)
        line = fig.add_subplot(grid[0, :2])
        plt.xlabel("Index", fontsize=fontsize, fontweight="bold")
        plt.ylabel(i, fontsize=fontsize, fontweight="bold")
        plt.xticks(fontsize=fontsize3, fontweight="bold")
        plt.yticks(fontsize=fontsize3, fontweight="bold")
        hist = fig.add_subplot(grid[1, 0])
        plt.xlabel(i, fontsize=fontsize, fontweight="bold")
        plt.ylabel("Frequency", fontsize=fontsize, fontweight="bold")
        plt.xticks(fontsize=fontsize3, fontweight="bold")
        plt.yticks(fontsize=fontsize3, fontweight="bold")
        dens = fig.add_subplot(grid[1, 1])
        plt.xlabel(i, fontsize=fontsize, fontweight="bold")
        plt.ylabel("Density", fontsize=fontsize, fontweight="bold")
        plt.xticks(fontsize=fontsize3, fontweight="bold")
        plt.yticks(fontsize=fontsize3, fontweight="bold")
        fig.suptitle(f"Diagnostic plots of {i}", fontsize=fontsize)
        sns.lineplot(data=df[i], ax=line)
        sns.histplot(df[i], ax=hist, kde=False)
        try:
            sns.kdeplot(df[i], ax=dens, warn_singular=False)
        except Exception:
            pass
        plt.savefig(os.path.join(path, "diagnostics", f"{prefix}_{i}_hyperparameter.{plot_format}"))
        plt.close()
        Log.print_log(f'Plot of {i} saved in {os.path.join(path, "diagnostics")}')
