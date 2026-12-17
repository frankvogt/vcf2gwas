from __future__ import annotations

import gzip
import os
import re
from collections.abc import Iterable, Sequence
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from vcf2gwas.plotting import get_font_sizes
from vcf2gwas.subprocess_utils import _run_subprocess


class QC:
    """Genotype and phenotype quality control plotting helpers."""

    @staticmethod
    def pheno_QC(df: pd.DataFrame, X: Sequence[int], folder: str, plot_format: str = "png") -> None:
        fs = get_font_sizes()
        for x in X:
            x_name = df.columns[x - 1]
            plt.figure(figsize=(16, 12))
            sns.histplot(df[x_name])
            sns.despine(offset=10)
            plt.title(f"Distribution of {x_name}", fontsize=fs["fontsize"])
            plt.xticks(fontsize=fs["fontsize2"], fontweight="bold")
            plt.xlabel(str(x_name), fontsize=fs["fontsize"], fontweight="bold")
            plt.yticks(fontsize=fs["fontsize2"], fontweight="bold")
            plt.ylabel("Count", fontsize=fs["fontsize"], fontweight="bold")
            plt.savefig(os.path.join(folder, f"Distribution_{x_name}.{plot_format}"))
            plt.close()

    @staticmethod
    def plot_windowed_variant_density(
        pos: Any,
        window_size: int,
        outname: str,
        qc_dir: str,
        title: str | None = None,
        plot_format: str = "png",
    ) -> None:
        pos_arr = np.asarray(pos)
        if pos_arr.size == 0:
            return

        fs = get_font_sizes()
        max_pos = float(pos_arr.max())
        bins = np.arange(0, max_pos + window_size, window_size)
        if bins.size < 2:
            bins = np.array([0.0, max(max_pos, float(window_size))])

        x = (bins[1:] + bins[:-1]) / 2
        h, _ = np.histogram(pos_arr, bins=bins)
        y = h / window_size

        plt.subplots(figsize=(16, 10))
        sns.lineplot(x=x, y=y)
        sns.despine(offset=10)
        if title:
            plt.title(title, fontsize=fs["fontsize"])
        plt.xticks(fontsize=fs["fontsize2"], fontweight="bold")
        plt.yticks(fontsize=fs["fontsize2"], fontweight="bold")

        plt.xlabel("Chromosome position (bp)", fontsize=fs["fontsize"], fontweight="bold")
        plt.ylabel("Variant density (bp$^{-1}$)", fontsize=fs["fontsize"], fontweight="bold")
        plt.savefig(os.path.join(qc_dir, f"{outname}.{plot_format}"))
        plt.close()

    @staticmethod
    def plot_variant_hist(
        variants: Any,
        f: str,
        outname: str,
        qc_dir: str,
        bins: int = 30,
        plot_format: str = "png",
    ) -> None:
        if f == "DP":
            bins = 50
        if isinstance(variants, dict) or (hasattr(variants, "dtype") and getattr(variants.dtype, "names", None)):
            x = np.asarray(variants[f][:])
        elif hasattr(variants, "__getitem__") and not isinstance(variants, (np.ndarray, list, tuple, pd.Series)):
            x = np.asarray(variants[f][:])
        else:
            x = np.asarray(variants)
        x = x[np.isfinite(x)]
        if x.size == 0:
            return

        fs = get_font_sizes()
        plt.subplots(figsize=(16, 12))
        sns.histplot(data=x, bins=bins)
        sns.despine(offset=10)
        plt.xticks(fontsize=fs["fontsize2"], fontweight="bold")
        plt.yticks(fontsize=fs["fontsize2"], fontweight="bold")
        plt.xlabel(f, fontsize=fs["fontsize"], fontweight="bold")
        plt.ylabel("No. variants", fontsize=fs["fontsize"], fontweight="bold")
        plt.title(f"Variant {f} distribution", fontsize=fs["fontsize"])
        plt.savefig(os.path.join(qc_dir, f"{outname}.{plot_format}"))
        plt.close()

    @staticmethod
    def _detect_vcf_info_fields(
        vcf: str,
        candidates: Sequence[str] = ("DP", "MQ", "QD"),
    ) -> list[str]:
        """Return candidate INFO field names declared in the VCF header."""
        opener = gzip.open if str(vcf).endswith(".gz") else open
        found: set[str] = set()
        info_re = re.compile(r"^##INFO=<ID=([^,>]+)")
        with opener(vcf, "rt", errors="replace") as fh:
            for line in fh:
                if line.startswith("#CHROM"):
                    break
                if line.startswith("##INFO="):
                    match = info_re.match(line)
                    if match:
                        found.add(match.group(1))
                elif not line.startswith("#"):
                    break
        return [tag for tag in candidates if tag in found]

    @staticmethod
    def geno_QC(
        vcf: str,
        dir_name: str,
        qc_dir: str,
        chr: Iterable[str],
        Log: Any,
        plot_format: str = "png",
    ) -> None:
        available_tags = QC._detect_vcf_info_fields(vcf, candidates=("DP", "MQ", "QD"))
        fmt = "%POS" + "".join(f"\t%INFO/{tag}" for tag in available_tags) + "\n"

        for chrom_name in chr:
            Log.print_log(f"QC for Chromosome: {chrom_name}")
            chr_dir = os.path.join(qc_dir, chrom_name)
            os.makedirs(chr_dir, exist_ok=True)

            proc = _run_subprocess(
                ["bcftools", "query", "-r", str(chrom_name), "-f", fmt, vcf],
                "bcftools query",
                log=Log,
            )

            pos_list: list[int] = []
            tag_lists: dict[str, list[float]] = {tag: [] for tag in available_tags}
            for line in proc.stdout.splitlines():
                if not line:
                    continue
                parts = line.split("\t")
                try:
                    pos_list.append(int(parts[0]))
                except (ValueError, IndexError):
                    continue
                for idx, tag in enumerate(available_tags, start=1):
                    val_str = parts[idx] if idx < len(parts) else "."
                    if val_str not in ("", "."):
                        try:
                            tag_lists[tag].append(float(val_str))
                        except ValueError:
                            pass

            pos = np.asarray(pos_list, dtype=np.int64)
            QC.plot_windowed_variant_density(
                pos, 100000, f"VD_{chrom_name}", chr_dir, title="Raw variant density", plot_format=plot_format
            )

            for val in available_tags:
                arr = np.asarray(tag_lists[val], dtype=float)
                if arr.size > 0:
                    QC.plot_variant_hist(arr, val, f"{val}_{chrom_name}", chr_dir, plot_format=plot_format)
