from __future__ import annotations

import os
import shutil
import subprocess
from collections.abc import Sequence
from typing import Any

import numpy as np
import pandas as pd

from vcf2gwas.export import export_gwas_ssf
from vcf2gwas.gemma import Gemma
from vcf2gwas.io_utils import make_dir
from vcf2gwas.locus import compute_lead_ld_r2, plot_locus_region, select_lead_snps
from vcf2gwas.plotting import (
    benjamini_hochberg,
    bslmm_diagnostics,
    compute_lambda_gc,
    format_data as _format_data,
    manh_plot as _manh_plot,
    ppoints as _ppoints,
    qq_plot as _qq_plot,
)


class Post_analysis:
    """Post-processing helpers for GEMMA association and BSLMM outputs."""

    @staticmethod
    def check_return_codes(pc_prefix: str, dir_temp: str) -> None:
        with open(os.path.join(dir_temp, f"vcf2gwas_process_report_{pc_prefix}.txt")) as code_file:
            code_file_str = code_file.read()
        if "0" not in code_file_str:
            raise ChildProcessError()

    @staticmethod
    def get_gemma_success(
        l1: list[Any],
        l2: list[Any],
        l3: list[Any],
        l4: list[Any],
        lr: list[Any],
        dir_temp: str,
    ) -> None:
        fail_file = os.path.join(dir_temp, "vcf2gwas_gemma_fail.txt")
        if not os.path.isfile(fail_file):
            return
        with open(fail_file) as file:
            rm_list = [line.rstrip() for line in file]

        indexes = [i for i, item in enumerate(l1) if item in rm_list]
        for index in sorted(indexes, reverse=True):
            r = l1.pop(index)
            lr.append(r)
            del l2[index]
            del l3[index]
            del l4[index]

    @staticmethod
    def load_df(prefix: str, case: str, path: str) -> pd.DataFrame:
        """Read GEMMA tab-delimited output file."""
        return pd.read_csv(os.path.join(path, f"{prefix}.{case}.txt"), sep="\t")

    @staticmethod
    def format_data(
        prefix: str,
        case: str,
        pcol: str,
        path: str,
        sep: str = "\t",
        chromosome: str = "chr",
    ) -> tuple[pd.DataFrame, Any]:
        return _format_data(prefix, case, pcol, path, sep=sep, chromosome=chromosome)

    @staticmethod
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
        return _manh_plot(
            df,
            dir_temp,
            Log,
            prefix,
            pcol,
            path,
            sigval,
            x,
            nolabel,
            colors=colors,
            refSNP=refSNP,
            correction=correction,
            suggestive=suggestive,
            plot_format=plot_format,
        )

    @staticmethod
    def ppoints(n: int | Any) -> list[float]:
        return _ppoints(n)

    @staticmethod
    def qq_plot(
        df: pd.DataFrame,
        pcol: str,
        prefix: str,
        path: str,
        Log: Any,
        plot_format: str = "png",
        dir_temp: str | None = None,
    ) -> float | None:
        return _qq_plot(df, pcol, prefix, path, Log, plot_format=plot_format, dir_temp=dir_temp)

    @staticmethod
    def make_top_list(
        df: pd.DataFrame,
        top_list1: list[list[str]],
        top_list2: list[list[str]],
        top_list3: list[list[str]],
        n: int,
        x: int,
        pcol: str,
        pheno: str,
        path: str,
        prefix: str,
        dir_temp: str | None,
    ) -> str | None:
        """Collect top n / significant SNPs and write per-phenotype sig_SNPs CSV."""
        n1 = x if x > n else n
        written_summary: str | None = None
        for a, target_list in zip([n, x, n1], [top_list1, top_list2, top_list3]):
            l_sig: list[list[str]] = []
            new_df = df.head(a).dropna(axis=0, how="any")
            col: list[str] = []
            for col_name in ["chr", "rs", "ps", pcol]:
                col = new_df[col_name].astype(str).tolist()
                target_list.append(col)
                if a == x:
                    l_sig.append(col)
            if a == x:
                if "p_adj" in new_df.columns:
                    l_sig.append(new_df["p_adj"].astype(str).tolist())
                    sig_cols = ["chr", "SNP_ID", "SNP_pos", "p_value", "p_adj", "phenotype"]
                else:
                    sig_cols = ["chr", "SNP_ID", "SNP_pos", "p_value", "phenotype"]
                l_sig.append([str(pheno)] * len(col))
                sig_df = pd.DataFrame(l_sig).T
                sig_df.columns = pd.Index(sig_cols)
                filename = os.path.join(path, f"sig_SNPs_{prefix}.csv")
                sig_df.to_csv(filename, index=False)
                written_summary = filename
                if dir_temp is not None:
                    with open(os.path.join(dir_temp, "vcf2gwas_summary_paths.txt"), "a") as file:
                        file.write(f"{filename}\n")
        return written_summary

    @staticmethod
    def print_top_list(
        l1: list[list[str]],
        l2: list[list[str]],
        l3: list[list[str]],
        cols: Sequence[str],
        path: str,
        pc_prefix: str,
        snp_prefix: str,
    ) -> None:
        """Save summarized MultiIndex top/significant SNP CSV files."""
        for l, s in zip([l1, l2, l3], ["top_SNPs", "sig_SNPs", "merge_SNPs"]):
            df = pd.DataFrame(l).T
            iterables = [list(cols), ["chr", "SNP_ID", "SNP_pos", "p_value"]]
            df.columns = pd.MultiIndex.from_product(iterables)
            df.to_csv(os.path.join(path, f"{s}{pc_prefix}_{snp_prefix}.csv"), sep=",")

    @staticmethod
    def run_clumping(
        bfile_prefix: str,
        assoc_path: str,
        pcol: str,
        out_dir: str,
        prefix: str,
        memory: int,
        threads: int,
        chrom: int,
        clump_p1: float,
        clump_r2: float,
        clump_kb: int,
        Log: Any,
    ) -> str | None:
        """Run plink --clump LD clumping on association output and save CSV summary."""
        if not os.path.isfile(assoc_path):
            return None
        assoc_df = pd.read_csv(assoc_path, sep="\t")
        if "rs" not in assoc_df.columns or pcol not in assoc_df.columns:
            return None

        clump_dir = os.path.join(out_dir, "clumping")
        make_dir(clump_dir)
        tmp_tsv = os.path.join(clump_dir, f"{prefix}_{pcol}_clump_input.tsv")
        out_prefix = os.path.join(clump_dir, f"{prefix}_{pcol}")

        valid_df = assoc_df[["rs", pcol]].dropna().copy()
        valid_df.columns = pd.Index(["SNP", "P"])
        valid_df.to_csv(tmp_tsv, sep="\t", index=False)

        cmd = [
            "plink",
            "--bfile",
            bfile_prefix,
            "--clump",
            tmp_tsv,
            "--clump-snp-field",
            "SNP",
            "--clump-field",
            "P",
            "--clump-p1",
            str(clump_p1),
            "--clump-r2",
            str(clump_r2),
            "--clump-kb",
            str(clump_kb),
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
            proc.check_returncode()
        except Exception as err:
            Log.print_log(f"Warning: LD clumping skipped/failed ({err})")
            return None
        finally:
            if os.path.exists(tmp_tsv):
                try:
                    os.remove(tmp_tsv)
                except OSError:
                    pass

        clumped_raw = f"{out_prefix}.clumped"
        if not os.path.isfile(clumped_raw):
            Log.print_log(f"No SNPs passed LD clumping threshold p1={clump_p1}")
            return None

        clumped_df = pd.read_csv(clumped_raw, sep=r"\s+")
        csv_out = f"{out_prefix}_clumped.csv"
        clumped_df.to_csv(csv_out, index=False)
        Log.print_log(f'LD clumping identified {len(clumped_df)} lead SNP(s), saved to "{csv_out}"')
        return csv_out

    @staticmethod
    def should_auto_clump(sig_df: pd.DataFrame, auto_min: int = 20, clump_kb: int = 250) -> bool:
        """Return True when significant SNPs are numerous enough and clustered within `clump_kb`."""
        if auto_min <= 0 or sig_df.empty or len(sig_df) < auto_min:
            return False
        if not {"chr", "ps"}.issubset(sig_df.columns):
            return False
        win_bp = max(1, int(clump_kb)) * 1000
        for _chrom, grp in sig_df.groupby(sig_df["chr"].astype(str), sort=False):
            pos = np.sort(pd.to_numeric(grp["ps"], errors="coerce").dropna().to_numpy(dtype=np.int64))
            if pos.size < 2:
                continue
            if bool(np.any(np.diff(pos) <= win_bp)):
                return True
        return False

    @staticmethod
    def run_postprocessing(
        top_ten: list[list[str]],
        top_sig: list[list[str]],
        top_all: list[list[str]],
        Log: Any,
        model: str | None,
        n: str | None,
        prefix2: str,
        path: str,
        n_top: int,
        i: str,
        sigval: float | None,
        nolabel: bool,
        noplot: bool,
        dir_temp: str | None,
        correction: str = "bonferroni",
        suggestive: float | None = None,
        plot_format: str = "png",
        clump: bool = False,
        no_clump: bool = False,
        clump_auto_min: int = 20,
        clump_p1: float = 1e-4,
        clump_r2: float = 0.5,
        clump_kb: int = 250,
        bfile_prefix: str | None = None,
        memory: int = 2000,
        threads: int = 1,
        chrom: int = 1,
        locus_plot: bool = False,
        locus_window: int = 250,
        locus_max: int = 5,
        genes_df: pd.DataFrame | None = None,
        export_ssf: bool = False,
        engine_name: str = "gemma",
        n_samples: int | None = None,
    ) -> dict[str, Any]:
        """Run post-processing and plotting for a completed GWAS analysis."""
        Log.print_log(f"Starting post-processing of {i}..")
        meta: dict[str, Any] = {
            "lambda_gc": None,
            "clump_file": None,
            "plot_files": [],
            "locus_plots": [],
            "ssf_files": [],
            "heritability": None,
            "auto_clumped": False,
            "pheno_metric": {},
        }
        pve_info: dict[str, float | None] | None = None

        if model in ("-lm", "-lmm") and n is not None:
            if model == "-lmm" and engine_name == "gemma":
                pve_val, pve_se = Gemma.read_gemma_pve(path, prefix2)
                if pve_val is not None:
                    pve_info = {"pve": pve_val, "se": pve_se}
                    meta["heritability"] = pve_info
                    se_str = f" ± {pve_se:.4f}" if pve_se is not None else ""
                    Log.print_log(f"Estimated SNP heritability (PVE / h²): {pve_val:.4f}{se_str}")
                    with open(os.path.join(path, f"Summary_{prefix2}.txt"), "a") as file:
                        file.write(f"Estimated SNP heritability (PVE / h2): {pve_val:.4f}{se_str}\n")

            pcols = Lin_models.set_pcol(n)
            Log.print_log("Summarizing p-values..")
            sig_count = 0
            df2 = pd.DataFrame()
            p_col = pcols[-1]
            plot_dict: dict[str, list[str]] = {"manhattan": [], "qq": [], "locus": [], "diagnostics": []}
            clump_loci_count = 0
            sig_p_thresh: float | None = None
            lam: float | None = None

            for p in pcols:
                df = Lin_models.load_df(prefix2, "assoc", path)
                x = len(df.index)

                if dir_temp is not None:
                    with open(os.path.join(dir_temp, "vcf2gwas_snpcount_total.txt"), "a") as file:
                        file.write(f"{x}\n")
                with open(os.path.join(path, f"Summary_{prefix2}.txt"), "a") as file:
                    file.write(f"Total SNPs analyzed by GEMMA: {x}\n")

                df2 = Lin_models.get_p_values(df, p, prefix2, path, correction=correction)
                Log.print_log(f'Variants with the best {p} score saved in {os.path.join(path, "best_p-values")}')

                # Resolve numeric p-value significance threshold
                if sigval is not None:
                    sig_p_thresh = float(10.0 ** (-sigval)) if sigval > 0 else None
                elif correction == "fdr" and "p_adj" in df2.columns:
                    rej = df2["p_adj"] <= 0.05
                    sig_p_thresh = float(pd.to_numeric(df2.loc[rej, p], errors="coerce").max()) if bool(rej.any()) else None
                elif x > 0:
                    sig_p_thresh = 0.05 / x
                else:
                    sig_p_thresh = None

                p_numeric = pd.to_numeric(df2[p], errors="coerce") if p in df2.columns else pd.Series(dtype=float)
                sig_rows = df2[p_numeric <= sig_p_thresh] if (sig_p_thresh is not None and not df2.empty) else pd.DataFrame()

                sig_count = 0
                lam = None
                if not noplot:
                    df3 = Lin_models.format_data(prefix2, "assoc", p, path)
                    sig_count = Lin_models.manh_plot(
                        df3,
                        dir_temp,
                        Log,
                        prefix2,
                        p,
                        path,
                        sigval,
                        x,
                        nolabel,
                        refSNP="rs",
                        correction=correction,
                        suggestive=suggestive,
                        plot_format=plot_format,
                    )
                    lam = Lin_models.qq_plot(df, p, prefix2, path, Log, plot_format=plot_format, dir_temp=dir_temp)
                    manh_file = os.path.join(path, "manhattan", f"{p}_manh_{prefix2}.{plot_format}")
                    qq_file = os.path.join(path, "QQ", f"{p}_qq_{prefix2}.{plot_format}")
                    if os.path.isfile(manh_file):
                        meta["plot_files"].append(manh_file)
                        plot_dict["manhattan"].append(manh_file)
                    if os.path.isfile(qq_file):
                        meta["plot_files"].append(qq_file)
                        plot_dict["qq"].append(qq_file)
                else:
                    lam = compute_lambda_gc(pd.to_numeric(df[p], errors="coerce"))
                    if lam is not None:
                        Log.print_log(f"Genomic inflation factor (lambda_GC): {lam:.4f}")
                        with open(os.path.join(path, f"Summary_{prefix2}.txt"), "a") as file:
                            file.write(f"Genomic inflation factor (lambda_GC): {lam:.4f}\n")

                if lam is not None:
                    meta["lambda_gc"] = lam
                    if dir_temp is not None and p == pcols[-1]:
                        with open(os.path.join(dir_temp, "vcf2gwas_lambda_gc.txt"), "a") as file:
                            file.write(f"{i}\t{lam:.6f}\n")

                auto_trigger = (
                    (not clump)
                    and (not no_clump)
                    and (bfile_prefix is not None)
                    and (shutil.which("plink") is not None)
                    and Post_analysis.should_auto_clump(sig_rows, auto_min=clump_auto_min, clump_kb=clump_kb)
                )
                run_clump_now = (clump and not no_clump) or auto_trigger
                clump_csv: str | None = None
                assoc_file = os.path.join(path, f"{prefix2}.assoc.txt")
                if run_clump_now and bfile_prefix is not None:
                    if auto_trigger:
                        meta["auto_clumped"] = True
                        Log.print_log(
                            f"Auto-enabling LD clumping for {i} ({len(sig_rows)} clustered significant SNPs >= {clump_auto_min}; pass --no-clump to disable)"
                        )
                    clump_csv = Post_analysis.run_clumping(
                        bfile_prefix,
                        assoc_file,
                        p,
                        path,
                        prefix2,
                        memory,
                        threads,
                        chrom,
                        clump_p1,
                        clump_r2,
                        clump_kb,
                        Log,
                    )
                    if clump_csv is not None:
                        meta["clump_file"] = clump_csv
                        try:
                            clump_loci_count = len(pd.read_csv(clump_csv))
                        except Exception:
                            clump_loci_count = 0
                        if dir_temp is not None:
                            with open(os.path.join(dir_temp, "vcf2gwas_clump_paths.txt"), "a") as file:
                                file.write(f"{clump_csv}\n")

                if locus_plot and p == pcols[-1]:
                    leads = select_lead_snps(
                        df2,
                        p,
                        clump_csv=clump_csv,
                        sig_p_thresh=sig_p_thresh,
                        window_kb=locus_window,
                        max_loci=locus_max,
                    )
                    sig_y = float(-np.log10(max(sig_p_thresh, np.finfo(float).tiny))) if sig_p_thresh else None
                    sugg_y = (
                        float(-np.log10(suggestive)) if (suggestive is not None and 0 < suggestive < 1.0)
                        else (float(suggestive) if (suggestive is not None and suggestive >= 1.0) else None)
                    )
                    ld_work = os.path.join(path, "locus_plots", "_ld_tmp")
                    for lead in leads:
                        ld_map = (
                            compute_lead_ld_r2(bfile_prefix, lead["rs"], locus_window, ld_work, memory, threads, chrom)
                            if bfile_prefix is not None
                            else {lead["rs"]: 1.0}
                        )
                        lpath = plot_locus_region(
                            df2,
                            p,
                            lead["rs"],
                            lead["chr"],
                            lead["ps"],
                            path,
                            prefix2,
                            ld_r2=ld_map,
                            genes_df=genes_df,
                            window_kb=locus_window,
                            sig_log10p=sig_y,
                            suggestive_log10p=sugg_y,
                            plot_format=plot_format,
                        )
                        if lpath is not None and os.path.isfile(lpath):
                            meta["locus_plots"].append(lpath)
                            meta["plot_files"].append(lpath)
                            plot_dict["locus"].append(lpath)
                    if os.path.isdir(ld_work):
                        shutil.rmtree(ld_work, ignore_errors=True)
                    if meta["locus_plots"]:
                        Log.print_log(f"Generated {len(meta['locus_plots'])} regional locus plot(s) in {os.path.join(path, 'locus_plots')}")

                if export_ssf and p == pcols[-1] and os.path.isfile(assoc_file):
                    ind_n = n_samples if n_samples is not None else (Gemma.read_gemma_ind(path, prefix2) or None)
                    ssf_tsv, _ssf_meta = export_gwas_ssf(
                        assoc_file,
                        p,
                        path,
                        prefix2,
                        trait_name=i,
                        engine=engine_name,
                        n_samples=ind_n,
                    )
                    meta["ssf_files"].append(ssf_tsv)
                    Log.print_log(f'GWAS-SSF summary statistics saved to "{ssf_tsv}"')

                p_col = p

            top_snp_info: dict[str, Any] | None = None
            if not df2.empty and p_col in df2.columns:
                valid_top = df2[pd.to_numeric(df2[p_col], errors="coerce").notna()]
                if not valid_top.empty:
                    tr = valid_top.iloc[0]
                    top_snp_info = {
                        "rs": str(tr["rs"]) if "rs" in valid_top.columns else "",
                        "chr": str(tr["chr"]) if "chr" in valid_top.columns else "",
                        "ps": int(tr["ps"]) if "ps" in valid_top.columns and pd.notna(tr["ps"]) else None,
                        "p_value": float(tr[p_col]),
                        "p_adj": float(tr["p_adj"]) if "p_adj" in valid_top.columns and pd.notna(tr["p_adj"]) else None,
                        "beta": float(tr["beta"]) if "beta" in valid_top.columns and pd.notna(tr["beta"]) else None,
                        "se": float(tr["se"]) if "se" in valid_top.columns and pd.notna(tr["se"]) else None,
                        "af": float(tr["af"]) if "af" in valid_top.columns and pd.notna(tr["af"]) else None,
                    }
            meta["pheno_metric"] = {
                "n_samples": n_samples if n_samples is not None else (Gemma.read_gemma_ind(path, prefix2) or None),
                "snp_total": int(len(df2.index)),
                "snp_sig": int(sig_count),
                "sig_level": f"{sig_p_thresh:.2e}" if sig_p_thresh is not None else "-",
                "lambda_gc": lam,
                "heritability": pve_info,
                "top_snp": top_snp_info,
                "clump_loci_count": clump_loci_count,
                "auto_clumped": bool(meta["auto_clumped"]),
                "plots": plot_dict,
            }

            Lin_models.make_top_list(df2, top_ten, top_sig, top_all, n_top, sig_count, p_col, i, path, prefix2, dir_temp)

        elif model == "-bslmm":
            Log.print_log("Summarizing hyperparameters..")
            Bslmm.format_col(prefix2, path)
            df = Bslmm.load_df(prefix2, "hyp", path)
            df = Bslmm.rm_unnamed(df)
            if "pve" in df.columns and not df["pve"].dropna().empty:
                pve_mean = float(df["pve"].mean())
                pve_sd = float(df["pve"].std(ddof=1)) if len(df["pve"].dropna()) > 1 else None
                pve_info = {"pve": pve_mean, "se": pve_sd}
                meta["heritability"] = pve_info
                Log.print_log(f"BSLMM mean PVE (h²): {pve_mean:.4f}" + (f" ± {pve_sd:.4f}" if pve_sd is not None else ""))
            a = Bslmm.get_hyper(df, prefix2, path)
            Log.print_log(
                f'Mean, median, and 95% ETPI of hyperparameters saved as "hyperparameters.csv" in {os.path.join(path, "hyperparameters")}'
            )
            Bslmm.diagnostics(df, a, prefix2, path, Log, plot_format=plot_format)

            Log.print_log("Summarizing parameters..")
            df2 = Bslmm.load_df(prefix2, "param", path)
            x = len(df2.index)
            if dir_temp is not None:
                with open(os.path.join(dir_temp, "vcf2gwas_snpcount_total.txt"), "a") as file:
                    file.write(f"{x}\n")
            with open(os.path.join(path, f"Summary_{prefix2}.txt"), "a") as file:
                file.write(f"Total SNPs analyzed by GEMMA: {x}\n")

            Bslmm.get_eff(df2, prefix2, path)
            Log.print_log(f'Variants with highest sparse effects saved in {os.path.join(path, "highest_effects")}')
            df3 = Bslmm.get_pip(df2, prefix2, path)
            Log.print_log(
                f'Variants with highest Posterior Inclusion Probability (PIP) (== gamma) saved in {os.path.join(path, "high_PIP")}'
            )

            sig_count = 0
            bslmm_plots: dict[str, list[str]] = {"manhattan": [], "qq": [], "locus": [], "diagnostics": []}
            diag_dir = os.path.join(path, "diagnostics")
            if os.path.isdir(diag_dir):
                for fn in sorted(os.listdir(diag_dir)):
                    if fn.endswith(f".{plot_format}"):
                        bslmm_plots["diagnostics"].append(os.path.join(diag_dir, fn))
            if not noplot:
                df4 = Bslmm.format_data(prefix2, "param", "gamma", path)
                n1 = Bslmm.manh_plot(
                    df4, dir_temp, Log, prefix2, "gamma", path, sigval, x, nolabel, refSNP="rs", plot_format=plot_format
                )
                df5 = Bslmm.format_data(prefix2, "param", "eff", path)
                n2 = Bslmm.manh_plot(
                    df5, dir_temp, Log, prefix2, "eff", path, sigval, x, nolabel, refSNP="rs", plot_format=plot_format
                )
                sig_count = max([n1, n2])
                for pcol_bslmm in ("gamma", "eff"):
                    pf = os.path.join(path, "manhattan", f"{pcol_bslmm}_manh_{prefix2}.{plot_format}")
                    if os.path.isfile(pf):
                        meta["plot_files"].append(pf)
                        bslmm_plots["manhattan"].append(pf)

            meta["pheno_metric"] = {
                "n_samples": n_samples if n_samples is not None else (Gemma.read_gemma_ind(path, prefix2) or None),
                "snp_total": int(x),
                "snp_sig": int(sig_count),
                "sig_level": "-",
                "lambda_gc": None,
                "heritability": pve_info,
                "top_snp": None,
                "clump_loci_count": 0,
                "auto_clumped": False,
                "plots": bslmm_plots,
            }

            Bslmm.make_top_list(df3, top_ten, top_sig, top_all, n_top, sig_count, "gamma", i, path, prefix2, dir_temp)
        else:
            Log.print_log("No post-processing necessary!")
        Log.print_log(f"Analysis of {i} completed\n")
        return meta


class Lin_models(Post_analysis):
    """Post-analysis subclass for GEMMA linear and linear mixed models."""

    @staticmethod
    def set_pcol(n: str | int) -> list[str]:
        pdict = {
            "1": ["p_wald"],
            "2": ["p_lrt"],
            "3": ["p_score"],
            "4": ["p_lrt", "p_score", "p_wald"],
        }
        return pdict[str(n)]

    @staticmethod
    def get_p_values(
        df: pd.DataFrame,
        pcol: str,
        prefix: str,
        path: str,
        correction: str = "bonferroni",
    ) -> pd.DataFrame:
        work = df.copy()
        if correction == "fdr" and pcol not in ("gamma", "eff") and pcol in work.columns:
            work["p_adj"] = benjamini_hochberg(pd.to_numeric(work[pcol], errors="coerce"))
        df2 = work.sort_values(by=pcol, ascending=True)
        df3 = work[work[pcol].notna()]

        top1 = df2[df2[pcol] < df2[pcol].quantile(0.01)]
        top01 = df2[df2[pcol] < df2[pcol].quantile(0.001)]
        top001 = df2[df2[pcol] < df2[pcol].quantile(0.0001)]

        file_path = os.path.join(path, "best_p-values")
        make_dir(file_path)
        top1.to_csv(os.path.join(file_path, f"{pcol}_{prefix}_top0.01.csv"))
        top01.to_csv(os.path.join(file_path, f"{pcol}_{prefix}_top0.001.csv"))
        top001.to_csv(os.path.join(file_path, f"{pcol}_{prefix}_top0.0001.csv"))
        if df3.empty:
            df2["rs"] = "NaN"
            df2["chr"] = "NaN"
            df2["ps"] = "NaN"
            df2[pcol] = "NaN"
        return df2


class Bslmm(Post_analysis):
    """Post-analysis subclass for GEMMA BSLMM outputs."""

    @staticmethod
    def format_col(prefix: str, path: str) -> None:
        hyp_path = os.path.join(path, f"{prefix}.hyp.txt")
        with open(hyp_path) as f:
            new_text = (
                f.read()
                .replace("h ", "h")
                .replace(" pve", "pve")
                .replace(" rho", "rho")
                .replace(" pge", "pge")
                .replace(" pi", "pi")
                .replace(" n_gamma", "n_gamma\t")
            )
        with open(hyp_path, "w") as f:
            f.write(new_text)

    @staticmethod
    def rm_unnamed(df: pd.DataFrame) -> pd.DataFrame:
        return df.loc[:, ~df.columns.str.contains("^Unnamed")]

    @staticmethod
    def get_hyper(df: pd.DataFrame, prefix: str, path: str) -> pd.Index:
        a = df.columns
        b = df.mean(axis=0)
        df3_temp = pd.DataFrame(list(zip(a, b)))
        c = df.quantile([0.5, 0.025, 0.975]).T.reset_index(drop=True)
        df3 = pd.concat([df3_temp, c], axis=1)
        df3.columns = pd.Index(["hyperparam", "mean", "median", "2.5%", "97.5"])
        make_dir(os.path.join(path, "hyperparameters"))
        df3.to_csv(os.path.join(path, "hyperparameters", f"{prefix}_hyperparameters.csv"))
        return a

    @staticmethod
    def diagnostics(df: pd.DataFrame, a: Any, prefix: str, path: str, Log: Any, plot_format: str = "png") -> None:
        bslmm_diagnostics(df, a, prefix, path, Log, plot_format=plot_format)

    @staticmethod
    def get_eff(df: pd.DataFrame, prefix: str, path: str) -> pd.DataFrame:
        df["eff"] = df.beta * df.gamma
        df5 = df.sort_values(by="eff", ascending=False)
        df6 = df5[df5["eff"] > 0]

        top1 = df6[df6["eff"] > df6["eff"].quantile(0.99)]
        top01 = df6[df6["eff"] > df6["eff"].quantile(0.999)]
        top001 = df6[df6["eff"] > df6["eff"].quantile(0.9999)]

        df.to_csv(os.path.join(path, f"{prefix}.param.txt"), sep="\t", index=False)
        file_path = os.path.join(path, "highest_effects")
        make_dir(file_path)
        top1.to_csv(os.path.join(file_path, f"{prefix}_top1%eff.csv"))
        top01.to_csv(os.path.join(file_path, f"{prefix}_top01%eff.csv"))
        top001.to_csv(os.path.join(file_path, f"{prefix}_top001%eff.csv"))
        if df6.empty:
            df5["rs"] = "NaN"
            df5["chr"] = "NaN"
            df5["ps"] = "NaN"
            df5["eff"] = "NaN"
        return df5

    @staticmethod
    def get_pip(df: pd.DataFrame, prefix: str, path: str) -> pd.DataFrame:
        df7 = df.sort_values(by="gamma", ascending=False)
        df8 = df[df["gamma"].notna()]

        pip01 = df7[df7["gamma"] > 0.01]
        pip10 = df7[df7["gamma"] > 0.1]
        pip25 = df7[df7["gamma"] > 0.25]
        pip50 = df7[df7["gamma"] > 0.5]

        file_path = os.path.join(path, "high_PIP")
        make_dir(file_path)
        pip01.to_csv(os.path.join(file_path, f"{prefix}_pip1%.csv"))
        pip10.to_csv(os.path.join(file_path, f"{prefix}_pip10%.csv"))
        pip25.to_csv(os.path.join(file_path, f"{prefix}_pip25%.csv"))
        pip50.to_csv(os.path.join(file_path, f"{prefix}_pip50%.csv"))
        if df8.empty:
            df7["rs"] = "NaN"
            df7["chr"] = "NaN"
            df7["ps"] = "NaN"
            df7["gamma"] = "NaN"
        return df7
