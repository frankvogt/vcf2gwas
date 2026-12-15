from __future__ import annotations

import os
from collections.abc import Sequence
from typing import Any

import pandas as pd

from vcf2gwas.io_utils import make_dir
from vcf2gwas.plotting import (
    bslmm_diagnostics,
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
        )

    @staticmethod
    def ppoints(n: int | Any) -> list[float]:
        return _ppoints(n)

    @staticmethod
    def qq_plot(df: pd.DataFrame, pcol: str, prefix: str, path: str, Log: Any) -> None:
        _qq_plot(df, pcol, prefix, path, Log)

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
                l_sig.append([str(pheno)] * len(col))
                sig_df = pd.DataFrame(l_sig).T
                sig_df.columns = pd.Index(["chr", "SNP_ID", "SNP_pos", "p_value", "phenotype"])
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
    ) -> None:
        """Run post-processing and plotting for a completed GEMMA analysis."""
        Log.print_log(f"Starting post-processing of {i}..")
        if model in ("-lm", "-lmm") and n is not None:
            pcols = Lin_models.set_pcol(n)
            Log.print_log("Summarizing p-values..")
            sig_count = 0
            df2 = pd.DataFrame()
            p_col = pcols[-1]
            for p in pcols:
                df = Lin_models.load_df(prefix2, "assoc", path)
                x = len(df.index)

                if dir_temp is not None:
                    with open(os.path.join(dir_temp, "vcf2gwas_snpcount_total.txt"), "a") as file:
                        file.write(f"{x}\n")
                with open(os.path.join(path, f"Summary_{prefix2}.txt"), "a") as file:
                    file.write(f"Total SNPs analyzed by GEMMA: {x}\n")

                df2 = Lin_models.get_p_values(df, p, prefix2, path)
                Log.print_log(f'Variants with the best {p} score saved in {os.path.join(path, "best_p-values")}')

                sig_count = 0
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
                    )
                    Lin_models.qq_plot(df, p, prefix2, path, Log)
                p_col = p

            Lin_models.make_top_list(df2, top_ten, top_sig, top_all, n_top, sig_count, p_col, i, path, prefix2, dir_temp)

        elif model == "-bslmm":
            Log.print_log("Summarizing hyperparameters..")
            Bslmm.format_col(prefix2, path)
            df = Bslmm.load_df(prefix2, "hyp", path)
            df = Bslmm.rm_unnamed(df)
            a = Bslmm.get_hyper(df, prefix2, path)
            Log.print_log(
                f'Mean, median, and 95% ETPI of hyperparameters saved as "hyperparameters.csv" in {os.path.join(path, "hyperparameters")}'
            )
            Bslmm.diagnostics(df, a, prefix2, path, Log)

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
            if not noplot:
                df4 = Bslmm.format_data(prefix2, "param", "gamma", path)
                n1 = Bslmm.manh_plot(df4, dir_temp, Log, prefix2, "gamma", path, sigval, x, nolabel, refSNP="rs")
                df5 = Bslmm.format_data(prefix2, "param", "eff", path)
                n2 = Bslmm.manh_plot(df5, dir_temp, Log, prefix2, "eff", path, sigval, x, nolabel, refSNP="rs")
                sig_count = max([n1, n2])

            Bslmm.make_top_list(df3, top_ten, top_sig, top_all, n_top, sig_count, "gamma", i, path, prefix2, dir_temp)
        else:
            Log.print_log("No post-processing necessary!")
        Log.print_log(f"Analysis of {i} completed\n")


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
    def get_p_values(df: pd.DataFrame, pcol: str, prefix: str, path: str) -> pd.DataFrame:
        df2 = df.sort_values(by=pcol, ascending=True)
        df3 = df[df[pcol].notna()]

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
    def diagnostics(df: pd.DataFrame, a: Any, prefix: str, path: str, Log: Any) -> None:
        bslmm_diagnostics(df, a, prefix, path, Log)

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
