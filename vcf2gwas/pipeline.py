from __future__ import annotations

import concurrent.futures
import dataclasses
import hashlib
import math
import os
import shutil
import subprocess
import time
from collections.abc import Sequence
from typing import Any

import pandas as pd

from vcf2gwas import __version__
from vcf2gwas.annotation import Summary
from vcf2gwas.checkpoint import CheckpointManager
from vcf2gwas.config import GwasConfig, GwasResult, WorkerResult
from vcf2gwas.dimred import label_point as _label_point, pca_calc as _pca_calc, pheno_transformation, umap_calc as _umap_calc
from vcf2gwas.engines import get_engine
from vcf2gwas.gemma import Gemma
from vcf2gwas.io_utils import (
    Converter,
    Processing,
    check_files,
    check_files2,
    check_files3,
    concat_lists,
    listtostring,
    make_dir,
    pheno_switcher,
    pheno_switcher2,
    set_cols,
    set_model,
    set_n,
    set_pc_prefix,
)
from vcf2gwas.logging_utils import (
    Logger,
    change_model_dir_names,
    get_log_path,
    move_log,
    raise_error,
    raise_warning,
    runtime_format,
)
from vcf2gwas.parsing import delete_string as _delete_string, get_default_memory_mb, get_default_threads
from vcf2gwas.plotting import configure_plot_style
from vcf2gwas.postprocess import Post_analysis
from vcf2gwas.qc import QC
from vcf2gwas.report import generate_html_report


class Starter:
    """Helper methods for pipeline argument/file preparation and legacy compatibility."""

    @staticmethod
    def run_vcf2gwas(args: Sequence[str], dir_temp: str) -> None:
        process = subprocess.run(list(args))
        with open(os.path.join(dir_temp, "vcf2gwas_process_report.txt"), "a") as file:
            file.write(f"{process.returncode}\n")

    @staticmethod
    def get_gene_file(gene_files: Sequence[str], Log: Any) -> tuple[list[str], list[str]]:
        gene_dict = {
            "HS": "Homo sapiens",
            "MM": "Mus musculus",
            "DR": "Danio rerio",
            "RN": "Rattus norvegicus",
            "GG": "Gallus gallus",
            "DM": "drosophila melanogaster",
            "CE": "Caenorhabditis elegans",
            "SC": "Saccharomyces cerevisiae",
            "AG": "Anopheles gambiae",
            "AT": "Arabidopsis thaliana",
            "SL": "Solanum lycopersicum",
            "ZM": "Zea mays",
            "OS": "Oryza sativa",
            "VV": "Vitis vinifera",
        }
        gene_file_dict = {code: f"GFF_{code}.csv" for code in gene_dict}

        gene_files2: list[str] = []
        species: list[str] = []
        species2: list[str] = []
        for gene_file in gene_files:
            if gene_file in gene_dict:
                species.append(gene_dict[gene_file])
                species2.append(gene_dict[gene_file])
                gene_files2.append(os.path.join(os.path.dirname(__file__), "GFF_files", gene_file_dict[gene_file]))
            else:
                gene_files2.append(gene_file)
                species2.append("")
        if len(species) > 1 and len(species) == len(set(species)):
            raise_error(ValueError, "Two different species chosen for gene comparison", Log)

        gene_files2 = list(set(gene_files2))
        seen_names: set[str] = set()
        deduped: list[str] = []
        for name in gene_files2:
            base = os.path.split(name)[1]
            if base not in seen_names:
                seen_names.add(base)
                deduped.append(name)
        return deduped, species2

    @staticmethod
    def check_vals(name: str, var: int, min_val: int, max_val: int, Log: Any) -> None:
        if var == 0:
            raise_error(ValueError, f"Input value for dimension reduction ({name}) must be greater than zero!", Log)
        elif var < min_val:
            raise_warning(
                UserWarning,
                f"Input value for dimension reduction ({name}) is not recommended to be less than {min_val}!\n",
                Log,
            )
        elif var > max_val:
            raise_warning(
                UserWarning,
                f"Input value for dimension reduction ({name}) is not recommended to be greater than {max_val}!\n",
                Log,
            )

    @staticmethod
    def adjust_threads(items: Sequence[Any], threads: int, rest: int, threads_list: list[str]) -> None:
        for i in range(len(items)):
            threads2 = threads + 1 if i + 1 <= rest else threads
            threads_list.append(str(threads2))

    @staticmethod
    def label_point(x: pd.Series, y: pd.Series, val: pd.Series, texts: list[Any]) -> None:
        _label_point(x, y, val, texts)

    @staticmethod
    def umap_calc(
        df: pd.DataFrame,
        pheno_file: str,
        n: int,
        seed: bool,
        pheno_path: str,
        metric: str,
        Log: Any,
    ) -> None:
        _umap_calc(df, pheno_file, n, seed, pheno_path, metric, Log)

    @staticmethod
    def pca_calc(df: pd.DataFrame, pheno_file: str, n: int, pheno_path: str, Log: Any) -> None:
        _pca_calc(df, pheno_file, n, pheno_path, Log)

    @staticmethod
    def get_part_str(s: str, x: str) -> str:
        from string import ascii_lowercase

        if x in s:
            for c in ascii_lowercase:
                if x in s and f"{x}{c}" not in s:
                    x = f"{x}{c}"
        return x

    @staticmethod
    def split_phenofile1(
        X: Sequence[int],
        df: pd.DataFrame,
        pheno_file: str,
        pheno_list: list[str],
        pheno_path: str,
        part_str: str,
    ) -> None:
        for ind, i in enumerate(X, start=1):
            df_new = df.iloc[:, i - 1]
            df_name = f'{pheno_file.removesuffix(".csv")}.{part_str}{ind}.csv'
            pheno_list.append(df_name)
            df_new.to_csv(os.path.join(pheno_path, df_name), na_rep="NA")

    @staticmethod
    def split_phenofile2(
        threads: int,
        threads3: int,
        rest2: int,
        col_dict: dict[int, list[int]],
        X: Sequence[int],
        df: pd.DataFrame,
        pheno_file: str,
        pheno_list: list[str],
        pheno_path: str,
        part_str: str,
    ) -> None:
        for i in range(threads):
            x = 0
            cols: list[int] = []
            for _c in range(threads3):
                cols.append(i + x)
                x = x + threads
            if i + 1 <= rest2:
                cols.append(i + x)
            col_dict[i] = cols
            df_new = df.iloc[:, [X[idx] - 1 for idx in col_dict[i]]]
            df_name = f'{pheno_file.removesuffix(".csv")}.{part_str}{i + 1}.csv'
            pheno_list.append(df_name)
            df_new.to_csv(os.path.join(pheno_path, df_name), na_rep="NA")

    @staticmethod
    def delete_string(args: list[str], strings: Sequence[str]) -> list[str]:
        return _delete_string(args, strings)

    @staticmethod
    def edit_args1(
        pheno_list: Sequence[str],
        args: list[str],
        args_list: list[list[str]],
        threads_list: Sequence[str],
        umap_switch: bool,
        pca_switch: bool,
        A: bool,
        pheno_path: Sequence[str],
    ) -> None:
        for i in range(len(pheno_list)):
            args2 = list(args)
            args_list.append(args2)
            args_list[i].insert(4, "--threads")
            args_list[i].insert(5, threads_list[i])
            args_list[i].insert(6, "--pfile")
            path_idx = i // 2 if (umap_switch and pca_switch) else i
            args_list[i].insert(7, os.path.join(pheno_path[path_idx], pheno_list[i]))
            if (umap_switch or pca_switch) and not A:
                args_list[i].insert(8, "--allphenotypes")

    @staticmethod
    def edit_args2(
        pheno_list: Sequence[str],
        args: list[str],
        args_list: list[list[str]],
        threads_list: Sequence[str],
        pheno_file: str,
        A: bool,
        pheno_path: Sequence[str],
    ) -> None:
        for i in range(len(pheno_list)):
            args2 = list(args)
            args_list.append(args2)
            args_list[i].insert(4, "--threads")
            args_list[i].insert(5, threads_list[i])
            args_list[i] = [os.path.join(pheno_path[0], pheno_list[i]) if pheno_file in x else x for x in args_list[i]]
            if not A:
                args_list[i].insert(6, "--allphenotypes")

    @staticmethod
    def edit_args3(args: list[str], threads: int, args_list: list[list[str]]) -> None:
        args.insert(4, "--threads")
        args.insert(5, str(threads))
        args_list.append(args)

    @staticmethod
    def check_return_codes(Log: Any, dir_temp: str) -> None:
        report_path = os.path.join(dir_temp, "vcf2gwas_process_report.txt")
        with open(report_path) as code_file:
            code_file_str = code_file.read()
        if "1" in code_file_str:
            if "0" in code_file_str:
                Log.print_log("Most analyses successfully completed\n")
            else:
                shutil.rmtree(dir_temp, ignore_errors=True)
                raise SystemExit()
        elif "0" not in code_file_str:
            shutil.rmtree(dir_temp, ignore_errors=True)
            codes_summary = ", ".join(code_file_str.split()) or "none"
            raise_error(
                RuntimeError,
                f"During the analysis, vcf2gwas encountered an unexpected error (child exit code(s): {codes_summary})",
                Log,
            )
        else:
            os.remove(report_path)
            Log.print_log("Analysis successfully completed\n")

    @staticmethod
    def get_snpcounts(dir_temp: str) -> tuple[int | str, int | str]:
        p_total = os.path.join(dir_temp, "vcf2gwas_snpcount_total.txt")
        p_sig = os.path.join(dir_temp, "vcf2gwas_snpcount_sig.txt")
        try:
            with open(p_total) as file:
                lines = [int(i.rstrip()) for i in file if i.rstrip()]
            x1, x2 = min(lines), max(lines)
        except Exception:
            x1 = x2 = 0
        try:
            with open(p_sig) as file2:
                lines2 = [int(i.rstrip()) for i in file2 if i.rstrip()]
            n1, n2 = min(lines2), max(lines2)
        except Exception:
            n1 = n2 = 0
        x: int | str = x1 if x1 == x2 else (listtostring([x1, x2], " - ") or 0)
        n: int | str = n1 if n1 == n2 else (listtostring([n1, n2], " - ") or 0)
        for p in (p_total, p_sig):
            if os.path.exists(p):
                os.remove(p)
        return x, n

    @staticmethod
    def get_count(name: str, dir_temp: str) -> int | str:
        target = os.path.join(dir_temp, name)
        try:
            with open(target) as file:
                raw = [i.rstrip() for i in file if i.rstrip()]
            try:
                vals: list[Any] = [int(i) for i in raw]
            except Exception:
                vals = raw
            x1, x2 = min(vals), max(vals)
        except Exception:
            x1 = x2 = 0
        if x1 == x2:
            x: int | str = "-" if x1 == 0 else x1
        else:
            x = listtostring([x1, x2], " - ") or "-"
        if os.path.exists(target):
            os.remove(target)
        return x

    @staticmethod
    def get_gemma_fail(dir_temp: str) -> tuple[int, str]:
        with open(os.path.join(dir_temp, "vcf2gwas_gemma_fail.txt")) as file:
            lines = [i.rstrip() for i in file if i.rstrip()]
        return len(lines), listtostring(lines, ",") or ""


def _read_lines(path: str) -> list[str]:
    if not os.path.isfile(path):
        return []
    with open(path) as f:
        return [line.strip() for line in f if line.strip()]


def _format_range_ints(values: Sequence[int], zero_as_dash: bool = False) -> int | str:
    if not values:
        return "-" if zero_as_dash else 0
    lo, hi = min(values), max(values)
    if lo == hi:
        return "-" if (zero_as_dash and lo == 0) else lo
    return f"{lo} - {hi}"


def _format_range_strs(values: Sequence[str]) -> str:
    if not values:
        return "-"
    lo, hi = min(values), max(values)
    return lo if lo == hi else f"{lo} - {hi}"


def _run_gemma_item(task_args: tuple[Any, ...]) -> str:
    return Gemma.run_gemma(*task_args)


def run_worker(
    config: GwasConfig,
    worker_temp: str,
    genes_df: pd.DataFrame | None = None,
) -> WorkerResult:
    """Execute genotype/phenotype alignment, GEMMA, and post-processing for one worker slice."""
    start = time.perf_counter()
    configure_plot_style(config.fontsize)
    out_dir2 = os.path.join(config.output, "Output")
    timestamp2 = config.timestamp or time.strftime("%Y%m%d_%H%M%S")
    os.makedirs(worker_temp, exist_ok=True)
    os.environ["NUMEXPR_MAX_THREADS"] = str(config.threads)

    for marker_file in (
        "vcf2gwas_snpcount_total.txt",
        "vcf2gwas_snpcount_sig.txt",
        "vcf2gwas_sig_level.txt",
        "vcf2gwas_ind_gemma.txt",
        "vcf2gwas_summary_paths.txt",
        "vcf2gwas_gemma_fail.txt",
    ):
        with open(os.path.join(worker_temp, marker_file), "a"):
            pass

    pheno_file_temp = config.pfile
    pheno_file_path_str = ""
    pheno_file: str | None = None
    if pheno_file_temp is not None:
        plist = []
        path_parts = []
        for p in pheno_file_temp:
            path_parts.append(os.path.split(p)[0])
            plist.append(os.path.split(p)[1])
        pheno_file_path_str = listtostring(path_parts) or ""
        pheno_file = listtostring(plist)

    covar_file_path = config.cfile
    covar_temp = [covar_file_path] if covar_file_path is not None else None
    covar_file = os.path.split(covar_file_path)[1] if covar_file_path is not None else None

    engine_name = config.engine.lower().strip()
    engine_obj = get_engine(engine_name)
    if engine_name == "plink2":
        model: str | None = "plink2_logistic" if config.binary else "plink2_linear"
        post_model: str | None = "-lm"
        post_n: str | None = "1"
    elif engine_name == "regenie":
        model = "regenie_binary" if config.binary else "regenie_quantitative"
        post_model = "-lm"
        post_n = "1"
    else:
        model = set_model(config.lm, config.gk, config.eigen, config.lmm, config.bslmm)
        post_model = model
        post_n = set_n(config.lm, config.gk, config.lmm, config.bslmm)

    model2 = change_model_dir_names(model) if model is not None else None
    worker_ckpt = CheckpointManager(config.output, enabled=config.resume)

    pc_prefix = set_pc_prefix(pheno_file, covar_file, "_")
    if model in ["-gk", "-eigen"]:
        pc_prefix = set_pc_prefix(pheno_file, covar_file, "")

    path = out_dir2 if model2 is None else os.path.join(out_dir2, model2)
    log_path = get_log_path(path, timestamp2)
    result = WorkerResult(pheno_file=pheno_file)

    with Logger(pc_prefix, log_path, quiet=config.quiet, verbose=config.verbose) as Log:
        Log.print_log(f"\nBeginning with analysis of {pheno_file}\n")
        Log.debug_log(f"Worker started: engine={engine_name}, threads={config.threads}, memory={config.memory}")

        snp_file2 = config.vcf
        snp_file = os.path.split(snp_file2)[1]
        X: list[int] | None = (
            pheno_switcher(pheno_file_temp, list(config.pheno))
            if (pheno_file_temp is not None and config.pheno is not None)
            else None
        )
        Y: list[int] | None = (
            pheno_switcher(covar_temp, list(config.covar))
            if (covar_temp is not None and config.covar is not None)
            else None
        )
        A = config.allphenotypes
        B = config.allcovariates
        pca = config.kcpca
        keep = config.retain
        n_top = config.topsnp
        multi = config.multi
        sigval = config.sigval
        nolabel = config.nolabel
        noplot = config.noplot
        burn = str(config.burn)
        sampling = str(config.sampling)
        snpmax = str(config.snpmax)
        correction = config.correction
        sex_file = config.sex_file
        split_par = config.split_par

        pheno_file2 = os.path.join(pheno_file_path_str, pheno_file) if pheno_file is not None else None
        covar_file2 = covar_file_path
        covar_file_name: str | None = None

        Log.print_log("Preparing files\n")
        Log.print_log("Checking and adjusting files..")

        is_plink_worker = bool(config.bfile)
        if is_plink_worker and config.bfile:
            snp_prefix = os.path.basename(config.bfile)
            _cl_w, _cn_w, chrom = Converter.read_plink_chroms(config.bfile, "bfile")
            subset_name = f"sub{pc_prefix}_{snp_prefix}"
            subset_temp_1 = subset_name
            folder = f"files{pc_prefix}_{snp_prefix}"
            subset2 = os.path.join(worker_temp, f"mod_{subset_name}")
            subset = os.path.join(worker_temp, subset_name)
            Log.print_log("Checking individuals in PLINK BED fileset..")
            list1 = Processing.read_plink_samples(config.bfile, "bfile")
            list1_org = list1
        else:
            snp_prefix = snp_file.removesuffix(".vcf.gz")
            chrom, _chrom_list = Converter.set_chrom(snp_file2, switch=not config.quiet)
            subset_name = f"sub{pc_prefix}_{snp_prefix}"
            subset_temp_1 = subset_name
            folder = f"files{pc_prefix}_{snp_prefix}"
            subset2 = os.path.join(worker_temp, f"mod_{subset_name}")
            subset = os.path.join(worker_temp, subset_name)
            subset_temp = subset
            Log.print_log("Checking individuals in VCF file..")
            list1 = Processing.process_snp_file(snp_file2)
            list1_org = list1

        diff1a: list[str] = []
        diff1b: list[str] = []
        length1 = 0
        length2 = 0

        if pheno_file is None or pheno_file2 is None:
            Log.print_log("No phenotype file specified")
            pheno_subset1 = pd.DataFrame()
            subset_temp = snp_file2
        else:
            Log.print_log("Checking individuals in phenotype file..")
            if covar_file is not None and not is_plink_worker:
                subset_temp_1 = f"temp_{subset_temp_1}"
                subset_temp = os.path.join(worker_temp, subset_temp_1)
            pheno_df = Processing.load_pheno(pheno_file2)
            list2 = Processing.pheno_index(pheno_df)
            diff1a = Processing.make_diff(list1, list2)
            diff2 = Processing.make_diff(list2, list1)
            if is_plink_worker:
                if len(list2) == len(list1) and set(list2) == set(list1):
                    Log.print_log("All phenotype and genotype individuals match")
                else:
                    Log.print_log("Not all individuals in phenotype and genotype file match")
                pheno_subset1 = Processing.rm_pheno(pheno_df, diff2, pheno_file)
            else:
                pheno_subset1 = Processing.make_uniform(
                    list1, list2, diff1a, diff2, pheno_df, subset_temp, snp_file2, pheno_file, "phenotype", Log
                )
            length1 = len(pheno_subset1.columns)
            if covar_file is not None and not is_plink_worker:
                subset_temp_1 = f"{subset_temp_1}.vcf.gz"
                subset_temp = os.path.join(worker_temp, subset_temp_1)
            Log.print_log(
                f"Removed {len(diff1a)} out of {len(list1)} genotype individuals, {len(list1) - len(diff1a)} remaining \n"
                f"Removed {len(diff2)} out of {len(list2)} phenotype individuals, {len(list2) - len(diff2)} remaining"
            )
            list1 = [i for i in list1 if i not in diff1a]

        if covar_file is None or covar_file2 is None:
            Log.print_log("No covariate file specified")
            pheno_subset2 = pd.DataFrame()
        else:
            Log.print_log("Checking individuals in covariate file..")
            covar_df = Processing.load_pheno(covar_file2)
            list3 = Processing.pheno_index(covar_df)
            diff1b = Processing.make_diff(list1, list3)
            diff3 = Processing.make_diff(list3, list1)
            if is_plink_worker:
                if len(list3) == len(list1) and set(list3) == set(list1):
                    Log.print_log("All covariate and genotype individuals match")
                else:
                    Log.print_log("Not all individuals in covariate and genotype file match")
                pheno_subset2 = Processing.rm_pheno(covar_df, diff3, covar_file)
                list1 = [i for i in list1 if i not in diff1b]
            elif set(diff1a) == set(diff1b) and len(set(diff1a)) != 0:
                pheno_subset2 = Processing.rm_pheno(covar_df, diff3, covar_file)
                shutil.copy(subset_temp, f"{subset}.vcf.gz")
                Log.print_log("Not all individuals in covariate and genotype file match")
            else:
                pheno_subset2 = Processing.make_uniform(
                    list1, list3, diff1b, diff3, covar_df, subset, subset_temp, covar_file, "covariate", Log
                )
            length2 = len(pheno_subset2.columns)
            Log.print_log(
                f"Removed {len(diff1b)} out of {len(list1)} genotype individuals, {len(list1) - len(diff1b)} remaining \n"
                f"Removed {len(diff3)} out of {len(list3)} covariate individuals, {len(list3) - len(diff3)} remaining"
            )

        if not is_plink_worker and model in ("-gk", "-eigen") and pheno_file is None and covar_file is None:
            shutil.copy(snp_file2, f"{subset}.vcf.gz")

        diff1c = list(set(diff1a) & set(diff1b))
        diff_num = len(diff1a) + len(diff1b) - len(diff1c)
        remaining_ind = len(list1_org) - diff_num

        if remaining_ind == 0:
            if not keep and not is_plink_worker:
                Converter.remove_files(subset, pheno_file, subset2, snp_file2)
            raise_error(ValueError, "No individuals left! Check if IDs in genotype and phenotype file are of the same format", Log)

        result.ind_count = remaining_ind
        Log.print_log(f"In total, removed {diff_num} out of {len(list1_org)} genotype individuals, {remaining_ind} remaining")
        Log.print_log("Files successfully adjusted\n")

        Log.print_log("Filtering and converting files\n")
        if is_plink_worker and config.bfile:
            bed_file_src = f"{config.bfile}.bed"
            bed_stat = os.stat(bed_file_src) if os.path.isfile(bed_file_src) else None
            bed_key = worker_ckpt.hash_params(
                {
                    "bfile_name": os.path.basename(config.bfile),
                    "bed_size": bed_stat.st_size if bed_stat is not None else 0,
                    "bed_mtime_ns": bed_stat.st_mtime_ns if bed_stat is not None else 0,
                    "samples": sorted(list1),
                    "chrom": chrom,
                }
            )
            if len(list1) == len(list1_org) and set(list1) == set(list1_org):
                for ext in ("bed", "bim", "fam"):
                    shutil.copy2(f"{config.bfile}.{ext}", f"{subset2}.{ext}")
                Log.print_log("Copied prepared PLINK BED files for worker\n")
            else:
                Log.print_log("Subsetting PLINK BED files to matching samples..")
                Converter.prepare_plink_input(
                    config.bfile,
                    "bfile",
                    subset2,
                    min_af=0.0,
                    chrom=chrom,
                    memory=config.memory,
                    threads=config.threads,
                    keep_samples=list1,
                )
        else:
            os.rename(f"{subset}.vcf.gz", f"{subset2}.vcf.gz")

            vcf_stat = os.stat(config.vcf) if os.path.isfile(config.vcf) else None
            bed_key = worker_ckpt.hash_params(
                {
                    "vcf_name": os.path.basename(config.vcf),
                    "vcf_size": vcf_stat.st_size if vcf_stat is not None else 0,
                    "vcf_mtime_ns": vcf_stat.st_mtime_ns if vcf_stat is not None else 0,
                    "samples": sorted(list1),
                    "chrom": chrom,
                    "geno": config.geno,
                    "mind": config.mind,
                    "hwe": config.hwe,
                    "split_par": split_par,
                },
                [sex_file],
            )
            cached_bed = worker_ckpt.get_cached_bed(bed_key)
            if cached_bed is not None:
                for ext in ("bed", "bim", "fam"):
                    shutil.copy2(f"{cached_bed}.{ext}", f"{subset2}.{ext}")
                Log.print_log("Resumed PLINK BED files from checkpoint cache\n")
            else:
                Log.print_log("Converting to PLINK BED..")
                timer = time.perf_counter()
                bed_kwargs: dict[str, Any] = {"sex_file": sex_file, "split_par": split_par}
                if config.geno is not None:
                    bed_kwargs["geno"] = config.geno
                if config.mind is not None:
                    bed_kwargs["mind"] = config.mind
                if config.hwe is not None:
                    bed_kwargs["hwe"] = config.hwe
                Converter.make_bed(
                    subset2,
                    chrom,
                    config.memory,
                    config.threads,
                    list1,
                    **bed_kwargs,
                )
                Log.print_log(f"Successfully converted to PLINK BED (Duration: {runtime_format(round(time.perf_counter() - timer, 2))})\n")
                worker_ckpt.save_bed(bed_key, subset2)

        n_vars_bed, n_samples_bed = Converter.count_plink_bed(subset2)
        result.qc_counts = {"variants_plink": n_vars_bed, "samples_plink": n_samples_bed}
        if n_vars_bed is not None:
            Log.print_log(f"Variants remaining after PLINK QC: {n_vars_bed}")
            if n_vars_bed == 0:
                raise_error(ValueError, "No variants remain after PLINK QC filtering!", Log)
        if n_samples_bed is not None:
            Log.print_log(f"Samples remaining after PLINK QC: {n_samples_bed}")
            if n_samples_bed == 0:
                raise_error(ValueError, "No samples remain after PLINK QC filtering!", Log)

        if not keep and not is_plink_worker:
            Converter.remove_files(subset, pheno_file, subset2, snp_file2)

        if pca is not None:
            Log.print_log("Performing principal component analysis..")
            if config.quiet:
                Processing.pca_analysis(subset2, pca, config.memory, config.threads, chrom, quiet=True)
            else:
                Processing.pca_analysis(subset2, pca, config.memory, config.threads, chrom)
            Log.print_log("Principal component analysis successfully completed\n")

        Log.print_log("Adding phenotypes/covariates to .fam file\n")
        Log.print_log("Editing .fam file..")
        fam = Processing.prepare_fam(subset2)

        X_sel: list[int]
        if pheno_file is None:
            X_sel = []
            cols1: list[str] = []
            Log.print_log("No phenotype file specified, continuing without")
        elif A:
            X_sel = [i + 1 for i in range(length1)]
            Log.print_log("All phenotypes chosen")
            cols1 = [str(i) for i in Processing.edit_fam(fam, pheno_subset1, subset2, X_sel, "p", "Phenotype", Log)]
        else:
            cols1 = []
            if X is None:
                X_sel = []
                Log.print_log("No phenotypes were specified, continuing without")
            else:
                X_sel = X
                Processing.edit_fam(fam, pheno_subset1, subset2, X_sel, "p", "Phenotype", Log)

        Y_sel: list[int]
        if covar_file is None:
            Y_sel = []
            cols2: list[str] = []
            if model == "-lmm":
                Log.print_log("No covariate file specified, continuing without")
        elif model in ["-lm", "-lmm"] or engine_name in ("plink2", "regenie"):
            Y_sel = [i + 1 for i in range(length2)] if B else (Y or [])
            covar_file_name = Processing.make_covarfile(fam, pheno_subset2, subset2, Y_sel, Log)
            Y_sel = []
            cols2 = []
        elif B:
            Y_sel = [i + 1 for i in range(length2)]
            Log.print_log("All covariates chosen")
            cols2 = [str(i) for i in Processing.edit_fam(fam, pheno_subset2, subset2, Y_sel, "c", "Covariate", Log)]
        else:
            cols2 = []
            if Y is None:
                Y_sel = []
                Log.print_log("No covariates were specified, continuing without")
            else:
                Y_sel = Y
                Processing.edit_fam(fam, pheno_subset2, subset2, Y_sel, "c", "Covariate", Log)

        if model in ("-gk", "-eigen") and pheno_file is None and covar_file is None:
            fam["results"] = 1
            fam.to_csv(f"{subset2}.fam", sep=" ", header=False)

        engine_label = engine_name.upper()
        Log.print_log("Editing .fam file successful\n")
        Log.print_log(f"Initialising {engine_label}\n")

        if not cols1:
            cols1 = set_cols(cols1, X_sel, pheno_subset1)
        if not cols2:
            cols2 = set_cols(cols2, Y_sel, pheno_subset2)

        if multi:
            joined = listtostring(cols1 + cols2, "+") or ""
            columns = [joined]
        else:
            columns = cols1 + cols2
        if model in ("-gk", "-eigen") or (X_sel == [] and Y_sel == []):
            columns = [""]

        n = set_n(config.lm, config.gk, config.lmm, config.bslmm)
        filename = config.relmatrix
        filename2: str | None = None
        if pca is not None:
            filename = f"{subset2}.eigenvec"
            filename2 = f"{subset2}.eigenval"

        x_idx = 1
        top_ten: list[list[str]] = []
        top_sig: list[list[str]] = []
        top_all: list[list[str]] = []

        if model is None:
            Log.print_log(f"{engine_label} can't be executed since no model was specified!\n")
            result.return_codes.append("0")
        else:
            Log.print_log(f"Running {engine_label}\n")
            Log.print_log(f'Phenotypes to analyze: {listtostring(columns, ", ")}\n')
            timer = time.perf_counter()

            prefix_list: list[str] = []
            prefix2_list: list[str] = []
            i_list: list[str] = []
            i_list2: list[str] = []
            N_list: list[list[int]] = []
            path_list: list[str | None] = []

            for i in columns:
                prefix = subset2
                prefix2 = f"{i}_{os.path.split(prefix)[1]}"
                col_label = i
                if col_label == "":
                    prefix2 = os.path.split(prefix)[1]
                    col_label = "results"

                if X_sel == [] and Y_sel == []:
                    N_vals = [1]
                else:
                    N_vals = [x_idx]
                    x_idx += 1
                    if multi:
                        N_vals = concat_lists(X_sel, Y_sel)

                path_temp: str | None = None
                if model not in ("-gk", "-eigen"):
                    path_temp = os.path.join(path, col_label, f"{col_label}_{timestamp2}")
                    make_dir(path_temp)
                    with open(os.path.join(path_temp, f"Summary_{prefix2}.txt"), "a") as file:
                        file.write(f"Individuals cleared for analyis: {remaining_ind}\n")

                prefix_list.append(prefix)
                prefix2_list.append(prefix2)
                i_list.append(col_label)
                N_list.append(N_vals)
                path_list.append(path_temp)

                if engine_name == "gemma" and model in ("-eigen", "-lmm") and filename is None:
                    fam_hash = ""
                    if os.path.isfile(f"{prefix}.fam"):
                        with open(f"{prefix}.fam", "rb") as f_fh:
                            fam_hash = hashlib.sha256(f_fh.read()).hexdigest()[:16]
                    covar_hash = ""
                    if covar_file_name is not None and os.path.isfile(covar_file_name):
                        with open(covar_file_name, "rb") as c_fh:
                            covar_hash = hashlib.sha256(c_fh.read()).hexdigest()[:16]
                    gk_key = worker_ckpt.hash_params(
                        {"bed_key": bed_key, "fam": fam_hash, "covar_hash": covar_hash},
                    )
                    cached_gk = worker_ckpt.get_cached_file("kinship", gk_key, "rel.cXX.txt")
                    if cached_gk is not None:
                        rel_target = f"{prefix}.cXX.txt"
                        shutil.copy2(cached_gk, rel_target)
                        filename = rel_target
                        Log.print_log("Resumed relatedness matrix from checkpoint cache")
                    else:
                        filename, gk_code = Gemma.rel_matrix(prefix, Log, covar_file_name, pc_prefix)
                        if gk_code != "0":
                            result.return_codes.append(gk_code)
                            Gemma.write_returncodes(gk_code, pc_prefix, worker_temp)
                        elif filename is not None:
                            worker_ckpt.save_file("kinship", gk_key, filename, "rel.cXX.txt")

            if engine_name == "gemma":
                gemma_tasks = [
                    (
                        p1,
                        p2,
                        model,
                        n,
                        n_arg,
                        p_out,
                        Log,
                        filename,
                        filename2,
                        pca,
                        covar_file_name,
                        col_lbl,
                        i_list2,
                        burn,
                        sampling,
                        snpmax,
                        pc_prefix,
                        worker_temp,
                    )
                    for p1, p2, n_arg, p_out, col_lbl in zip(prefix_list, prefix2_list, N_list, path_list, i_list)
                ]
                with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, config.threads)) as executor:
                    codes = list(executor.map(_run_gemma_item, gemma_tasks))
            else:
                codes = [
                    engine_obj.run_association(
                        bfile_prefix=p1,
                        prefix2=p2,
                        out_path=p_out or path,
                        Log=Log,
                        pheno_label=col_lbl,
                        pheno_col_idx=n_arg[0] if n_arg else 1,
                        covar_file_name=covar_file_name,
                        pc_prefix=pc_prefix,
                        dir_temp=worker_temp,
                        memory=config.memory,
                        threads=config.threads,
                        chrom=chrom,
                        binary=config.binary,
                    )
                    for p1, p2, n_arg, p_out, col_lbl in zip(prefix_list, prefix2_list, N_list, path_list, i_list)
                ]
            result.return_codes.extend(codes)

            timer_total = round(time.perf_counter() - timer, 2)
            if "0" not in result.return_codes:
                raise ChildProcessError()

            Post_analysis.get_gemma_success(i_list, prefix2_list, path_list, columns, i_list2, worker_temp)
            Log.print_log(f"\nAssociation stage completed successfully (Duration: {runtime_format(timer_total)})\n")

            Log.print_log("Analyzing association results\n")
            for p2, path_temp, col_lbl in zip(prefix2_list, path_list, i_list):
                if path_temp is not None:
                    post_meta = Post_analysis.run_postprocessing(
                        top_ten,
                        top_sig,
                        top_all,
                        Log,
                        post_model,
                        post_n,
                        p2,
                        path_temp,
                        n_top,
                        col_lbl,
                        sigval,
                        nolabel,
                        noplot,
                        worker_temp,
                        correction=correction,
                        suggestive=config.suggestive,
                        plot_format=config.plot_format,
                        clump=config.clump,
                        no_clump=config.no_clump,
                        clump_auto_min=config.clump_auto_min,
                        clump_p1=config.clump_p1,
                        clump_r2=config.clump_r2,
                        clump_kb=config.clump_kb,
                        bfile_prefix=subset2,
                        memory=config.memory,
                        threads=config.threads,
                        chrom=chrom,
                        locus_plot=config.locus_plot,
                        locus_window=config.locus_window,
                        locus_max=config.locus_max,
                        genes_df=genes_df,
                        export_ssf=config.export_ssf,
                        engine_name=engine_name,
                        n_samples=remaining_ind,
                    )
                    if post_meta.get("lambda_gc") is not None:
                        result.lambda_gc[col_lbl] = float(post_meta["lambda_gc"])
                    if post_meta.get("clump_file") is not None:
                        result.clump_paths.append(str(post_meta["clump_file"]))
                    if post_meta.get("heritability") is not None:
                        result.heritability[col_lbl] = post_meta["heritability"]
                    if post_meta.get("auto_clumped"):
                        result.auto_clumped.append(col_lbl)
                    if post_meta.get("pheno_metric"):
                        result.pheno_metrics[col_lbl] = post_meta["pheno_metric"]
                    result.locus_plots.extend(post_meta.get("locus_plots", []))
                    result.ssf_paths.extend(post_meta.get("ssf_files", []))
                    result.plot_paths.extend(post_meta.get("plot_files", []))
            Log.print_log("Analysis of association results completed successfully\n")

        Log.print_log("Starting clean-up\n")
        if model not in ("-gk", "-eigen", None):
            path2 = os.path.join(path, "Summary", "temp", "top_SNPs")
            make_dir(path2)
            Post_analysis.print_top_list(top_ten, top_sig, top_all, columns, path2, pc_prefix, snp_prefix)
            Log.print_log("Top SNPs saved")

        make_dir(os.path.join(path, "Files"))
        path3 = os.path.join(path, "Files", folder)
        make_dir(path3)

        Log.print_log("Moving files..")
        move_prefixes = (os.path.split(subset)[1], os.path.split(subset2)[1])
        for fname in os.listdir(worker_temp):
            if fname.startswith(move_prefixes):
                shutil.move(os.path.join(worker_temp, fname), os.path.join(path3, fname))

        if model == "-gk":
            rel_dir = os.path.join(path, "Relatedness Matrix", f"rel_matrix_{timestamp2}")
            make_dir(rel_dir)
            for fname in os.listdir(path3):
                if fname.endswith("XX.txt"):
                    shutil.move(os.path.join(path3, fname), os.path.join(rel_dir, fname))
        elif model == "-eigen":
            eig_dir = os.path.join(path, "Eigen Vectors", f"rel_matrix_{timestamp2}")
            make_dir(eig_dir)
            for fname in os.listdir(path3):
                if fname.endswith(("eigenD.txt", "eigenU.txt")):
                    shutil.move(os.path.join(path3, fname), os.path.join(eig_dir, fname))

        result.gemma_ind_counts = [int(v) for v in _read_lines(os.path.join(worker_temp, "vcf2gwas_ind_gemma.txt"))]
        result.snp_total_counts = [int(v) for v in _read_lines(os.path.join(worker_temp, "vcf2gwas_snpcount_total.txt"))]
        result.snp_sig_counts = [int(v) for v in _read_lines(os.path.join(worker_temp, "vcf2gwas_snpcount_sig.txt"))]
        result.sig_levels = _read_lines(os.path.join(worker_temp, "vcf2gwas_sig_level.txt"))
        result.summary_paths = _read_lines(os.path.join(worker_temp, "vcf2gwas_summary_paths.txt"))
        result.failed_phenotypes = _read_lines(os.path.join(worker_temp, "vcf2gwas_gemma_fail.txt"))

        time_total = runtime_format(round(time.perf_counter() - start, 2))
        Log.print_log(f"Clean up successful \n\nAnalysis of {pheno_file} finished successfully\nRuntime: {time_total}\n")

    move_log(model, pc_prefix, snp_prefix, timestamp2, log_path)
    return result


def _run_worker_task(task: tuple[GwasConfig, str, pd.DataFrame | None]) -> WorkerResult:
    cfg, w_temp, genes_df = task
    return run_worker(cfg, w_temp, genes_df=genes_df)


def run_gwas(config: GwasConfig) -> GwasResult:
    """Run the full vcf2gwas pipeline in-process and return a structured GwasResult."""
    start = time.perf_counter()
    configure_plot_style(config.fontsize)

    out_dir = config.output
    out_dir2 = os.path.join(out_dir, "Output")
    os.makedirs(out_dir2, exist_ok=True)

    timestamp_human = time.strftime("%a, %d %b %Y %H:%M", time.localtime())
    timestamp2 = config.timestamp or time.strftime("%Y%m%d_%H%M%S")
    version = __version__

    dir_temp = os.path.join(out_dir, f"_vcf2gwas_temp_{timestamp2}")
    shutil.rmtree(dir_temp, ignore_errors=True)
    qc_dir = os.path.join(dir_temp, f"QC_{timestamp2}")
    make_dir(qc_dir)

    try:
        engine_name = config.engine.lower().strip()
        get_engine(engine_name)
        if config.geno_pca is not None and config.geno_pca < 1:
            raise ValueError(f"--geno-pca must be >= 1 (got {config.geno_pca})")
        if config.geno is not None and not (0.0 <= config.geno <= 1.0):
            raise ValueError(f"--geno must be between 0.0 and 1.0 (got {config.geno})")
        if config.mind is not None and not (0.0 <= config.mind <= 1.0):
            raise ValueError(f"--mind must be between 0.0 and 1.0 (got {config.mind})")
        if config.hwe is not None and not (0.0 < config.hwe <= 1.0):
            raise ValueError(f"--hwe must be in (0.0, 1.0] (got {config.hwe})")
        if engine_name in ("plink2", "regenie") and (
            config.gk is not None or config.eigen or config.bslmm is not None or config.lmm is not None or config.multi
        ):
            raise SyntaxError(
                f"--engine {engine_name} does not support GEMMA-specific options (-gk, -eigen, -lmm, -bslmm, -multi)"
            )

        ckpt = CheckpointManager(out_dir, enabled=config.resume)
        source_count = sum(bool(x) for x in (config.vcf, config.bfile, config.pgen))
        if source_count > 1:
            raise ValueError("Specify only one genotype input source: -v/--vcf, --bfile, or --pgen")
        if source_count == 0:
            raise ValueError("No genotype input specified (-v/--vcf, --bfile, or --pgen)")
        geno_source_type = "bfile" if config.bfile else ("pgen" if config.pgen else "vcf")
        if geno_source_type == "bfile" and config.bfile:
            snp_file2 = config.bfile
            snp_file = os.path.basename(config.bfile)
        elif geno_source_type == "pgen" and config.pgen:
            snp_file2 = config.pgen
            snp_file = os.path.basename(config.pgen)
        else:
            snp_file2 = config.vcf
            if not snp_file2.endswith((".vcf", ".vcf.gz")):
                raise ValueError("VCF file is neither in .vcf or .vcf.gz format")
            snp_file = os.path.split(snp_file2)[1]
        qc_funnel: list[dict[str, Any]] = []

        pheno_files_raw = config.pfile
        pheno_files_temp: list[str] | None = None
        pheno_files_path: list[str] = []
        pheno_files: list[str] | None = None
        pheno: str | None = None
        switch = False

        if pheno_files_raw is not None:
            p_list_temp = []
            pheno_dir = os.path.join(dir_temp, "Pheno")
            make_dir(pheno_dir)
            for pf in pheno_files_raw:
                p_file = os.path.join(pheno_dir, os.path.split(pf)[1])
                shutil.copy(pf, p_file)
                p_list_temp.append(p_file)
            pheno_files_temp = p_list_temp
            plist = []
            for p in p_list_temp:
                pheno_files_path.append(os.path.split(p)[0])
                plist.append(os.path.split(p)[1])
            pheno_files = plist
            pheno = listtostring(pheno_files)
            if len(pheno_files) > 1 and pheno is not None:
                switch = True
                pheno = pheno.replace(".csv", "").replace(" ", "_")

        covar_in = config.cfile
        ascovariate = config.ascovariate
        transform_metric = config.transform
        transform_switch = transform_metric is not None
        umap_n = config.UMAP
        pca_n = config.PCA
        geno_pca_n = config.geno_pca
        geno_pca_switch = False
        combine_covar_pca = False
        orig_covar_path: str | None = None
        umap_switch2 = False
        pca_switch2 = False

        if transform_switch:
            ascovariate = False
        if umap_n is None and pca_n is None:
            ascovariate = False
        if covar_in is not None and ascovariate:
            raise SyntaxError("Only one covariate file allowed, cannot use both -cf/--cfile and -asc/--ascovariate")
        elif geno_pca_n is not None and ascovariate:
            raise SyntaxError("Only one covariate source allowed, cannot combine --geno-pca with -asc/--ascovariate")
        elif covar_in is not None:
            if covar_in.lower() == "pca":
                covar_in = os.path.join(dir_temp, "vcf2gwas_geno_pca.csv")
                geno_pca_switch = True
            elif geno_pca_n is not None:
                geno_pca_switch = True
                combine_covar_pca = True
                orig_covar_path = covar_in
        elif geno_pca_n is not None:
            covar_in = os.path.join(dir_temp, "vcf2gwas_geno_pca.csv")
            geno_pca_switch = True
        elif ascovariate:
            if switch:
                raise SyntaxError("Only one phenotype file is allowed when employing -asc/--ascovariate")
            if umap_n is not None and pca_n is not None:
                raise SyntaxError(
                    "Only one covariate file allowed, cannot use both -U/--UMAP and -P/--PCA in conjunction with -asc/--ascovariate"
                )
            if umap_n is not None and pheno_files is not None:
                umap_switch2 = True
                covar_in = os.path.join(pheno_files_path[0], f'{pheno_files[0].removesuffix(".csv")}_umap.csv')
            elif pca_n is not None and pheno_files is not None:
                pca_switch2 = True
                covar_in = os.path.join(pheno_files_path[0], f'{pheno_files[0].removesuffix(".csv")}_pca.csv')

        covar_temp = [covar_in] if covar_in is not None else None
        covar_file = covar_in
        covar = os.path.split(covar_in)[1] if covar_in is not None else None

        lm = config.lm
        gk = config.gk
        eigen = config.eigen
        lmm = config.lmm
        bslmm = config.bslmm
        if engine_name == "plink2":
            model: str | None = "plink2_logistic" if config.binary else "plink2_linear"
        elif engine_name == "regenie":
            model = "regenie_binary" if config.binary else "regenie_quantitative"
        else:
            model = set_model(lm, gk, eigen, lmm, bslmm)
        if model == "-bslmm" and covar is not None:
            raise SyntaxError("GEMMA doesn't support adding Covariates when running BSLMM")
        if model in ["-gk", "-eigen"]:
            pheno_files = None
            pheno = None
            covar = None
            switch = False

        model2 = change_model_dir_names(model) if model is not None else None
        model2_temp = model.removeprefix("-") if model is not None else None
        path = out_dir2 if model2 is None else os.path.join(out_dir2, model2)
        make_dir(path)

        pc_prefix = set_pc_prefix(pheno, covar, timestamp2)
        pc_prefix2 = set_pc_prefix(pheno, covar, "" if model in ["-gk", "-eigen"] else "_")

        final_log_file: str | None = None
        summary_dir_out: str | None = None
        worker_results: list[WorkerResult] = []
        snp_total: int | str = 0
        snp_sig: int | str = 0
        failed_list_str = ""
        all_lambda_gc: dict[str, float] = {}
        all_clump_files: list[str] = []
        html_report_path: str | None = None

        with Logger(pc_prefix, path, quiet=config.quiet, verbose=config.verbose) as Log:
            Log.just_log(f"\nvcf2gwas v{version} \n")
            Log.just_log("Initialising..\n")
            Log.print_log(f"Start time: {timestamp_human}\n")
            Log.print_log("Parsing arguments..")
            Log.debug_log(
                f"Resolved config: engine={engine_name}, resume={config.resume}, plot_format={config.plot_format}, html_report={config.html_report}"
            )

            gene_file_in = config.genefile
            species: list[str] = []
            gene_file_path: list[str] = []
            gene_file: list[str] | None = None
            if gene_file_in is not None:
                dedup_gf = list(set(gene_file_in))
                resolved_gf, species = Starter.get_gene_file(dedup_gf, Log)
                gene_file_path = list(resolved_gf)
                gene_file = [os.path.split(gf)[1] for gf in resolved_gf]
            gene_thresh = config.genethresh

            Log.print_log(f"Genotype file: {snp_file}")
            if model in ["-lm", "-lmm", "-bslmm"] and pheno_files is None:
                raise_error(SyntaxError, "No phenotype file specified", Log)
            if pheno_files is not None:
                Log.print_log(f'Phenotype file(s): {listtostring(pheno_files, ", ")}')
            if covar is not None:
                if combine_covar_pca:
                    Log.print_log(f"Covariate file: {covar} + {geno_pca_n} genotype principal components")
                elif geno_pca_switch:
                    Log.print_log("Covariates: principal components of genotype file")
                elif umap_switch2:
                    Log.print_log("Covariates: UMAP embeddings of phenotype file")
                elif pca_switch2:
                    Log.print_log("Covariates: principal components of phenotype file")
                else:
                    Log.print_log(f"Covariate file: {covar}")
            if gene_file is not None:
                for gf, s_name in zip(gene_file, species):
                    if s_name == "":
                        Log.print_log(f"Gene comparison file: {gf}")
                    else:
                        Log.print_log(f"Gene comparison with: {s_name}")

            if geno_source_type == "vcf":
                check_files(snp_file2, gene_file, gene_file_path)
            elif gene_file is not None:
                for gf_name, gf_path in zip(gene_file, gene_file_path):
                    if not os.path.isfile(gf_path):
                        raise FileNotFoundError(f'Gene file "{gf_name}" does not exist ({gf_path})')
            if pheno_files is not None:
                for idx_pf, pf_name in enumerate(pheno_files):
                    check_files2(pf_name, os.path.join(pheno_files_path[idx_pf], pf_name))
            covar2: str | None = None
            if covar is not None:
                covar2 = covar_file
                if not geno_pca_switch and not umap_switch2 and not pca_switch2 and covar2 is not None:
                    check_files3(covar, covar2)

            X: Any = None if model in ["-gk", "-eigen"] else config.pheno
            X_org = X
            if pheno_files_temp is not None and X is not None:
                X = pheno_switcher(pheno_files_temp, list(X))

            Y: Any = config.covar
            n_pca = geno_pca_n if geno_pca_n is not None else 2
            if geno_pca_switch and not combine_covar_pca:
                if Y is None and geno_pca_n is None:
                    Y = ["2"]
                    Log.print_log("Info: no number of principal components specified, now using 2 PCs for the analysis")
                if geno_pca_n is None:
                    n_pca = int(listtostring(Y) or "2")
                Y = None
            if covar_temp is None:
                Y = None
            Y_org = Y
            if covar_temp is not None and Y is not None:
                Y = pheno_switcher(covar_temp, list(Y))
            user_covar_sel: list[int] | None = list(Y) if (combine_covar_pca and Y is not None and not config.allcovariates) else None

            A = config.allphenotypes
            B = config.allcovariates
            if umap_switch2 or pca_switch2 or (geno_pca_switch and not combine_covar_pca):
                B = True
            if A and X is not None:
                X = None
                raise_warning(SyntaxWarning, "Option 'allphenotypes' will overwrite your phenotype selection", Log)
            if B and Y is not None:
                Y = None
                raise_warning(SyntaxWarning, "Option 'allcovariates' will overwrite your covariate selection", Log)

            x_test: list[Any] = []
            if X is not None and Y is not None:
                x_test = list(set(X) & set(Y))
            if pheno == covar and x_test:
                raise_error(
                    ValueError,
                    f'The same data was selected as phenotype and covariate (column {listtostring(x_test, ", ")} in "{pheno}"). This will cause issues during the analysis with GEMMA',
                    Log,
                )

            n_top = config.topsnp
            chr_filter = config.chromosome
            n = set_n(lm, gk, lmm, bslmm)
            filename = os.path.split(config.relmatrix)[1] if config.relmatrix is not None else None
            if filename is None and model == "-eigen":
                raise_error(SyntaxError, "No relatedness matrix file specified to carry out the eigen-decomposition", Log)
            min_af = config.minaf
            pca = config.kcpca
            keep = config.retain
            multi = config.multi
            if multi:
                switch = True
            seed = config.seed
            sigval = config.sigval
            nolabel = config.nolabel
            noqc = config.noqc
            noplot = config.noplot
            burn = config.burn
            sampling = config.sampling
            snpmax = config.snpmax
            correction = config.correction

            Log.print_log("\nArguments parsed successfully")
            Log.print_log("\nPreparing files\n")

            memory = min(config.memory, get_default_memory_mb())
            memory2 = memory
            if memory < 1000:
                raise_error(MemoryError, "Not enough memory available (at least 1000 MB required)", Log)

            threads = config.threads
            os.environ["NUMEXPR_MAX_THREADS"] = str(threads)
            threads_org = threads
            cpu = get_default_threads()
            if cpu < threads:
                threads = cpu
            if threads == 0:
                raise_error(ChildProcessError, "No logical cores available!", Log)

            umap_switch = False
            if not ascovariate and umap_n is not None:
                Starter.check_vals("UMAP", umap_n, 1, 5, Log)
                umap_switch = True
            umapmetric = config.umapmetric

            pca_switch = False
            if not ascovariate and pca_n is not None:
                Starter.check_vals("PCA", pca_n, 2, 10, Log)
                pca_switch = True

            if model is None:
                raise_error(SyntaxError, "No model specified for GEMMA analysis", Log)
            if model not in ["-gk", "-eigen"]:
                if not A:
                    if not umap_switch and not pca_switch and X is None:
                        raise_error(SyntaxError, "No phenotypes specified for GEMMA analysis", Log)
                elif covar2 is not None and not B:
                    if not geno_pca_switch and not umap_switch2 and not pca_switch2 and Y is None:
                        raise_error(SyntaxError, "No covariates specified for GEMMA analysis", Log)
                if not A and not B and not umap_switch and not pca_switch and not geno_pca_switch:
                    if X is None and Y is None:
                        raise_error(SyntaxError, "No phenotypes and covariates specified for GEMMA analysis", Log)

            pheno_list: list[str] = []
            threads_list: list[str] = []
            l: int | None = None
            pheno_files2: list[str] = []
            analysis_num = 0
            part_str = "part"
            rest = 0
            threads2 = threads

            if umap_switch and umap_n is not None:
                X = [i + 1 for i in range(umap_n)]
            if pca_switch and pca_n is not None:
                X = [i + 1 for i in range(pca_n)]
            if umap_switch and pca_switch:
                switch = True
            if not umap_switch and not pca_switch and pheno_files is not None:
                pheno_files2 = list(pheno_files)
            if X is None and model not in ["-gk", "-eigen"]:
                X = []

            if pheno_files is not None:
                num = len(pheno_files) * 2 if (umap_switch and pca_switch) else len(pheno_files)
                if num > threads:
                    msg = (
                        "Not enough logical cores available to analyze the input files when performing both UMAP and PCA"
                        if (umap_switch and pca_switch)
                        else "Not enough logical cores available to analyze all phenotype input files"
                    )
                    raise_error(ChildProcessError, msg, Log)
                if num > memory / 1e3:
                    msg = (
                        "Not enough memory available to analyze the input files when performing both UMAP and PCA"
                        if (umap_switch and pca_switch)
                        else "Not enough memory available to analyze all phenotype input files"
                    )
                    raise_error(MemoryError, msg, Log)

                for idx_pf, pf_name in enumerate(pheno_files):
                    pheno_path = pheno_files_path[idx_pf]
                    pheno_file_full = os.path.join(pheno_path, pf_name)
                    df = Processing.load_pheno(pheno_file_full)
                    col_count = len(df.columns)

                    if not umap_switch and not pca_switch:
                        if not set(X).issubset([i + 1 for i in range(col_count)]):
                            raise_error(ValueError, "The selected phenotype data does not exist in the phenotype file", Log)
                    if covar2 is not None and Y is not None:
                        if not geno_pca_switch and not umap_switch2 and not pca_switch2:
                            df_covar = Processing.load_pheno(covar2)
                            if not set(Y).issubset([i + 1 for i in range(len(df_covar.columns))]):
                                raise_error(ValueError, "The selected covariate data does not exist in the covariate file", Log)

                    cur_pf = pf_name
                    if transform_switch and transform_metric is not None:
                        Log.print_log(f"Performing {transform_metric} transformation on {cur_pf}..")
                        pf_trans = f'{cur_pf.removesuffix(".csv")}_transformed.csv'
                        df = pheno_transformation.transform(df, pf_trans, pheno_path, method=transform_metric)
                        Log.print_log(f'Saved as "{pf_trans}" temporarily in {pheno_path}\nTransformation successful\n')
                        cur_pf = pf_trans

                    if (umap_switch or umap_switch2) and umap_n is not None:
                        if col_count < umap_n:
                            raise_error(ValueError, f"Not enough phenotypes in {cur_pf} to perform UMAP (at least {umap_n} required)", Log)
                        Log.print_log(f"Performing UMAP dimensionality reduction on {cur_pf}..")
                        pf_umap = f'{cur_pf.removesuffix(".csv")}_umap.csv'
                        if umap_switch:
                            pheno_files2.append(pf_umap)
                        Starter.umap_calc(df, pf_umap, umap_n, seed, pheno_path, umapmetric, Log)
                        Log.print_log(f'Saved as "{pf_umap}" temporarily in {pheno_path}\nUMAP calculated successful\n')

                    if (pca_switch or pca_switch2) and pca_n is not None:
                        if col_count < pca_n:
                            raise_error(ValueError, f"Not enough phenotypes in {cur_pf} to perform PCA (at least {pca_n} required)", Log)
                        Log.print_log(f"Performing PCA dimensionality reduction on {cur_pf}..")
                        pf_pca = f'{cur_pf.removesuffix(".csv")}_pca.csv'
                        if pca_switch:
                            pheno_files2.append(pf_pca)
                        Starter.pca_calc(df, pf_pca, pca_n, pheno_path, Log)
                        Log.print_log(f'Saved as "{pf_pca}" temporarily in {pheno_path}\nPCA calculated successful\n')

                for idx_pf, pf_name in enumerate(pheno_files2):
                    Log.print_log(f"Checking {pf_name}..")
                    pheno_path = pheno_files_path[idx_pf // 2] if (umap_switch and pca_switch) else pheno_files_path[idx_pf]
                    df = Processing.load_pheno(os.path.join(pheno_path, pf_name))
                    part_str = Starter.get_part_str(pf_name, part_str)

                    if not A and len(X) > len(df.columns):
                        raise_warning(
                            UserWarning,
                            f"More phenotypes selected than present in {pf_name}!\nUsing all available phenotypes..",
                            Log,
                        )
                        X = [i + 1 for i in range(len(df.columns))]

                    if A:
                        l = len(df.columns)
                        X = [i + 1 for i in range(l)]
                    elif X != []:
                        l = len(X)
                    else:
                        l = 1

                    if not noqc:
                        try:
                            QC.pheno_QC(df, X, qc_dir, plot_format=config.plot_format)
                            Log.print_log("Phenotype distribution(s) successfully plotted")
                        except Exception as e:
                            raise_error(RuntimeError, e, Log)

                    if switch:
                        rest = threads % len(pheno_files2)
                        threads2 = threads // len(pheno_files2)
                        memory2 = memory // len(pheno_files2)
                        pheno_list.append(pf_name)
                    elif l == 1:
                        memory2 = memory
                        pheno_list.append(pf_name)
                    elif l <= threads and l <= memory / 1e3:
                        rest = threads % l
                        threads2 = threads // l
                        memory2 = memory // l
                        Starter.split_phenofile1(X, df, pf_name, pheno_list, pheno_path, part_str)
                        Log.print_log("Phenotype file split up successful")
                    else:
                        threads_temp = threads if l > threads else math.floor(memory / 1e3)
                        rest = 0
                        threads2 = 1
                        memory2 = memory // threads_temp
                        col_dict: dict[int, list[int]] = {}
                        rest2 = l % threads_temp
                        threads3 = l // threads_temp
                        Starter.split_phenofile2(threads_temp, threads3, rest2, col_dict, X, df, pf_name, pheno_list, pheno_path, part_str)
                        Log.print_log("Phenotype file split up successful")

                    if not umap_switch and not pca_switch:
                        analysis_num += l

            if umap_switch and pca_switch and umap_n is not None and pca_n is not None:
                analysis_num += (umap_n + pca_n) * (len(pheno_files2) // 2)

            if memory2 < 1000:
                raise_warning(ResourceWarning, "Memory might not be sufficient to carry out analysis!", Log)
            if memory2 == 0:
                raise_error(MemoryError, "Memory not sufficient to carry out analysis!", Log)

            covar_cols: list[str] = []
            pca_csv_path = os.path.join(dir_temp, "vcf2gwas_geno_pca.csv")
            prepared_bfile: str | None = None

            if geno_source_type in ("bfile", "pgen"):
                snp_prefix = snp_file
                chr2, chr_num, chrom = Converter.read_plink_chroms(snp_file2, geno_source_type, chr_filter)
                chr_list = chr2
                chr3 = listtostring(chr2, ", ") or ""
                chr_str = None if chr_filter is None else (listtostring(chr2, ",") or None)
                chrom_list = list(chr2)

                raw_samples_plink = Processing.read_plink_samples(snp_file2, geno_source_type)
                var_file = f"{snp_file2}.pvar" if geno_source_type == "pgen" else f"{snp_file2}.bim"
                raw_vars_plink: int | None = None
                if os.path.isfile(var_file):
                    with open(var_file, encoding="utf-8", errors="replace") as vfh:
                        raw_vars_plink = sum(1 for ln in vfh if ln.strip() and not ln.startswith("#"))
                qc_funnel.append({"stage": f"Raw {geno_source_type.upper()} input", "variants": raw_vars_plink, "samples": len(raw_samples_plink)})

                plink_temp_dir = os.path.join(dir_temp, "PLINK")
                make_dir(plink_temp_dir)
                prepared_bfile = os.path.join(plink_temp_dir, snp_prefix)
                plink_key = ckpt.hash_params(
                    {
                        "source_type": geno_source_type,
                        "minaf": min_af,
                        "chr": chr_str,
                        "geno": config.geno,
                        "mind": config.mind,
                        "hwe": config.hwe,
                        "split_par": config.split_par,
                    },
                    [f"{snp_file2}.{'pgen' if geno_source_type == 'pgen' else 'bed'}", config.sex_file],
                )
                cached_plink = ckpt.get_cached_bed(plink_key)
                if cached_plink is not None:
                    for ext in ("bed", "bim", "fam"):
                        shutil.copy2(f"{cached_plink}.{ext}", f"{prepared_bfile}.{ext}")
                    Log.print_log(f"Resumed prepared PLINK BED fileset from checkpoint cache ({geno_source_type})")
                else:
                    Log.print_log(f"\nPreparing {geno_source_type.upper()} input via plink2..")
                    timer = time.perf_counter()
                    Converter.prepare_plink_input(
                        snp_file2,
                        geno_source_type,
                        prepared_bfile,
                        min_af=min_af,
                        chrom=chrom,
                        memory=memory,
                        threads=threads,
                        chr_list=chr2 if chr_filter is not None else None,
                        sex_file=config.sex_file,
                        split_par=config.split_par,
                        geno=config.geno,
                        mind=config.mind,
                        hwe=config.hwe,
                    )
                    Log.print_log(f"PLINK input prepared (Duration: {runtime_format(round(time.perf_counter() - timer, 2))})")
                    ckpt.save_bed(plink_key, prepared_bfile)

                filt_vars, filt_samps = Converter.count_plink_bed(prepared_bfile)
                qc_funnel.append({"stage": f"Filtered ({geno_source_type.upper()} QC)", "variants": filt_vars, "samples": filt_samps})
                if filt_vars == 0:
                    raise_error(ValueError, "No variants remain after PLINK QC filtering!", Log)
                if filt_samps == 0:
                    raise_error(ValueError, "No samples remain after PLINK QC filtering!", Log)

                if geno_pca_switch:
                    pca_key = ckpt.hash_params({"plink_key": plink_key, "n_pca": n_pca})
                    cached_pca = ckpt.get_cached_file("geno_pca", pca_key, "vcf2gwas_geno_pca.csv")
                    if cached_pca is not None:
                        shutil.copy2(cached_pca, pca_csv_path)
                        covar_cols = pd.read_csv(pca_csv_path, index_col=0, nrows=0).columns.astype(str).tolist()
                        Log.print_log("Resumed genotype PCA covariates from checkpoint cache")
                    else:
                        Log.print_log("\nExtracting principal components from PLINK fileset..")
                        timer = time.perf_counter()
                        covar_cols = Processing.pca_from_bfile(prepared_bfile, n_pca, memory, threads, chrom, dir_temp)
                        Log.print_log(f"PCA successful (Duration: {runtime_format(round(time.perf_counter() - timer, 2))})")
                        ckpt.save_file("geno_pca", pca_key, pca_csv_path, "vcf2gwas_geno_pca.csv")

                    if combine_covar_pca and orig_covar_path is not None:
                        combined_path = os.path.join(dir_temp, "vcf2gwas_combined_covar.csv")
                        covar2, covar_cols = Processing.merge_covar_and_pca(
                            orig_covar_path, pca_csv_path, combined_path, selected_covar_cols=user_covar_sel
                        )
                        B = True
                        Log.print_log(f"Merged covariate file and genotype PCs into {len(covar_cols)} total covariates")

                base_worker_cfg = dataclasses.replace(
                    config,
                    vcf="",
                    bfile=prepared_bfile,
                    pgen=None,
                    memory=memory2,
                    timestamp=timestamp2,
                )
            else:
                if snp_file.endswith(".vcf"):
                    Log.print_log("\nCompressing VCF file..")
                    timer = time.perf_counter()
                    snp_file2 = Converter.compress_snp_file(snp_file2)
                    snp_file = f"{snp_file}.gz"
                    Log.print_log(f"VCF file successfully compressed (Duration: {runtime_format(round(time.perf_counter() - timer, 2))})")

                snp_prefix = snp_file.removesuffix(".vcf.gz") if snp_file.endswith(".vcf.gz") else snp_file.removesuffix(".gz")

                Log.print_log("\nIndexing VCF file..")
                if not os.path.exists(f"{snp_file2}.csi"):
                    timer = time.perf_counter()
                    Converter.index_vcf(snp_file2)
                    Log.print_log(f"VCF file successfully indexed (Duration: {runtime_format(round(time.perf_counter() - timer, 2))})")
                else:
                    Log.print_log("VCF file already indexed")

                chr2, chr_num = Converter.check_chrom(snp_file2, chr_filter)
                chr_list = chr2
                chr3 = listtostring(chr2, ", ") or ""
                chr_str = None if chr_filter is None else (listtostring(chr2, ",") or None)

                temp_dir = os.path.join(dir_temp, "VCF")
                make_dir(temp_dir)
                snp_file2_org = snp_file2
                snp_file2_filtered = os.path.join(temp_dir, snp_file)

                chrom, chrom_set = Converter.set_chrom(snp_file2_org, switch=False)
                chrom_list = sorted(chrom_set)
                if not noqc:
                    Log.print_log("\nStarting genotype Quality Control..")
                    timer = time.perf_counter()
                    QC.geno_QC(snp_file2_org, dir_temp, qc_dir, chrom_list, Log, plot_format=config.plot_format)
                    Log.print_log(f"Quality control successful (Duration: {runtime_format(round(time.perf_counter() - timer, 2))})")

                before_vars = Converter.count_variants_vcf(snp_file2_org)
                if before_vars is not None:
                    Log.print_log(f"\nVariants before filtering: {before_vars}")

                vcf_cache_key = ckpt.hash_params({"minaf": min_af, "chr": chr_str}, [snp_file2_org])
                cached_vcf = ckpt.get_cached_file("filtered_vcf", vcf_cache_key, snp_file)
                if cached_vcf is not None:
                    shutil.copy2(cached_vcf, snp_file2_filtered)
                    Log.print_log(f"Resumed filtered VCF from checkpoint cache (minaf={min_af})")
                else:
                    Log.print_log(f"\nFiltering SNPs..\nMinor allele frequency: {min_af}")
                    timer = time.perf_counter()
                    Converter.filter_snps(min_af, snp_file2_org, snp_file2_filtered, chr_str)
                    Log.print_log(f"SNPs successfully filtered (Duration: {runtime_format(round(time.perf_counter() - timer, 2))})")
                    ckpt.save_file("filtered_vcf", vcf_cache_key, snp_file2_filtered, snp_file)

                after_vars = Converter.count_variants_vcf(snp_file2_filtered)
                if after_vars is not None:
                    Log.print_log(f"Variants after filtering (minaf={min_af}): {after_vars}")
                    if after_vars == 0:
                        raise_error(
                            ValueError,
                            "No variants remain after SNP filtering! Relax -q/--minaf or -chr filters.",
                            Log,
                        )
                qc_funnel.append({"stage": "Raw VCF input", "variants": before_vars if before_vars is not None else "-", "samples": "-"})
                qc_funnel.append({"stage": f"Filtered VCF (minaf={min_af})", "variants": after_vars if after_vars is not None else "-", "samples": "-"})
                if os.path.exists(f"{snp_file2_org}.csi"):
                    os.remove(f"{snp_file2_org}.csi")

                if geno_pca_switch:
                    pca_key = ckpt.hash_params({"vcf_key": vcf_cache_key, "n_pca": n_pca, "minaf": min_af, "chr": chr_str})
                    cached_pca = ckpt.get_cached_file("geno_pca", pca_key, "vcf2gwas_geno_pca.csv")
                    if cached_pca is not None:
                        shutil.copy2(cached_pca, pca_csv_path)
                        covar_cols = pd.read_csv(pca_csv_path, index_col=0, nrows=0).columns.astype(str).tolist()
                        Log.print_log("Resumed genotype PCA covariates from checkpoint cache")
                    else:
                        Log.print_log("\nExtracting principal components from VCF file..")
                        timer = time.perf_counter()
                        list1 = Processing.process_snp_file(snp_file2_filtered)
                        covar_cols = Processing.pca_analysis2(snp_file2_filtered, n_pca, memory, threads, chrom, list1, dir_temp)
                        Log.print_log(f"PCA successful (Duration: {runtime_format(round(time.perf_counter() - timer, 2))})")
                        ckpt.save_file("geno_pca", pca_key, pca_csv_path, "vcf2gwas_geno_pca.csv")

                    if combine_covar_pca and orig_covar_path is not None:
                        combined_path = os.path.join(dir_temp, "vcf2gwas_combined_covar.csv")
                        covar2, covar_cols = Processing.merge_covar_and_pca(
                            orig_covar_path, pca_csv_path, combined_path, selected_covar_cols=user_covar_sel
                        )
                        B = True
                        Log.print_log(f"Merged covariate file and genotype PCs into {len(covar_cols)} total covariates")

                # Build per-worker configurations directly (no argv rewriting or subprocess re-invocation)
                base_worker_cfg = dataclasses.replace(
                    config,
                    vcf=snp_file2_filtered,
                    bfile=None,
                    pgen=None,
                    memory=memory2,
                    timestamp=timestamp2,
                )
            if covar is None:
                base_worker_cfg = dataclasses.replace(base_worker_cfg, cfile=None, covar=None)
            else:
                base_worker_cfg = dataclasses.replace(
                    base_worker_cfg,
                    cfile=covar2,
                    covar=None if B else config.covar,
                    allcovariates=B,
                )
            if model in ["-gk", "-eigen"]:
                base_worker_cfg = dataclasses.replace(
                    base_worker_cfg, pfile=None, cfile=None, pheno=None, covar=None
                )

            worker_configs: list[GwasConfig] = []
            if l is None:
                worker_configs.append(dataclasses.replace(base_worker_cfg, threads=threads))
            elif switch:
                Starter.adjust_threads(pheno_list, threads2, rest, threads_list)
                for idx_w, pf_name in enumerate(pheno_list):
                    path_idx = idx_w // 2 if (umap_switch and pca_switch) else idx_w
                    w_pfile = [os.path.join(pheno_files_path[path_idx], pf_name)]
                    w_pheno = None if (umap_switch or pca_switch) else config.pheno
                    w_allpheno = True if ((umap_switch or pca_switch) and not A) else A
                    worker_configs.append(
                        dataclasses.replace(
                            base_worker_cfg,
                            threads=int(threads_list[idx_w]),
                            pfile=w_pfile,
                            pheno=w_pheno,
                            allphenotypes=w_allpheno,
                        )
                    )
            elif l != 1:
                Starter.adjust_threads(pheno_list, threads2, rest, threads_list)
                for idx_w, pf_name in enumerate(pheno_list):
                    w_pfile = [os.path.join(pheno_files_path[0], pf_name)]
                    worker_configs.append(
                        dataclasses.replace(
                            base_worker_cfg,
                            threads=int(threads_list[idx_w]),
                            pfile=w_pfile,
                            pheno=None,
                            allphenotypes=True if not A else A,
                        )
                    )
                if umap_switch:
                    Log.print_log(
                        f"\nInfo:\nAfter reducing dimensions of {pheno} via UMAP, it has been split up in {len(pheno_list)} parts in order to ensure maximum efficiency"
                    )
                else:
                    Log.print_log(
                        f"\nInfo:\n{pheno} has been split up in {len(pheno_list)} parts in order to ensure maximum efficiency"
                    )
            else:
                worker_configs.append(dataclasses.replace(base_worker_cfg, threads=threads))

            log_path2 = os.path.join(path, "Logs", f"logs{pc_prefix2}_{snp_prefix}_{timestamp2}")
            make_dir(log_path2)
            Log.print_log("\nFile preparations completed")

            primary_genes_df: pd.DataFrame | None = None
            if config.locus_plot and gene_file_path:
                try:
                    gf0 = gene_file_path[0]
                    if gf0.lower().endswith((".gff", ".gff3", ".gtf", ".gff.gz", ".gff3.gz", ".gtf.gz")):
                        primary_genes_df = Summary.gff_converter(gf0)
                    else:
                        primary_genes_df = pd.read_csv(gf0, sep=",", compression="infer")
                except Exception:
                    primary_genes_df = None

            Log.print_log("\nStarting analysis..")
            worker_tasks = [
                (w_cfg, os.path.join(dir_temp, f"worker_{idx_w}"), primary_genes_df)
                for idx_w, w_cfg in enumerate(worker_configs)
            ]
            if len(worker_tasks) == 1:
                worker_results = [run_worker(*worker_tasks[0])]
            else:
                with concurrent.futures.ProcessPoolExecutor(max_workers=threads_org) as executor:
                    worker_results = list(executor.map(_run_worker_task, worker_tasks))

            all_codes = [c for wr in worker_results for c in wr.return_codes]
            if "1" in all_codes:
                if "0" in all_codes:
                    Log.print_log("Most analyses successfully completed\n")
                else:
                    raise SystemExit()
            elif "0" not in all_codes:
                codes_summary = ", ".join(all_codes) or "none"
                raise_error(
                    RuntimeError,
                    f"During the analysis, vcf2gwas encountered an unexpected error (child exit code(s): {codes_summary})",
                    Log,
                )
            else:
                Log.print_log("Analysis successfully completed\n")

            all_summary_paths = [p for wr in worker_results for p in wr.summary_paths]
            with open(os.path.join(dir_temp, "vcf2gwas_summary_paths.txt"), "w") as sp_file:
                for sp in all_summary_paths:
                    sp_file.write(f"{sp}\n")

            path2 = ""
            filenames: list[str] = []
            filenames2: list[str] = []
            str_list: list[list[str]] = [[], [], []]
            name_list: list[str] = []
            name_list2: list[str] = []
            file_dict: dict[str, str] = {}

            if model not in ("-gk", "-eigen", None):
                path2_temp = os.path.join(path, "Summary", "temp")
                make_dir(path2_temp)
                path2 = os.path.join(path, "Summary", f"summary{pc_prefix2}_{snp_prefix}_{timestamp2}")
                os.rename(path2_temp, path2)
                summary_dir_out = path2
                path3 = os.path.join(path2, "top_SNPs")
                prefix_list = [set_pc_prefix(pf_name, covar, "_") for pf_name in pheno_list]
                last_pc_prefix3 = prefix_list[-1] if prefix_list else ""
                filenames, str_list = Summary.summarizer(
                    path3, path2, last_pc_prefix3, snp_prefix, n_top, Log, prefix_list, plot_format=config.plot_format
                )
                temp_res, file_dict = Summary.ind_summary(path2, filenames, str_list, dir_temp)
                filenames, str_list = temp_res[0], temp_res[1]
                if gene_file is not None:
                    filenames2, temp_names = Summary.gene_compare(
                        filenames, str_list, gene_file, gene_file_path, gene_thresh, path2, snp_prefix, chr_list, Log
                    )
                    name_list, name_list2 = temp_names[0], temp_names[1]
                    Summary.gene_occurrence(filenames2)
                    Summary.pheno_compare_split(filenames2, file_dict, name_list, name_list2)

            if not noqc and pheno_files is not None:
                qc_path = os.path.join(path, "QC")
                make_dir(qc_path)
                shutil.move(qc_dir, qc_path)
                Log.print_log(f"\nQuality control files moved to {qc_path}")

            path5 = os.path.join(path, "Files")
            make_dir(path5)
            pheno_temp = [f'files_{x_name.removesuffix(".csv")}_{snp_prefix}' for x_name in pheno_list]
            if not switch:
                if len(pheno_list) > 1:
                    for pf_name in pheno_list:
                        pf_rm = os.path.join(pheno_files_path[0], pf_name)
                        if os.path.exists(pf_rm):
                            os.remove(pf_rm)
                    for c, pheno_t in enumerate(pheno_temp, start=1):
                        for folder in os.listdir(path5):
                            if pheno_t == folder:
                                folder2 = f'{folder.replace(f".{part_str}{c}", "")}_{timestamp2}'
                                shutil.move(os.path.join(path5, folder), os.path.join(path5, folder2))
                                path6 = os.path.join(path5, folder2)
                                for f_item in os.listdir(path6):
                                    if f_item.endswith((".log.txt", ".cXX.txt", ".log", ".bim", ".bed", ".nosex", ".covariates.txt")):
                                        os.rename(
                                            os.path.join(path6, f_item),
                                            os.path.join(path6, f_item.replace(f".{part_str}{c}", "")),
                                        )
                                for folder3 in os.listdir(path5):
                                    if folder3 in pheno_temp:
                                        for f_item in os.listdir(os.path.join(path5, folder3)):
                                            if f_item.endswith(".fam"):
                                                shutil.move(os.path.join(path5, folder3, f_item), os.path.join(path5, folder2, f_item))
                                        shutil.rmtree(os.path.join(path5, folder3))
                else:
                    for folder in os.listdir(path5):
                        if model in ["-gk", "-eigen"]:
                            if f"files_{snp_prefix}" == folder:
                                shutil.move(os.path.join(path5, folder), os.path.join(path5, f"{folder}_{timestamp2}"))
                        elif pheno_temp and pheno_temp[0] == folder:
                            os.rename(os.path.join(path5, folder), os.path.join(path5, f"{folder}_{timestamp2}"))
            else:
                for folder in os.listdir(path5):
                    if folder in pheno_temp:
                        os.rename(os.path.join(path5, folder), os.path.join(path5, f"{folder}_{timestamp2}"))

            if geno_pca_switch and os.path.isfile(pca_csv_path):
                for folder in os.listdir(path5):
                    if folder.endswith(timestamp2):
                        shutil.copy(pca_csv_path, os.path.join(path5, folder, f"{snp_prefix}_PCA.csv"))
                        if combine_covar_pca and covar2 is not None and os.path.isfile(covar2):
                            shutil.copy(covar2, os.path.join(path5, folder, f"{snp_prefix}_combined_covar.csv"))

            if umap_switch or pca_switch or umap_switch2 or pca_switch2:
                switch_names = ["UMAP", "PCA"]
                for idx_sw, sw in enumerate([umap_switch, pca_switch, umap_switch2, pca_switch2]):
                    if sw and pheno_files is not None:
                        path4 = os.path.join(path, switch_names[idx_sw % 2], f"{switch_names[idx_sw % 2]}_{timestamp2}")
                        make_dir(path4)
                        for idx_pf, pf_name in enumerate(pheno_files):
                            p_dir = pheno_files_path[idx_pf // 2] if (umap_switch and pca_switch) else pheno_files_path[idx_pf]
                            prefix_match = (
                                f'{pf_name.removesuffix(".csv")}_transformed_{switch_names[idx_sw % 2].lower()}'
                                if transform_switch
                                else f'{pf_name.removesuffix(".csv")}_{switch_names[idx_sw % 2].lower()}'
                            )
                            for f_item in os.listdir(p_dir):
                                if f_item.startswith(prefix_match):
                                    shutil.move(os.path.join(p_dir, f_item), os.path.join(path4, f_item))
                        Log.print_log(f"\nMoved {switch_names[idx_sw % 2]} files to {path4}")

            if transform_switch and pheno_files is not None:
                path_trans = os.path.join(path, "Transformation", f"Transformation_{timestamp2}")
                make_dir(path_trans)
                for idx_pf, pf_name in enumerate(pheno_files):
                    p_dir = pheno_files_path[idx_pf]
                    for f_item in os.listdir(p_dir):
                        if f_item.startswith(f'{pf_name.removesuffix(".csv")}_transformed'):
                            shutil.move(os.path.join(p_dir, f_item), os.path.join(path_trans, f_item))

            Converter.remove_covar(covar)

            time_total = runtime_format(round(time.perf_counter() - start, 2))
            Log.print_log(f"\nClean up successful \n\nvcf2gwas has been successfully completed! \nRuntime: {time_total}\n")

            pheno_files_str = listtostring(pheno_files, ", ") if pheno_files is not None else None
            X_names = ""
            X_disp: Any = X
            Y_disp: Any = Y

            if X is not None:
                X1: list[Any] = []
                if umap_switch:
                    X1.append(f"{umap_n} UMAP embedding(s)")
                if pca_switch:
                    X1.append(f"{pca_n} principal components")
                if not umap_switch and not pca_switch and pheno_files_temp is not None:
                    X_resolved, X_names_list = pheno_switcher2(pheno_files_temp, X_org, X)
                    Summary.pheno_summary(filenames, filenames2, str_list, path2, X_names_list, name_list, snp_prefix)
                    X_names = listtostring(X_names_list, ", ") or ""
                    X1 = X_resolved
                X_disp = listtostring(X1, ", ")
                if path2 and os.path.isdir(path2):
                    for f_item in os.listdir(path2):
                        if "temp_summary" in f_item:
                            os.remove(os.path.join(path2, f_item))
            if Y is not None and covar_temp is not None and not combine_covar_pca:
                Y_resolved, _Y_names_list = pheno_switcher2(covar_temp, Y_org, Y)
                Y_disp = listtostring(Y_resolved, ", ")
            if geno_pca_switch:
                Y_disp = len(covar_cols)
            if umap_switch2:
                Y_disp = umap_n
            if pca_switch2:
                Y_disp = pca_n

            all_snp_total = [c for wr in worker_results for c in wr.snp_total_counts]
            all_snp_sig = [c for wr in worker_results for c in wr.snp_sig_counts]
            all_sig_levels = [s for wr in worker_results for s in wr.sig_levels]
            all_ind = [wr.ind_count for wr in worker_results if wr.ind_count is not None]
            all_gemma_ind = [c for wr in worker_results for c in wr.gemma_ind_counts]
            all_failed = [f for wr in worker_results for f in wr.failed_phenotypes]
            all_lambda_gc = {k: v for wr in worker_results for k, v in wr.lambda_gc.items()}
            all_clump_files = [p for wr in worker_results for p in wr.clump_paths]
            all_plot_paths = [p for wr in worker_results for p in wr.plot_paths]
            all_heritability = {k: v for wr in worker_results for k, v in wr.heritability.items()}
            all_locus_plots = [p for wr in worker_results for p in wr.locus_plots]
            all_ssf_files = [p for wr in worker_results for p in wr.ssf_paths]
            all_pheno_metrics = {k: v for wr in worker_results for k, v in wr.pheno_metrics.items()}
            all_auto_clumped = [p for wr in worker_results for p in wr.auto_clumped]

            plink_qc_vars = [wr.qc_counts["variants_plink"] for wr in worker_results if wr.qc_counts.get("variants_plink") is not None]
            plink_qc_samps = [wr.qc_counts["samples_plink"] for wr in worker_results if wr.qc_counts.get("samples_plink") is not None]
            if plink_qc_vars or plink_qc_samps:
                qc_funnel.append(
                    {
                        "stage": "Post-PLINK QC",
                        "variants": _format_range_ints([v for v in plink_qc_vars if v is not None]) if plink_qc_vars else "-",
                        "samples": _format_range_ints([s for s in plink_qc_samps if s is not None]) if plink_qc_samps else "-",
                    }
                )

            snp_total = _format_range_ints(all_snp_total)
            snp_sig = "-" if noplot else _format_range_ints(all_snp_sig)
            sig_level_disp = _format_range_strs(all_sig_levels)
            ind_count_disp = _format_range_ints(all_ind, zero_as_dash=True)
            gemma_count_disp = _format_range_ints(all_gemma_ind, zero_as_dash=True)
            failed_list_str = listtostring(all_failed, ",") or ""

            qc_funnel.append({"stage": "Analyzed in GWAS", "variants": snp_total, "samples": gemma_count_disp})

            all_qc_plots: list[str] = []
            qc_root = os.path.join(path, "QC", f"QC_{timestamp2}")
            if os.path.isdir(qc_root):
                for root_q, _dirs_q, files_q in os.walk(qc_root):
                    for fn_q in sorted(files_q):
                        if fn_q.lower().endswith((".png", ".svg", ".pdf")):
                            all_qc_plots.append(os.path.join(root_q, fn_q))

            input_str = config.command_str or f"vcf2gwas {'--bfile ' + config.bfile if config.bfile else ('--pgen ' + config.pgen if config.pgen else '-v ' + config.vcf)}"
            if config.html_report and model not in ("-gk", "-eigen", None):
                html_report_path = generate_html_report(
                    out_dir=path,
                    version=version,
                    engine=engine_name,
                    model=model2_temp,
                    correction=correction,
                    snp_prefix=snp_prefix,
                    timestamp=timestamp2,
                    snp_total=snp_total,
                    snp_sig=snp_sig,
                    ind_count=ind_count_disp,
                    runtime_seconds=round(time.perf_counter() - start, 2),
                    lambda_gc=all_lambda_gc,
                    plot_paths=all_plot_paths,
                    clump_files=all_clump_files,
                    summary_dir=summary_dir_out,
                    command_str=input_str,
                    qc_funnel=qc_funnel,
                    pheno_metrics=all_pheno_metrics,
                    heritability=all_heritability,
                    locus_plots=all_locus_plots,
                    qc_plots=all_qc_plots,
                    ssf_files=all_ssf_files,
                    failed_phenotypes=all_failed,
                    auto_clumped=all_auto_clumped,
                    run_params={
                        "Genotype Source": geno_source_type.upper(),
                        "MAF (--minaf)": min_af,
                        "Variant Missingness (--geno)": config.geno,
                        "Sample Missingness (--mind)": config.mind,
                        "HWE (--hwe)": config.hwe,
                        "Genotype PCs (--geno-pca)": config.geno_pca,
                        "Covariates": covar,
                        "Transform": transform_metric,
                        "Suggestive Line": config.suggestive,
                        "Plot Format": config.plot_format,
                        "Threads / Memory": f"{threads} / {memory} MB",
                    },
                )
                Log.print_log(f'Interactive HTML report saved as "{html_report_path}"')

            Log.summary(
                snp_file,
                pheno_files_str,
                covar,
                X_disp,
                Y_disp,
                model2_temp,
                n,
                filename,
                min_af,
                A,
                B,
                pca,
                keep,
                memory,
                threads,
                n_top,
                gene_file,
                species,
                gene_thresh,
                multi,
                umap_n,
                umapmetric,
                pca_n,
                out_dir2,
                analysis_num,
                sigval,
                nolabel,
                chr_filter,
                chr3,
                chr_num,
                X_names,
                snp_total,
                snp_sig,
                sig_level_disp,
                geno_pca_switch,
                burn,
                sampling,
                snpmax,
                noqc,
                input_str,
                noplot,
                ind_count_disp,
                gemma_count_disp,
                umap_switch2,
                pca_switch2,
                ascovariate,
                transform_metric,
                len(all_failed),
                failed_list_str,
                correction=correction,
                engine=engine_name,
                lambda_gc=all_lambda_gc,
                geno_pca=config.geno_pca,
                geno=config.geno,
                mind=config.mind,
                hwe=config.hwe,
                clump=config.clump,
                heritability=all_heritability,
            )

        if model is not None:
            src_log = os.path.join(path, f"vcf2gwas{pc_prefix}.log.txt")
            dst_log = os.path.join(path, f"vcf2gwas_{snp_prefix}{pc_prefix2}_{timestamp2}.log.txt")
            shutil.move(src_log, dst_log)
            final_log_file = dst_log

        return GwasResult(
            output_dir=out_dir2,
            model_dir=path,
            log_file=final_log_file,
            summary_dir=summary_dir_out,
            snp_total=snp_total,
            snp_sig=snp_sig,
            failed_phenotypes=all_failed,
            worker_results=worker_results,
            runtime_seconds=round(time.perf_counter() - start, 2),
            engine=engine_name,
            lambda_gc=all_lambda_gc,
            clump_files=all_clump_files,
            html_report=html_report_path,
            heritability=all_heritability,
            locus_plots=all_locus_plots,
            ssf_files=all_ssf_files,
        )
    finally:
        shutil.rmtree(dir_temp, ignore_errors=True)
