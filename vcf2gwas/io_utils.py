from __future__ import annotations

import gzip
import os
import shutil
import subprocess
import sys
from collections.abc import Iterable, Sequence
from typing import Any

import pandas as pd

from vcf2gwas.logging_utils import raise_error
from vcf2gwas.subprocess_utils import _run_subprocess


def flatten_list(nested: Iterable[Iterable[Any]]) -> list[Any]:
    """Flatten one level of nested iterables and remove duplicates preserving order."""
    flat = [item for sublist in nested for item in sublist]
    return list(dict.fromkeys(flat))


def set_pc_prefix(pheno_file: str | None, covar_file: str | None, string: str) -> str:
    """Build filename prefix from phenotype/covariate file names."""
    pc_prefix = string
    if covar_file != None:
        pc_prefix = f'{string}{covar_file.removesuffix(".csv")}'
    if pheno_file != None:
        pc_prefix = f'{string}{pheno_file.removesuffix(".csv")}'
    if covar_file == None and pheno_file == None:
        pc_prefix = string
    return pc_prefix


def check_files(
    snp_file2: str,
    gene_file: Sequence[str] | None,
    gene_file_path: Sequence[str],
) -> None:
    """Verify genotype and gene comparison input files exist."""
    if not os.path.isfile(snp_file2):
        raise FileNotFoundError("VCF file non existent")
    if gene_file != None:
        for file in gene_file_path:
            if not os.path.isfile(file):
                raise FileNotFoundError(
                    "Gene comparison file non existent, please check if file path was specified correctly"
                )


def check_files2(pheno_file: str | None, pheno_file2: str) -> None:
    """Verify phenotype file exists."""
    if pheno_file != None and not os.path.isfile(pheno_file2):
        raise FileNotFoundError(
            "Phenotype file non existent, please check if file path was specified correctly"
        )


def check_files3(covar_file: str | None, covar_file2: str) -> None:
    """Verify covariate file exists."""
    if covar_file != None and not os.path.isfile(covar_file2):
        raise FileNotFoundError(
            "Covariate file non existent, please check if file path was specified correctly"
        )


def make_dir(name: str) -> bool:
    """Create directory `name` if missing; return True if it already existed."""
    try:
        os.makedirs(name)
        return False
    except OSError:
        return True


def listtostring(items: Iterable[Any] | None, string: str = " ") -> str | None:
    """Convert an iterable to a delimited string."""
    if items is None:
        return None
    try:
        return string.join(map(str, items))
    except Exception:
        return None


def concat_lists(X: Sequence[Any], Y: Sequence[Any]) -> list[int]:
    """Return 1-based consecutive indices spanning `X` and `Y`."""
    c = len(X) + len(Y)
    return list(range(1, c + 1))


def set_cols(cols: list[str], X: Sequence[int], pheno_subset: pd.DataFrame) -> list[str]:
    """Resolve 1-based column indices to column names."""
    if pheno_subset.empty:
        return []
    for i in X:
        name = str(pheno_subset.columns[i - 1])
        cols.append(name)
    return cols


def pheno_switcher(genos: Sequence[str], phenos: list[Any]) -> list[int]:
    """Resolve phenotype/covariate names or 1-based indices to 1-based integer indices."""
    phenos_org = phenos
    resolved: list[Any] = phenos
    try:
        resolved = [int(i) for i in phenos]
    except Exception:
        pass

    for g in genos:
        df = pd.read_csv(g, index_col=0)
        x = df.columns
        try:
            if any(int(i) > len(x) for i in resolved):
                resolved = phenos_org
        except Exception:
            pass
        x_int = list(range(1, len(x) + 1))
        pdict = dict(zip(x, x_int))

        if all(i in x for i in resolved):
            switch = 1
        elif any(i in x for i in resolved):
            switch = -1
        elif all(i in pdict.values() for i in resolved):
            switch = 0
        else:
            switch = -1

        if switch == -1:
            raise ValueError("Please make sure to only select phenotypes/covariates featured in the file")
        if switch == 1:
            resolved = [pdict[i] for i in resolved]

    return [int(i) for i in resolved]


def pheno_switcher2(
    genos: Sequence[str],
    phenos: list[Any] | None,
    phenos2: list[int],
) -> tuple[list[str], list[str]]:
    """Resolve phenotype/covariate selections back to column names."""
    phenos_org = phenos
    resolved_in: list[Any] = [] if phenos is None else phenos
    try:
        resolved_in = [int(i) for i in resolved_in]
    except Exception:
        pass

    x_list: list[str] = []
    out_names: list[str] = [str(i) for i in phenos2]

    for g in genos:
        df = pd.read_csv(g, index_col=0)
        x = df.columns
        x_list = [str(col) for col in x.values]
        x_int = list(range(1, len(x) + 1))
        try:
            if any(int(i) > len(x) for i in resolved_in):
                resolved_in = phenos_org or []
        except Exception:
            pass
        pdict = dict(zip(x, x_int))
        pdict2 = dict(zip(x_int, x))

        if all(i in x for i in resolved_in):
            switch = 1
        elif any(i in x for i in resolved_in):
            switch = -1
        elif phenos is None:
            switch = 1
        elif all(i in pdict.values() for i in resolved_in):
            switch = 0
        else:
            switch = -1

        if switch == -1:
            raise ValueError("Please make sure to only select phenotypes/covariates featured in the file")
        out_names = [str(pdict2[i]) for i in phenos2]
        x_list = out_names

    return out_names, x_list


def set_model(
    lm: int | None,
    gk: int | None,
    eigen: bool,
    lmm: int | None,
    bslmm: int | None,
) -> str | None:
    models = ["-lm", "-gk", "-eigen", "-lmm", "-bslmm"]
    selected = None
    for idx, val in enumerate((lm, gk, eigen, lmm, bslmm)):
        if val != None and val != False:
            selected = models[idx]
    return selected


def set_n(
    lm: int | None,
    gk: int | None,
    lmm: int | None,
    bslmm: int | None,
) -> str | None:
    n = None
    for val in (lm, gk, lmm, bslmm):
        if val != None:
            n = str(val)
    return n


class Processing:
    """Functions for processing and aligning genotype, phenotype, and covariate files."""

    @staticmethod
    def load_pheno(pheno_file: str) -> pd.DataFrame:
        """Read phenotype CSV file and remove duplicate sample rows."""
        df = pd.read_csv(pheno_file, index_col=0)
        return df[~df.index.duplicated(keep="first")]

    @staticmethod
    def process_snp_file(snp_file: str) -> list[str]:
        """Read sample IDs from a VCF file via bcftools."""
        out = subprocess.run(["bcftools", "query", "-l", snp_file], stdout=subprocess.PIPE, text=True)
        out.check_returncode()
        return [line.strip() for line in out.stdout.splitlines() if line.strip()]

    @staticmethod
    def rm_geno(diff: Sequence[str], subset: str, snp_file: str) -> None:
        """Remove excess individuals from VCF file."""
        df2 = pd.Series(list(diff))
        df2.to_csv(f"{subset}.txt", header=None, index=None)

        if df2.empty:
            shutil.copy(snp_file, f"{subset}.vcf.gz")
        else:
            remove = subprocess.run(
                ["bcftools", "view", "-S", f"^{subset}.txt", snp_file, "-Oz", "-o", f"{subset}.vcf.gz"],
                stdout=subprocess.PIPE,
                text=True,
            )
            remove.check_returncode()

    @staticmethod
    def rm_pheno(df: pd.DataFrame, diff: Sequence[str], File: str | None = None) -> pd.DataFrame:
        """Remove excess individuals from phenotype/covariate DataFrame."""
        return df[~df.index.isin(diff)]

    @staticmethod
    def pheno_index(file: pd.DataFrame) -> list[str]:
        """Normalize and return DataFrame index as list of strings."""
        file.index = file.index.astype(str).str.strip()
        return file.index.tolist()

    @staticmethod
    def make_diff(l1: Sequence[str], l2: Sequence[str]) -> list[str]:
        """Return elements present in `l1` and missing from `l2`."""
        return list(set(l1) - set(l2))

    @staticmethod
    def make_uniform(
        l1: Sequence[str],
        l2: Sequence[str],
        diff1: Sequence[str],
        diff2: Sequence[str],
        df: pd.DataFrame,
        subset: str,
        snp_file: str,
        File: str,
        string: str,
        Log: Any,
    ) -> pd.DataFrame:
        """Align VCF and CSV sample sets, returning adjusted DataFrame."""
        if len(l2) == len(l1) and set(l2) == set(l1):
            Log.print_log(f"All {string} and genotype individuals match")
        else:
            Log.print_log(f"Not all individuals in {string} and genotype file match")
        Processing.rm_geno(diff1, subset, snp_file)
        return Processing.rm_pheno(df, diff2, File)

    @staticmethod
    def prepare_fam(subset2: str) -> pd.DataFrame:
        """Read PLINK .fam file indexed by IID (col 1) while preserving FID (col 0) and dropping col 5."""
        fam = pd.read_csv(f"{subset2}.fam", header=None, sep=r"\s+", dtype={0: str, 1: str})
        fam.index = fam[1].astype(str).str.strip()
        return fam.drop(fam.columns[5], axis=1)

    @staticmethod
    def edit_fam(
        fam: pd.DataFrame,
        pheno_subset: pd.DataFrame,
        subset2: str,
        X: Sequence[int],
        char: str,
        string: str,
        Log: Any,
    ) -> list[Any]:
        """Align phenotype/covariate data to .fam order and write updated .fam file."""
        pheno_subset_new = pheno_subset.reindex(fam.index)
        for i in X:
            try:
                fam[f"{i}{char}"] = pheno_subset_new.iloc[:, (i - 1)]
            except IndexError:
                msg = f"Selected {string}(s) not in {string} file"
                raise_error(IndexError, msg, Log)
        fam2 = fam.dropna(axis=1, how="all")
        if len(fam2.columns) <= 5:
            msg = "Please make sure that the individual names don't contain any special characters/delimiters/spaces"
            raise_error(ValueError, msg, Log)
        fam.to_csv(f"{subset2}.fam", sep=" ", header=False, index=False, na_rep="NA")
        Log.print_log(f"{string}(s) added to .fam file")
        return pheno_subset_new.columns.tolist()

    @staticmethod
    def make_covarfile(
        fam: pd.DataFrame,
        pheno_subset: pd.DataFrame,
        subset2: str,
        Y: Sequence[int],
        Log: Any,
    ) -> str:
        """Create GEMMA covariate file with intercept column."""
        pheno_subset_new = pheno_subset.reindex(fam.index)
        new = pd.DataFrame()
        for i in Y:
            try:
                new[str(i)] = pheno_subset_new.iloc[:, (i - 1)]
            except IndexError:
                msg = "Error: selected covariate(s) not in covariate file"
                raise_error(IndexError, msg, Log)
        new["newindex"] = 1
        new = new.set_index("newindex")
        name = f"{subset2}.covariates.txt"
        new.to_csv(name, sep=" ", header=False, na_rep="NA")
        return name

    @staticmethod
    def merge_covar_and_pca(
        covar_csv_path: str,
        pca_csv_path: str,
        out_csv_path: str,
        selected_covar_cols: Sequence[int] | None = None,
    ) -> tuple[str, list[str]]:
        """Merge a covariate CSV with genotype PCs on overlapping sample IDs."""
        covar_df = Processing.load_pheno(covar_csv_path)
        pca_df = Processing.load_pheno(pca_csv_path)
        covar_df.index = covar_df.index.astype(str).str.strip()
        pca_df.index = pca_df.index.astype(str).str.strip()

        if selected_covar_cols is not None:
            covar_sub = covar_df.iloc[:, [c - 1 for c in selected_covar_cols]].copy()
        else:
            covar_sub = covar_df.copy()

        existing = set(covar_sub.columns.astype(str))
        renamed_cols: list[str] = []
        for col in pca_df.columns:
            col_name = str(col)
            if col_name in existing:
                candidate = f"geno_{col_name}"
                while candidate in existing:
                    candidate = f"{candidate}_pca"
                col_name = candidate
            existing.add(col_name)
            renamed_cols.append(col_name)
        pca_clean = pca_df.copy()
        pca_clean.columns = pd.Index(renamed_cols)

        merged = covar_sub.join(pca_clean, how="inner")
        if merged.empty:
            raise ValueError(
                "No overlapping samples between covariate file and genotype PCA results"
            )
        os.makedirs(os.path.dirname(out_csv_path) or ".", exist_ok=True)
        merged.to_csv(out_csv_path, na_rep="NA")
        return out_csv_path, [str(c) for c in merged.columns.tolist()]

    @staticmethod
    def pca_analysis(
        subset2: str,
        pca: float,
        memory: int,
        threads: int,
        chrom: int,
        quiet: bool = False,
    ) -> None:
        """Perform LD pruning and PCA via plink without polluting CWD."""
        fam = pd.read_csv(f"{subset2}.fam", index_col=0, header=None, sep=r"\s+")
        n = fam.shape[0]
        del fam

        for i in range(5):
            if not quiet:
                print(f"\nPruning iteration {i}..")
            p1 = subprocess.run(
                [
                    "plink",
                    "--bfile",
                    subset2,
                    "--mind",
                    "1",
                    "--indep-pairwise",
                    "100",
                    "10",
                    str(pca),
                    "--out",
                    subset2,
                    "--allow-no-sex",
                    "--memory",
                    str(memory),
                    "--threads",
                    str(threads),
                    "--chr-set",
                    str(chrom),
                ],
                stdout=subprocess.DEVNULL if quiet else None,
                stderr=subprocess.DEVNULL if quiet else None,
            )
            p1.check_returncode()
            p2 = subprocess.run(
                [
                    "plink",
                    "--bfile",
                    subset2,
                    "--mind",
                    "1",
                    "--extract",
                    f"{subset2}.prune.in",
                    "--make-bed",
                    "--out",
                    subset2,
                    "--allow-no-sex",
                    "--memory",
                    str(memory),
                    "--threads",
                    str(threads),
                    "--chr-set",
                    str(chrom),
                ],
                stdout=subprocess.DEVNULL if quiet else None,
                stderr=subprocess.DEVNULL if quiet else None,
            )
            p2.check_returncode()

        if not quiet:
            print("\nExtracting principal components..")
        do_pca = subprocess.run(
            [
                "plink",
                "--pca",
                str(n),
                "--bfile",
                subset2,
                "--mind",
                "1",
                "--out",
                subset2,
                "--allow-no-sex",
                "--memory",
                str(memory),
                "--threads",
                str(threads),
                "--chr-set",
                str(chrom),
            ],
            stdout=subprocess.PIPE,
            text=True,
        )
        do_pca.check_returncode()

        df = pd.read_csv(f"{subset2}.eigenvec", header=None, sep=r"\s+")
        df = df.drop([0, 1], axis=1)
        df.to_csv(f"{subset2}.eigenvec", index=False, header=False, sep=" ")

        subset_dir = os.path.dirname(subset2) or "."
        subset_base = os.path.basename(subset2)
        for fname in os.listdir(subset_dir):
            if fname.startswith(subset_base) and (fname.endswith("~") or fname.endswith((".prune.in", ".prune.out"))):
                try:
                    os.remove(os.path.join(subset_dir, fname))
                except OSError:
                    pass

    @staticmethod
    def pca_analysis2(
        snp_file: str,
        n: int,
        memory: int,
        threads: int,
        chrom: int,
        list1: Sequence[str],
        dir_temp: str,
    ) -> list[str]:
        """Extract genotype principal components via plink."""
        name = os.path.join(dir_temp, "vcf2gwas_geno_pca")
        cmd = [
            "plink",
            "--pca",
            str(n),
            "--vcf",
            snp_file,
            "--mind",
            "1",
            "--out",
            name,
            "--set-missing-var-ids",
            "@:#",
            "--allow-extra-chr",
            "0",
        ]
        if any("_" in item for item in list1):
            cmd.append("--double-id")
        cmd.extend(["--memory", str(memory), "--threads", str(threads)])
        if chrom > 24:
            cmd.extend(["--chr-set", str(chrom)])

        do_pca = subprocess.run(cmd, stdout=subprocess.PIPE, text=True)
        do_pca.check_returncode()

        df = pd.read_csv(f"{name}.eigenvec", header=None, sep=r"\s+")
        while len(df.columns) > n + 1:
            df = df.drop(df.columns[0], axis=1)
        cols = [""]
        cols2 = []
        for i in range(n):
            cols.append(f"PC{i + 1}")
            cols2.append(f"PC{i + 1}")
        df.columns = pd.Index(cols)
        for file in os.listdir(dir_temp):
            if file.startswith("vcf2gwas_geno_pca"):
                os.remove(os.path.join(dir_temp, file))
        df.to_csv(f"{name}.csv", index=False)
        return cols2

    @staticmethod
    def read_plink_samples(prefix: str, source_format: str = "bfile") -> list[str]:
        """Read sample IIDs from a PLINK1 .fam or PLINK2 .psam file."""
        if source_format == "pgen":
            psam_path = f"{prefix}.psam"
            with open(psam_path, encoding="utf-8", errors="replace") as fh:
                lines = [ln.strip() for ln in fh if ln.strip()]
            if not lines:
                return []
            if lines[0].startswith("#") or "IID" in lines[0].split():
                header = [c.lstrip("#") for c in lines[0].split()]
                iid_idx = header.index("IID") if "IID" in header else (1 if len(header) > 1 else 0)
                return [ln.split()[iid_idx] for ln in lines[1:] if len(ln.split()) > iid_idx]
            return [ln.split()[1] if len(ln.split()) > 1 else ln.split()[0] for ln in lines]

        fam_path = f"{prefix}.fam"
        with open(fam_path, encoding="utf-8", errors="replace") as fh:
            samples: list[str] = []
            for ln in fh:
                parts = ln.strip().split()
                if not parts:
                    continue
                samples.append(parts[1] if len(parts) > 1 else parts[0])
        return samples

    @staticmethod
    def pca_from_bfile(
        bfile_prefix: str,
        n: int,
        memory: int,
        threads: int,
        chrom: int,
        dir_temp: str,
    ) -> list[str]:
        """Extract genotype principal components directly from a PLINK1 BED fileset."""
        name = os.path.join(dir_temp, "vcf2gwas_geno_pca")
        cmd = [
            "plink",
            "--pca",
            str(n),
            "--bfile",
            bfile_prefix,
            "--mind",
            "1",
            "--out",
            name,
            "--allow-no-sex",
            "--allow-extra-chr",
            "--memory",
            str(memory),
            "--threads",
            str(threads),
        ]
        if chrom > 24:
            cmd.extend(["--chr-set", str(min(chrom, 95))])

        do_pca = subprocess.run(cmd, stdout=subprocess.PIPE, text=True)
        do_pca.check_returncode()

        df = pd.read_csv(f"{name}.eigenvec", header=None, sep=r"\s+")
        while len(df.columns) > n + 1:
            df = df.drop(df.columns[0], axis=1)
        cols = [""] + [f"PC{i + 1}" for i in range(n)]
        cols2 = [f"PC{i + 1}" for i in range(n)]
        df.columns = pd.Index(cols)
        for file in os.listdir(dir_temp):
            if file.startswith("vcf2gwas_geno_pca"):
                os.remove(os.path.join(dir_temp, file))
        df.to_csv(f"{name}.csv", index=False)
        return cols2


class Converter:
    """Functions for compressing, indexing, filtering, and converting genotype files."""

    @staticmethod
    def compress_snp_file(snp_file: str) -> str:
        """Compress VCF file with bgzip via bcftools."""
        process = subprocess.run(["bcftools", "view", snp_file, "-Oz", "-o", f"{snp_file}.gz"])
        process.check_returncode()
        return f"{snp_file}.gz"

    @staticmethod
    def index_vcf(snp_file: str, quiet: bool = False) -> None:
        """Index (and sort if needed) a compressed VCF file."""
        process = subprocess.run(["bcftools", "index", "-f", snp_file])
        if process.returncode != 0:
            if not quiet:
                print("VCF unsorted \nSorting..")
            proc_sort = subprocess.run(["bcftools", "sort", snp_file, "-Oz", "-o", snp_file])
            proc_sort.check_returncode()
            proc_idx = subprocess.run(["bcftools", "index", "-f", snp_file])
            proc_idx.check_returncode()

    @staticmethod
    def check_chrom_exemption(ls_set: Iterable[str]) -> int:
        """Compute maximum numeric chromosome index or chromosome count."""
        nr_list: list[int] = []
        for item in ls_set:
            digits: list[str | None] = [None] * len(item)
            m = 0
            for char in item:
                if char.isdigit():
                    current = digits[m]
                    digits[m] = char if current is None else current + char
                else:
                    m += 1
            nr_list.extend(int(part) for part in digits if part is not None)

        ls_list = list(ls_set)
        l = len(ls_list)
        l2 = max(nr_list) if nr_list else 0
        return l if l >= l2 else l2

    @staticmethod
    def set_chrom(snp_file: str, switch: bool = True) -> tuple[int, set[str]]:
        """Extract chromosome set and effective chromosome count from VCF."""
        out = subprocess.run(["bcftools", "query", "-f", "%CHROM\n", snp_file], stdout=subprocess.PIPE, text=True)
        out.check_returncode()
        ls_set = set(out.stdout.split())
        length = Converter.check_chrom_exemption(ls_set)
        if switch:
            try:
                print(f'Chromosomes: {listtostring(sorted(ls_set), ", ")}')
            except Exception:
                pass
        return length, ls_set

    @staticmethod
    def check_chrom(snp_file: str, chr: Sequence[str] | None) -> tuple[list[str], int]:
        """Validate requested chromosomes against VCF chromosomes."""
        out = subprocess.run(["bcftools", "query", "-f", "%CHROM\n", snp_file], stdout=subprocess.PIPE, text=True)
        out.check_returncode()
        ls_set = set(out.stdout.split())

        if chr != None:
            chr_list = list(dict.fromkeys(chr))
            chr_set = set(chr_list)
            chr_num = len(chr_list)
            if not chr_set.issubset(ls_set):
                raise ValueError("Please provide the chromosomes in the same format as in the VCF file")
        else:
            chr_list = sorted(ls_set)
            chr_num = len(ls_set)

        return chr_list, chr_num

    @staticmethod
    def count_variants_vcf(vcf_path: str) -> int | None:
        """Count variants in a real VCF/VCF.GZ file, or return None for mock placeholders."""
        if not os.path.isfile(vcf_path):
            return None
        with open(vcf_path, "rb") as fh:
            magic = fh.read(2)
        is_gzip = magic == b"\x1f\x8b"
        is_plain_vcf = magic.startswith(b"#")
        if not is_gzip and not is_plain_vcf:
            return None

        if os.path.isfile(f"{vcf_path}.csi") or os.path.isfile(f"{vcf_path}.tbi"):
            try:
                proc = subprocess.run(
                    ["bcftools", "index", "-n", vcf_path],
                    capture_output=True,
                    text=True,
                )
                if proc.returncode == 0 and proc.stdout.strip().isdigit():
                    return int(proc.stdout.strip())
            except Exception:
                pass

        opener = gzip.open if is_gzip else open
        try:
            count = 0
            with opener(vcf_path, "rt", errors="replace") as txt_fh:
                for line in txt_fh:
                    if line and not line.startswith("#"):
                        count += 1
            return count
        except Exception:
            return None

    @staticmethod
    def count_plink_bed(prefix: str) -> tuple[int | None, int | None]:
        """Return (n_variants, n_samples) from PLINK .bim and .fam files if present."""
        bim_path = f"{prefix}.bim"
        fam_path = f"{prefix}.fam"
        n_vars: int | None = None
        n_samples: int | None = None
        if os.path.isfile(bim_path):
            with open(bim_path) as fh:
                n_vars = sum(1 for line in fh if line.strip())
        if os.path.isfile(fam_path):
            with open(fam_path) as fh:
                n_samples = sum(1 for line in fh if line.strip())
        return n_vars, n_samples

    @staticmethod
    def filter_snps(min_af: float, subset: str, subset2: str, chr: str | None) -> None:
        """Filter biallelic SNPs above minimum minor allele frequency via bcftools."""
        cmd = ["bcftools", "view"]
        if chr is not None:
            cmd.extend(["-r", chr])
        cmd.extend(["-m2", "-M2", "-v", "snps", "-q", f"{min_af}:minor", subset, "-Oz", "-o", subset2])
        _run_subprocess(cmd, "bcftools view")

    @staticmethod
    def make_bed(
        subset2: str,
        chrom: int,
        memory: int,
        threads: int,
        list1: Sequence[str],
        sex_file: str | None = None,
        split_par: str | None = None,
        geno: float | None = None,
        mind: float | None = None,
        hwe: float | None = None,
    ) -> None:
        """Convert VCF file to PLINK BED files via plink2."""
        if geno is not None and not (0.0 <= geno <= 1.0):
            raise ValueError(f"--geno missingness threshold must be between 0.0 and 1.0 (got {geno})")
        if mind is not None and not (0.0 <= mind <= 1.0):
            raise ValueError(f"--mind missingness threshold must be between 0.0 and 1.0 (got {mind})")
        if hwe is not None and not (0.0 < hwe <= 1.0):
            raise ValueError(f"--hwe p-value threshold must be in (0.0, 1.0] (got {hwe})")

        cmd = [
            "plink2",
            "--vcf",
            f"{subset2}.vcf.gz",
            "--make-bed",
            "--out",
            subset2,
            "--mind",
            str(mind) if mind is not None else "1",
            "--set-missing-var-ids",
            "@:#$r,$a",
            "--allow-extra-chr",
            "--double-id",
            "--memory",
            str(memory),
            "--threads",
            str(threads),
        ]
        if geno is not None:
            cmd.extend(["--geno", str(geno)])
        if hwe is not None:
            cmd.extend(["--hwe", str(hwe)])
        if chrom > 24:
            cmd.extend(["--chr-set", str(min(chrom, 95))])
        if sex_file:
            cmd.extend(["--update-sex", sex_file])
        if split_par:
            cmd.extend(["--split-par", split_par])

        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            stderr = (proc.stderr or "").strip()
            stdout = (proc.stdout or "").strip()
            detail = stderr or stdout or f"exit code {proc.returncode}"
            hint = ""
            if "no sex information" in detail.lower() or "--update-sex" in detail.lower():
                hint = (
                    "\nHint: Your VCF contains sex chromosomes (e.g., chrX/chrY). "
                    "Supply sample sex via '--sex-file <file>' (and optionally '--split-par b38' for human data), "
                    "or restrict to autosomes with '-chr'."
                )
            print(f"plink2 failed (exit code {proc.returncode}): {detail}{hint}", file=sys.stderr)
            proc.check_returncode()

    @staticmethod
    def read_plink_chroms(
        prefix: str,
        source_format: str = "bfile",
        chr_filter: Sequence[str] | None = None,
    ) -> tuple[list[str], int, int]:
        """Read chromosomes from .bim or .pvar and return (chr_list, chr_num, effective_chrom)."""
        chrom_set: set[str] = set()
        if source_format == "pgen":
            pvar_path = f"{prefix}.pvar"
            with open(pvar_path, encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    if not line or line.startswith("#"):
                        continue
                    chrom_set.add(line.split("\t", 1)[0].split()[0])
        else:
            bim_path = f"{prefix}.bim"
            with open(bim_path, encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    parts = line.strip().split()
                    if parts:
                        chrom_set.add(parts[0])

        if chr_filter is not None:
            chr_list = list(dict.fromkeys(chr_filter))
            if not set(chr_list).issubset(chrom_set):
                raise ValueError("Please provide the chromosomes in the same format as in the PLINK file")
        else:
            chr_list = sorted(chrom_set)
        eff_chrom = Converter.check_chrom_exemption(chr_list or chrom_set)
        return chr_list, len(chr_list), eff_chrom

    @staticmethod
    def prepare_plink_input(
        source_prefix: str,
        source_format: str,
        out_prefix: str,
        min_af: float = 0.0,
        chrom: int = 1,
        memory: int = 2000,
        threads: int = 1,
        chr_list: Sequence[str] | None = None,
        keep_samples: Sequence[str] | None = None,
        sex_file: str | None = None,
        split_par: str | None = None,
        geno: float | None = None,
        mind: float | None = None,
        hwe: float | None = None,
    ) -> None:
        """Filter/subset a PLINK1 (--bfile) or PLINK2 (--pgen) fileset into PLINK1 BED format."""
        if geno is not None and not (0.0 <= geno <= 1.0):
            raise ValueError(f"--geno missingness threshold must be between 0.0 and 1.0 (got {geno})")
        if mind is not None and not (0.0 <= mind <= 1.0):
            raise ValueError(f"--mind missingness threshold must be between 0.0 and 1.0 (got {mind})")
        if hwe is not None and not (0.0 < hwe <= 1.0):
            raise ValueError(f"--hwe p-value threshold must be in (0.0, 1.0] (got {hwe})")

        input_flag = "--pfile" if source_format == "pgen" else "--bfile"
        os.makedirs(os.path.dirname(out_prefix) or ".", exist_ok=True)
        cmd = [
            "plink2",
            input_flag,
            source_prefix,
            "--make-bed",
            "--out",
            out_prefix,
            "--mind",
            str(mind) if mind is not None else "1",
            "--allow-extra-chr",
            "--memory",
            str(memory),
            "--threads",
            str(threads),
        ]
        if min_af and min_af > 0.0:
            cmd.extend(["--maf", str(min_af)])
        if geno is not None:
            cmd.extend(["--geno", str(geno)])
        if hwe is not None:
            cmd.extend(["--hwe", str(hwe)])
        if chr_list:
            cmd.extend(["--chr", ",".join(str(c) for c in chr_list)])
        if chrom > 24:
            cmd.extend(["--chr-set", str(min(chrom, 95))])
        if sex_file:
            cmd.extend(["--update-sex", sex_file])
        if split_par:
            cmd.extend(["--split-par", split_par])

        keep_file: str | None = None
        if keep_samples is not None:
            keep_set = {str(s).strip() for s in keep_samples}
            keep_rows: list[tuple[str, str]] = []
            if source_format == "pgen":
                with open(f"{source_prefix}.psam", encoding="utf-8", errors="replace") as fh:
                    lines = [ln.strip() for ln in fh if ln.strip()]
                if lines and (lines[0].startswith("#") or "IID" in lines[0].split()):
                    hdr = [c.lstrip("#") for c in lines[0].split()]
                    iid_i = hdr.index("IID") if "IID" in hdr else (1 if len(hdr) > 1 else 0)
                    fid_i = hdr.index("FID") if "FID" in hdr else None
                    for ln in lines[1:]:
                        parts = ln.split()
                        if len(parts) > iid_i and parts[iid_i] in keep_set:
                            fid = parts[fid_i] if fid_i is not None and len(parts) > fid_i else parts[iid_i]
                            keep_rows.append((fid, parts[iid_i]))
                else:
                    for ln in lines:
                        parts = ln.split()
                        if len(parts) >= 2 and parts[1] in keep_set:
                            keep_rows.append((parts[0], parts[1]))
                        elif parts and parts[0] in keep_set:
                            keep_rows.append((parts[0], parts[0]))
            else:
                with open(f"{source_prefix}.fam", encoding="utf-8", errors="replace") as fh:
                    for ln in fh:
                        parts = ln.strip().split()
                        if len(parts) >= 2 and parts[1] in keep_set:
                            keep_rows.append((parts[0], parts[1]))
                        elif parts and parts[0] in keep_set:
                            keep_rows.append((parts[0], parts[0]))
            keep_file = f"{out_prefix}.keep.tmp"
            with open(keep_file, "w", encoding="utf-8") as fh:
                for fid, iid in keep_rows:
                    fh.write(f"{fid}\t{iid}\n")
            cmd.extend(["--keep", keep_file])

        try:
            proc = subprocess.run(cmd, capture_output=True, text=True)
            if proc.returncode != 0:
                stderr = (proc.stderr or "").strip()
                stdout = (proc.stdout or "").strip()
                detail = stderr or stdout or f"exit code {proc.returncode}"
                print(f"plink2 failed (exit code {proc.returncode}): {detail}", file=sys.stderr)
                proc.check_returncode()
        finally:
            if keep_file and os.path.exists(keep_file):
                try:
                    os.remove(keep_file)
                except OSError:
                    pass

    @staticmethod
    def remove_files(subset: str, File: str | None, subset2: str, snp_file: str) -> None:
        """Remove temporary intermediate genotype/subset files."""
        for target in (f"sub_{File}", f"{subset}.txt", f"{subset}.vcf.gz", f"{subset2}.vcf.gz"):
            try:
                os.remove(target)
            except OSError:
                pass

    @staticmethod
    def remove_covar(covar: str | None) -> None:
        """Remove temporary covariates file."""
        if covar != None:
            try:
                os.remove(f"sub_{covar}")
            except OSError:
                pass
