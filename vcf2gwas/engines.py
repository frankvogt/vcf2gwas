from __future__ import annotations

import glob
import os
import shutil
import subprocess
import sys
from abc import ABC, abstractmethod
from collections.abc import Sequence
from typing import Any

import numpy as np
import pandas as pd

from vcf2gwas.gemma import Gemma


def _prepare_assoc_inputs(
    bfile_prefix: str,
    pheno_col_idx: int,
    covar_file_name: str | None,
    out_dir: str,
    file_prefix: str,
    sep: str = "\t",
) -> tuple[str, str | None, bool]:
    """Write phenotype and optional covariate files aligned to PLINK .fam order."""
    fam_path = f"{bfile_prefix}.fam"
    fam = pd.read_csv(fam_path, sep=r"\s+", header=None, dtype=str)
    target_col = 4 + max(1, pheno_col_idx)
    if target_col >= fam.shape[1]:
        target_col = 5 if fam.shape[1] > 5 else fam.shape[1] - 1

    pheno_vals = fam.iloc[:, target_col].fillna("NA")
    pheno_df = pd.DataFrame(
        {
            "#FID" if sep == "\t" else "FID": fam.iloc[:, 0],
            "IID": fam.iloc[:, 1],
            "PHENO": pheno_vals,
        }
    )
    os.makedirs(out_dir, exist_ok=True)
    pheno_tsv = os.path.join(out_dir, f"{file_prefix}.pheno.tsv")
    pheno_df.to_csv(pheno_tsv, sep=sep, index=False, na_rep="NA")

    numeric_vals = pd.to_numeric(pheno_vals, errors="coerce").dropna().unique()
    is_zero_one = len(numeric_vals) > 0 and set(numeric_vals.tolist()).issubset({0.0, 1.0})

    covar_tsv: str | None = None
    if covar_file_name is not None and os.path.isfile(covar_file_name):
        cov_raw = pd.read_csv(covar_file_name, sep=r"\s+", header=None, dtype=str)
        if cov_raw.shape[1] > 1 and len(cov_raw) == len(fam):
            cov_cols = cov_raw.iloc[:, 1:].copy()
            cov_cols.columns = pd.Index([f"COV{i + 1}" for i in range(cov_cols.shape[1])])
            cov_out = pd.concat(
                [
                    pd.DataFrame(
                        {
                            "#FID" if sep == "\t" else "FID": fam.iloc[:, 0].values,
                            "IID": fam.iloc[:, 1].values,
                        }
                    ),
                    cov_cols.reset_index(drop=True),
                ],
                axis=1,
            )
            covar_tsv = os.path.join(out_dir, f"{file_prefix}.covar.tsv")
            cov_out.to_csv(covar_tsv, sep=sep, index=False, na_rep="NA")

    return pheno_tsv, covar_tsv, is_zero_one


def _record_assoc_ind_count(path: str, prefix2: str, n_obs: int, dir_temp: str | None) -> None:
    if dir_temp is not None:
        with open(os.path.join(dir_temp, "vcf2gwas_ind_gemma.txt"), "a") as fh:
            fh.write(f"{n_obs}\n")
    with open(os.path.join(path, f"Summary_{prefix2}.txt"), "a") as fh:
        fh.write(f"Individuals used for analysis: {n_obs}\n")


def _surface_proc_error(proc: subprocess.CompletedProcess[str], tool_name: str, Log: Any) -> None:
    """Log and print stderr (or stdout when stderr is empty) on subprocess failure."""
    detail = (proc.stderr or "").strip() or (proc.stdout or "").strip()
    if detail:
        msg = f"{tool_name} failed (exit code {proc.returncode}):\n{detail}"
        Log.error_log(msg)
        print(msg, file=sys.stderr)


class GwasEngine(ABC):
    """Abstract interface for GWAS association backends."""

    name: str
    required_binary: str

    def validate_binary(self) -> str:
        """Ensure required CLI executable is on PATH, raising FileNotFoundError otherwise."""
        resolved = shutil.which(self.required_binary)
        if resolved is None:
            raise FileNotFoundError(
                f"Required binary '{self.required_binary}' for --engine {self.name} was not found on PATH. "
                f"Install it via conda/mamba (e.g. `mamba install -c bioconda {self.required_binary}`)."
            )
        return resolved

    @abstractmethod
    def run_association(
        self,
        *,
        bfile_prefix: str,
        prefix2: str,
        out_path: str,
        Log: Any,
        pheno_label: str,
        pheno_col_idx: int,
        covar_file_name: str | None,
        pc_prefix: str,
        dir_temp: str | None,
        memory: int,
        threads: int,
        chrom: int,
        binary: bool = False,
        model: str | None = None,
        n: str | None = None,
        N: Sequence[Any] = (),
        filename: str | None = None,
        filename2: str | None = None,
        pca: float | None = None,
        i_list2: list[str] | None = None,
        burn: str = "100000",
        sampling: str = "1000000",
        snpmax: str = "300",
    ) -> str:
        """Execute association test and produce {out_path}/{prefix2}.assoc.txt."""


class GemmaEngine(GwasEngine):
    """Default GEMMA GWAS association backend."""

    name = "gemma"
    required_binary = "gemma"

    def run_association(
        self,
        *,
        bfile_prefix: str,
        prefix2: str,
        out_path: str,
        Log: Any,
        pheno_label: str,
        pheno_col_idx: int,
        covar_file_name: str | None,
        pc_prefix: str,
        dir_temp: str | None,
        memory: int,
        threads: int,
        chrom: int,
        binary: bool = False,
        model: str | None = None,
        n: str | None = None,
        N: Sequence[Any] = (),
        filename: str | None = None,
        filename2: str | None = None,
        pca: float | None = None,
        i_list2: list[str] | None = None,
        burn: str = "100000",
        sampling: str = "1000000",
        snpmax: str = "300",
    ) -> str:
        return Gemma.run_gemma(
            bfile_prefix,
            prefix2,
            model,
            n,
            N,
            out_path,
            Log,
            filename,
            filename2,
            pca,
            covar_file_name,
            pheno_label,
            i_list2 if i_list2 is not None else [],
            burn,
            sampling,
            snpmax,
            pc_prefix,
            dir_temp,
        )


class Plink2Engine(GwasEngine):
    """PLINK2 --glm GWAS backend supporting linear and binary logistic/Firth regression."""

    name = "plink2"
    required_binary = "plink2"

    @staticmethod
    def normalize_glm_output(glm_path: str, assoc_out_path: str, binary: bool = False) -> int:
        """Convert PLINK2 .glm.{linear,logistic.hybrid,firth} output into GEMMA .assoc.txt schema."""
        df = pd.read_csv(glm_path, sep=r"\s+")
        if "TEST" in df.columns:
            add_df = df[df["TEST"] == "ADD"]
            if not add_df.empty:
                df = add_df.copy()

        chrom_col = "#CHROM" if "#CHROM" in df.columns else "CHROM"
        n_obs = int(pd.to_numeric(df["OBS_CT"], errors="coerce").max()) if "OBS_CT" in df.columns and not df.empty else 0

        if "BETA" in df.columns:
            beta_vals = pd.to_numeric(df["BETA"], errors="coerce")
        elif "OR" in df.columns:
            or_vals = pd.to_numeric(df["OR"], errors="coerce")
            beta_vals = np.log(np.where(or_vals > 0, or_vals, np.nan))
        else:
            beta_vals = pd.Series(np.nan, index=df.index)

        if "SE" in df.columns:
            se_vals = pd.to_numeric(df["SE"], errors="coerce")
        elif "LOG(OR)_SE" in df.columns:
            se_vals = pd.to_numeric(df["LOG(OR)_SE"], errors="coerce")
        else:
            se_vals = pd.Series(np.nan, index=df.index)

        a1 = df["A1"].astype(str) if "A1" in df.columns else pd.Series("N", index=df.index)
        if "REF" in df.columns and "ALT" in df.columns:
            ref = df["REF"].astype(str)
            alt = df["ALT"].astype(str)
            a0 = pd.Series(np.where(a1 == alt, ref, alt), index=df.index)
        elif "OMITTED" in df.columns:
            a0 = df["OMITTED"].astype(str)
        else:
            a0 = pd.Series("N", index=df.index)

        af_vals = (
            pd.to_numeric(df["A1_FREQ"], errors="coerce")
            if "A1_FREQ" in df.columns
            else pd.Series(np.nan, index=df.index)
        )
        p_vals = pd.to_numeric(df["P"], errors="coerce") if "P" in df.columns else pd.Series(np.nan, index=df.index)
        rs_vals = df["ID"].astype(str) if "ID" in df.columns else df[chrom_col].astype(str) + ":" + df["POS"].astype(str)

        out = pd.DataFrame(
            {
                "chr": df[chrom_col],
                "rs": rs_vals,
                "ps": df["POS"],
                "n_miss": 0,
                "allele1": a1,
                "allele0": a0,
                "af": af_vals,
                "beta": beta_vals,
                "se": se_vals,
                "p_wald": p_vals,
            }
        )
        out.to_csv(assoc_out_path, sep="\t", index=False)
        return n_obs

    def run_association(
        self,
        *,
        bfile_prefix: str,
        prefix2: str,
        out_path: str,
        Log: Any,
        pheno_label: str,
        pheno_col_idx: int,
        covar_file_name: str | None,
        pc_prefix: str,
        dir_temp: str | None,
        memory: int,
        threads: int,
        chrom: int,
        binary: bool = False,
        model: str | None = None,
        n: str | None = None,
        N: Sequence[Any] = (),
        filename: str | None = None,
        filename2: str | None = None,
        pca: float | None = None,
        i_list2: list[str] | None = None,
        burn: str = "100000",
        sampling: str = "1000000",
        snpmax: str = "300",
    ) -> str:
        self.validate_binary()
        pheno_tsv, covar_tsv, is_zero_one = _prepare_assoc_inputs(
            bfile_prefix, pheno_col_idx, covar_file_name, out_path, f"plink2_{prefix2}", sep="\t"
        )
        use_binary = binary or is_zero_one
        if is_zero_one and not binary:
            Log.print_log(
                f"Detected 0/1 binary phenotype values for {pheno_label}; "
                "enabling PLINK2 --1 logistic/Firth coding (pass --binary explicitly to treat as binary)"
            )
        Log.print_log(f"Starting with {pheno_label} analysis (PLINK2 --glm{' logistic/Firth' if use_binary else ' linear'})..")
        Log.print_log(f"Output will be saved in {out_path}/")

        raw_out = os.path.join(out_path, f"{prefix2}.plink2")

        cmd = [
            "plink2",
            "--bfile",
            bfile_prefix,
            "--pheno",
            pheno_tsv,
            "--pheno-name",
            "PHENO",
        ]
        if covar_tsv is not None:
            cmd.extend(["--covar", covar_tsv, "--covar-variance-standardize"])
        glm_opts = ["firth-fallback", "allow-no-covars", "hide-covar"] if use_binary else ["allow-no-covars", "hide-covar"]
        cmd.extend(["--glm", *glm_opts])
        if is_zero_one:
            cmd.append("--1")
        cmd.extend(
            [
                "--allow-extra-chr",
                "--out",
                raw_out,
                "--memory",
                str(memory),
                "--threads",
                str(threads),
            ]
        )
        if chrom > 24:
            cmd.extend(["--chr-set", str(min(chrom, 95))])

        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            _surface_proc_error(proc, "PLINK2", Log)

        code = str(proc.returncode)
        Gemma.write_returncodes(code, pc_prefix, dir_temp)
        if code == "0":
            candidates = [
                f"{raw_out}.PHENO.glm.logistic.hybrid",
                f"{raw_out}.PHENO.glm.logistic",
                f"{raw_out}.PHENO.glm.firth",
                f"{raw_out}.PHENO.glm.linear",
            ]
            glm_file = next((c for c in candidates if os.path.isfile(c)), None)
            if glm_file is None:
                matched = sorted(glob.glob(f"{raw_out}*.glm.*"))
                glm_file = matched[0] if matched else None
            if glm_file is None:
                Log.error_log(f"PLINK2 completed without producing a .glm output for {prefix2}")
                code = "1"
            else:
                assoc_out = os.path.join(out_path, f"{prefix2}.assoc.txt")
                n_obs = self.normalize_glm_output(glm_file, assoc_out, binary=use_binary)
                _record_assoc_ind_count(out_path, prefix2, n_obs, dir_temp)
                Log.print_log(f"PLINK2 executed successfully on {pheno_label}")

        if code != "0" and dir_temp is not None:
            with open(os.path.join(dir_temp, "vcf2gwas_gemma_fail.txt"), "a") as fh:
                fh.write(f"{pheno_label}\n")
        return code


class RegenieEngine(GwasEngine):
    """REGENIE two-step whole-genome GWAS backend for quantitative and binary traits."""

    name = "regenie"
    required_binary = "regenie"

    @staticmethod
    def normalize_regenie_output(regenie_path: str, assoc_out_path: str) -> int:
        """Convert REGENIE Step 2 output into GEMMA .assoc.txt schema."""
        df = pd.read_csv(regenie_path, sep=r"\s+")
        if "TEST" in df.columns:
            add_df = df[df["TEST"] == "ADD"]
            if not add_df.empty:
                df = add_df.copy()

        n_obs = int(pd.to_numeric(df["N"], errors="coerce").max()) if "N" in df.columns and not df.empty else 0
        log10p = pd.to_numeric(df["LOG10P"], errors="coerce") if "LOG10P" in df.columns else pd.Series(np.nan, index=df.index)
        with np.errstate(over="ignore", under="ignore"):
            p_vals = np.where(log10p.notna(), np.maximum(np.power(10.0, -log10p), np.finfo(float).tiny), np.nan)

        out = pd.DataFrame(
            {
                "chr": df["CHROM"],
                "rs": df["ID"].astype(str),
                "ps": df["GENPOS"],
                "n_miss": 0,
                "allele1": df["ALLELE1"].astype(str),
                "allele0": df["ALLELE0"].astype(str),
                "af": pd.to_numeric(df["A1FREQ"], errors="coerce") if "A1FREQ" in df.columns else np.nan,
                "beta": pd.to_numeric(df["BETA"], errors="coerce") if "BETA" in df.columns else np.nan,
                "se": pd.to_numeric(df["SE"], errors="coerce") if "SE" in df.columns else np.nan,
                "p_wald": p_vals,
            }
        )
        out.to_csv(assoc_out_path, sep="\t", index=False)
        return n_obs

    def run_association(
        self,
        *,
        bfile_prefix: str,
        prefix2: str,
        out_path: str,
        Log: Any,
        pheno_label: str,
        pheno_col_idx: int,
        covar_file_name: str | None,
        pc_prefix: str,
        dir_temp: str | None,
        memory: int,
        threads: int,
        chrom: int,
        binary: bool = False,
        model: str | None = None,
        n: str | None = None,
        N: Sequence[Any] = (),
        filename: str | None = None,
        filename2: str | None = None,
        pca: float | None = None,
        i_list2: list[str] | None = None,
        burn: str = "100000",
        sampling: str = "1000000",
        snpmax: str = "300",
    ) -> str:
        self.validate_binary()
        pheno_file, covar_file, is_zero_one = _prepare_assoc_inputs(
            bfile_prefix, pheno_col_idx, covar_file_name, out_path, f"regenie_{prefix2}", sep=" "
        )
        use_binary = binary or is_zero_one
        if is_zero_one and not binary:
            Log.print_log(
                f"Detected 0/1 binary phenotype values for {pheno_label}; "
                "enabling REGENIE --bt binary mode (pass --binary explicitly to treat as binary)"
            )
        Log.print_log(f"Starting with {pheno_label} analysis (REGENIE{' binary' if use_binary else ' quantitative'})..")
        Log.print_log(f"Output will be saved in {out_path}/")

        step1_out = os.path.join(out_path, f"{prefix2}.regenie_step1")
        step2_out = os.path.join(out_path, f"{prefix2}.regenie_step2")
        lowmem_prefix = os.path.join(out_path, f"{prefix2}.regenie_tmp")

        cmd1 = [
            "regenie",
            "--step",
            "1",
            "--bed",
            bfile_prefix,
            "--phenoFile",
            pheno_file,
            "--bsize",
            "1000",
            "--lowmem",
            "--lowmem-prefix",
            lowmem_prefix,
            "--out",
            step1_out,
            "--threads",
            str(threads),
        ]
        if covar_file is not None:
            cmd1.extend(["--covarFile", covar_file])
        if use_binary:
            cmd1.append("--bt")

        proc1 = subprocess.run(cmd1, capture_output=True, text=True)
        if proc1.returncode != 0:
            _surface_proc_error(proc1, "REGENIE step 1", Log)
            code = str(proc1.returncode)
            Gemma.write_returncodes(code, pc_prefix, dir_temp)
            if dir_temp is not None:
                with open(os.path.join(dir_temp, "vcf2gwas_gemma_fail.txt"), "a") as fh:
                    fh.write(f"{pheno_label}\n")
            return code

        cmd2 = [
            "regenie",
            "--step",
            "2",
            "--bed",
            bfile_prefix,
            "--phenoFile",
            pheno_file,
            "--bsize",
            "400",
            "--pred",
            f"{step1_out}_pred.list",
            "--out",
            step2_out,
            "--threads",
            str(threads),
        ]
        if covar_file is not None:
            cmd2.extend(["--covarFile", covar_file])
        if use_binary:
            cmd2.extend(["--bt", "--firth", "--approx"])

        proc2 = subprocess.run(cmd2, capture_output=True, text=True)
        if proc2.returncode != 0:
            _surface_proc_error(proc2, "REGENIE step 2", Log)

        code = str(proc2.returncode)
        Gemma.write_returncodes(code, pc_prefix, dir_temp)
        if code == "0":
            candidate = f"{step2_out}_PHENO.regenie"
            reg_file = candidate if os.path.isfile(candidate) else None
            if reg_file is None:
                matched = sorted(glob.glob(f"{step2_out}*.regenie"))
                reg_file = matched[0] if matched else None
            if reg_file is None:
                Log.error_log(f"REGENIE completed without producing a .regenie output for {prefix2}")
                code = "1"
            else:
                assoc_out = os.path.join(out_path, f"{prefix2}.assoc.txt")
                n_obs = self.normalize_regenie_output(reg_file, assoc_out)
                _record_assoc_ind_count(out_path, prefix2, n_obs, dir_temp)
                Log.print_log(f"REGENIE executed successfully on {pheno_label}")

        if code != "0" and dir_temp is not None:
            with open(os.path.join(dir_temp, "vcf2gwas_gemma_fail.txt"), "a") as fh:
                fh.write(f"{pheno_label}\n")
        return code


def get_engine(name: str) -> GwasEngine:
    """Return a GWAS association engine instance for `name`."""
    normalized = name.lower().strip()
    engines: dict[str, GwasEngine] = {
        "gemma": GemmaEngine(),
        "plink2": Plink2Engine(),
        "regenie": RegenieEngine(),
    }
    if normalized not in engines:
        raise ValueError(f"Unknown GWAS engine '{name}'. Supported engines: gemma, plink2, regenie.")
    return engines[normalized]
