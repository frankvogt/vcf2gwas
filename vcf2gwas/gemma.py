from __future__ import annotations

import os
import subprocess
import sys
from collections.abc import Sequence
from typing import Any


class Gemma:
    """Wrapper functions for invoking GEMMA models and reading outputs."""

    @staticmethod
    def write_returncodes(code: str, pc_prefix: str, dir_temp: str | None) -> None:
        if dir_temp is None:
            return
        with open(os.path.join(dir_temp, f"vcf2gwas_process_report_{pc_prefix}.txt"), "a") as file:
            file.write(code)

    @staticmethod
    def read_gemma_ind(path: str, prefix: str) -> int:
        """Read analyzed individual count from GEMMA's .log.txt output."""
        log_file = os.path.join(path, f"{prefix}.log.txt")
        if not os.path.isfile(log_file):
            return 0
        with open(log_file) as file:
            for line in file:
                if line.startswith("## number of analyzed individuals"):
                    nums = [int(s) for s in line.split() if s.isdigit()]
                    if nums:
                        return nums[0]
        return 0

    @staticmethod
    def read_gemma_pve(path: str, prefix: str) -> tuple[float | None, float | None]:
        """Parse SNP heritability estimate (PVE) and SE from GEMMA's .log.txt output."""
        log_file = os.path.join(path, f"{prefix}.log.txt")
        if not os.path.isfile(log_file):
            return None, None
        pve: float | None = None
        se_pve: float | None = None
        with open(log_file, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                lower = line.lower().strip()
                if lower.startswith("## pve estimate") and "=" in line:
                    try:
                        pve = float(line.split("=", 1)[1].strip().split()[0])
                    except ValueError:
                        pass
                elif lower.startswith("## se(pve)") and "=" in line:
                    try:
                        se_pve = float(line.split("=", 1)[1].strip().split()[0])
                    except ValueError:
                        pass
        return pve, se_pve

    @staticmethod
    def write_gemma_ind(path: str, prefix: str, dir_temp: str | None) -> int:
        n = Gemma.read_gemma_ind(path, prefix)
        if dir_temp is not None:
            with open(os.path.join(dir_temp, "vcf2gwas_ind_gemma.txt"), "a") as file:
                file.write(f"{n}\n")
        with open(os.path.join(path, f"Summary_{prefix}.txt"), "a") as file:
            file.write(f"Individuals used for analysis by GEMMA: {n}\n")
        return n

    @staticmethod
    def _run_gemma_cmd(command: Sequence[str], Log: Any) -> subprocess.CompletedProcess[str]:
        quiet = bool(getattr(Log, "quiet", False))
        run_kwargs: dict[str, Any] = {"stderr": subprocess.PIPE, "text": True}
        if quiet:
            run_kwargs["stdout"] = subprocess.DEVNULL
        process = subprocess.run(list(command), **run_kwargs)
        if process.stderr:
            if not quiet or process.returncode != 0:
                print(process.stderr, file=sys.stderr, end="")
            if process.returncode != 0:
                Log.error_log(process.stderr.strip())
        return process

    @staticmethod
    def insert_N(N: Sequence[Any], command: list[str], x: int) -> list[str]:
        for n in reversed(N):
            command.insert(x, str(n))
        return command

    @staticmethod
    def rel_matrix(
        prefix: str,
        Log: Any,
        covar_file_name: str | None,
        pc_prefix: str,
        model: str = "-gk",
        n: str = "1",
    ) -> tuple[str | None, str]:
        """Compute relatedness matrix with GEMMA inside prefix's parent directory."""
        Log.print_log("Creating relatedness matrix..")
        out_dir = os.path.dirname(prefix) or "."
        out_name = os.path.basename(prefix)
        cmd = ["gemma", "-bfile", prefix, model, n]
        if covar_file_name != None:
            cmd.extend(["-c", covar_file_name])
        cmd.extend(["-o", out_name, "-outdir", out_dir])

        process = Gemma._run_gemma_cmd(cmd, Log)
        code = str(process.returncode)
        if code == "0":
            Log.print_log("Relatedness matrix created successfully")
        filename: str | None = f"{prefix}.cXX.txt" if n == "1" else None
        return filename, code

    @staticmethod
    def lm(
        prefix: str,
        prefix2: str,
        model: str,
        n: str,
        N: Sequence[Any],
        path: str,
        Log: Any,
        covar_file_name: str | None,
        pc_prefix: str,
        dir_temp: str | None,
    ) -> str:
        """Run GEMMA linear model."""
        Log.print_log("Calculating linear model..")
        if covar_file_name == None:
            command = ["gemma", "-bfile", prefix, model, n, "-n", "-o", prefix2, "-outdir", path]
        else:
            command = ["gemma", "-bfile", prefix, model, n, "-n", "-c", covar_file_name, "-o", prefix2, "-outdir", path]
        command = Gemma.insert_N(N, command, 6)
        process = Gemma._run_gemma_cmd(command, Log)
        code = str(process.returncode)
        Gemma.write_returncodes(code, pc_prefix, dir_temp)
        if code == "0":
            Gemma.write_gemma_ind(path, prefix2, dir_temp)
            Log.print_log("Linear model calculated successfully")
        return code

    @staticmethod
    def eigen(
        prefix: str,
        filename: str | None,
        model: str,
        Log: Any,
        pc_prefix: str,
        dir_temp: str | None,
    ) -> str:
        """Perform eigen-decomposition of relatedness matrix."""
        Log.print_log("Decomposing relatedness matrix..")
        out_dir = os.path.dirname(prefix) or "."
        out_name = os.path.basename(prefix)
        cmd = ["gemma", "-bfile", prefix]
        if filename is not None:
            cmd.extend(["-k", filename])
        cmd.extend([model, "-o", out_name, "-outdir", out_dir])
        process = Gemma._run_gemma_cmd(cmd, Log)
        code = str(process.returncode)
        Gemma.write_returncodes(code, pc_prefix, dir_temp)
        if code == "0":
            Log.print_log("Eigen-decomposition of relatedness matrix successful")
        return code

    @staticmethod
    def lmm(
        pca: float | None,
        prefix: str,
        prefix2: str,
        filename: str | None,
        filename2: str | None,
        model: str,
        n: str,
        N: Sequence[Any],
        path: str,
        Log: Any,
        covar_file_name: str | None,
        pc_prefix: str,
        dir_temp: str | None,
    ) -> str:
        """Run GEMMA linear mixed model."""
        Log.print_log("Calculating linear mixed model..")
        if covar_file_name == None:
            if pca != None:
                command = ["gemma", "-bfile", prefix, "-d", str(filename2), "-u", str(filename), model, n, "-n", "-o", prefix2, "-outdir", path]
                command = Gemma.insert_N(N, command, 10)
            else:
                command = ["gemma", "-bfile", prefix, "-k", str(filename), model, n, "-n", "-o", prefix2, "-outdir", path]
                command = Gemma.insert_N(N, command, 8)
        else:
            if pca != None:
                command = ["gemma", "-bfile", prefix, "-d", str(filename2), "-u", str(filename), model, n, "-n", "-c", covar_file_name, "-o", prefix2, "-outdir", path]
                command = Gemma.insert_N(N, command, 10)
            else:
                command = ["gemma", "-bfile", prefix, "-k", str(filename), model, n, "-n", "-c", covar_file_name, "-o", prefix2, "-outdir", path]
                command = Gemma.insert_N(N, command, 8)
        process = Gemma._run_gemma_cmd(command, Log)
        code = str(process.returncode)
        Gemma.write_returncodes(code, pc_prefix, dir_temp)
        if code == "0":
            Gemma.write_gemma_ind(path, prefix2, dir_temp)
            Log.print_log("Linear mixed model calculated successfully")
        return code

    @staticmethod
    def bslmm(
        prefix: str,
        prefix2: str,
        model: str,
        n: str,
        N: Sequence[Any],
        path: str,
        Log: Any,
        burn: str,
        sampling: str,
        snpmax: str,
        pc_prefix: str,
        dir_temp: str | None,
    ) -> str:
        """Run GEMMA Bayesian Sparse Linear Mixed Model."""
        Log.print_log("Calculating bayesian sparse linear mixed model..")
        command = [
            "gemma",
            "-bfile",
            prefix,
            model,
            n,
            "-n",
            "-w",
            str(burn),
            "-s",
            str(sampling),
            "-smax",
            str(snpmax),
            "-o",
            prefix2,
            "-outdir",
            path,
        ]
        command = Gemma.insert_N(N, command, 6)
        process = Gemma._run_gemma_cmd(command, Log)
        code = str(process.returncode)
        Gemma.write_returncodes(code, pc_prefix, dir_temp)
        if code == "0":
            Gemma.write_gemma_ind(path, prefix2, dir_temp)
            Log.print_log("Bayesian sparse linear mixed model calculated successfully")
        return code

    @staticmethod
    def run_gemma(
        prefix: str,
        prefix2: str,
        model: str | None,
        n: str | None,
        N: Sequence[Any],
        path: str | None,
        Log: Any,
        filename: str | None,
        filename2: str | None,
        pca: float | None,
        covar_file_name: str | None,
        i: str,
        i_list2: list[str],
        burn: str,
        sampling: str,
        snpmax: str,
        pc_prefix: str,
        dir_temp: str | None,
    ) -> str:
        """Dispatch GEMMA execution based on selected model."""
        Log.print_log(f"Starting with {i} analysis..")
        if model not in ("-gk", "-eigen"):
            Log.print_log(f"Output will be saved in {path}/")

        if model == "-lm" and n is not None and path is not None:
            code = Gemma.lm(prefix, prefix2, model, n, N, path, Log, covar_file_name, pc_prefix, dir_temp)
        elif model == "-gk" and n is not None:
            _f, code = Gemma.rel_matrix(prefix, Log, covar_file_name, pc_prefix, model, n)
            Gemma.write_returncodes(code, pc_prefix, dir_temp)
        elif model == "-eigen":
            if filename != None:
                Log.print_log("Reading relatedness matrix..")
            code = Gemma.eigen(prefix, filename, model, Log, pc_prefix, dir_temp)
        elif model == "-lmm" and n is not None and path is not None:
            if filename != None:
                if pca != None:
                    Log.print_log("Reading eigenvalues and eigenvectors..")
                else:
                    Log.print_log("Reading relatedness matrix..")
            code = Gemma.lmm(pca, prefix, prefix2, filename, filename2, model, n, N, path, Log, covar_file_name, pc_prefix, dir_temp)
        elif model == "-bslmm" and n is not None and path is not None:
            code = Gemma.bslmm(prefix, prefix2, model, n, N, path, Log, burn, sampling, snpmax, pc_prefix, dir_temp)
        else:
            Log.print_log("No model was chosen!")
            code = "0"

        if code == "0":
            Log.print_log(f"GEMMA executed successfully on {i}")
        elif dir_temp is not None:
            with open(os.path.join(dir_temp, "vcf2gwas_gemma_fail.txt"), "a") as file:
                file.write(f"{i}\n")
        return code
