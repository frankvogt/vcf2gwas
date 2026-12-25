#!/usr/bin/env python

"""
Copyright (C) 2021, Frank Vogt

This file is part of vcf2gwas.

vcf2gwas is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

vcf2gwas is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with vcf2gwas.  If not, see <https://www.gnu.org/licenses/>.
"""

from __future__ import annotations

import os
import shutil
import sys
import time

from vcf2gwas.config import GwasConfig
from vcf2gwas.install import main as installer
from vcf2gwas.parsing import Parser, set_version_number
from vcf2gwas.pipeline import run_gwas
from vcf2gwas.validation import validate_config

argvals = None


def main(timestamp: str, argvals: list[str] | None = argvals) -> int:
    version = set_version_number()
    raw_argv = list(sys.argv[1:]) if argvals is None else list(argvals)
    P = Parser(argvals)

    quiet = bool(P.set_quiet())
    if not quiet:
        print(f"\nvcf2gwas v{version} \n")
        print("Initialising..\n")

    geno = P.set_geno()
    if P.set_example() or geno == "test":
        out_dir = P.set_out_dir()
        if out_dir == os.getcwd() and not quiet:
            installer()
            input_base = "input"
        else:
            input_base = installer(target_dir=out_dir, quiet=quiet)
        vcf = os.path.join(input_base, "example.vcf.gz")
        pheno = os.path.join(input_base, "example.csv")
        test_argv = ["--timestamp", timestamp, "-v", vcf, "-pf", pheno, "-p", "1", "-lm"]
        if out_dir != os.getcwd():
            test_argv.extend(["-o", out_dir])
        if P.set_dry_run():
            test_argv.append("--dry-run")
        if P.set_verbose():
            test_argv.append("--verbose")
        if quiet:
            test_argv.append("--quiet")
        P = Parser(test_argv)
        raw_argv = test_argv

    lm = P.set_lm()
    lmm = P.set_lmm()
    covar = P.set_covar()
    engine = P.set_engine()
    if engine == "gemma" and lm is None and lmm is None and covar is not None:
        raise SyntaxError(
            "A covariate file can only be added with GEMMA when using the linear model ('-lm') or the linear mixed model ('-lmm')"
        )

    config = GwasConfig.from_namespace(P.args, timestamp=timestamp, raw_argv=raw_argv)
    if config.dry_run:
        report = validate_config(config)
        if not config.quiet:
            print(report.format_report())
        return 0 if report.ok else 1

    run_gwas(config)
    return 0


def run_main() -> None:
    timestamp = time.strftime("%Y%m%d_%H%M%S")
    try:
        sys.exit(main(timestamp))
    except KeyboardInterrupt:
        print("\nvcf2gwas interrupted")
        print("Cleaning up temporary files\n")
    finally:
        shutil.rmtree(f"_vcf2gwas_temp_{timestamp}", ignore_errors=True)


if __name__ == "__main__":
    run_main()
