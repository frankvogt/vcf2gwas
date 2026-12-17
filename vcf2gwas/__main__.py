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

argvals = None


def main(timestamp: str, argvals: list[str] | None = argvals) -> int:
    version = set_version_number()
    print(f"\nvcf2gwas v{version} \n")
    print("Initialising..\n")

    raw_argv = list(sys.argv[1:]) if argvals is None else list(argvals)
    P = Parser(argvals)

    geno = P.set_geno()
    if geno == "test":
        installer()
        vcf = os.path.join("input", "example.vcf.gz")
        pheno = os.path.join("input", "example.csv")
        test_argv = ["--timestamp", timestamp, "-v", vcf, "-pf", pheno, "-p", "1", "-lm"]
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
