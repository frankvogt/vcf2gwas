#!/usr/bin/env python

"""CLI compatibility shim for vcf2gwas.starter (delegates to vcf2gwas.pipeline.run_gwas)."""

from __future__ import annotations

import sys
import time

from vcf2gwas.config import GwasConfig
from vcf2gwas.parsing import Parser
from vcf2gwas.pipeline import run_gwas


def main(argv: list[str] | None = None) -> int:
    P = Parser(argv)
    raw_argv = list(sys.argv[1:]) if argv is None else list(argv)
    ts = P.set_timestamp() or time.strftime("%Y%m%d_%H%M%S")
    config = GwasConfig.from_namespace(P.args, timestamp=ts, raw_argv=raw_argv)
    run_gwas(config)
    return 0


if __name__ == "__main__":
    sys.exit(main())
