#!/usr/bin/env python

"""CLI compatibility shim for vcf2gwas.analysis (delegates to vcf2gwas.pipeline.run_worker)."""

from __future__ import annotations

import os
import sys
import time

from vcf2gwas.config import GwasConfig
from vcf2gwas.parsing import Parser
from vcf2gwas.pipeline import run_worker


def main(argv: list[str] | None = None) -> int:
    P = Parser(argv)
    raw_argv = list(sys.argv[1:]) if argv is None else list(argv)
    ts = P.set_timestamp() or time.strftime("%Y%m%d_%H%M%S")
    config = GwasConfig.from_namespace(P.args, timestamp=ts, raw_argv=raw_argv)
    worker_temp = os.path.join(config.output, f"_vcf2gwas_temp_{ts}")
    run_worker(config, worker_temp)
    return 0


if __name__ == "__main__":
    sys.exit(main())
