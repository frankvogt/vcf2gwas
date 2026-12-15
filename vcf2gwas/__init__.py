"""vcf2gwas: Python API and CLI for comprehensive GWAS analysis using GEMMA."""

from __future__ import annotations

__version__ = "0.10.0"

from vcf2gwas.config import GwasConfig, GwasResult

__all__ = ["GwasConfig", "GwasResult", "__version__", "run_gwas"]


def run_gwas(config: GwasConfig) -> GwasResult:
    """Run the vcf2gwas pipeline with the given configuration."""
    from vcf2gwas.pipeline import run_gwas as _run_gwas

    return _run_gwas(config)
