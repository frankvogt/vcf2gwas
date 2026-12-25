"""vcf2gwas: Python API and CLI for comprehensive GWAS analysis."""

from __future__ import annotations

__version__ = "1.0.0"

from vcf2gwas.config import GwasConfig, GwasResult
from vcf2gwas.validation import ValidationCheck, ValidationReport, validate_config

__all__ = [
    "GwasConfig",
    "GwasResult",
    "ValidationCheck",
    "ValidationReport",
    "__version__",
    "run_gwas",
    "validate_config",
]


def run_gwas(config: GwasConfig) -> GwasResult:
    """Run the vcf2gwas pipeline with the given configuration."""
    from vcf2gwas.pipeline import run_gwas as _run_gwas

    return _run_gwas(config)
