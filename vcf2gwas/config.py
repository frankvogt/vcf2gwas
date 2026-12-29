from __future__ import annotations

import argparse
import json
import os
import sys
import time
from dataclasses import dataclass, field, fields
from typing import Any

from vcf2gwas.parsing import get_default_memory_mb, get_default_threads

_LIST_FIELDS = {"pfile", "pheno", "covar", "genefile", "chromosome"}
_KEY_ALIASES = {
    "config": "config_file",
    "pca": "PCA",
    "umap": "UMAP",
}


def load_config_dict(path: str) -> dict[str, Any]:
    """Load and validate a vcf2gwas configuration dictionary from TOML, JSON, or YAML."""
    if not os.path.isfile(path):
        raise FileNotFoundError(f"Configuration file not found: {path}")

    lower = path.lower()
    raw: Any
    if lower.endswith(".toml"):
        if sys.version_info >= (3, 11):
            import tomllib

            toml_mod: Any = tomllib
        else:
            try:
                import tomli

                toml_mod = tomli
            except ImportError as exc:
                raise ImportError(
                    "Reading .toml configuration files on Python <3.11 requires 'tomli' (`pip install tomli`)."
                ) from exc
        with open(path, "rb") as fh:
            raw = toml_mod.load(fh)
    elif lower.endswith(".json"):
        with open(path, encoding="utf-8") as fh:
            raw = json.load(fh)
    elif lower.endswith((".yaml", ".yml")):
        try:
            import yaml
        except ImportError as exc:
            raise ImportError(
                "Reading YAML configuration files requires PyYAML (`pip install pyyaml`)."
            ) from exc
        with open(path, encoding="utf-8") as fh:
            raw = yaml.safe_load(fh)
    else:
        raise ValueError(
            f"Unsupported configuration format for '{path}'. Use .toml, .json, or .yaml/.yml."
        )

    if not isinstance(raw, dict):
        raise ValueError(f"Configuration file '{path}' must decode to a mapping/table.")

    section = raw.get("vcf2gwas")
    if isinstance(section, dict) and len(raw) == 1:
        raw = section
    elif isinstance(section, dict):
        merged = {k: v for k, v in raw.items() if k != "vcf2gwas"}
        merged.update(section)
        raw = merged

    valid_fields = {f.name for f in fields(GwasConfig)}
    normalized: dict[str, Any] = {}
    unknown: list[str] = []
    for raw_key, val in raw.items():
        key = str(raw_key).strip().replace("-", "_")
        key = _KEY_ALIASES.get(key.lower(), key)
        if key not in valid_fields:
            unknown.append(str(raw_key))
            continue
        if key in _LIST_FIELDS and val is not None:
            if isinstance(val, (list, tuple)):
                normalized[key] = [str(item) for item in val]
            else:
                normalized[key] = [str(val)]
        else:
            normalized[key] = val

    if unknown:
        raise ValueError(
            f"Unknown configuration key(s) in '{path}': {', '.join(sorted(unknown))}"
        )
    return normalized


@dataclass
class GwasConfig:
    """Typed configuration for running a vcf2gwas pipeline."""

    vcf: str = ""
    bfile: str | None = None
    pgen: str | None = None
    pfile: list[str] | None = None
    cfile: str | None = None
    pheno: list[str] | None = None
    covar: list[str] | None = None
    genefile: list[str] | None = None
    genethresh: int = 100000
    minaf: float = 0.01
    chromosome: list[str] | None = None
    topsnp: int = 15
    memory: int = field(default_factory=get_default_memory_mb)
    threads: int = field(default_factory=get_default_threads)
    relmatrix: str | None = None
    PCA: int | None = None
    UMAP: int | None = None
    umapmetric: str = "euclidean"
    transform: str | None = None
    kcpca: float | None = None
    sigval: float | None = None
    correction: str = "bonferroni"
    sex_file: str | None = None
    split_par: str | None = None
    burn: int = 100000
    sampling: int = 1000000
    snpmax: int = 300
    fontsize: int = 26
    output: str = field(default_factory=os.getcwd)
    lm: int | None = None
    gk: int | None = None
    eigen: bool = False
    lmm: int | None = None
    bslmm: int | None = None
    allphenotypes: bool = False
    allcovariates: bool = False
    ascovariate: bool = False
    multi: bool = False
    nolabel: bool = False
    noqc: bool = False
    noplot: bool = False
    seed: bool = False
    retain: bool = False
    geno_pca: int | None = None
    geno: float | None = None
    mind: float | None = None
    hwe: float | None = None
    suggestive: float | None = None
    clump: bool = False
    no_clump: bool = False
    clump_auto_min: int = 20
    clump_p1: float = 1e-4
    clump_r2: float = 0.5
    clump_kb: int = 250
    locus_plot: bool = False
    locus_window: int = 250
    locus_max: int = 5
    export_ssf: bool = False
    engine: str = "gemma"
    binary: bool = False
    plot_format: str = "png"
    html_report: bool = True
    resume: bool = False
    config_file: str | None = None
    dry_run: bool = False
    verbose: bool = False
    quiet: bool = False
    timestamp: str | None = None
    command_str: str = ""

    @classmethod
    def from_file(cls, path: str, **overrides: Any) -> GwasConfig:
        """Build a GwasConfig from a .toml, .json, or .yaml/.yml file with optional overrides."""
        data = load_config_dict(path)
        for key, val in overrides.items():
            if val is not None:
                data[key] = val
        if not (data.get("vcf") or data.get("bfile") or data.get("pgen")):
            raise ValueError(
                f"Configuration file '{path}' must specify a genotype input ('vcf', 'bfile', or 'pgen')."
            )
        data["config_file"] = path
        if not data.get("command_str"):
            data["command_str"] = f"vcf2gwas --config {path}"
        return cls(**data)

    @classmethod
    def from_namespace(
        cls,
        args: argparse.Namespace,
        timestamp: str | None = None,
        raw_argv: list[str] | None = None,
    ) -> GwasConfig:
        """Build a GwasConfig from parsed argparse Namespace."""
        ts = timestamp or getattr(args, "timestamp", None) or time.strftime("%Y%m%d_%H%M%S")
        if raw_argv is not None:
            cmd_str = "vcf2gwas " + " ".join(raw_argv)
        elif args.vcf:
            cmd_str = f"vcf2gwas -v {args.vcf}"
        elif getattr(args, "bfile", None):
            cmd_str = f"vcf2gwas --bfile {args.bfile}"
        elif getattr(args, "pgen", None):
            cmd_str = f"vcf2gwas --pgen {args.pgen}"
        else:
            cmd_str = "vcf2gwas"
        html_rep = False if getattr(args, "no_html_report", False) else bool(
            True if getattr(args, "html_report", None) is None else args.html_report
        )
        return cls(
            vcf=args.vcf or "",
            bfile=getattr(args, "bfile", None),
            pgen=getattr(args, "pgen", None),
            pfile=list(args.pfile) if args.pfile is not None else None,
            cfile=args.cfile,
            pheno=list(args.pheno) if args.pheno is not None else None,
            covar=list(args.covar) if args.covar is not None else None,
            genefile=list(args.genefile) if args.genefile is not None else None,
            genethresh=args.genethresh,
            minaf=args.minaf,
            chromosome=list(args.chromosome) if args.chromosome is not None else None,
            topsnp=args.topsnp,
            memory=args.memory,
            threads=args.threads,
            relmatrix=args.relmatrix,
            PCA=args.PCA,
            UMAP=args.UMAP,
            umapmetric=args.umapmetric,
            transform=args.transform,
            kcpca=args.kcpca,
            sigval=args.sigval,
            correction=args.correction,
            sex_file=args.sex_file,
            split_par=args.split_par,
            burn=args.burn,
            sampling=args.sampling,
            snpmax=args.snpmax,
            fontsize=args.fontsize,
            output=args.output,
            lm=args.lm,
            gk=args.gk,
            eigen=args.eigen,
            lmm=args.lmm,
            bslmm=args.bslmm,
            allphenotypes=args.allphenotypes,
            allcovariates=args.allcovariates,
            ascovariate=args.ascovariate,
            multi=args.multi,
            nolabel=args.nolabel,
            noqc=args.noqc,
            noplot=args.noplot,
            seed=args.seed,
            retain=args.retain,
            geno_pca=args.geno_pca,
            geno=args.geno,
            mind=args.mind,
            hwe=args.hwe,
            suggestive=args.suggestive,
            clump=args.clump,
            no_clump=getattr(args, "no_clump", False),
            clump_auto_min=getattr(args, "clump_auto_min", 20),
            clump_p1=args.clump_p1,
            clump_r2=args.clump_r2,
            clump_kb=args.clump_kb,
            locus_plot=getattr(args, "locus_plot", False),
            locus_window=getattr(args, "locus_window", 250),
            locus_max=getattr(args, "locus_max", 5),
            export_ssf=getattr(args, "export_ssf", False),
            engine=args.engine,
            binary=args.binary,
            plot_format=args.plot_format,
            html_report=html_rep,
            resume=args.resume,
            config_file=getattr(args, "config", None),
            dry_run=getattr(args, "dry_run", False),
            verbose=getattr(args, "verbose", False),
            quiet=getattr(args, "quiet", False),
            timestamp=ts,
            command_str=cmd_str,
        )


@dataclass
class WorkerResult:
    """Structured result from a single phenotype-file analysis worker."""

    return_codes: list[str] = field(default_factory=list)
    ind_count: int | None = None
    gemma_ind_counts: list[int] = field(default_factory=list)
    snp_total_counts: list[int] = field(default_factory=list)
    snp_sig_counts: list[int] = field(default_factory=list)
    sig_levels: list[str] = field(default_factory=list)
    summary_paths: list[str] = field(default_factory=list)
    failed_phenotypes: list[str] = field(default_factory=list)
    pheno_file: str | None = None
    error: str | None = None
    lambda_gc: dict[str, float] = field(default_factory=dict)
    clump_paths: list[str] = field(default_factory=list)
    plot_paths: list[str] = field(default_factory=list)
    heritability: dict[str, dict[str, float | None]] = field(default_factory=dict)
    locus_plots: list[str] = field(default_factory=list)
    ssf_paths: list[str] = field(default_factory=list)
    qc_counts: dict[str, int | None] = field(default_factory=dict)
    pheno_metrics: dict[str, dict[str, Any]] = field(default_factory=dict)
    auto_clumped: list[str] = field(default_factory=list)


@dataclass
class GwasResult:
    """Structured top-level result returned by run_gwas()."""

    output_dir: str
    model_dir: str
    log_file: str | None = None
    summary_dir: str | None = None
    snp_total: int | str = 0
    snp_sig: int | str = 0
    failed_phenotypes: list[str] = field(default_factory=list)
    worker_results: list[WorkerResult] = field(default_factory=list)
    runtime_seconds: float = 0.0
    engine: str = "gemma"
    lambda_gc: dict[str, float] = field(default_factory=dict)
    clump_files: list[str] = field(default_factory=list)
    html_report: str | None = None
    heritability: dict[str, dict[str, float | None]] = field(default_factory=dict)
    locus_plots: list[str] = field(default_factory=list)
    ssf_files: list[str] = field(default_factory=list)
