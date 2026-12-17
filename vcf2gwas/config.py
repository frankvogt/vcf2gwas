from __future__ import annotations

import argparse
import os
import time
from dataclasses import dataclass, field

from vcf2gwas.parsing import get_default_memory_mb, get_default_threads


@dataclass
class GwasConfig:
    """Typed configuration for running a vcf2gwas pipeline."""

    vcf: str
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
    clump_p1: float = 1e-4
    clump_r2: float = 0.5
    clump_kb: int = 250
    engine: str = "gemma"
    binary: bool = False
    plot_format: str = "png"
    html_report: bool = False
    resume: bool = False
    timestamp: str | None = None
    command_str: str = ""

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
        else:
            cmd_str = f"vcf2gwas -v {args.vcf}"
        return cls(
            vcf=args.vcf,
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
            clump_p1=args.clump_p1,
            clump_r2=args.clump_r2,
            clump_kb=args.clump_kb,
            engine=args.engine,
            binary=args.binary,
            plot_format=args.plot_format,
            html_report=args.html_report,
            resume=args.resume,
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
