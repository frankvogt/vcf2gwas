#!/usr/bin/env python

"""Compatibility facade re-exporting vcf2gwas utilities from modular submodules."""

from __future__ import annotations

import subprocess

from vcf2gwas.annotation import Summary
from vcf2gwas.checkpoint import CheckpointManager
from vcf2gwas.config import load_config_dict
from vcf2gwas.dimred import label_point, pca_calc, pheno_transformation, umap_calc
from vcf2gwas.engines import GemmaEngine, Plink2Engine, RegenieEngine, get_engine
from vcf2gwas.export import export_gwas_ssf
from vcf2gwas.gemma import Gemma
from vcf2gwas.locus import compute_lead_ld_r2, plot_locus_region, select_lead_snps
from vcf2gwas.io_utils import (
    Converter,
    Processing,
    check_files,
    check_files2,
    check_files3,
    concat_lists,
    flatten_list,
    listtostring,
    make_dir,
    pheno_switcher,
    pheno_switcher2,
    set_cols,
    set_model,
    set_n,
    set_pc_prefix,
)
from vcf2gwas.logging_utils import (
    Logger,
    change_model_dir_names,
    custom_warning,
    get_log_path,
    move_log,
    raise_error,
    raise_warning,
    runtime_format,
)
from vcf2gwas.pipeline import Starter, run_gwas, run_worker
from vcf2gwas.plotting import (
    _adjust_plot_texts,
    benjamini_hochberg,
    bslmm_diagnostics,
    compute_lambda_gc,
    configure_plot_style,
    fontsize,
    fontsize2,
    fontsize3,
    fontsize4,
    fontsize5,
    fontsize6,
    format_data,
    get_font_sizes,
    manh_plot,
    ppoints,
    qq_plot,
)
from vcf2gwas.postprocess import Bslmm, Lin_models, Post_analysis
from vcf2gwas.qc import QC
from vcf2gwas.report import generate_html_report
from vcf2gwas.subprocess_utils import _run_subprocess, check_external_tools
from vcf2gwas.validation import ValidationCheck, ValidationReport, validate_config

__all__ = [
    "Bslmm",
    "CheckpointManager",
    "Converter",
    "Gemma",
    "GemmaEngine",
    "Lin_models",
    "Logger",
    "Plink2Engine",
    "Post_analysis",
    "Processing",
    "QC",
    "RegenieEngine",
    "Starter",
    "Summary",
    "ValidationCheck",
    "ValidationReport",
    "_adjust_plot_texts",
    "_run_subprocess",
    "benjamini_hochberg",
    "bslmm_diagnostics",
    "change_model_dir_names",
    "check_external_tools",
    "check_files",
    "check_files2",
    "check_files3",
    "compute_lambda_gc",
    "compute_lead_ld_r2",
    "concat_lists",
    "configure_plot_style",
    "custom_warning",
    "export_gwas_ssf",
    "flatten_list",
    "fontsize",
    "fontsize2",
    "fontsize3",
    "fontsize4",
    "fontsize5",
    "fontsize6",
    "format_data",
    "generate_html_report",
    "get_engine",
    "get_font_sizes",
    "get_log_path",
    "label_point",
    "listtostring",
    "load_config_dict",
    "make_dir",
    "manh_plot",
    "move_log",
    "pca_calc",
    "pheno_switcher",
    "pheno_switcher2",
    "pheno_transformation",
    "plot_locus_region",
    "ppoints",
    "qq_plot",
    "raise_error",
    "raise_warning",
    "run_gwas",
    "run_worker",
    "runtime_format",
    "select_lead_snps",
    "set_cols",
    "set_model",
    "set_n",
    "set_pc_prefix",
    "subprocess",
    "umap_calc",
    "validate_config",
]
