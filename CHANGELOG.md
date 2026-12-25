# Changelog

All notable changes to `vcf2gwas` are documented in this file.

## [1.0.0] - 2026-12-17

### Added
- Configuration file loading via `--config <file.toml|json|yaml>` and `GwasConfig.from_file()` (CLI flags override config values; optional list fields coalesce cleanly).
- Dedicated pre-flight validation API (`validate_config`, `ValidationReport`, `ValidationCheck`) and `--dry-run` CLI mode checking external binaries, file existence, VCF–phenotype–covariate sample overlap, phenotype variance/scale/binary coding, and chromosome naming consistency before execution.
- Cleaner `--example` CLI flag (keeping `-v test` as a backward-compatible alias) plus `--verbose` and `--quiet` console verbosity controls.
- Python API quickstart, `config.toml` template, and Troubleshooting / FAQ in `MANUAL.md` and `README.md`.

### Changed
- Removed legacy `vcf2gwas/README.pdf` binary and stopped copying `README.pdf`/`LICENSE` into the user's working directory during `--example` / `-v test`.
- Updated `install.py` to use `importlib.resources` and target `-o/--output` when provided.
- Updated package metadata to `1.0.0` (`Development Status :: 5 - Production/Stable`).

## [0.11.0] - 2026-12-15

### Added
- Pluggable GWAS backends via `--engine {gemma,plink2,regenie}` and `--binary` for logistic/Firth regression (`plink2 --glm`) and two-step whole-genome regression (`regenie`) with automatic `0`/`1` trait detection.
- Combined covariate CSV + genotype PCs via `--geno-pca <N>` (standalone or merged with `-cf <file.csv>`).
- Extended PLINK2 QC filters (`--geno`, `--mind`, `--hwe`) with before/after variant and sample count logging.
- Genomic inflation factor ($\lambda_{\text{GC}}$) calculation and QQ-plot annotation, `--suggestive` Manhattan lines, Benjamini-Hochberg `p_adj` columns in top/significant CSVs under `-cm fdr`, `--plot-format {png,pdf,svg}`, and optional LD clumping (`--clump`).
- GTF/GFF3/gzip support in `Summary.gff_converter` and vectorized `Overlapping gene` (`Distance = 0`) reporting alongside upstream/downstream genes.
- Offline interactive HTML reports (`--html-report`) and stage checkpointing (`--resume`).

## [0.10.0] - 2026-12-11

### Changed
- Decomposed monolithic `vcf2gwas/utils.py` into focused, PEP 484-typed modules (`config.py`, `pipeline.py`, `io_utils.py`, `qc.py`, `dimred.py`, `gemma.py`, `postprocess.py`, `annotation.py`, `plotting.py`, `logging_utils.py`, `subprocess_utils.py`) with `vcf2gwas/utils.py` preserved as a compatibility façade.
- Introduced the in-process Python API (`GwasConfig`, `GwasResult`, `run_gwas`) and eliminated 3-process CLI re-invocation and CWD temporary file pollution.
- Vectorized `Summary.gene_compare` via chromosome-grouped `numpy.searchsorted` and rasterized dense Manhattan/QQ scatter artists.

## [0.9.0] - 2026-12-09

### Fixed & Changed
- Migrated packaging to PEP 517/621 `pyproject.toml`, targeting Python 3.10–3.13, with modernized Conda recipe, multi-arch `micromamba` Docker builds, and GitHub Actions CI.
- Removed import-time `conda`/`pip` auto-installers and hardcoded `python3.9` calls; updated `pandas` >= 2.0, `seaborn` >= 0.12, and `adjustText` >= 0.8 API compatibility.
- Added Benjamini-Hochberg FDR correction (`-cm/--correction fdr`), sex chromosome flags (`--sex-file`, `--split-par`), BSLMM SNP count fix, and streamed `bcftools query` in `QC.geno_QC`.
