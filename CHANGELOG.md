# Changelog

All notable changes to `vcf2gwas` are documented in this file.

## [1.1.0] - 2026-12-25

### Added
- **Rank-based Inverse Normal Transformation (`-t int`)**: Blom's rank-based INT for skewed/non-normal quantitative phenotypes (handles negatives, ties, `NA`s, and constant columns).
- **Direct PLINK1/PLINK2 input support (`--bfile`, `--pgen`)**: Run GWAS directly from `.bed/.bim/.fam` or `.pgen/.pvar/.psam` prefixes without a VCF file or `bcftools` (mutually exclusive with `-v/--vcf`, fully integrated with `--dry-run`, `--geno`/`--mind`/`--hwe`, `--geno-pca`, and `--resume`).
- **GEMMA SNP heritability ($h^2$ / PVE)**: Parses `## pve estimate` and `## se(pve)` from GEMMA LMM/BSLMM logs into `GwasResult.heritability`, `Summary_*.txt`, logs, and the HTML report.
- **Smart automatic LD clumping (`--clump-auto-min`, `--no-clump`)**: Automatically enables `plink --clump` when a phenotype has `>= 20` significant SNPs with at least one pair within `--clump-kb` (default `250 kb`). Disable with `--no-clump` or `--clump-auto-min 0`, or force with `--clump`.
- **LocusZoom-style regional association plots (`--locus-plot`, `--locus-window`, `--locus-max`)**: Generates regional LD-colored ($r^2$ bins) Manhattan plots with lead SNP highlighting and staggered gene-track subplots (when `-gf` is supplied) in `png`, `pdf`, or `svg`.
- **GWAS-SSF standardized summary statistics export (`--export-ssf`)**: Exports GWAS-Catalog-compatible `.ssf.tsv.gz` files and MD5-checksummed `-meta.yaml` sidecars for direct submission and meta-analysis.
- **Bioconda-ready recipe**: Updated `conda.recipe/meta.yaml` (PyPI sdist URL, `run_exports`, `extra.recipe-maintainers`, DOI identifier).

### Changed
- **HTML report enabled by default (`--no-html-report` to disable)**: Upgraded `report_*.html` into a rich, offline, self-contained interactive report featuring provenance/command & run configuration, warning banner for failed phenotypes or genomic inflation, QC sample/variant attrition funnel, per-phenotype summary table ($\lambda_{\text{GC}}$ badges, $h^2 \pm \text{SE}$, top hit, loci count), tabbed plot explorer (Manhattan, QQ, LocusZoom, QC, BSLMM) with click-to-zoom lightbox, searchable/sortable gene-annotated SNP table with CSV download, clumped loci tables, candidate gene overview tables, and SSF export links. (`--html-report` remains supported to override `html_report = false` in config files.)
- Updated package metadata to `1.1.0`.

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
