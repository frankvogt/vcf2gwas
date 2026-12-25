# `vcf2gwas` CLI & Feature Test Commands

This guide provides copy-pasteable commands to manually test all major `vcf2gwas` features and options using the bundled datasets in `vcf2gwas/input/` and `files/Comparison/dataset/`.

> **Prerequisites:** Run from the repository root inside an environment with `vcf2gwas` (`pip install -e .`), `bcftools`, `plink`, `plink2`, and `gemma` installed (plus optional `regenie` for Section 8).

```bash
mkdir -p /tmp/vcf2gwas-tests
```

---

## 1. Automated Verification Suite (`ruff`, `mypy`, `pytest`)

**Lint, type-check, and run unit + integration tests:**
```bash
ruff check vcf2gwas tests
mypy vcf2gwas
MPLBACKEND=Agg pytest -v
```
Runs static checks and all unit/API tests, plus `test_end_to_end_example_lmm_fdr` automatically when `bcftools`, `plink`, `plink2`, and `gemma` are on `PATH`.

**Built-in installation smoke test (`--example` and legacy `-v test`):**
```bash
mkdir -p /tmp/vcf2gwas-tests/builtin_test
vcf2gwas --example -o /tmp/vcf2gwas-tests/builtin_test
ls -la /tmp/vcf2gwas-tests/builtin_test
```
Copies bundled example input files into `/tmp/vcf2gwas-tests/builtin_test/input/` (without leaving legacy `README.pdf` or `LICENSE` clutter in the directory) and runs a default GEMMA linear model (`-lm 1`) on `example.vcf.gz` / `example.csv`. (`vcf2gwas -v test` remains supported as a backward-compatible alias.)

---

## 2. GEMMA Models (`-lm`, `-lmm`, `-gk`, `-eigen`, `-bslmm`, `-KC`, `-multi`)

### 2.1 Linear Model (`-lm`) with Wald, LRT, and Score tests (`-lm 4`)
```bash
vcf2gwas \
  -v vcf2gwas/input/example_chrx.vcf.gz \
  -pf vcf2gwas/input/example_quant.csv -p trait_q2 \
  --sex-file vcf2gwas/input/example_sex.txt \
  -lm 4 -nq \
  -o /tmp/vcf2gwas-tests/gemma_lm4
```
Tests GEMMA linear regression outputting all three frequentist p-value columns (`p_wald`, `p_lrt`, `p_score`) along with Manhattan/QQ plots and $\lambda_{\text{GC}}$.

### 2.2 Univariate Linear Mixed Model (`-lmm`) with auto-computed kinship
```bash
vcf2gwas \
  -v vcf2gwas/input/example.vcf.gz \
  -pf vcf2gwas/input/example.csv -p 1 \
  -lmm -gf AT -nq \
  -o /tmp/vcf2gwas-tests/gemma_lmm
```
Standard GEMMA LMM on *A. thaliana* `avrRpm` with automatic relatedness matrix estimation and *A. thaliana* (`AT`) gene annotation.

### 2.3 Multivariate LMM (`-lmm --multi`) on multiple quantitative traits
```bash
vcf2gwas \
  -v files/Comparison/dataset/mouse_hs1940.vcf.gz \
  -pf files/Comparison/dataset/mouse_hs1940.csv -p CD8 -p MCH \
  -lmm --multi -nq \
  -o /tmp/vcf2gwas-tests/gemma_mv_lmm
```
Jointly models `CD8` and `MCH` across 1,940 related mouse samples in a multivariate GEMMA LMM.

### 2.4 Relatedness Matrix (`-gk`) + Eigen-Decomposition (`-eigen`) + PCA Kinship (`-KC`)
```bash
# Compute centered relatedness matrix
vcf2gwas \
  -v vcf2gwas/input/example_chrx.vcf.gz \
  --sex-file vcf2gwas/input/example_sex.txt \
  -gk 1 -nq \
  -o /tmp/vcf2gwas-tests/gemma_gk

# Run LMM using PCA-based kinship (-KC) instead of GEMMA -gk
vcf2gwas \
  -v vcf2gwas/input/example_chrx.vcf.gz \
  -pf vcf2gwas/input/example_quant.csv -p trait_q2 \
  --sex-file vcf2gwas/input/example_sex.txt \
  -lmm -KC 0.5 -nq \
  -o /tmp/vcf2gwas-tests/gemma_kcpca
```
Verifies standalone kinship estimation (`-gk`) and LD-pruned PCA kinship (`-KC`) without polluting the current working directory.

### 2.5 Bayesian Sparse Linear Mixed Model (`-bslmm`)
```bash
vcf2gwas \
  -v vcf2gwas/input/example_chrx.vcf.gz \
  -pf vcf2gwas/input/example_quant.csv -p trait_q2 \
  --sex-file vcf2gwas/input/example_sex.txt \
  -bslmm 1 -w 1000 -s 5000 -nq \
  -o /tmp/vcf2gwas-tests/gemma_bslmm
```
Runs a short MCMC BSLMM chain (`-w 1000 -s 5000`) to test hyperparameter trace/density diagnostics, PIP (`gamma`) and sparse effect (`eff`) summaries, and accurate SNP-count reporting.

---

## 3. Phenotype Transformations & Dimensionality Reduction (`-t`, `-P`, `-U`, `-asc`)

### 3.1 Phenotype transformation (`-t standardize`) + PCA (`-P 2`) as phenotypes
```bash
vcf2gwas \
  -v vcf2gwas/input/example_chrx.vcf.gz \
  -pf vcf2gwas/input/example_quant.csv \
  --sex-file vcf2gwas/input/example_sex.txt \
  -t standardize -P 2 -lm -nq \
  -o /tmp/vcf2gwas-tests/pheno_pca
```
Standardizes quantitative phenotypes across rows, reduces them to 2 principal components, and runs GWAS on the PCs.

### 3.2 UMAP phenotype embeddings (`-U 2`) used as covariates (`-asc`)
```bash
vcf2gwas \
  -v vcf2gwas/input/example_chrx.vcf.gz \
  -pf vcf2gwas/input/example_quant.csv -p trait_q2 \
  --sex-file vcf2gwas/input/example_sex.txt \
  -U 2 -asc -lm -nq \
  -o /tmp/vcf2gwas-tests/pheno_umap_covar
```
Computes 2 UMAP embeddings from the phenotype matrix and passes them as covariates via `-asc`.

---

## 4. Covariates & Genotype PCs (`-cf`, `--geno-pca`)

### 4.1 Standalone genotype PCs (`--geno-pca`)
```bash
vcf2gwas \
  -v vcf2gwas/input/example_chrx.vcf.gz \
  -pf vcf2gwas/input/example_quant.csv -p trait_q2 \
  --sex-file vcf2gwas/input/example_sex.txt \
  --geno-pca 3 -lm -nq \
  -o /tmp/vcf2gwas-tests/geno_pca_only
```
Extracts 3 genotype PCs from the filtered VCF and includes them as covariates without needing `-cf PCA`.

### 4.2 Combined covariate CSV + genotype PCs (`-cf <csv> --geno-pca`)
```bash
vcf2gwas \
  -v vcf2gwas/input/example_chrx.vcf.gz \
  -pf vcf2gwas/input/example_quant.csv -p trait_q2 \
  -cf vcf2gwas/input/example_covar.csv -c batch -c env_score \
  --geno-pca 2 --sex-file vcf2gwas/input/example_sex.txt \
  -lmm -nq \
  -o /tmp/vcf2gwas-tests/covar_plus_pca
```
Jointly adjusts for `batch` and `env_score` from `example_covar.csv` together with 2 genotype PCs (`PC1`, `PC2`), saving the merged covariate table in `Files/`.

---

## 5. Variant/Sample QC Filters, Sex Chromosomes & QC Plots (`--geno`, `--mind`, `--hwe`, `--sex-file`, `-chr`)

### 5.1 Full QC filtering + genotype/phenotype QC plots enabled
```bash
vcf2gwas \
  -v vcf2gwas/input/example_chrx.vcf.gz \
  -pf vcf2gwas/input/example_quant.csv -p trait_q2 \
  --sex-file vcf2gwas/input/example_sex.txt \
  -q 0.05 --geno 0.1 --mind 0.1 --hwe 1e-4 \
  -lm \
  -o /tmp/vcf2gwas-tests/qc_filters
```
Exercises `bcftools` MAF filtering, `plink2` `--geno`/`--mind`/`--hwe`/`--update-sex` filtering, before/after variant & sample count logging, and `DP`/`MQ`/`QD` + variant-density + phenotype-histogram QC plots.

### 5.2 Chromosome subsetting (`-chr`)
```bash
vcf2gwas \
  -v vcf2gwas/input/example_chrx.vcf.gz \
  -pf vcf2gwas/input/example_quant.csv -p trait_q2 \
  -chr 1 -chr 2 \
  -lm -nq \
  -o /tmp/vcf2gwas-tests/chr_subset
```
Restricts analysis to autosomes `1` and `2` (skipping `X`, so `--sex-file` is not required).

---

## 6. Multiple-Testing Correction, Suggestive Thresholds, Diagnostics & Plot Formats

### 6.1 Benjamini-Hochberg FDR (`-cm fdr`) + suggestive line (`--suggestive`) + SVG plots (`--plot-format svg`)
```bash
vcf2gwas \
  -v vcf2gwas/input/example_chrx.vcf.gz \
  -pf vcf2gwas/input/example_quant.csv -p trait_q2 \
  --sex-file vcf2gwas/input/example_sex.txt \
  -lm -cm fdr --suggestive 1e-4 --plot-format svg -nq \
  -o /tmp/vcf2gwas-tests/fdr_svg
```
Applies BH FDR correction (adding `p_adj` to `best_p-values/*.csv` and `sig_SNPs_*.csv`), draws a dashed suggestive line at $p = 10^{-4}$, annotates $\lambda_{\text{GC}}$ on the QQ plot, and saves plots as `.svg`.

### 6.2 Custom significance cutoff (`-sv`) + PDF plots (`--plot-format pdf`) + no SNP labels (`-nl`)
```bash
vcf2gwas \
  -v vcf2gwas/input/example_chrx.vcf.gz \
  -pf vcf2gwas/input/example_quant.csv -p trait_q2 \
  --sex-file vcf2gwas/input/example_sex.txt \
  -lm -sv 4 --plot-format pdf -nl -nq \
  -o /tmp/vcf2gwas-tests/custom_pdf
```
Sets a manual significance threshold at $-\log_{10}(p) = 4$, skips text label placement (`-nl`), and exports `.pdf` figures.

---

## 7. Gene Annotation (`.gtf.gz` + Overlapping Genes) & LD Clumping (`--clump`)

### 7.1 GTF.gz annotation with overlapping & flanking genes + LD clumping
```bash
vcf2gwas \
  -v vcf2gwas/input/example_chrx.vcf.gz \
  -pf vcf2gwas/input/example_quant.csv -p trait_q2 \
  --sex-file vcf2gwas/input/example_sex.txt \
  -lm -cm fdr -gf vcf2gwas/input/example_genes.gtf.gz -gt 50000 \
  --clump --clump-p1 1e-2 --clump-r2 0.5 --clump-kb 250 \
  -nq \
  -o /tmp/vcf2gwas-tests/gtf_clump
```
Tests `.gtf.gz` parsing, reports `SYNTH_G1_CAUSAL` under the `Overlapping gene` (`Distance = 0`) column group alongside `Upstream gene` and `Downstream gene` for causal SNP `1:510000`, and runs `plink --clump` writing `clumping/*_clumped.csv`.

### 7.2 Built-in mouse (`MM`) gene comparison on 1,940-sample cohort
```bash
vcf2gwas \
  -v files/Comparison/dataset/mouse_hs1940.vcf.gz \
  -pf files/Comparison/dataset/mouse_hs1940.csv -p CD8 \
  -cf files/Comparison/dataset/mouse_hs1940.csv -c MCH \
  --geno-pca 3 -q 0.05 --geno 0.1 \
  -lmm -cm fdr -gf MM --clump --clump-p1 1e-3 \
  --html-report -nq \
  -o /tmp/vcf2gwas-tests/mouse_lmm_full
```
Full real-cohort integration test combining covariates, genotype PCs, QC filters, LMM, FDR, mouse gene annotation, LD clumping, and HTML reporting.

---

## 8. Pluggable GWAS Engines (`--engine plink2`, `--engine regenie`, `--binary`)

### 8.1 PLINK2 Linear GLM (quantitative multi-trait)
```bash
vcf2gwas \
  -v vcf2gwas/input/example_chrx.vcf.gz \
  -pf vcf2gwas/input/example_quant.csv -ap \
  -cf vcf2gwas/input/example_covar.csv -ac --geno-pca 2 \
  --sex-file vcf2gwas/input/example_sex.txt \
  --engine plink2 -cm fdr --suggestive 1e-4 --plot-format svg --html-report -nq \
  -o /tmp/vcf2gwas-tests/plink2_linear
```
Runs `plink2 --glm` linear regression across both quantitative traits with merged CSV covariates + 2 genotype PCs.

### 8.2 PLINK2 Binary Logistic / Firth GLM (explicit `--binary` and `0`/`1` auto-detection)
```bash
# Explicit --binary flag
vcf2gwas \
  -v vcf2gwas/input/example.vcf.gz \
  -pf vcf2gwas/input/example.csv -p 1 \
  --engine plink2 --binary --plot-format png --html-report -nq \
  -o /tmp/vcf2gwas-tests/plink2_binary

# Auto-detection of 0/1 binary trait when --binary is omitted
vcf2gwas \
  -v vcf2gwas/input/example.vcf.gz \
  -pf vcf2gwas/input/example.csv -p 1 \
  --engine plink2 -nq \
  -o /tmp/vcf2gwas-tests/plink2_autobin
```
Verifies `plink2 --glm firth-fallback --1` on binary `avrRpm` and automatic `0`/`1` detection.

### 8.3 REGENIE Quantitative & Binary Whole-Genome Regression
*(Requires `regenie` installed via `conda install -c conda-forge -c bioconda regenie`. Uses the compact `example_chrx.vcf.gz` so Step 1 finishes in seconds.)*
```bash
# Quantitative REGENIE with merged covariates + genotype PCs
vcf2gwas \
  -v vcf2gwas/input/example_chrx.vcf.gz \
  -pf vcf2gwas/input/example_quant.csv -p trait_q2 \
  -cf vcf2gwas/input/example_covar.csv -ac --geno-pca 2 \
  --sex-file vcf2gwas/input/example_sex.txt \
  --engine regenie -cm fdr --suggestive 1e-4 --html-report -nq \
  -o /tmp/vcf2gwas-tests/regenie_qt

# Binary REGENIE (--bt --firth --approx) on example.csv
vcf2gwas \
  -v vcf2gwas/input/example_chrx.vcf.gz \
  -pf vcf2gwas/input/example.csv -p 1 \
  --sex-file vcf2gwas/input/example_sex.txt \
  --engine regenie --binary -cm fdr --suggestive 1e-4 --html-report -nq \
  -o /tmp/vcf2gwas-tests/regenie_bt
```
Verifies REGENIE Step 1 + Step 2 execution, `LOG10P` normalization to GEMMA-compatible `.assoc.txt`, and unified downstream plotting/reporting.

---

## 9. Interactive HTML Report (`--html-report`) & Stage Checkpointing (`--resume`)

```bash
# Run 1: Populates Output/.vcf2gwas_cache/ (filtered VCF, genotype PCA, PLINK BED, kinship)
vcf2gwas \
  -v vcf2gwas/input/example.vcf.gz \
  -pf vcf2gwas/input/example_quant.csv -p trait_q1 \
  -lmm --geno-pca 2 --resume -nq \
  -o /tmp/vcf2gwas-tests/resume_report

# Run 2: Reuses cached stages and adds FDR + suggestive line + GTF annotation + HTML report
vcf2gwas \
  -v vcf2gwas/input/example.vcf.gz \
  -pf vcf2gwas/input/example_quant.csv -p trait_q1 \
  -lmm --geno-pca 2 -cm fdr --suggestive 1e-5 \
  -gf vcf2gwas/input/example_genes.gtf.gz \
  --html-report --resume -nq \
  -o /tmp/vcf2gwas-tests/resume_report
```
Confirm the second run logs `Resumed ... from checkpoint cache` for VCF filtering, genotype PCA, PLINK BED, and kinship matrix, then open the generated `report_*.html` in `Summary/` to verify embedded plots, $\lambda_{\text{GC}}$ badges, table search/sort, and CSV download.

---

## 10. Configuration Files (`--config`), Pre-Flight Validation (`--dry-run`) & Verbosity (`--verbose`, `--quiet`)

### 10.1 Pre-flight validation (`--dry-run`)
```bash
# Passing pre-flight check (exits 0 with Result: READY)
vcf2gwas \
  -v vcf2gwas/input/example_chrx.vcf.gz \
  -pf vcf2gwas/input/example_quant.csv -p trait_q2 \
  -cf vcf2gwas/input/example_covar.csv -ac \
  --sex-file vcf2gwas/input/example_sex.txt \
  -gf vcf2gwas/input/example_genes.gtf.gz \
  -lmm --dry-run

# Failing pre-flight check on mismatched chromosome name (exits 1 before running GWAS)
vcf2gwas \
  -v vcf2gwas/input/example_chrx.vcf.gz \
  -pf vcf2gwas/input/example_quant.csv -p trait_q2 \
  -chr chr99 -lm --dry-run
```
Validates required external binaries, input files, VCF–phenotype–covariate sample ID overlap, trait variance/binary coding, and chromosome naming (`chr1` vs `1`) without invoking downstream stages.

### 10.2 TOML config (`--config`) with CLI overrides & `--verbose` / `--quiet`
```bash
cat <<'EOF' > /tmp/vcf2gwas-tests/run_config.toml
[vcf2gwas]
vcf = "vcf2gwas/input/example_chrx.vcf.gz"
pfile = ["vcf2gwas/input/example_quant.csv"]
pheno = ["trait_q1"]
cfile = "vcf2gwas/input/example_covar.csv"
allcovariates = true
sex-file = "vcf2gwas/input/example_sex.txt"
geno-pca = 2
lmm = 1
correction = "fdr"
suggestive = 1e-4
genefile = ["vcf2gwas/input/example_genes.gtf.gz"]
html-report = true
noqc = true
output = "/tmp/vcf2gwas-tests/from_config"
EOF

# Validate config upfront
vcf2gwas --config /tmp/vcf2gwas-tests/run_config.toml --dry-run

# Override phenotype list (-p) and enable [DEBUG] diagnostic logging (--verbose)
vcf2gwas --config /tmp/vcf2gwas-tests/run_config.toml -p trait_q2 --verbose

# Silence routine console output (--quiet) while writing full logs to disk
vcf2gwas --config /tmp/vcf2gwas-tests/run_config.toml -p trait_q2 --quiet -o /tmp/vcf2gwas-tests/from_config_quiet
```

---

## 11. Programmatic Python API Smoke Test

```bash
python -c '
import json, tempfile
from pathlib import Path
from vcf2gwas import GwasConfig, run_gwas, validate_config

cfg = GwasConfig(
    vcf="vcf2gwas/input/example_chrx.vcf.gz",
    pfile=["vcf2gwas/input/example_quant.csv"],
    pheno=["trait_q2"],
    cfile="vcf2gwas/input/example_covar.csv",
    allcovariates=True,
    geno_pca=2,
    sex_file="vcf2gwas/input/example_sex.txt",
    geno=0.1,
    hwe=1e-4,
    engine="plink2",
    correction="fdr",
    suggestive=1e-4,
    genefile=["vcf2gwas/input/example_genes.gtf.gz"],
    clump=True,
    clump_p1=1e-2,
    html_report=True,
    noqc=True,
    output="/tmp/vcf2gwas-tests/python_api",
)
report = validate_config(cfg)
print(report.format_report())
assert report.ok, report.errors

res = run_gwas(cfg)
print("Engine:", res.engine)
print("SNPs:", res.snp_total, "Sig:", res.snp_sig)
print("Lambda_GC:", res.lambda_gc)
print("Clump files:", res.clump_files)
print("HTML report:", res.html_report)

# Also verify GwasConfig.from_file round-trip with overrides
with tempfile.TemporaryDirectory() as td:
    cfg_path = Path(td) / "api_run.json"
    cfg_path.write_text(json.dumps({"vcf": cfg.vcf, "pfile": cfg.pfile, "pheno": ["trait_q1"], "lmm": 1}))
    loaded = GwasConfig.from_file(str(cfg_path), pheno=["trait_q2"], dry_run=True)
    assert loaded.pheno == ["trait_q2"] and validate_config(loaded).ok
'
```
Tests pre-flight validation (`validate_config`), `GwasConfig.from_file(...)`, and the typed in-process `run_gwas` / `GwasResult` Python API end to end without invoking the CLI.
