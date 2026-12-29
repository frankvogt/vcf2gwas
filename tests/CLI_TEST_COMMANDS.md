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
Standard GEMMA LMM on *A. thaliana* `avrRpm` with automatic relatedness matrix estimation and *A. thaliana* (`AT`) gene annotation. GEMMA LMM logs, `Summary_*.txt`, and the default HTML report also display SNP heritability ($h^2$ / PVE $\pm$ SE).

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

### 3.3 Rank-based Inverse Normal Transformation (`-t int`)
```bash
vcf2gwas \
  -v vcf2gwas/input/example_chrx.vcf.gz \
  -pf vcf2gwas/input/example_quant.csv -p trait_q2 \
  --sex-file vcf2gwas/input/example_sex.txt \
  -t int -lmm -nq \
  -o /tmp/vcf2gwas-tests/pheno_int
```
Applies Blom's rank-based inverse normal transformation column-wise across non-missing observations (handles negative values, ties, `NA`s, and constant columns).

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

## 7. Gene Annotation (`.gtf.gz` + Overlapping Genes), Smart LD Clumping & LocusZoom Plots

### 7.1 GTF.gz annotation with overlapping & flanking genes + explicit LD clumping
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
  -nq \
  -o /tmp/vcf2gwas-tests/mouse_lmm_full
```
Full real-cohort integration test combining covariates, genotype PCs, QC filters, LMM (with $h^2$ / PVE), FDR, mouse gene annotation, LD clumping, and the default-on HTML report.

### 7.3 Smart Automatic LD Clumping (`--clump-auto-min`, `--no-clump`)
```bash
# Default auto-clumping (--clump-auto-min 20 within --clump-kb 250) on clustered hits
vcf2gwas \
  -v vcf2gwas/input/example.vcf.gz \
  -pf vcf2gwas/input/example.csv -p 1 \
  -lm -gf AT -nq \
  -o /tmp/vcf2gwas-tests/auto_clump_default

# Lower threshold to trigger auto-clumping more readily
vcf2gwas \
  -v vcf2gwas/input/example.vcf.gz \
  -pf vcf2gwas/input/example.csv -p 1 \
  -lm -gf AT --clump-auto-min 5 -nq \
  -o /tmp/vcf2gwas-tests/auto_clump_5

# Disable automatic clumping (--no-clump or --clump-auto-min 0)
vcf2gwas \
  -v vcf2gwas/input/example.vcf.gz \
  -pf vcf2gwas/input/example.csv -p 1 \
  -lm -gf AT --no-clump -nq \
  -o /tmp/vcf2gwas-tests/auto_clump_off
```
Verifies automatic `plink --clump` activation on dense significant peaks (logged and noted in the HTML report banner) and clean opt-out with `--no-clump` / `--clump-auto-min 0`.

### 7.4 LocusZoom-Style Regional LD + Gene-Track Plots (`--locus-plot`, `--locus-window`, `--locus-max`)
```bash
# PNG regional LD + A. thaliana gene-track plots around top 3 loci (250 kb half-window)
vcf2gwas \
  -v vcf2gwas/input/example.vcf.gz \
  -pf vcf2gwas/input/example.csv -p 1 \
  -lmm -gf AT --locus-plot --locus-window 250 --locus-max 3 -nq \
  -o /tmp/vcf2gwas-tests/locus_plots_at

# SVG regional LD + GTF gene-track plot on synthetic causal locus
vcf2gwas \
  -v vcf2gwas/input/example_chrx.vcf.gz \
  -pf vcf2gwas/input/example_quant.csv -p trait_q2 \
  --sex-file vcf2gwas/input/example_sex.txt \
  -lm -cm fdr -gf vcf2gwas/input/example_genes.gtf.gz \
  --locus-plot --locus-window 250 --locus-max 2 --plot-format svg -nq \
  -o /tmp/vcf2gwas-tests/locus_plots_svg
```
Checks `locus_plots/` outputs colored by pairwise LD $r^2$ with staggered gene-track subplots and confirms regional plots are embedded in `Summary/report_*.html`.

---

## 8. Pluggable GWAS Engines (`--engine plink2`, `--engine regenie`, `--binary`)

### 8.1 PLINK2 Linear GLM (quantitative multi-trait)
```bash
vcf2gwas \
  -v vcf2gwas/input/example_chrx.vcf.gz \
  -pf vcf2gwas/input/example_quant.csv -ap \
  -cf vcf2gwas/input/example_covar.csv -ac --geno-pca 2 \
  --sex-file vcf2gwas/input/example_sex.txt \
  --engine plink2 -cm fdr --suggestive 1e-4 --plot-format svg -nq \
  -o /tmp/vcf2gwas-tests/plink2_linear
```
Runs `plink2 --glm` linear regression across both quantitative traits with merged CSV covariates + 2 genotype PCs (HTML report is generated automatically by default).

### 8.2 PLINK2 Binary Logistic / Firth GLM (explicit `--binary` and `0`/`1` auto-detection)
```bash
# Explicit --binary flag
vcf2gwas \
  -v vcf2gwas/input/example.vcf.gz \
  -pf vcf2gwas/input/example.csv -p 1 \
  --engine plink2 --binary --plot-format png -nq \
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
  --engine regenie -cm fdr --suggestive 1e-4 -nq \
  -o /tmp/vcf2gwas-tests/regenie_qt

# Binary REGENIE (--bt --firth --approx) on example.csv
vcf2gwas \
  -v vcf2gwas/input/example_chrx.vcf.gz \
  -pf vcf2gwas/input/example.csv -p 1 \
  --sex-file vcf2gwas/input/example_sex.txt \
  --engine regenie --binary -cm fdr --suggestive 1e-4 -nq \
  -o /tmp/vcf2gwas-tests/regenie_bt
```
Verifies REGENIE Step 1 + Step 2 execution, `LOG10P` normalization to GEMMA-compatible `.assoc.txt`, and unified downstream plotting/reporting.

---

## 9. Default-On Interactive HTML Report (`--no-html-report`) & Stage Checkpointing (`--resume`)

```bash
# Run 1: Populates Output/.vcf2gwas_cache/ (filtered VCF, genotype PCA, PLINK BED, kinship)
# Note: report_*.html is generated by default in v1.1.0 (no --html-report flag needed)
vcf2gwas \
  -v vcf2gwas/input/example.vcf.gz \
  -pf vcf2gwas/input/example_quant.csv -p trait_q1 \
  -lmm --geno-pca 2 --resume -nq \
  -o /tmp/vcf2gwas-tests/resume_report

# Run 2: Reuses cached stages and adds FDR + suggestive line + GTF annotation + locus plots + SSF
vcf2gwas \
  -v vcf2gwas/input/example.vcf.gz \
  -pf vcf2gwas/input/example_quant.csv -p trait_q1 \
  -lmm --geno-pca 2 -cm fdr --suggestive 1e-5 \
  -gf vcf2gwas/input/example_genes.gtf.gz \
  --locus-plot --export-ssf --resume -nq \
  -o /tmp/vcf2gwas-tests/resume_report

# Disable HTML report generation explicitly
vcf2gwas \
  -v vcf2gwas/input/example.vcf.gz \
  -pf vcf2gwas/input/example_quant.csv -p trait_q1 \
  -lmm --no-html-report -nq \
  -o /tmp/vcf2gwas-tests/no_report
ls /tmp/vcf2gwas-tests/no_report/*/Summary/*/report_*.html 2>/dev/null || echo "OK: no HTML report written"
```
Confirm Run 2 logs `Resumed ... from checkpoint cache` for VCF filtering, genotype PCA, PLINK BED, and kinship matrix, then open `Summary/report_*.html` to verify:
* Provenance/command box and run configuration summary
* Warning banners (failed phenotypes, genomic inflation $\lambda_{\text{GC}} > 1.15$, or automatic LD clumping)
* QC sample & variant attrition funnel
* Per-phenotype summary table ($\lambda_{\text{GC}}$ badges, GEMMA $h^2 \pm \text{SE}$, top hit, clumped loci count)
* Tabbed plot explorer (Manhattan, QQ, LocusZoom, QC) with click-to-zoom lightbox
* Searchable/sortable gene-annotated SNP table with CSV download, clumped loci tables, candidate gene overview, and GWAS-SSF export links

---

## 10. Configuration Files (`--config`), Input Validation (`--dry-run`) & Verbosity (`--verbose`, `--quiet`)

### 10.1 Input validation (`--dry-run`)
```bash
# Passing input validation (exits 0 with Result: READY)
vcf2gwas \
  -v vcf2gwas/input/example_chrx.vcf.gz \
  -pf vcf2gwas/input/example_quant.csv -p trait_q2 \
  -cf vcf2gwas/input/example_covar.csv -ac \
  --sex-file vcf2gwas/input/example_sex.txt \
  -gf vcf2gwas/input/example_genes.gtf.gz \
  -lmm --dry-run

# Failing input validation on mismatched chromosome name (exits 1 before running GWAS)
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
html-report = false
noqc = true
output = "/tmp/vcf2gwas-tests/from_config"
EOF

# Validate config upfront
vcf2gwas --config /tmp/vcf2gwas-tests/run_config.toml --dry-run

# Override phenotype list (-p), re-enable HTML report (--html-report), and enable [DEBUG] logging (--verbose)
vcf2gwas --config /tmp/vcf2gwas-tests/run_config.toml -p trait_q2 --html-report --verbose

# Silence routine console output (--quiet) while writing full logs to disk
vcf2gwas --config /tmp/vcf2gwas-tests/run_config.toml -p trait_q2 --quiet -o /tmp/vcf2gwas-tests/from_config_quiet
```

---

## 11. Direct PLINK1 (`--bfile`) & PLINK2 (`--pgen`) Inputs

```bash
# Setup: convert example_chrx.vcf.gz to PLINK1 (.bed/.bim/.fam) and PLINK2 (.pgen/.pvar/.psam)
mkdir -p /tmp/vcf2gwas-tests/plink_inputs
plink2 --vcf vcf2gwas/input/example_chrx.vcf.gz --update-sex vcf2gwas/input/example_sex.txt --allow-extra-chr --make-bed --out /tmp/vcf2gwas-tests/plink_inputs/cohort
plink2 --vcf vcf2gwas/input/example_chrx.vcf.gz --update-sex vcf2gwas/input/example_sex.txt --allow-extra-chr --make-pgen --out /tmp/vcf2gwas-tests/plink_inputs/cohort

# PLINK1 --bfile input validation (does not require bcftools)
vcf2gwas \
  --bfile /tmp/vcf2gwas-tests/plink_inputs/cohort \
  -pf vcf2gwas/input/example_quant.csv -p trait_q2 \
  -lmm --dry-run

# Full PLINK1 --bfile run with QC filters and genotype PCs
vcf2gwas \
  --bfile /tmp/vcf2gwas-tests/plink_inputs/cohort \
  -pf vcf2gwas/input/example_quant.csv -p trait_q2 \
  --geno-pca 2 -q 0.05 --geno 0.1 \
  -lmm -nq \
  -o /tmp/vcf2gwas-tests/from_bfile

# Full PLINK2 --pgen run with PLINK2 engine, FDR, and LocusZoom plots
vcf2gwas \
  --pgen /tmp/vcf2gwas-tests/plink_inputs/cohort \
  -pf vcf2gwas/input/example_quant.csv -p trait_q2 \
  --engine plink2 -cm fdr --locus-plot -nq \
  -o /tmp/vcf2gwas-tests/from_pgen

# Verify mutual exclusion (exits non-zero when combining -v/--vcf with --bfile or --pgen)
vcf2gwas \
  -v vcf2gwas/input/example_chrx.vcf.gz \
  --bfile /tmp/vcf2gwas-tests/plink_inputs/cohort \
  -pf vcf2gwas/input/example_quant.csv -p trait_q2 \
  -lm --dry-run || echo "OK: rejected multiple genotype inputs"
```
Exercises direct PLINK1/PLINK2 ingestion without `bcftools`, sample/contig inspection in `--dry-run`, QC/PCA filtering, and mutual-exclusion enforcement across `-v`, `--bfile`, and `--pgen`.

---

## 12. GWAS-SSF Standardized Summary Statistics Export (`--export-ssf`)

```bash
vcf2gwas \
  -v vcf2gwas/input/example.vcf.gz \
  -pf vcf2gwas/input/example.csv -p 1 \
  -lmm --export-ssf -nq \
  -o /tmp/vcf2gwas-tests/ssf_export

# Inspect exported .ssf.tsv.gz columns/rows and -meta.yaml sidecar
SSF_FILE=$(find /tmp/vcf2gwas-tests/ssf_export -name "*.ssf.tsv.gz" | head -n 1)
META_FILE="${SSF_FILE}-meta.yaml"
gzip -dc "$SSF_FILE" | head -n 10
cat "$META_FILE"

# Verify MD5 checksum matches data_file_md5sum in metadata YAML
(sha256sum "$SSF_FILE" >/dev/null 2>&1 || true) && (md5sum "$SSF_FILE" 2>/dev/null || md5 -r "$SSF_FILE")
```
Confirms sorted GWAS-SSF v1.0 output (`chromosome`, `base_pair_location`, `effect_allele`, `other_allele`, `beta`, `standard_error`, `effect_allele_frequency`, `p_value`, `rsid`, `n`), matching `data_file_md5sum`, and SSF download links inside `report_*.html`.

---

## 13. Programmatic Python API Smoke Test

```bash
python -c '
import json, tempfile
from pathlib import Path
from vcf2gwas import GwasConfig, run_gwas, validate_config

assert GwasConfig().html_report is True, "html_report should default to True"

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
    lmm=1,
    correction="fdr",
    suggestive=1e-4,
    genefile=["vcf2gwas/input/example_genes.gtf.gz"],
    clump=True,
    clump_p1=1e-2,
    locus_plot=True,
    export_ssf=True,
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
print("Heritability:", res.heritability)
print("Clump files:", res.clump_files)
print("Locus plots:", res.locus_plots)
print("SSF files:", res.ssf_files)
print("HTML report:", res.html_report)

# Also verify GwasConfig.from_file round-trip with overrides
with tempfile.TemporaryDirectory() as td:
    cfg_path = Path(td) / "api_run.json"
    cfg_path.write_text(json.dumps({"vcf": cfg.vcf, "pfile": cfg.pfile, "pheno": ["trait_q1"], "lmm": 1}))
    loaded = GwasConfig.from_file(str(cfg_path), pheno=["trait_q2"], dry_run=True)
    assert loaded.pheno == ["trait_q2"] and validate_config(loaded).ok
'
```
Tests input validation (`validate_config`), `GwasConfig.from_file(...)`, default-on `html_report`, and the typed in-process `run_gwas` / `GwasResult` Python API including `heritability`, `locus_plots`, and `ssf_files`.
