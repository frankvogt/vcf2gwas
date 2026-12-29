# vcf2gwas
[![Anaconda-Server Badge](https://anaconda.org/fvogt257/vcf2gwas/badges/version.svg)](https://anaconda.org/fvogt257/vcf2gwas)
[![Anaconda-Server Badge](https://anaconda.org/fvogt257/vcf2gwas/badges/latest_release_date.svg)](https://anaconda.org/fvogt257/vcf2gwas)
[![Anaconda-Server Badge](https://anaconda.org/fvogt257/vcf2gwas/badges/license.svg)](https://anaconda.org/fvogt257/vcf2gwas)
[![Anaconda-Server Badge](https://anaconda.org/fvogt257/vcf2gwas/badges/platforms.svg)](https://anaconda.org/fvogt257/vcf2gwas)
## Contents

* [About The Project](#about-the-project)
    * [Built With](#built-with)
* [Getting Started](#getting-started)
    * [Prerequisites](#prerequisites)
    * [Installation via conda](#installation-via-conda)
    * [Installation via pip (PyPI)](#installation-via-pip-pypi)
    * [Installation via docker](#installation-via-docker)
* [Usage](#usage)
    * [Input Files](#input-files)
    * [Running *vcf2gwas*](#running-vcf2gwas)
    * [Python API](#python-api)
    * [Available Options](#available-options)
    * [Output](#output)
* [Contributing](#contributing)
* [License](#license)
* [Contact](#contact)
* [Acknowledgements](#acknowledgements)


## About The Project

Performing a genome-wide association study (GWAS) on a dataset can be a laborious task, especially when analysing multiple phenotypes. VCF and input files have to be processed and prepared in the right way depending on the way the analysis is performed and afterwards various operations need to be carried out.

*vcf2gwas* is a Python API and CLI wrapping GEMMA, PLINK/PLINK2, bcftools, and optionally REGENIE to perform GWAS directly from a VCF file with comprehensive post-analysis operations.  
Some of the benefits of this pipeline include:

* VCF file (or pre-converted PLINK1 `--bfile` / PLINK2 `--pgen` dataset) does not need to be edited by the user
* Input files will be adjusted, QC-filtered (`--minaf`, `--geno`, `--mind`, `--hwe`, `--sex-file`, `--split-par`), and formatted automatically
* Multiple GWAS backends supported: GEMMA (`-lm`, `-lmm`, `-bslmm`, `-gk`, `-eigen`), PLINK2 (`--engine plink2` linear and `--binary` logistic/Firth GLM), and optional REGENIE (`--engine regenie` quantitative and binary whole-genome regression)
* Dimensionality reduction via PCA or UMAP on phenotypes, phenotype transformations including rank-based inverse normal transform (`-t int`), plus genotype PCs (`--geno-pca`) that can be combined with external covariate CSV files
* Once the analysis has been executed, the results will be analyzed:
    * Manhattan plots (with Bonferroni/FDR correction and optional `--suggestive` line), Q-Q plots annotated with genomic inflation factor ($\lambda_{\text{GC}}$), LocusZoom-style regional LD + gene-track plots (`--locus-plot`), and BSLMM diagnostic plots in `png`, `pdf`, or `svg`
    * Summaries of top/significant SNPs (with BH FDR `p_adj`), GEMMA SNP heritability ($h^2 \pm \text{SE}$), smart automatic LD clumping (`--clump-auto-min`, `--no-clump`), GWAS-SSF export (`--export-ssf`), and default-on self-contained interactive HTML reports (`report_*.html`; disable with `--no-html-report`)
    * Fast vectorized gene annotation reporting overlapping (`Distance = 0`), upstream, and downstream genes from GFF3, GTF, CSV, or `.gz` files
* Stage checkpointing (`--resume`) caches expensive VCF filtering, genotype PCA, PLINK BED, and kinship steps across re-runs
* *vcf2gwas* analyzes multiple input files and phenotypes in parallel, saving significant time compared to manual GWAS workflows
* Results are reproducible on any compatible machine and figures are publication-ready <br/>
* Example plots are: <br/>
<img src="https://github.com/frankvogt/vcf2gwas/blob/main/files/lm_manh.png" alt="Manhattan-plot" width="50%"/><img src="https://github.com/frankvogt/vcf2gwas/blob/main/files/lm_qq.png" alt="QQ-plot" width="50%"/>  

If you use *vcf2gwas* in your research, please cite us:  
[*vcf2gwas* - Python API for comprehensive GWAS analysis using GEMMA](https://doi.org/10.1093/bioinformatics/btab710)

### Built with

*vcf2gwas* was built using [Python](https://www.python.org/), [bcftools](http://samtools.github.io/bcftools/bcftools.html), [PLINK](https://www.cog-genomics.org/plink/) and [GEMMA](https://github.com/genetics-statistics/GEMMA).  

[GEMMA](https://github.com/genetics-statistics/GEMMA) is the software implementing the Genome-wide Efficient Mixed Model Association algorithm for a standard linear mixed model and some of its close relatives for GWAS. It fits either a [univariate linear mixed model](https://doi.org/10.1038/ng.2310), a [multivariate linear mixed model](https://doi.org/10.1038/nmeth.2848) or a [Bayesian sparse linear mixed model](https://doi.org/10.1371/journal.pgen.1003264).

The exact versions of [Python](https://www.python.org/), [bcftools](http://samtools.github.io/bcftools/bcftools.html), [PLINK](https://www.cog-genomics.org/plink/) and [GEMMA](https://github.com/genetics-statistics/GEMMA) used to build the pipeline are available in the [environment](https://github.com/frankvogt/vcf2gwas/blob/main/vcf2gwas/environment.yml) file.

## Getting Started

These instructions will provide an easy way to get *vcf2gwas* running on your local machine.  
*vcf2gwas* works on macOS and Linux systems (Python 3.10–3.13) when run via [conda](https://conda.io/projects/conda/en/latest/user-guide/install/index.html) or [micromamba](https://mamba.readthedocs.io/en/latest/user_guide/micromamba.html). When running the multi-architecture (`linux/amd64`, `linux/arm64`) *vcf2gwas* Docker image, *vcf2gwas* runs on all operating systems supported by [docker](https://www.docker.com/).

### Prerequisites

The only requirement is an up to date version of either [conda](https://conda.io/projects/conda/en/latest/user-guide/install/index.html) or [docker](https://www.docker.com/products/docker-desktop/) installed on your machine.

### Installation via conda

It is a good practice to install the package in a clean environment.  
So first create a new environment (you can name it as you like), here with the exemplary name 'myenv':

```
conda create -n myenv
```

Next, activate the environment by typing:

```
conda activate myenv
```

Now, the *vcf2gwas* package can be installed:

```
conda install vcf2gwas -c conda-forge -c bioconda -c fvogt257 
```

*(Note: A Bioconda-ready recipe is available in [`conda.recipe/meta.yaml`](conda.recipe/meta.yaml). Once published on Bioconda, `-c fvogt257` will no longer be required.)*

Alternatively, from a cloned repository using `environment.yml` (recommended for Python 3.10–3.13):

```
conda env create -f vcf2gwas/environment.yml
conda activate vcf2gwas
pip install --no-deps --no-build-isolation .
```

Everything is ready for analysis now.  
Optionally, to test the installation and copy the bundled example datasets to an `input/` folder, run:

```
vcf2gwas --example
```

*(The legacy alias `vcf2gwas -v test` also continues to work.)*

Once the analysis is completed, the environment can be deactivated:

```
conda deactivate
```

### Installation via pip (PyPI)

*vcf2gwas* is also available on [PyPI](https://pypi.org/project/vcf2gwas/) (Python 3.10–3.13):

```
pip install vcf2gwas
```

**Note**: Installing via `pip` installs the Python package and dependencies only — `bcftools`, `plink`, `plink2`, and `gemma` must be installed separately and available on your `PATH` (for example via conda/micromamba using `vcf2gwas/environment.yml`).

### Installation via docker

Multi-architecture Docker images (`linux/amd64` and `linux/arm64`) are published to GitHub Container Registry (and legacy images on [Docker Hub](https://hub.docker.com/r/fvogt257/vcf2gwas)):

```
docker pull ghcr.io/frankvogt/vcf2gwas:latest
```

Everything is ready for analysis now.  
Optionally, to test the image and copy the example files to your current working directory, run:

```
docker run -v /path/to/current-working-directory/:/vcf2gwas/ ghcr.io/frankvogt/vcf2gwas:latest -v test
```

To build the multi-arch image locally with Docker Buildx:

```
docker buildx build --platform linux/amd64,linux/arm64 -f files/Docker/Dockerfile .
```

## Usage

The items below will explain the required format of the input files, the basic usage and available options as well as the structure of the output files.

### Input Files

There are multiple files that can be provided as input for *vcf2gwas*, below you can find an overview over these files.  
For more information about the example files provided with *vcf2gwas*, please refer to the [manual](https://github.com/frankvogt/vcf2gwas/blob/main/MANUAL.md).

#### Genotype file (VCF, PLINK1 `--bfile`, or PLINK2 `--pgen`):
Provide exactly one genotype input source:
* A VCF file (`.vcf` or `.vcf.gz`) via `-v` / `--vcf`, which does not need to be altered in any way.
* A PLINK1 binary fileset prefix (`.bed`, `.bim`, `.fam`) via `--bfile` (skips `bcftools`).
* A PLINK2 binary fileset prefix (`.pgen`, `.pvar`, `.psam`) via `--pgen` (skips `bcftools`).

#### Phenotype file(s):
One or multiple phenotype files can be used to provide the phenotype data for GEMMA. These files need to be in the comma separated `.csv` format.  
In the first column one has to put the IDs of the individuals. These IDs must match the individuals' IDs of the VCF file, since mismatched IDs will be removed from analysis.  The remaining columns resemble the phenotypes with the phenotype description as the column name. *vcf2gwas* will recognize either "-9" or "NA" as missing values and the phenotypes can be either continuous or binary.  
Example files to run GEMMA can be found in the input folder (VCF file + corresponding phenotype file with one phenotype). Below is an excerpt of the exemplary phenotype file `example.csv`:

||avrRpm|
|---|---|
|5837|1|
|6009|1|
|6898|1|
|6900|0|
|6901|0|

#### Covariate file:
**Note**: For GEMMA, covariates are supported with the linear model (`-lm`) and linear mixed model (`-lmm`). Covariates are also supported with `--engine plink2` and `--engine regenie`, and can be combined with genotype principal components using `--geno-pca <int>`.  
The covariate file has to be formatted in the same way as the phenotype file, with individual IDs in the first column and the covariates in the remaining columns with their respective names as column names.

#### Gene file:
*vcf2gwas* has GFF files for the most common species built-in. To compare the results, use the species abbreviation with the `-gf` / `--genefile` option (see [File affiliated options](#file-affiliated-options)). For more information about the available species, their abbreviations and the reference file used, please refer to the [manual](https://github.com/frankvogt/vcf2gwas/blob/main/MANUAL.md).  
To compare the results of the GWAS analysis with specific genes, a gene file can be provided as input in GFF3 (`.gff`, `.gff3`), GTF (`.gtf`), or comma-separated `.csv` format (optionally gzip-compressed `.gz`). Each SNP is annotated with any directly overlapping gene (`Distance = 0`) as well as the nearest upstream and downstream genes within `-gt` / `--genethresh`.  
If in the `.csv` format, the file needs at least three columns containing information about chromosome, gene start position and gene stop position. These columns have to be named 'chr', 'start' and 'stop'.  
Furthermore it is necessary that the chromosome information is in the same format as the chromosome information in the VCF file, otherwise *vcf2gwas* won't recognize the information correctly.  
Optional columns providing additional information have to be called 'ID', 'name' and 'comment'. Below is an excerpt of an exemplary gene file in the `.csv` format:

|chr|start|stop|ID|name|comment|
|---|---|---|---|---|---|
|1|3644420|3647768|AT1G10920.1|LOV1||
|1|4144935|4147817|AT1G12220.1|RPS5|Disease resistance protein family|
|5|17462611|17467448|AT5G43470.1|RPP8|Disease resistance protein family|

#### Relatedness matrix:

To perform GWAS, GEMMA needs a relatedness matrix, which *vcf2gwas* will calculate by default. Nonetheless one can provide a relatedness matrix manually.

### Running *vcf2gwas*

Once the virtual environment is activated, *vcf2gwas* can be run on the command-line by specifying the input files and the statistical model chosen for GEMMA. Below is an exemplary command for running a linear mixed model analysis on all phenotypes in `example.csv` using genotype information from `example.vcf.gz`, both in the [input](https://github.com/frankvogt/vcf2gwas/tree/main/vcf2gwas/input) directory.  

```
vcf2gwas -v example.vcf.gz -pf example.csv -ap -lmm
```

**Note**: When running *vcf2gwas* via [docker](https://www.docker.com/), replace in every command `vcf2gwas` with `docker run -v /path/to/current-working-directory/:/vcf2gwas/ ghcr.io/frankvogt/vcf2gwas:latest`:

```
docker run -v /path/to/current-working-directory/:/vcf2gwas/ ghcr.io/frankvogt/vcf2gwas:latest -v example.vcf.gz -pf example.csv -ap -lmm
```

### Python API

As of `v0.10.0` (expanded through `v1.1.0`), *vcf2gwas* can also be called programmatically in Python via `GwasConfig`, `validate_config`, `run_gwas`, and `GwasResult`:

```python
from vcf2gwas import GwasConfig, run_gwas, validate_config

cfg = GwasConfig(
    vcf="example.vcf.gz",  # or bfile="cohort" / pgen="cohort_p2"
    pfile=["example.csv"],
    pheno=["1"],
    lmm=1,
    geno_pca=2,
    correction="fdr",
    suggestive=1e-5,
    locus_plot=True,
    export_ssf=True,
    output=".",
)
# Or load from TOML / JSON / YAML: cfg = GwasConfig.from_file("config.toml")
report = validate_config(cfg)
if not report.ok:
    raise RuntimeError(report.format_report())

result = run_gwas(cfg)
print(
    result.snp_total,
    result.snp_sig,
    result.lambda_gc,
    result.heritability,
    result.html_report,
)
```

The available options will be elucidated in the next section.  
In the [manual](https://github.com/frankvogt/vcf2gwas/blob/main/MANUAL.md), detailed instructions on how to run *vcf2gwas* and its available options can be viewed.  
For a collection of ready-to-run test commands covering GEMMA, PLINK2, REGENIE, QC filters, combined covariates + genotype PCs, GTF gene annotation, LD clumping, HTML reports, checkpointing (`--resume`), and the Python API using the bundled example files in [vcf2gwas/input](https://github.com/frankvogt/vcf2gwas/tree/main/vcf2gwas/input), see [tests/CLI_TEST_COMMANDS.md](https://github.com/frankvogt/vcf2gwas/blob/main/tests/CLI_TEST_COMMANDS.md).

### Available Options:
#### File affiliated options: 
* `-v` / `--vcf` <filename>  
Specify genotype `.vcf` or `.vcf.gz` file (mutually exclusive with `--bfile` and `--pgen`; required unless `--bfile`, `--pgen`, `--config`, or `--example` is used).

* `--bfile` <prefix>  
Specify a PLINK1 binary fileset prefix (`.bed`/`.bim`/`.fam`) directly instead of a VCF file (skips `bcftools`).

* `--pgen` <prefix>  
Specify a PLINK2 binary fileset prefix (`.pgen`/`.pvar`/`.psam`) directly instead of a VCF file (skips `bcftools`).

* `--config` <filename>  
Load pipeline configuration options from a `.toml`, `.json`, or `.yaml`/`.yml` file (CLI flags override config values).

* `--dry-run`  
Validate external binaries, input files, sample ID overlap, phenotype variance/binary coding, and chromosome naming before running GWAS.

* `--example`  
Copy the bundled example input files to `input/` and run the built-in example workflow (alias for `-v test`).

* `--verbose` / `--quiet`  
`--verbose` prints `[DEBUG]` diagnostic details; `--quiet` suppresses routine console output while still writing full log files. (Note: `-q` remains `--minaf`.)

* `-pf` / `--pfile` <filename>  
Specify phenotype file.

* `-p` / `--pheno` <int>  
Specify phenotypes used for analysis:  
Type the phenotype name  
OR  
'1' selects first phenotype from phenotype file (second column), '2' the second phenotype (third column) and so on.

* `-ap` / `--allphenotypes`  
All phenotypes in the phenotype file will be used.

* `-cf` / `--cfile` <filename>  
Type 'PCA' to extract principal components from the `VCF` file  
OR  
Specify covariate file.

* `-c` / `--covar` <int>  
If 'PCA' selected for the `-cf` / `--cfile` option, set the amount of PCs used for the analysis  
Else:  
Specify covariates used for analysis:  
Type the covariate name  
OR  
'1' selects first covariate from covariate file (second column), '2' the second covariate (third column) and so on.

* `-ac` / `--allcovariates`  
All covariates in the covariate file will be used.

* `-chr`/ `--chromosome` <str>  
Specify chromosomes for analysis.  
By default, all chromosomes will be analyzed.  
Input value has to be in the same format as the CHROM value in the VCF file

* `-gf` / `--genefile` <filename>  
Specify gene file.

* `-gt` / `--genethresh` <int>  
Set a gene distance threshold (in bp) when comparing genes to SNPs from GEMMA results.  
Only SNPs with distances below threshold will be considered for comparison of each gene.

* `-k` / `--relmatrix`  
Specify relatedness matrix file.

* `-o`/ `--output`  
Change the output directory.  
Default is the current working directory.

#### GEMMA affiliated options:

* `-lm` {1,2,3,4}  
Association Tests with a Linear Model.  
optional: specify which frequentist test to use (default: 1)  
1: performs Wald test  
2: performs likelihood ratio test  
3: performs score test  
4: performs all three tests

* `-gk` {1,2}  
Estimate Relatedness Matrix from genotypes.  
optional: specify which relatedness matrix to estimate (default: 1)  
1: calculates the centered relatedness matrix  
2: calculates the standardized relatedness matrix

* `-eigen`  
Perform Eigen-Decomposition of the Relatedness Matrix.

* `-lmm` {1,2,3,4}  
Association Tests with Univariate Linear Mixed Models.  
optional: specify which frequentist test to use (default: 1)  
1: performs Wald test  
2: performs likelihood ratio test  
3: performs score test  
4: performs all three tests  
To perform Association Tests with Multivariate Linear Mixed Models, set `-m` / `--multi` option

* `-bslmm` {1,2,3}  
Fit a Bayesian Sparse Linear Mixed Model  
optional: specify which model to fit (default: 1)  
1: fits a standard linear BSLMM  
2: fits a ridge regression/GBLUP  
3: fits a probit BSLMM

* `-m` / `--multi`  
performs multivariate linear mixed model analysis with specified phenotypes  
only active in combination with '-lmm' option

* `-w` / `--burn`  
specify burn-in steps when using BSLMM model.  
Default value: 100,000

* `-s` / `--sampling`  
specify sampling steps when using BSLMM model.  
Default value: 1,000,000

* `-smax` / `--snpmax`  
specify maximum value for 'gamma' when using BSLMM model.  
Default value: 300

#### Miscellaneous options:

* `-M` / `--memory` <int>  
set memory usage (in MB)  
if not specified, half of total memory will be used

* `-T` / `--threads` <int>  
set core usage  
if not specified, all available logical cores minus 1 will be used

* `-q` / `--minaf` <float>  
minimum minor allele frequency (MAF) of sites to be used (default: 0.01)  
input value needs to be a value between 0.0 and 1.0
  
* `-ts` / `--topsnp` <int>  
number of top SNPs of each phenotype to be summarized (default: 15)  
after analysis the specified amount of top SNPs from each phenotype will be considered

* `-P` / `--PCA` <int>  
perform PCA on phenotypes and use resulting PCs as phenotypes for GEMMA analysis  
optional: set amount of PCs to be calculated (default: 2)  
recommended amount of PCs: 2 - 10

* `-U` / `--UMAP` <int>  
perform UMAP on phenotypes and use resulting embeddings as phenotypes for GEMMA analysis  
optional: set amount of embeddings to be calculated (default: 2)  
recommended amount of embeddings: 1 - 5

* `-um` / `--umapmetric` <str>  
choose the metric for UMAP to use to compute the distances in high dimensional space  
Default: euclidean  
Available metrics: euclidean, manhattan, braycurtis, cosine, hamming, jaccard, hellinger

* `-t` / `--transform` <str>  
transform the input phenotype file  
applies the selected metric across rows (except `int`, which applies Blom's rank-based inverse normal transformation column-wise and handles negative values and `NA`s)  
Default: wisconsin  
Available metrics: total, max, normalize, range, standardize, hellinger, log, logp1, pa, wisconsin, int

* `-asc` / `--ascovariate`
Use dimensionality reduction of phenotype file via UMAP or PCA as covariates  
Only works in conjunction with `-U` / `--UMAP` or `-P` / `--PCA`

* `-KC` / `--kcpca` <float> 
Kinship calculation via principal component analysis instead of GEMMA's internal method  
optional: r-squared threshold for LD pruning (default: 0.5)

* `-sv` / `--sigval` <int>  
set value where to draw significant line in manhattan plot  
<int> represents -log10(1e-<int>).  
Default: Bonferroni corrected with total amount of SNPs used for analysis.  
set <int> to '0' to disable line

* `-cm` / `--correction` <method>  
multiple testing correction method to use for the significance threshold (`bonferroni` (default) or `fdr` for Benjamini-Hochberg FDR, which also appends `p_adj` to `best_p-values/*.csv` and `sig_SNPs_*.csv`).

* `--suggestive` <float>  
draw a dashed suggestive threshold line on Manhattan plots (accepts either a p-value `< 1`, e.g., `1e-5`, or a $-\log_{10}(p)$ value `>= 1`, e.g., `5.0`).

* `--geno-pca` <int>  
extract `<int>` genotype principal components from the filtered VCF as covariates; can be used standalone or combined with an external covariate CSV via `-cf <file.csv>`.

* `--geno` <float>  
maximum per-variant missingness rate in `[0.0, 1.0]` passed to `plink2 --geno`.

* `--mind` <float>  
maximum per-sample missingness rate in `[0.0, 1.0]` passed to `plink2 --mind`.

* `--hwe` <float>  
Hardy-Weinberg equilibrium exact test p-value threshold in `(0.0, 1.0]` passed to `plink2 --hwe`.

* `--sex-file` <filename>  
optional PLINK2 `--update-sex` file for datasets containing sex chromosomes (`chrX`/`chrY`).

* `--split-par` <build>  
optional PLINK2 `--split-par` build code (e.g., `b37`, `b38`, `hg19`, `hg38`) for human `chrX` pseudoautosomal regions.

* `--engine` {gemma,plink2,regenie}  
GWAS association backend: `gemma` (default), `plink2` (`plink2 --glm` linear and logistic/Firth regression), or `regenie` (two-step whole-genome regression; requires `regenie` installed on `PATH`).

* `--binary`  
treat phenotype as a binary case-control trait (enables logistic/Firth regression in `plink2` and `--bt --firth --approx` in `regenie`; `0`/`1` traits are also auto-detected).

* `--clump` / `--no-clump` / `--clump-auto-min` <int> / `--clump-p1` <float> / `--clump-r2` <float> / `--clump-kb` <int>  
run `plink --clump` LD clumping on association outputs to identify independent lead SNPs (defaults: `auto-min=20` clustered significant SNPs within `clump-kb`, `p1=1e-4`, `r2=0.5`, `kb=250`). Use `--clump` to force clumping, `--no-clump` to disable it, or `--clump-auto-min 0` to disable automatic triggering.

* `--locus-plot` / `--locus-window` <int> / `--locus-max` <int>  
generate LocusZoom-style regional LD + gene-track association plots around top/lead SNPs (defaults: `window=250` kb half-window, `max=5` loci per phenotype; gene track plotted when `-gf` is supplied).

* `--export-ssf`  
export standardized GWAS-SSF v1.0 summary statistics (`.ssf.tsv.gz` + MD5-checksummed `-meta.yaml` sidecar).

* `--plot-format` {png,pdf,svg}  
output image format for Manhattan, QQ, LocusZoom, QC, BSLMM, and summary plots (default: `png`).

* `--html-report` / `--no-html-report`  
a self-contained, offline interactive HTML summary report (`report_*.html`) is **enabled by default** with provenance/configuration summary, warning banner, QC attrition funnel, per-phenotype summary ($\lambda_{\text{GC}}$, $h^2 \pm \text{SE}$, top hit, loci count), tabbed plots with lightbox zoom, searchable/sortable gene-annotated SNP table with CSV download, clumped loci tables, candidate gene overview, and SSF links. Pass `--no-html-report` to disable (or `--html-report` to override `html_report = false` in a config file).

* `--resume`  
cache and reuse completed VCF filtering, genotype PCA, PLINK BED, and kinship matrix stages under `Output/.vcf2gwas_cache/`.

* `-nl` / `--nolabel`  
remove the SNP labels in the manhattan plot  
reduces runtime if analysis results in many significant SNPs

* `-nq` / `--noqc`  
deactivate Quality Control plots  
reduces runtime

* `-np` / `--noplot`  
deactivate Manhattan and QQ-plots  
reduces runtime

* `-fs`/ `--fontsize` <int>  
set the fontsize of plots.  
Default value: 26

* `-sd` / `--seed`  
perform UMAP with random seed  
reduces reproducibility

* `-r` / `--retain`  
keep all temporary intermediate files  
e.g. subsetted and filtered VCF and .csv files


### Output

*vcf2gwas* will create an output folder with a hierarchical structure consisting of multiple folders containing plots, summaries, GEMMA output files, log files and so on, depending on the selected options.

#### Interactive HTML Report (generated by default)
Every association run automatically writes a **self-contained, offline interactive HTML report** (`Summary/report_*.html`) that opens directly in any browser with no server or internet required (disable with `--no-html-report`). It brings the full run together in one place:
* **Provenance & diagnostics:** Exact command line, software version, run configuration, and warning banners for failed phenotypes, genomic inflation ($\lambda_{\text{GC}} > 1.15$), small sample sizes, or automatic LD clumping.
* **QC & per-phenotype overview:** Sample/variant attrition funnel and a per-phenotype summary table showing $N$, SNP counts, significance threshold, color-coded $\lambda_{\text{GC}}$ badges, GEMMA SNP heritability ($h^2 \pm \text{SE}$), top hit, and clumped loci count.
* **Interactive plots & tables:** Tabbed plot explorer (Manhattan, Q-Q, LocusZoom regional plots, QC, and BSLMM diagnostics) with click-to-zoom lightbox, a searchable/sortable gene-annotated SNP table with one-click CSV export, clumped lead-SNP tables, candidate gene overview tables, and links to exported GWAS-SSF files.

Below are the QQ-plot and manhattan-plot that are produced when running the test command mentioned in [Installation via conda](#installation-via-conda):  
<!--[Manhattan-plot](https://github.com/frankvogt/vcf2gwas/blob/main/files/lm_manh.png), [QQ-plot](https://github.com/frankvogt/vcf2gwas/blob/main/files/lm_qq.png)  -->
<img src="https://github.com/frankvogt/vcf2gwas/blob/main/files/lm_manh.png" alt="Manhattan-plot" width="50%"/><img src="https://github.com/frankvogt/vcf2gwas/blob/main/files/lm_qq.png" alt="QQ-plot" width="50%"/>  
The exemplary directory and file structure of the output folder after running a linear mixed model analysis on a single phenotype is shown below:

```
output/
├── .vcf2gwas_cache/          (created only when --resume is enabled)
└── 'model'                   (e.g. Linear_Mixed_Model, PLINK2_Logistic, REGENIE_Quantitative)
    ├── 'phenotype'
    │   ├── QQ
    │   │   └── QQ plot figure annotated with lambda_GC (.png/.svg/.pdf)
    │   ├── summary file (.txt)
    │   ├── association output file (.assoc.txt) & engine log
    │   ├── best_p-values
    │   │   ├── top 1% variants (.csv, includes p_adj under -cm fdr)
    │   │   ├── top 0.1% variants (.csv)
    │   │   └── top 0.01% variants (.csv)
    │   ├── clumping          (when --clump or smart auto-clumping runs)
    │   │   └── clumped lead SNPs (.csv)
    │   ├── locus_plots       (when --locus-plot is enabled)
    │   │   └── regional LD + gene-track figures (.png/.svg/.pdf)
    │   ├── ssf               (when --export-ssf is enabled)
    │   │   ├── summary statistics (.ssf.tsv.gz)
    │   │   └── metadata sidecar (-meta.yaml)
    │   ├── manhattan
    │   │   └── manhattan plot figure (.png/.svg/.pdf)
    │   └── significant SNP summary file (.csv)
    ├── Files
    │   └── files_'file'
    │       ├── PLINK BED files (.bed, .bim, .fam)
    │       ├── PLINK log file (.log)
    │       ├── GEMMA relatedness matrix (.txt) & log
    │       └── genotype PCA / combined covariate CSVs (when --geno-pca is used)
    ├── Logs
    │   └── analysis log file (.txt)
    ├── QC
    │   ├── phenotype QC plot (.png/.svg/.pdf)
    │   └── genotype QC plots (.png/.svg/.pdf)
    ├── Summary
    │   ├── summarized top/significant SNPs (.csv)
    │   ├── gene comparison & overview tables (Upstream, Overlapping, Downstream)
    │   ├── report_*.html     (enabled by default; disable with --no-html-report)
    │   └── top_SNPs
    │       └── phenotype top SNPs (.csv)
    └── vcf2gwas log file (.txt)
```

The names of the directories in quotes as well as the file names will vary based on the selected options and the file and phenotype names.

## License

Distributed under the terms of the GNU General Public License. See [LICENSE](https://github.com/frankvogt/vcf2gwas/blob/main/LICENSE) for more information.

## Contact

If you run into any troubles, please raise an issue on the github page.

## Acknowledgements

The GEMMA software was developed by:

[Xiang Zhou](http://www.xzlab.org/)  
Dept. of Biostatistics  
University of Michigan

Peter Carbonetto, Tim Flutre, Matthew Stephens, [Pjotr Prins](https://thebird.nl/) and [others](https://github.com/genetics-statistics/GEMMA/graphs/contributors) have also contributed to the development of the GEMMA software.  

* [Genome-wide efficient mixed-model analysis for association studies](https://doi.org/10.1038/ng.2310)  
* [Efficient multivariate linear mixed model algorithms for genome-wide association studies](https://doi.org/10.1038/nmeth.2848)  
* [Polygenic Modeling with Bayesian Sparse Linear Mixed Models](https://doi.org/10.1371/journal.pgen.1003264)
