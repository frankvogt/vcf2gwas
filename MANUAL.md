# *vcf2gwas* manual

## About

This manual is meant to clarify the most important options and possibilities when running *vcf2gwas*.  
**Note**: When running *vcf2gwas* via [docker](https://www.docker.com/), replace `vcf2gwas` in every command with `docker run -v /path/to/current-working-directory/:/vcf2gwas/ ghcr.io/frankvogt/vcf2gwas:latest`.  
To obtain example files for running *vcf2gwas*, run:

```
vcf2gwas --example
```

*(Or with the `-o` flag to choose a target directory: `vcf2gwas --example -o my_run`; the legacy alias `vcf2gwas -v test` is also supported.)*

Besides testing the installation, this will copy the bundled example input files (including `example.vcf.gz`, `example.csv`, `example_quant.csv`, `example_covar.csv`, `example_sex.txt`, `example_genes.gtf.gz`, and `example_chrx.vcf.gz`) to an `input/` folder in your current working directory.  
The VCF file `example.vcf.gz` contains pre-filtered SNP information of about 60 accessions of *A. thaliana* from the [1001 Genomes](https://1001genomes.org/accessions.html) project.  
The phenotype file `example.csv` is made up of the `avrRpm1` phenotype from the [AraPheno](https://arapheno.1001genomes.org/phenotype/17/) database for the same accessions.  
For copy-pasteable CLI and Python API test commands demonstrating all models, backends (`gemma`, `plink2`, `regenie`), QC filters, covariates + genotype PCs, GTF annotation, LD clumping, HTML reports, and `--resume` checkpointing on these example files, see [tests/CLI_TEST_COMMANDS.md](https://github.com/frankvogt/vcf2gwas/blob/main/tests/CLI_TEST_COMMANDS.md).

## Contents

* [GEMMA models](#gemma-models)
    * [Running a linear model analysis](#running-a-linear-model-analysis)
    * [Running a linear mixed model analysis](#running-a-linear-mixed-model-analysis)
    * [Running a bayesian sparse linear mixed model analysis](#running-a-bayesian-sparse-linear-mixed-model-analysis)
* [File related options](#file-related-options)
    * [Selecting multiple phenotype files](#selecting-multiple-phenotype-files)
    * [Analyzing multiple phenotypes](#analyzing-multiple-phenotypes)
    * [Transforming phenotype values](#transforming-phenotype-values)
    * [Adding covariates](#adding-covariates)
    * [Comparing results to specific genes](#comparing-results-to-specific-genes)
    * [Adding a relatedness matrix](#adding-a-relatedness-matrix)
    * [Analyzing a subset of chromosomes](#analyzing-a-subset-of-chromosomes)
    * [Changing the output directory](#changing-the-output-directory)
* [Miscellaneous options](#miscellaneous-options)
    * [Limiting memory and core usage](#limiting-memory-and-core-usage)
    * [Using dimensionality reduction of phenotypes for analysis](#using-dimensionality-reduction-of-phenotypes-for-analysis)
    * [Using PCA of genotypes instead of standard relatedness matrix](#using-pca-of-genotypes-instead-of-standard-relatedness-matrix)
    * [Filter out SNPs](#filter-out-snps)
    * [Change manhattan plot](#change-manhattan-plot)
    * [Change font size in all plots](#change-font-size-in-all-plots)
    * [GWAS backends (PLINK2 & REGENIE)](#gwas-backends-plink2--regenie)
    * [Direct PLINK1/PLINK2 inputs (--bfile / --pgen)](#direct-plink1plink2-inputs---bfile----pgen)
    * [LD clumping & regional LocusZoom plots](#ld-clumping--regional-locuszoom-plots)
    * [GWAS-SSF export (--export-ssf)](#gwas-ssf-export---export-ssf)
    * [Interactive HTML report & checkpointing (--resume)](#interactive-html-report--checkpointing---resume)
    * [Configuration files (--config)](#configuration-files---config)
    * [Input validation (--dry-run) & verbosity](#input-validation---dry-run--verbosity)
    * [Keep temporary files](#keep-temporary-files)
* [Python API Quickstart](#python-api-quickstart)
* [Output](#output)
    * [Quality Control](#quality-control)
    * [Plots](#plots)
    * [Summaries](#summaries)
* [Troubleshooting & FAQ](#troubleshooting--faq)

## GEMMA models

This sections demonstrates the usage of *vcf2gwas* when running the different analysis models of GEMMA.  

To read more in detail about the different models GEMMA is able to run, please refer to their [manual](https://github.com/genetics-statistics/GEMMA/blob/master/doc/manual.pdf).

### Running a linear model analysis

To run a linear model analysis with default settings, select a `VCF` file with the `-v/--vcf` and a phenotype file with the `-pf/--pfile` option, respectively. To select a specific phenotype from the phenotype file, utilize the `-p/--pheno` option:

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lm
```

This will use the first phenotype column in the phenotype file for analysis.

### Running a linear mixed model analysis

GEMMA offers univariate and multivariate linear mixed model analysis. 

#### Univariate linear mixed model

To run a linear mixed model analysis with default settings, type:

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lmm
```

This again uses the first phenotype column in the phenotype file to carry out the analysis.  
To analyse multiple phenotypes (for example the 1st, 2nd and 4th) independently, run:

```
vcf2gwas -v [filename] -pf [filename] -p 1 -p 2 -p 4 -lmm
```

This will carry out the univariate linear mixed model analysis for the 1st, 2nd and 4th phenotype column in the phenotype file.

#### Multivariate linear mixed model

To analyse these phenotypes jointly, employ the `-m/--multi` option:

```
vcf2gwas -v [filename] -pf [filename] -p 1 -p 2 -p 4 -lmm --multi
```

### Running a bayesian sparse linear mixed model analysis

Run a bayesian sparse linear mixed model analysis with any phenotype in the phenotype file:

```
vcf2gwas -v [filename] -pf [filename] -p [int] -bslmm
```

To change to amount of burn-in steps, sampling steps and maximum value for 'gamma' from their default values (100,000, 1,000,000 and 300, respectively), use the `-w/--burn`, `-s/--sampling` and `-smax/--snpmax` options, respectively.

## File related options

*vcf2gwas* is capable of analyzing multiple phenotypes from one or multiple phenotypes at once. 
Depending on the available cores and memory of the machine running the analysis and the number of phenotypes to be analyzed, the phenotype file will be split up during the analysis to ensure maximum efficiency by analyzing phenotypes in parallel.

### Selecting multiple phenotype files

*vcf2gwas* is able to take in multiple phenotype files by employing the `-pf/--pfile` option for each file:

```
vcf2gwas -v [filename] -pf [filename1] -pf [filename2] -p [int] -lmm
```

If multiple phenotypes are specified, these phenotypes will be analyzed in every phenotype file.
This is advantageous if one wants to analyze the same phenotypes with a different subset of the individuals in the `VCF` file. 

### Analyzing multiple phenotypes

To analyze multiple phenotypes in one run you can either specify multiple phenotypes (by either typing the phenotype names or specifying the phenotype column position)

```
vcf2gwas -v [filename] -pf [filename] -p [name1] -p [name2] -p [name3] -lmm

vcf2gwas -v [filename] -pf [filename] -p [num1] -p [num2] -p [num3] -lmm
```

or select all phenotypes in the phenotype file at once utilizing the `-ap/--allphenotypes` option:

```
vcf2gwas -v [filename] -pf [filename] -ap -lmm
```

### Transforming phenotype values

vcf2gwas offers the option to transform the phenotype values in the phenotype file(s). The selected metric (default: 'wisconsin') is applied across rows.  
To transform the phenotypes, employ the `-t/--transform` option and to change the metric to one of the other supported metrics, add it as an argument to the option:

```
vcf2gwas -v [filename] -pf [filename1] -p [int] -lmm -t hellinger
```

Now, vcf2gwas, transforms the phenotypes according to the hellinger metric.  
The following metrics are available:
* *total*: Divides each observation by row sum
* *max*: Divides each observation by row max
* *normalize*: Chord transformation, also euclidean normalization, making the length of each row 1
* *range*: Converts the range of the data to 0 and 1
* *standardize*: Standardizes each observation (i.e. z-score)
* *hellinger*: Square-root of the total transformation
* *log*: Returns ln(x+1)
* *logp1*: Returns ln(x) + 1, if x > 0. Otherwise returns 0
* *pa*: Converts data to binary absence (0) presence (1) data
* *wisconsin*: First divides an observation by the max of the column, then the sum of the row. That is, it applies ‘max’ down columns then ‘total’ across rows
* *int*: Rank-based inverse normal transformation (Blom's formula), applied **column-wise** across non-missing values. Accepts negative values, preserves `NA`s, and returns `0.0` for constant traits—ideal for skewed quantitative GWAS phenotypes.

These functions are taken from the [ecopy](https://ecopy.readthedocs.io/en/latest/index.html) package.

**Note**: If desired, one can also use the [dimensionality reduction](#using-dimensionality-reduction-of-phenotypes-for-analysis) options in conjunction with the transformation. vcf2gwas will first transform the phenotypes and then reduce the dimensionality of the transformed phenotypes according to the chosen method and use these results as phenotypes.

### Adding covariates

Covariates are supported with GEMMA's linear model (`-lm`) and linear mixed model (`-lmm`), as well as with `--engine plink2` and `--engine regenie`.  
To extract principal components from the `VCF` file for subsequent use as covariates, use `--geno-pca <int>` (or legacy `-cf PCA -c <int>`):

```
vcf2gwas -v [filename] -pf [filename] -p [num1] --geno-pca 2 -lmm
```

You can also **combine** an external covariate `.csv` file with genotype PCs in a single run:

```
vcf2gwas -v [filename] -pf [filename] -p [num1] -cf [covar.csv] -c 1 --geno-pca 3 -lmm
```

This merges the selected covariates from `covar.csv` with 3 genotype PCs (`PC1`–`PC3`) on overlapping samples (saving the merged covariate file in `Files/`).  

To use principal components or UMAP embeddings of the phenotypic data as covariates for the analysis, see [Using dimensionality reduction of phenotypes for analysis](#using-dimensionality-reduction-of-phenotypes-for-analysis).  

To supply only an external covariate `.csv` file formatted in the same way as the phenotype file, use `-cf/--cfile` and `-c/--covar`:

```
vcf2gwas -v [filename] -pf [filename] -p [num1] -cf [filename] -c 1 -lmm
```

Here, the 1st covariate column of the covariate file will be considered in the analysis of the selected phenotype.
Similarly to the phenotype options, multiple covariates can be selected (either by name or column number) as well as all at once using `-ac/--allcovariates`.  
**Note**: Even if no covariates were added to the analysis, GEMMA will always use the intercept as a covariate.

### Comparing results to specific genes

Comparing the GWAS results to specific genes of interest can be a tedious task. To facilitate this process, *vcf2gwas* comes with GFF gene files already built-in for the most common species. Comparison to a species can be selected by employing the `-gf/--genefile` option and the abbreviation for the species:

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lmm -gf [abbreviation]
```

Below are all supported species, their abbreviations as well as the used references and their sources:

|Species|Abbreviation|Scientific name|Reference|Source|
|---|---|---|---|---|
|Anopheles|AG|anopheles gambiae|AgamP4.51|[link](http://ftp.ensemblgenomes.org/pub/metazoa/release-51/gff3/anopheles_gambiae/)|
|Arabidopsis|AT|arabidopsis thaliana|TAIR10.51|[link](http://ftp.ensemblgenomes.org/pub/plants/release-51/gff3/arabidopsis_thaliana/)|
|C. elegans|CE|caenorhabditis elegans|WBcel235|[link](http://ftp.ensembl.org/pub/release-104/gff3/caenorhabditis_elegans/)|
|Fruit fly|DM|drosophila melanogaster|BDGP6.32|[link](http://ftp.ensembl.org/pub/release-104/gff3/drosophila_melanogaster/)|
|Zebrafish|DR|danio rerio|GRCz11|[link](http://ftp.ensembl.org/pub/release-104/gff3/danio_rerio/)|
|Chicken|GG|gallus gallus|GRCg6a|[link](http://ftp.ensembl.org/pub/release-104/gff3/gallus_gallus/)|
|Human|HS|homo sapiens|GRCh38.p13|[link](http://ftp.ensembl.org/pub/release-104/gff3/homo_sapiens/)|
|Mouse|MM|mus musculus|GRCm39|[link](http://ftp.ensembl.org/pub/release-104/gff3/mus_musculus/)|
|Rice|OS|oryza sativa|IRGSP-1.0.51|[link](http://ftp.ensemblgenomes.org/pub/plants/release-51/gff3/oryza_sativa/)|
|Rat|RN|rattus norvegicus|Rnor_6.0|[link](http://ftp.ensembl.org/pub/release-104/gff3/rattus_norvegicus/)|
|Yeast|SC|saccharomyces cerevisiae|R64-1-1|[link](http://ftp.ensembl.org/pub/release-104/gff3/saccharomyces_cerevisiae/)|
|Tomato|SL|solanum lycopersicum|SL3.0.51|[link](http://ftp.ensemblgenomes.org/pub/plants/release-51/gff3/solanum_lycopersicum/)|
|Grape|VV|vitis vinifera|12X.51|[link](http://ftp.ensemblgenomes.org/pub/plants/release-51/gff3/vitis_vinifera/)|
|Maize|ZM|zea mays|Zm-B73-REFERENCE-NAM-5.0.51|[link](http://ftp.ensemblgenomes.org/pub/plants/release-51/gff3/zea_mays/)|

Furthermore, *vcf2gwas* supports adding custom gene files in GFF3 (`.gff`, `.gff3`), GTF (`.gtf`), or comma-separated `.csv` format—including gzip-compressed `.gz` files—using the `-gf/--genefile` option:

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lmm -gf [filename.gtf.gz]
```

One can also add multiple 'gene-files' or use the built-in files in combination with 'gene-files' to efficiently compare the results of the analysis with different subsets of genes.

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lmm -gf [abbreviation] -gf [filename1] -gf [filename2]
```

If the file is in the `.csv` format, the file needs at least three columns containing information about chromosome, gene start position and gene stop position. These columns have to be named 'chr', 'start' and 'stop'.  

*vcf2gwas* recognizes chromosomes in the following formats (here the first chromosome): `Chr1`, `chr1`, `1`.  
If the chromosomes in the `VCF` file are of a different format, it is necessary that the chromosome information in the gene file is formatted in the same way, otherwise *vcf2gwas* won't recognize the information correctly.  

*vcf2gwas* will summarize the n best SNPs (specified with `-ts/--topsnp`) of every analyzed phenotype and compare them to the genes in the file, reporting any **overlapping gene** containing the SNP (`start <= pos <= stop`, `Distance = 0`) as well as the closest upstream and downstream genes within `-gt/--genethresh`.  

**Note**: Since for each SNP only the overlapping gene and closest upstream/downstream genes are shown, this feature serves as an initial candidate screen and closer inspection is recommended.

### Adding a relatedness matrix

Although *vcf2gwas* will by default calculate a relatedness matrix depending on the chosen model, one may want to add a different one instead to the analysis. This is possible by employing the `-k/--relmatrix` option:

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lmm -k [filename]
```

To use *vcf2gwas* to just calculate a relatedness matrix from the VCF file, run the `-gk` option:

```
vcf2gwas -v [filename] -gk 
```

To calculate the relatedness matrix and perform its eigen-decomposition in the same run, use the `-eigen` option:

```
vcf2gwas -v [filename] -eigen
```

Of course the `-eigen` option can also be used when supplying your own relatedness matrix with the `-k/--relmatrix` option.

### Analyzing a subset of chromosomes

By default *vcf2gwas* analyzes all chromosomes available in the `VCF` file. If one wants to analyze only a subset of the chromosomes, employ the `-chr/--chromosome` option:

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lmm -chr [num1] -chr [num2]
```

Here, only the two specified chromosomes chromosomes will be used for the analysis, speeding up the whole process.

### Changing the output directory

By default, *vcf2gwas* will save the output in the current working directory. To change to a unique output directory, use the `-o/--output` option to specify a path:

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lmm -o dir/example/
```

## Miscellaneous options

In this section other useful options of *vcf2gwas* will be elucidated.

### Limiting memory and core usage

By default *vcf2gwas* will use half of the available memory and all logical cores minus one. It can be important to limit usage of these resources especially when running the analysis on a machine shared with others.  
To set the memory (in MB) and core usage employ the `-M/--memory` and `-T/--threads` option, respectively:

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lmm -M 8000 -T 6
```

Now, *vcf2gwas* uses 8 GB of memory and 6 cores to carry out the analysis.  
It is recommended to not set the memory to less than 1 GB.

### Using dimensionality reduction of phenotypes for analysis

When analyzing many phenotypes it can be escpecially beneficial to reduce the phenotypic dimensions. This allows the user to analyze or account for underlying structures in their phenotypic data by either using the output of the dimensionality reduction as phenotypes for GEMMA or adding them as covariates to the analysis.  
*vcf2gwas* offers two often-used methods to reduce the dimensions: principal component analysis ([PCA](https://en.wikipedia.org/wiki/Principal_component_analysis)) and Uniform Manifold Approximation and Projection ([UMAP](https://arxiv.org/abs/1802.03426)).  
When using the ouput as phenotypes, both methods can be used either separately or simultaneously in the analysis.

#### PCA

To perform PCA on the phenotype data and use the principal components as phenotypes for the analysis, use the `-P/--PCA` option.  
By default, *vcf2gwas* will reduce the phenotype dimensionality to 2 PCs. To change this value to any value between 2 and 10, append the value to the option:

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lmm -P 3
```

Now, *vcf2gwas* will reduce the phenotype dimensionality to 3 instead of 2. *vcf2gwas* will also plot the variance explained of the principal components, so that the user can estimate the amount of sufficient PCs.

#### UMAP

To perform UMAP reduction on the phenotype data and use the embeddings as phenotypes for the analysis, use the `-U/--UMAP` option.  
By default, *vcf2gwas* will reduce the phenotype dimensionality to 2 embeddings. To change this value to any value between 1 and 5, append the value to the option:

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lmm -U 3
```

Now, *vcf2gwas* will reduce the phenotype dimensionality to 3 instead of 2.  

By default, *vcf2gwas* uses euclidean metric for UMAP calculations. The metric can be changed with the `-um/--umapmetric` option:

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lmm -U 3 -um manhattan
```

The manhattan metric is now used to calculate the UMAP embeddings.  
The following is a list of the available metrics:  
* *euclidean*
* *manhattan*
* *braycurtis*
* *cosine*
* *hamming*
* *jaccard*
* *hellinger*

#### Using PCs or UMAP embeddings as covariates

Another useful option is `-asc/--ascovariates`. It allows the user to utilize a variable amount principal components or UMAP embeddings of their phenotypic data as covariates in the analysis of said phenotypes:

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lmm -U 3 -asc
```

Here, the phenotypic dimensionality will be reduced to 3 UMAP embeddings which will be subsequently used as covariates for the analysis.  
**Note**: This option takes only effect in conjuction with either the `-U/--UMAP` or `-P/--PCA` option, but not both simultaneously. 
Furthermore, only one phenotype file can be added to the analysis to take advantage of this option.

### Using PCA of genotypes instead of standard relatedness matrix

*vcf2gwas* uses GEMMAs standard method of kinship calculation for the linear mixed model, which produces a relatedness matrix. Instead of using this standard method, the relatedness matrix can optionally be calculated via PCA by utilizing the `-KC/--kcpca` option.  
The SNP data from the VCF file will be pruned by linkage disequilibrium with a default r-squared threshold of 0.5. To change the threshold, append the value to the option:

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lmm -KC 0.8
```

### Filter out SNPs

By default, *vcf2gwas* will filter out SNPs with a minor allele frequency <= 0.01 via `bcftools`. Additional variant and sample QC filters can be applied during `plink2 --make-bed` conversion:

* `-q` / `--minaf <float>`: Minimum minor allele frequency (default: `0.01`).
* `--geno <float>`: Maximum per-variant missingness rate in `[0.0, 1.0]`.
* `--mind <float>`: Maximum per-sample missingness rate in `[0.0, 1.0]`.
* `--hwe <float>`: Hardy-Weinberg equilibrium exact test p-value threshold in `(0.0, 1.0]`.

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lmm -q 0.05 --geno 0.1 --mind 0.1 --hwe 1e-6
```

Exact variant and sample counts before and after filtering are logged automatically, and an informative error is raised if zero variants or samples remain.

If your VCF includes sex chromosomes (`chrX`/`chrY`) and `plink2` requests sex information, supply a PLINK2 sex file via `--sex-file <filename>` (and optionally `--split-par b38` for human pseudoautosomal regions), or restrict to autosomes with `-chr`.

### Change manhattan plot

The manhattan plot produced from association results features by default a significance threshold line (Bonferroni-corrected $\alpha = 0.05$ across analyzed SNPs). Alternatively, Benjamini-Hochberg FDR correction can be selected via `-cm fdr` (`--correction fdr`), which also appends a `p_adj` column to `best_p-values/*.csv` and `sig_SNPs_*.csv`. QQ plots are automatically annotated with the genomic inflation factor ($\lambda_{\text{GC}}$).

An optional dashed suggestive threshold line can be added via `--suggestive` (accepting either a p-value `< 1`, e.g. `1e-5`, or $-\log_{10}(p)$ `>= 1`), and plot output formats can be switched between `png` (default), `pdf`, and `svg` via `--plot-format`:

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lmm -cm fdr --suggestive 1e-5 --plot-format svg
```

To change the significance threshold line manually, use the `-sv/--sigval` option:

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lmm -sv 7
```

The line will now be drawn at *-log10(1e-7)*.  
To disable the line and not label any SNPs, change the value to 0.

To remove the SNP lables completely, utilize the `-nl/--nolabel` option.  

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lmm -nl
```

**Note**: This can be beneficial to reduce the overall runtime when the analysis results in many significant SNPs.  

To deactivate the manhattan and QQ-plots completely, employ the `-np/--noplot` option.

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lmm -np
```

**Note**: This can be beneficial when using custom vcf files missing e.g. variant positions, or to reduce overall runtime.

### Change font size in all plots

Since the resulting plots may be used in various contexts, the font size of the plots produced by *vcf2gwas* can be changed by using the `-fs/--fontsize` option.

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lmm -fs 20
```

The font sizes of the plots will now be changed from the default value of 26 pt to 20 pt.

### GWAS backends (PLINK2 & REGENIE)

In addition to the default GEMMA backend (`--engine gemma`), *vcf2gwas* supports pluggable GWAS backends that normalize their outputs into the same downstream post-processing, plotting, gene-annotation, LD-clumping, and HTML-reporting pipeline:

* **PLINK2 (`--engine plink2`):** Runs `plink2 --glm` for fast covariate/PC-adjusted linear regression on quantitative traits, or logistic/Firth regression (`firth-fallback`) on binary case-control traits when `--binary` is set (or when `0`/`1` binary phenotypes are auto-detected):

```
vcf2gwas -v [filename] -pf [filename] -p 1 --engine plink2 --binary --geno-pca 3
```

* **REGENIE (`--engine regenie`):** Runs two-step whole-genome regression (`regenie --step 1` and `--step 2`, adding `--bt --firth --approx` for binary traits) for large/biobank-scale cohorts. Requires `regenie` installed on `PATH` (e.g., `conda install -c conda-forge -c bioconda regenie`):

```
vcf2gwas -v [filename] -pf [filename] -p 1 --engine regenie -cf [covar.csv] -ac --geno-pca 2
```

### Direct PLINK1/PLINK2 inputs (--bfile / --pgen)

In addition to VCF files (`-v/--vcf`), *vcf2gwas* accepts pre-converted PLINK binary datasets directly (skipping `bcftools`):

```bash
# PLINK1 (.bed / .bim / .fam)
vcf2gwas --bfile cohort -pf phenotypes.csv -ap -lmm

# PLINK2 (.pgen / .pvar / .psam)
vcf2gwas --pgen cohort_p2 -pf phenotypes.csv -ap --engine plink2
```

Exactly one genotype source (`-v`, `--bfile`, or `--pgen`) may be specified. QC filters (`-q/--minaf`, `--geno`, `--mind`, `--hwe`), `--geno-pca`, `--sex-file`, `--split-par`, `--dry-run`, and `--resume` all work seamlessly.

### LD clumping & regional LocusZoom plots

To collapse correlated association peaks into independent lead SNPs, *vcf2gwas* supports both **smart automatic** and explicit `plink --clump` post-processing:

* **Auto-clumping (on by default):** Automatically runs `plink --clump` whenever a phenotype has at least `--clump-auto-min` (default: `20`) significant SNPs with at least one pair on the same chromosome within `--clump-kb` (default: `250 kb`).
* **Force clumping:** Pass `--clump` to always run clumping regardless of hit count.
* **Disable clumping:** Pass `--no-clump` (or `--clump-auto-min 0`) to turn automatic clumping off.

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lmm --clump --clump-p1 1e-4 --clump-r2 0.5 --clump-kb 250
```

Clumped lead-SNP tables are written to `clumping/*_clumped.csv` inside each phenotype's output folder and displayed in the HTML report.

To generate **LocusZoom-style regional association plots** colored by pairwise LD ($r^2$) around lead/top SNPs (with an aligned gene-track subplot when `-gf` is supplied):

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lmm -gf AT --locus-plot --locus-window 250 --locus-max 5
```

Regional plots are written to `locus_plots/` in the selected `--plot-format` (`png`, `pdf`, or `svg`) and embedded in the HTML report.

### GWAS-SSF export (--export-ssf)

Export standardized GWAS-Catalog-compatible Summary Statistics Format (SSF v1.0) files (`.ssf.tsv.gz`) alongside an MD5-checksummed `-meta.yaml` sidecar:

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lmm --export-ssf
```

Outputs are saved under `ssf/` inside each phenotype's folder and linked from the HTML report.

### Interactive HTML report & checkpointing (--resume)

* **HTML report (enabled by default; disable with `--no-html-report`):** Generates a self-contained, offline interactive report (`report_*.html`) inside `Summary/` displaying:
  * Provenance/command line, software version, and run configuration summary
  * Warning banner for failed phenotypes or genomic inflation ($\lambda_{\text{GC}} > 1.10$ or $< 0.90$)
  * QC sample/variant attrition funnel across pipeline steps
  * Per-phenotype summary table ($\lambda_{\text{GC}}$ badges, GEMMA SNP heritability $h^2 \pm \text{SE}$, significant/clumped loci counts, top hit)
  * Tabbed plot explorer (Manhattan, QQ, LocusZoom regional plots, QC, BSLMM) with click-to-zoom lightbox
  * Searchable/sortable gene-annotated SNP table with CSV download, clumped loci tables, candidate gene overview tables, and SSF export links
  *(Use `--html-report` to force-enable if `html_report = false` is set in a `--config` file.)*
* **Stage checkpointing (`--resume`):** Caches completed VCF/PLINK filtering, genotype PCA, PLINK BED conversion, and GEMMA relatedness matrix stages under `Output/.vcf2gwas_cache/` keyed by file metadata and filter parameters. Re-running with `--resume` reuses matching cached stages automatically:

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lmm --geno-pca 2 -cm fdr --locus-plot --export-ssf --resume
```

### Configuration files (--config)

Instead of passing long CLI commands, you can store options in a `.toml`, `.json`, or `.yaml`/`.yml` file and override individual settings on the command line:

```toml
# config.toml
[vcf2gwas]
vcf = "input/example.vcf.gz"
pfile = ["input/example.csv"]
pheno = ["1"]
lmm = 1
geno_pca = 2
genefile = ["AT"]
correction = "fdr"
suggestive = 1e-5
locus_plot = true
export_ssf = true
resume = true
output = "results"
```

```
vcf2gwas --config config.toml
vcf2gwas --config config.toml --threads 4 --dry-run
```

*(Note: on Python 3.10, `.toml` files require `tomli`, which is declared in package dependencies; Python 3.11+ uses stdlib `tomllib`.)*

### Input validation (--dry-run) & verbosity

* **Dry-run (`--dry-run`):** Checks required external tools on `PATH`, verifies all input files, checks VCF–phenotype–covariate sample ID overlap, inspects phenotype variance and binary coding, and confirms chromosome naming compatibility (`chr1` vs `1`) without running GWAS:

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lmm -gf [genes.gtf.gz] --dry-run
```

* **Verbosity (`--verbose` / `--quiet`):** Use `--verbose` to display `[DEBUG]` diagnostics or `--quiet` to silence routine stdout while still saving complete log files to disk.

### Keep temporary files

During the analysis, various temporary files like subsetted and filtered VCF and `.csv` files are produced. By default they are removed once they are no longer needed but if one wants to retain these files, employ the `-r/--retain` option:

```
vcf2gwas -v [filename] -pf [filename] -p 1 -lmm -r
```

## Python API Quickstart

`vcf2gwas` can be embedded directly in Python workflows using typed dataclasses and in-process execution:

```python
from vcf2gwas import GwasConfig, run_gwas, validate_config

cfg = GwasConfig.from_file("config.toml", threads=4)
report = validate_config(cfg)
print(report.format_report())

if report.ok:
    res = run_gwas(cfg)
    print(f"SNPs: {res.snp_total}, Significant: {res.snp_sig}, lambda_GC: {res.lambda_gc}")
    print(f"Heritability: {res.heritability}")
    print(f"Locus plots: {res.locus_plots}, SSF files: {res.ssf_files}")
    print(f"HTML report: {res.html_report}")
```

## Output

The following part shows some of the output plots and summaries produced by the analysis of the example files using the linear mixed model and standard options.

### Quality Control

*vcf2gwas* will produce quality control plots (saved in the `QC` directory) for the phenotype data as well as the genotype data:  

* For every analyzed phenotype, its distribution will be plotted.
* For every chromosome of the genotype data, the raw variant density and, if available, DP (depth of coverage), MQ (mapping quality) and QD (Qual normalized by Depth) will be plotted.

To reduce the runtime, quality control can be deactivated with the option `-nq/--noqc`.  

### Plots

Manhattan-plot labeling significant SNPs with a standard significant value threshold of *-log10(1e-6)*:
<img src="https://github.com/frankvogt/vcf2gwas/blob/main/files/lmm_manh.png" alt="Manhattan-plot" width="75%"/>

QQ-plot comparing the expected and observed probability distributions:
<img src="https://github.com/frankvogt/vcf2gwas/blob/main/files/lmm_qq.png" alt="QQ-plot" width="75%"/>

### Summaries

Amongst other things, *vcf2gwas* sorts the SNPs of every analyzed phenotype, records the genomic inflation factor ($\lambda_{\text{GC}}$) and GEMMA SNP heritability ($h^2 \pm \text{SE}$, when available) in logs, QQ plots, and `Summary_*.txt`, appends `p_adj` under `-cm fdr`, automatically runs LD clumping when significant SNPs cluster (`clumping/*_clumped.csv`; disable with `--no-clump`), optionally exports LocusZoom plots (`--locus-plot`) and GWAS-SSF files (`--export-ssf`), and compares top/significant SNPs against gene annotations (reporting **Overlapping gene** at `Distance = 0` alongside **Upstream gene** and **Downstream gene**). A self-contained interactive `report_*.html` is generated by default (disable with `--no-html-report`). Below is an example [output](https://github.com/frankvogt/vcf2gwas/blob/main/files/compared_summarized_top_SNPs_complete_example.csv) of a gene comparison when supplying a [gene file](https://github.com/frankvogt/vcf2gwas/blob/main/files/NLR.csv) containing information about NLR genes in *A. thaliana*:

||||Upstream gene|Upstream gene|Upstream gene|Upstream gene||Downstream gene|Downstream gene|Downstream gene|Downstream gene|
|---|---|---|---|---|---|---|---|---|---|---|---|
|SNP ID|Chr|Phenotypes|ID|Comment|Name|Distance|SNP pos|Distance|Name|Comment|ID|
|3:2237364|3|avrRpm|AT3G07040.1|NB-ARC domain-containing disease resistance protein|RPM1|8340|2237364|||||
|3:2237394|3|avrRpm|AT3G07040.1|NB-ARC domain-containing disease resistance protein|RPM1|8370|2237394|||||
|3:2237446|3|avrRpm|AT3G07040.1|NB-ARC domain-containing disease resistance protein|RPM1|8422|2237446|||||
|3:2237452|3|avrRpm|AT3G07040.1|NB-ARC domain-containing disease resistance protein|RPM1|8428|2237452|||||
|3:2289171|3|avrRpm|AT3G07040.1|NB-ARC domain-containing disease resistance protein|RPM1|60147|2289171|||||
|2:975138|2|avrRpm|AT2G03030.1|Toll-Interleukin-Resistance (TIR) domain family protein||84618|975138|28330||Toll-Interleukin-Resistance (TIR) domain family protein|AT2G03300.1|
|2:975234|2|avrRpm|AT2G03030.1|Toll-Interleukin-Resistance (TIR) domain family protein||84714|975234|28234||Toll-Interleukin-Resistance (TIR) domain family protein|AT2G03300.1|
|2:975320|2|avrRpm|AT2G03030.1|Toll-Interleukin-Resistance (TIR) domain family protein||84800|975320|28148||Toll-Interleukin-Resistance (TIR) domain family protein|AT2G03300.1|
|2:975405|2|avrRpm|AT2G03030.1|Toll-Interleukin-Resistance (TIR) domain family protein||84885|975405|28063||Toll-Interleukin-Resistance (TIR) domain family protein|AT2G03300.1|
|2:975411|2|avrRpm|AT2G03030.1|Toll-Interleukin-Resistance (TIR) domain family protein||84891|975411|28057||Toll-Interleukin-Resistance (TIR) domain family protein|AT2G03300.1|
|2:975490|2|avrRpm|AT2G03030.1|Toll-Interleukin-Resistance (TIR) domain family protein||84970|975490|27978||Toll-Interleukin-Resistance (TIR) domain family protein|AT2G03300.1|
|2:975590|2|avrRpm|AT2G03030.1|Toll-Interleukin-Resistance (TIR) domain family protein||85070|975590|27878||Toll-Interleukin-Resistance (TIR) domain family protein|AT2G03300.1|
|1:11273854|1|avrRpm|||||11273854|14598|RAC1|Disease resistance protein (TIR-NBS-LRR class) family|AT1G31540.2|
|1:11273813|1|avrRpm|||||11273813|14639|RAC1|Disease resistance protein (TIR-NBS-LRR class) family|AT1G31540.2|
|3:2165688|3|avrRpm|||||2165688|60264|RPM1|NB-ARC domain-containing disease resistance protein|AT3G07040.1|

## Troubleshooting & FAQ

* **Chromosome naming mismatch (`chr1` vs `1`) with `-chr` or `-gf`:**  
  Ensure `-chr` values exactly match the `CHROM` column in your VCF (`bcftools query -f '%CHROM\n' your.vcf.gz | sort -u`). Run `vcf2gwas ... --dry-run` first to catch VCF vs gene-file naming mismatches before computation.
* **No SNPs remaining after filtering (`-q/--minaf`, `--geno`, `--hwe`):**  
  Small or sparse VCFs can drop to 0 biallelic variants under strict `--minaf`, `--geno`, or `--hwe` filters. Check the logged before/after variant counts and relax `-q` (e.g., `-q 0.01`) or missingness thresholds.
* **Zero or very few overlapping sample IDs:**  
  Sample IDs in column 1 of phenotype/covariate CSVs must match the sample headers in the VCF (`bcftools query -l your.vcf.gz`). Watch out for trailing whitespace or mismatched prefixes. `--dry-run` reports the exact overlap count upfront.
* **Sex chromosome errors in PLINK2 (`chrX`/`chrY`):**  
  If `plink2 --make-bed` reports missing sex information, supply sample sex metadata via `--sex-file <file>` (and `--split-par hg38` for human data) or filter to autosomes with `-chr`.
* **GEMMA GSL / fitting errors on constant or extreme-scale phenotypes:**  
  Constant (zero-variance) traits cannot be fit; traits spanning extreme orders of magnitude (`> 1e6` or `< 1e-6`) can cause GSL domain errors in GEMMA. Normalize first with `-t standardize` (or validate upfront with `--dry-run`).
* **Binary case-control traits:**  
  GEMMA treats phenotypes linearly. For case-control phenotypes, use `--engine plink2 --binary` (logistic/Firth regression) or `--engine regenie --binary`. `0`/`1` traits automatically pass `--1` to PLINK2.

