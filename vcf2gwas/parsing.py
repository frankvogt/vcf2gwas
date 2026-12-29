#!/usr/bin/env python

"""
Copyright (C) 2021, Frank Vogt

This file is part of vcf2gwas.

vcf2gwas is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

vcf2gwas is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with vcf2gwas.  If not, see <https://www.gnu.org/licenses/>.
"""

import argparse
import os

import psutil

from vcf2gwas import __version__


def get_default_memory_mb() -> int:
    """Return half of system RAM in MB, with a safe fallback for restricted environments."""
    try:
        mem_mb = int(((psutil.virtual_memory().total / 1e9) // 2) * 1e3)
        return max(1000, mem_mb)
    except Exception:
        return 4000


def get_default_threads() -> int:
    """Return available logical CPU count minus one, clamped to at least 1."""
    return max(1, (os.cpu_count() or 1) - 1)


def set_version_number():
    return __version__

def delete_string(args, strings):

    for string in strings:
        temp_list = [i for i, e in enumerate(args) if e == string]
        temp_list2 = [x+1 for x in temp_list]
        temp_list = temp_list+temp_list2
        args = [j for i, j in enumerate(args) if i not in temp_list]
    return args

def getArgs(argv=None):
    """Description:
    Sets up Argument Parser and returns input arguments"""

    pre_parser = argparse.ArgumentParser(add_help=False)
    pre_parser.add_argument("--config", type=str, default=None)
    pre_args, _ = pre_parser.parse_known_args(argv)

    parser = argparse.ArgumentParser(formatter_class=argparse.RawTextHelpFormatter, description='Command-line interface for vcf2gwas.\n \nExample usage: vcf2gwas -v <VCF file> -pf <phenotype file> -ap -lmm', epilog="For a detailed description of all options, please refer to the manual.")
    version = set_version_number()

    # Options with variable input
    parser.add_argument(
        '--version', action='version', version=f'%(prog)s Version {version}'
    )
    parser.add_argument(
        '--config', metavar="<filename>", type=str, default=None,
        help="load pipeline options from a .toml, .json, or .yaml configuration file (CLI flags override config values)"
    )
    parser.add_argument(
        '--example', action='store_true', default=False,
        help="copy bundled example input files and run the built-in example workflow (alias for '-v test')"
    )
    parser.add_argument(
        '--dry-run', action='store_true', default=False,
        help="validate binaries, input files, sample overlap, phenotypes, and chromosomes without running GWAS"
    )
    parser.add_argument(
        '--verbose', action='store_true', default=False,
        help="enable verbose diagnostic output"
    )
    parser.add_argument(
        '--quiet', action='store_true', default=False,
        help="suppress routine console output (full logs are still written to disk)"
    )
    parser.add_argument(
        '--timestamp', type=str
    )
    parser.add_argument(
        "-v", "--vcf", metavar="<filename>", required=False, default=None, type=str, help="Genotype .vcf or .vcf.gz filename (required unless --config specifies 'vcf' or --example is used)"
    )
    parser.add_argument(
        "-pf", "--pfile", metavar="<filename>", action="append", type=str,
        help="specify phenotype filename \ncomma separated .csv file \nfirst column individuals, second column and onwards phenotypes"
    )
    parser.add_argument(
        "-cf", "--cfile", metavar="<filename>", type=str,
        help="To extract principal components from the VCF file, type 'PCA' \nOR \nspecify covariate filename \ncomma separated .csv file \nfirst column individuals, second column and onwards covariates"
    )
    parser.add_argument(
        "-p", "--pheno", metavar="<int/str>", action="append", type=str,
        help="if 'PCA' selected with the -cf/--cfile option, set the amount of PCs used for analysis \nelse: specify phenotypes used for analysis: \n type phenotype name \nOR \n '1' selects first phenotype from phenotype file (second column),\n '2' the second phenotype (third column) and so on"
    )
    parser.add_argument(
        "-c", "--covar", metavar="<int/str>", action="append", type=str,
        help="specify covariates used for analysis: \n type covariate name \nOR \n '1' selects first covariate from covariate file (second column),\n '2' the second covariate (third column) and so on"
    )
    parser.add_argument(
        "-gf", "--genefile", metavar="<filename>", action="append", type=str,
        help= "specify gene file name OR one of the abbreviations for common species \nresulting SNPs from analysis will be compared to these genes \n GFF3 formatted .gff file \nOR \n comma separated .csv file \n file must contain at least three columns: \n  -'chr' column containing chromosome value (same format as in VCF file \n  -'start' column containing start position of gene \n  -'stop' column containing stop position of gene \nfor further formatting information, please refer to the manual"
    )
    parser.add_argument(
        "-gt", "--genethresh", metavar="<int>", type=int, default=100000,
        help="set gene distance threshold when comparing genes (in bp) (default: %(default)s) \nonly SNPs with distances below threshold will be considered for comparison of each gene"
    )
    parser.add_argument(
        "-q", "--minaf", metavar="<float>", type=float, default=0.01,
        help="minimum minor allele frequency (MAF) of sites to be used (default: %(default)s) \ninput value needs to be a value between 0.0 and 1.0 "
    )
    parser.add_argument(
        "-chr", "--chromosome", metavar="<int/str>", action="append", type=str,
        help="specify chromosomes for analysis \nby default, all chromosomes will be analyzed \ninput value has to be in the same format as the CHROM value in the VCF file"
    )
    parser.add_argument(
        "-ts", "--topsnp", metavar="<int>", type=int, default=15,
        help="number of top SNPs of each phenotype to be summarized (default: %(default)s) \nafter analysis the specified amount of top SNPs from each phenotype will be considered"
    )
    parser.add_argument(
        "-M", "--memory", metavar="<int>", type=int, default=get_default_memory_mb(),
        help="set memory usage (in MB) \nif not specified, half of total memory will be used (%(default)s MB)"
    )
    parser.add_argument(
        "-T", "--threads", metavar="<int>", type=int, default=get_default_threads(),
        help="set core usage \nif not specified, all available logical cores minus 1 will be used (%(default)s cores)"
    )
    parser.add_argument(
        "-k", "--relmatrix", metavar="<filename>", type=str,
        help="specify relatedness matrix file name \nfor formatting details please refer to the manual"
    )
    parser.add_argument(
        "-P", "--PCA", metavar="<int>", type=int, nargs="?", const=2,
        help="perform PCA on phenotypes and use resulting PCs as phenotypes for GEMMA analysis \noptional: set amount of PCs to be calculated (default: %(const)s) \nrecommended amount of PCs: 2 - 10"
    )
    parser.add_argument(
        "-U", "--UMAP", metavar="<int>", type=int, nargs="?", const=2,
        help="perform UMAP on phenotypes and use resulting embeddings as phenotypes for GEMMA analysis \noptional: set amount of embeddings to be calculated (default: %(const)s) \nrecommended amount of embeddings: 1 - 5"
    )
    parser.add_argument(
        "-um", "--umapmetric", metavar="<str>", type=str, default="euclidean", choices=["euclidean", "manhattan", "braycurtis", "cosine", "hamming", "jaccard", "hellinger"],
        help="choose the metric for UMAP to use to compute the distances in high dimensional space \nDefault: %(default)s \nAvailable metrics: %(choices)s"
    )
    parser.add_argument(
        "-t", "--transform", metavar="<str>", type=str, nargs="?", const="wisconsin", choices=['total', 'max', 'normalize', 'range', 'standardize', 'hellinger', 'log', 'logp1', 'pa', 'wisconsin', 'int'],
        help="transform the input phenotype file \napplies the selected metric (note: 'int' applies rank-based inverse normal transformation per column) \nDefault: %(const)s \nAvailable metrics: %(choices)s"
    )
    parser.add_argument(
        "-KC", "--kcpca", metavar="<float>", nargs='?', const=0.5, type=float,
        help="Kinship calculation via principal component analysis instead of GEMMA's internal method \noptional: r-squared threshold for LD pruning (default: %(const)s)"
    )
    parser.add_argument(
        "-sv", "--sigval", metavar="<float>", type=float,
        help="set value where to draw significant line in manhattan plot \n<int> represents -log10(1e-<int>) \ndefault: Bonferroni corrected with total amount of SNPs used for analysis \nset <int> to '0' to disable line"
    )
    parser.add_argument(
        "-cm", "--correction", metavar="<method>", type=str, choices=["bonferroni", "fdr"], default="bonferroni",
        help="multiple testing correction method to use for significance threshold \noptions: 'bonferroni' (default) or 'fdr' (Benjamini-Hochberg)"
    )
    parser.add_argument(
        "--sex-file", metavar="<filename>", type=str, default=None,
        help="optional PLINK2 --update-sex file for datasets containing sex chromosomes (chrX/chrY)"
    )
    parser.add_argument(
        "--split-par", metavar="<build>", type=str, default=None,
        help="optional PLINK2 --split-par build code (e.g. b37, b38, hg19, hg38) for human chrX pseudoautosomal regions"
    )
    parser.add_argument(
        "--geno-pca", metavar="<int>", type=int, default=None,
        help="extract <int> genotype principal components from the VCF as covariates (can be combined with -cf <file.csv>)"
    )
    parser.add_argument(
        "--geno", metavar="<float>", type=float, default=None,
        help="maximum per-variant missingness rate in [0.0, 1.0] passed to plink2 --geno"
    )
    parser.add_argument(
        "--mind", metavar="<float>", type=float, default=None,
        help="maximum per-sample missingness rate in [0.0, 1.0] passed to plink2 --mind"
    )
    parser.add_argument(
        "--hwe", metavar="<float>", type=float, default=None,
        help="Hardy-Weinberg equilibrium exact test p-value threshold in (0.0, 1.0] passed to plink2 --hwe"
    )
    parser.add_argument(
        "--suggestive", metavar="<float>", type=float, default=None,
        help="draw suggestive threshold line on Manhattan plots (p-value < 1 or -log10(p) >= 1)"
    )
    parser.add_argument(
        "--bfile", metavar="<prefix>", type=str, default=None,
        help="direct PLINK1 binary fileset prefix (.bed/.bim/.fam) as genotype input instead of -v/--vcf"
    )
    parser.add_argument(
        "--pgen", metavar="<prefix>", type=str, default=None,
        help="direct PLINK2 binary fileset prefix (.pgen/.pvar/.psam) as genotype input instead of -v/--vcf"
    )
    parser.add_argument(
        "--clump", action="store_true", default=False,
        help="force LD clumping via plink --clump on association results regardless of hit count"
    )
    parser.add_argument(
        "--no-clump", action="store_true", default=False,
        help="disable LD clumping (including automatic clumping of clustered significant SNPs)"
    )
    parser.add_argument(
        "--clump-auto-min", metavar="<int>", type=int, default=20,
        help="auto-enable LD clumping when a phenotype has >= <int> clustered significant SNPs within --clump-kb (0 disables; default: %(default)s)"
    )
    parser.add_argument(
        "--clump-p1", metavar="<float>", type=float, default=1e-4,
        help="index SNP p-value threshold for LD clumping (default: %(default)s)"
    )
    parser.add_argument(
        "--clump-r2", metavar="<float>", type=float, default=0.5,
        help="LD r^2 threshold for clumping (default: %(default)s)"
    )
    parser.add_argument(
        "--clump-kb", metavar="<int>", type=int, default=250,
        help="physical window (kb) for LD clumping (default: %(default)s)"
    )
    parser.add_argument(
        "--locus-plot", action="store_true", default=False,
        help="generate LocusZoom-style regional LD + gene-track plots around top independent lead SNPs"
    )
    parser.add_argument(
        "--locus-window", metavar="<kb>", type=int, default=250,
        help="half-window size in kb around each lead SNP for --locus-plot (default: %(default)s)"
    )
    parser.add_argument(
        "--locus-max", metavar="<int>", type=int, default=5,
        help="maximum number of regional locus plots per phenotype (default: %(default)s)"
    )
    parser.add_argument(
        "--export-ssf", action="store_true", default=False,
        help="export standardized GWAS-SSF summary statistics (.ssf.tsv.gz + -meta.yaml sidecar)"
    )
    parser.add_argument(
        "--engine", metavar="<backend>", type=str, choices=["gemma", "plink2", "regenie"], default="gemma",
        help="GWAS association engine backend: 'gemma' (default), 'plink2', or 'regenie'"
    )
    parser.add_argument(
        "--binary", action="store_true", default=False,
        help="treat phenotype as binary case-control trait (logistic/Firth regression in plink2/regenie)"
    )
    parser.add_argument(
        "--plot-format", metavar="<fmt>", type=str, choices=["png", "pdf", "svg"], default="png",
        help="output image format for generated plots: 'png' (default), 'pdf', or 'svg'"
    )
    parser.add_argument(
        "--html-report", action="store_true", default=None,
        help="generate the interactive HTML summary report (enabled by default; use --no-html-report to disable)"
    )
    parser.add_argument(
        "--no-html-report", action="store_true", default=False,
        help="disable automatic generation of the interactive HTML summary report"
    )
    parser.add_argument(
        "--resume", action="store_true", default=False,
        help="resume from cached stage artifacts in Output/.vcf2gwas_cache/"
    )
    parser.add_argument(
        "-w", "--burn", metavar="<int>", type=int, default=100000,
        help="specify burn-in steps when using BSLMM model \ndefault: %(default)s"
    )
    parser.add_argument(
        "-s", "--sampling", metavar="<int>", type=int, default=1000000,
        help="specify sampling steps when using BSLMM model \ndefault: %(default)s"
    )
    parser.add_argument(
        "-smax", "--snpmax", metavar="<int>", type=int, default=300,
        help="specify maximum value for 'gamma' when using BSLMM model \ndefault: %(default)s"
    )
    parser.add_argument(
        "-fs", "--fontsize", metavar="<int>", type=int, default=26,
        help="Set the fontsize of plots \ndefault: %(default)s"
    )
    parser.add_argument(
        "-o", "--output", metavar="<path>", type=str, default=os.getcwd(),
        help="change the output directory \ndefault: %(default)s\ndirectory will be created if non-existent"
    )

    # GEMMA models
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "-lm", type=int, choices=[1,2,3,4], nargs="?", const=1,
        help="Association Tests with a Linear Model \noptional: specify which frequentist test to use (default: %(const)s) \n 1: performs Wald test \n 2: performs likelihood ratio test \n 3: performs score test \n 4: performs all three tests"
    )
    group.add_argument(
        "-gk", type=int, choices=[1,2], nargs="?", const=1,
        help="Estimate Relatedness Matrix from genotypes \noptional: specify which relatedness matrix to estimate (default: %(const)s) \n 1: calculates the centered relatedness matrix \n 2: calculates the standardized relatedness matrix"
    )
    group.add_argument(
        "-eigen", action="store_true",
        help="Perform Eigen-Decomposition of the Relatedness Matrix "
    )
    group.add_argument(
        "-lmm", type=int, choices=[1,2,3,4], nargs="?", const=1,
        help="Association Tests with Univariate Linear Mixed Models \noptional: specify which frequentist test to use (default: %(const)s) \n 1: performs Wald test \n 2: performs likelihood ratio test \n 3: performs score test \n 4: performs all three tests \nTo perform Association Tests with Multivariate Linear Mixed Models, set '-multi' option"
    )
    group.add_argument(
        "-bslmm", type=int, choices=[1,2,3], nargs="?", const=1,
        help="Fit a Bayesian Sparse Linear Mixed Model \noptional: specify which model to fit (default: %(const)s) \n 1: fits a standard linear BSLMM \n 2: fits a ridge regression/GBLUP \n 3: fits a probit BSLMM"
    )

    # True / False options
    parser.add_argument(
        "-ap", "--allphenotypes", action="store_true",
        help="all phenotypes will be used \nany phenotype selection with '-p' option will be overwritten"
    )
    parser.add_argument(
        "-ac", "--allcovariates", action="store_true",
        help="all covariates will be used \nany covariate selection with '-c' option will be overwritten"
    )
    parser.add_argument(
        "-asc", "--ascovariate", action="store_true",
        help="Use dimensionality reduction of phenotype file via UMAP or PCA as covariates \nOnly works in conjunction with -U/--UMAP or -P/--PCA"
    )
    parser.add_argument(
        "-m", "--multi", action="store_true",
        help="performs multivariate linear mixed model analysis with specified phenotypes \nonly active in combination with '-lmm' option"
    )
    parser.add_argument(
        "-nl", "--nolabel", action="store_true",
        help="remove the SNP labels in the manhattan plot \nreduces runtime if analysis results in many significant SNPs"
    )
    parser.add_argument(
        "-nq", "--noqc", action="store_true",
        help="deactivate Quality Control plots \nreduces runtime"
    )
    parser.add_argument(
        "-np", "--noplot", action="store_true",
        help="deactivate Manhattan and QQ-plots \nreduces runtime"
    )
    parser.add_argument(
        "-sd", "--seed", action="store_true",
        help="perform UMAP with random seed \nreduces reproducibility"
    )
    parser.add_argument(
        "-r", "--retain", action="store_true",
        help="keep all temporary intermediate files \ne.g. subsetted and filtered VCF and .csv files"
    )

    list_fields = {"pfile", "pheno", "covar", "genefile", "chromosome"}
    config_lists: dict[str, list[str]] = {}
    if pre_args.config:
        from vcf2gwas.config import load_config_dict

        cfg_defaults = load_config_dict(pre_args.config)
        scalar_defaults = {}
        for k, v in cfg_defaults.items():
            if k in list_fields:
                if v is not None:
                    config_lists[k] = list(v)
            elif k != "config_file":
                scalar_defaults[k] = v
        parser.set_defaults(**scalar_defaults)

    args = parser.parse_args(argv)
    for k, vals in config_lists.items():
        if getattr(args, k, None) is None:
            setattr(args, k, vals)
    if args.no_html_report:
        args.html_report = False
    elif args.html_report is None:
        args.html_report = True

    sources = [bool(getattr(args, s, None)) for s in ("vcf", "bfile", "pgen")]
    if sum(sources) > 1:
        parser.error("Specify only one genotype input source: -v/--vcf, --bfile, or --pgen")
    if not getattr(args, "example", False) and sum(sources) == 0:
        parser.error(
            "the following arguments are required: -v/--vcf, --bfile, or --pgen (or pass --config <file> / --example)"
        )
    return args

class Parser:
    """Description:
    contains functions regarding argument parser.
    Parses arguments from command-line input.
    Class methods return variables from input arguments"""

    def __init__(self, args):
        self.args = getArgs(args)

    def set_timestamp(self):
        return self.args.timestamp

    def set_geno(self):
        return self.args.vcf

    def set_pheno(self):
        return self.args.pfile

    def set_covar(self):
        return self.args.cfile

    def get_phenotypes(self):
        return self.args.pheno

    def get_covariates(self):
        return self.args.covar

    def set_gene_file(self):
        return self.args.genefile

    def set_gene_thresh(self):
        return self.args.genethresh

    def set_q(self):
        return self.args.minaf

    def set_chr(self):
        return self.args.chromosome

    def set_n_top(self):
        return self.args.topsnp

    def set_memory(self):
        return self.args.memory

    def set_threads(self):
        return self.args.threads

    def set_A(self):
        return self.args.allphenotypes

    def set_B(self):
        return self.args.allcovariates

    def set_P(self):
        return self.args.PCA

    def set_U(self):
        return self.args.UMAP

    def set_ascovariate(self):
        return self.args.ascovariate

    def set_umapmetric(self):
        return self.args.umapmetric

    def set_transform(self):
        return self.args.transform

    def set_sigval(self):
        return self.args.sigval

    def set_correction(self):
        return self.args.correction

    def set_sex_file(self):
        return self.args.sex_file

    def set_split_par(self):
        return self.args.split_par

    def set_burn(self):
        return self.args.burn

    def set_sampling(self):
        return self.args.sampling

    def set_snpmax(self):
        return self.args.snpmax

    def set_nolabel(self):
        return self.args.nolabel

    def set_noqc(self):
        return self.args.noqc

    def set_noplot(self):
        return self.args.noplot

    def set_fontsize(self):
        return self.args.fontsize

    def set_seed(self):
        return self.args.seed

    def set_keep(self):
        return self.args.retain

    def set_lm(self):
        return self.args.lm

    def set_gk(self):
        return self.args.gk

    def set_eigen(self):
        return self.args.eigen

    def set_lmm(self):
        return self .args.lmm

    def set_bslmm(self):
        return self.args.bslmm

    def set_filename(self):
        return self.args.relmatrix

    def set_pca(self):
        return self.args.kcpca

    def set_multi(self):
        return self.args.multi

    def set_out_dir(self):
        return self.args.output

    def set_geno_pca(self):
        return self.args.geno_pca

    def set_geno_missing(self):
        return self.args.geno

    def set_mind(self):
        return self.args.mind

    def set_hwe(self):
        return self.args.hwe

    def set_suggestive(self):
        return self.args.suggestive

    def set_clump(self):
        return self.args.clump

    def set_clump_p1(self):
        return self.args.clump_p1

    def set_clump_r2(self):
        return self.args.clump_r2

    def set_clump_kb(self):
        return self.args.clump_kb

    def set_engine(self):
        return self.args.engine

    def set_binary(self):
        return self.args.binary

    def set_plot_format(self):
        return self.args.plot_format

    def set_html_report(self):
        return self.args.html_report

    def set_resume(self):
        return self.args.resume

    def set_config(self):
        return self.args.config

    def set_dry_run(self):
        return self.args.dry_run

    def set_example(self):
        return self.args.example

    def set_verbose(self):
        return self.args.verbose

    def set_quiet(self):
        return self.args.quiet

    def set_bfile(self):
        return self.args.bfile

    def set_pgen(self):
        return self.args.pgen

    def set_no_clump(self):
        return self.args.no_clump

    def set_clump_auto_min(self):
        return self.args.clump_auto_min

    def set_locus_plot(self):
        return self.args.locus_plot

    def set_locus_window(self):
        return self.args.locus_window

    def set_locus_max(self):
        return self.args.locus_max

    def set_export_ssf(self):
        return self.args.export_ssf

    def set_no_html_report(self):
        return self.args.no_html_report
