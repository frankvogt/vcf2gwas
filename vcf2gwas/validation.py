from __future__ import annotations

import gzip
import os
import re
from dataclasses import dataclass, field
from typing import Literal

import numpy as np
import pandas as pd

from vcf2gwas.annotation import Summary
from vcf2gwas.config import GwasConfig
from vcf2gwas.engines import get_engine
from vcf2gwas.io_utils import Processing, pheno_switcher
from vcf2gwas.subprocess_utils import check_external_tools

_BUILTIN_GENE_CODES = frozenset(
    {"HS", "MM", "DR", "RN", "GG", "DM", "CE", "SC", "AG", "AT", "SL", "ZM", "OS", "VV"}
)
_CONTIG_RE = re.compile(r"^##contig=<ID=([^,>]+)")


@dataclass
class ValidationCheck:
    """Single pre-flight validation result item."""

    name: str
    status: Literal["pass", "warn", "fail"]
    message: str


@dataclass
class ValidationReport:
    """Structured pre-flight validation report returned by validate_config()."""

    checks: list[ValidationCheck] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return all(c.status != "fail" for c in self.checks)

    @property
    def errors(self) -> list[str]:
        return [c.message for c in self.checks if c.status == "fail"]

    @property
    def warnings(self) -> list[str]:
        return [c.message for c in self.checks if c.status == "warn"]

    def format_report(self) -> str:
        """Render a human-readable pre-flight checklist."""
        lines = ["vcf2gwas Pre-Flight Validation Report", "=" * 37]
        for chk in self.checks:
            tag = chk.status.upper()
            lines.append(f"[{tag}] {chk.name}: {chk.message}")
        summary = "READY" if self.ok else f"FAILED ({len(self.errors)} error(s), {len(self.warnings)} warning(s))"
        if self.ok and self.warnings:
            summary = f"READY WITH WARNINGS ({len(self.warnings)} warning(s))"
        lines.append("-" * 37)
        lines.append(f"Result: {summary}")
        return "\n".join(lines)


def _inspect_vcf_header(vcf_path: str) -> tuple[list[str] | None, set[str]]:
    """Read VCF samples and chromosome names quickly from VCF header/leading records."""
    if not os.path.isfile(vcf_path):
        return None, set()
    with open(vcf_path, "rb") as fh:
        magic = fh.read(2)
    is_gzip = magic == b"\x1f\x8b"
    is_plain = magic.startswith(b"#")
    if not is_gzip and not is_plain:
        return None, set()

    samples: list[str] | None = None
    chroms: set[str] = set()
    opener = gzip.open if is_gzip else open
    try:
        with opener(vcf_path, "rt", encoding="utf-8", errors="replace") as txt:
            seen_records = 0
            for line in txt:
                if line.startswith("##contig="):
                    match = _CONTIG_RE.match(line)
                    if match:
                        chroms.add(match.group(1).strip())
                elif line.startswith("#CHROM"):
                    parts = line.rstrip("\r\n").split("\t")
                    samples = [s.strip() for s in parts[9:] if s.strip()] if len(parts) > 9 else []
                elif line and not line.startswith("#"):
                    chrom_field = line.split("\t", 1)[0].strip()
                    if chrom_field:
                        chroms.add(chrom_field)
                    seen_records += 1
                    if seen_records >= 200:
                        break
    except OSError:
        return samples, chroms
    return samples, chroms


def _resolve_gene_annotation_df(gene_spec: str) -> tuple[str, pd.DataFrame]:
    code = gene_spec.strip()
    if code in _BUILTIN_GENE_CODES:
        csv_path = os.path.join(os.path.dirname(__file__), "GFF_files", f"GFF_{code}.csv")
        return f"GFF_{code}.csv", pd.read_csv(csv_path, sep=",")
    lower = gene_spec.lower()
    if lower.endswith((".gff", ".gff3", ".gtf", ".gff.gz", ".gff3.gz", ".gtf.gz")):
        return os.path.basename(gene_spec), Summary.gff_converter(gene_spec)
    return os.path.basename(gene_spec), pd.read_csv(gene_spec, sep=",", compression="infer")


def validate_config(config: GwasConfig, check_binaries: bool = True) -> ValidationReport:
    """Validate configuration parameters, external binaries, input files, sample IDs, and traits."""
    checks: list[ValidationCheck] = []

    # 1. Parameter bounds & engine/model compatibility
    try:
        engine_name = config.engine.lower().strip()
        get_engine(engine_name)
    except ValueError as err:
        checks.append(ValidationCheck("engine", "fail", str(err)))
        engine_name = "gemma"

    if not (0.0 <= config.minaf < 1.0):
        checks.append(ValidationCheck("minaf", "fail", f"--minaf must be in [0.0, 1.0) (got {config.minaf})."))
    elif config.minaf >= 0.5:
        checks.append(ValidationCheck("minaf", "warn", f"High --minaf ({config.minaf}) may remove almost all variants."))

    if config.geno is not None and not (0.0 <= config.geno <= 1.0):
        checks.append(ValidationCheck("geno_filter", "fail", f"--geno must be in [0.0, 1.0] (got {config.geno})."))
    if config.mind is not None and not (0.0 <= config.mind <= 1.0):
        checks.append(ValidationCheck("mind_filter", "fail", f"--mind must be in [0.0, 1.0] (got {config.mind})."))
    if config.hwe is not None and not (0.0 < config.hwe <= 1.0):
        checks.append(ValidationCheck("hwe_filter", "fail", f"--hwe must be in (0.0, 1.0] (got {config.hwe})."))
    if config.geno_pca is not None and config.geno_pca < 1:
        checks.append(ValidationCheck("geno_pca", "fail", f"--geno-pca must be >= 1 (got {config.geno_pca})."))
    if config.clump_auto_min < 0:
        checks.append(ValidationCheck("clump_auto_min", "fail", f"--clump-auto-min must be >= 0 (got {config.clump_auto_min})."))
    if config.locus_window <= 0:
        checks.append(ValidationCheck("locus_window", "fail", f"--locus-window must be > 0 (got {config.locus_window})."))
    if config.locus_max < 1:
        checks.append(ValidationCheck("locus_max", "fail", f"--locus-max must be >= 1 (got {config.locus_max})."))

    is_kinship_only = engine_name == "gemma" and (config.gk is not None or config.eigen)
    has_gemma_model = any(
        [
            config.lm is not None,
            config.lmm is not None,
            config.gk is not None,
            config.eigen,
            config.bslmm is not None,
        ]
    )
    if engine_name == "gemma":
        if not has_gemma_model:
            checks.append(
                ValidationCheck(
                    "model",
                    "fail",
                    "No model specified for --engine gemma (choose -lm, -lmm, -bslmm, -gk, or -eigen).",
                )
            )
        else:
            checks.append(ValidationCheck("model", "pass", "GEMMA model selection is valid."))
        if config.eigen and not config.relmatrix:
            checks.append(
                ValidationCheck("relmatrix", "fail", "-eigen requires a relatedness matrix via -k/--relmatrix.")
            )
        if config.bslmm is not None and (config.cfile is not None or config.geno_pca is not None or config.ascovariate):
            checks.append(
                ValidationCheck("bslmm_covar", "fail", "GEMMA -bslmm does not support covariates or --geno-pca.")
            )
    else:
        if config.gk is not None or config.eigen or config.lmm is not None or config.bslmm is not None or config.multi:
            checks.append(
                ValidationCheck(
                    "model",
                    "fail",
                    f"--engine {engine_name} does not support GEMMA-specific options (-gk, -eigen, -lmm, -bslmm, -multi).",
                )
            )
        else:
            mode = "binary" if config.binary else "quantitative"
            checks.append(ValidationCheck("model", "pass", f"Engine '{engine_name}' configured for {mode} GWAS."))

    # Genotype source detection (VCF vs PLINK1 --bfile vs PLINK2 --pgen)
    source_count = sum(bool(x) for x in (config.vcf, config.bfile, config.pgen))
    source_type = "bfile" if config.bfile else ("pgen" if config.pgen else "vcf")
    source_label = config.bfile or config.pgen or config.vcf or "genotype input"
    if source_count > 1:
        checks.append(
            ValidationCheck("genotype_input", "fail", "Specify only one genotype input source: -v/--vcf, --bfile, or --pgen.")
        )

    # 2. Required binaries
    if check_binaries:
        req_tools = ["plink2"]
        if source_type == "vcf":
            req_tools.insert(0, "bcftools")
        needs_plink = (
            config.kcpca is not None
            or config.geno_pca is not None
            or (config.cfile is not None and config.cfile.lower() == "pca")
            or config.clump
            or (config.locus_plot and not config.no_clump)
        )
        if needs_plink:
            req_tools.append("plink")
        if engine_name == "gemma":
            req_tools.append("gemma")
        elif engine_name == "regenie":
            req_tools.append("regenie")

        found = check_external_tools(req_tools)
        missing = [tool for tool, path in found.items() if path is None]
        if missing:
            checks.append(
                ValidationCheck(
                    "binaries",
                    "fail",
                    f"Missing required tool(s) on PATH: {', '.join(missing)}. "
                    f"Install via conda/mamba (`mamba install -c bioconda {' '.join(missing)}`).",
                )
            )
        else:
            checks.append(ValidationCheck("binaries", "pass", f"Found external tools: {', '.join(req_tools)}."))

    # 3. Input files
    vcf_samples: list[str] | None = None
    vcf_chroms: set[str] = set()
    if source_type == "bfile" and config.bfile:
        missing_exts = [ext for ext in ("bed", "bim", "fam") if not os.path.isfile(f"{config.bfile}.{ext}")]
        if missing_exts:
            checks.append(
                ValidationCheck("bfile", "fail", f"Missing PLINK1 file(s) for '{config.bfile}': {', '.join(missing_exts)}.")
            )
        else:
            checks.append(ValidationCheck("bfile", "pass", f"Found PLINK1 fileset '{config.bfile}.{{bed,bim,fam}}'."))
            try:
                vcf_samples = Processing.read_plink_samples(config.bfile, "bfile")
                from vcf2gwas.io_utils import Converter

                cl, _cn, _eff = Converter.read_plink_chroms(config.bfile, "bfile")
                vcf_chroms = set(cl)
                checks.append(
                    ValidationCheck(
                        "plink_samples",
                        "pass" if len(vcf_samples) > 0 else "fail",
                        f"PLINK1 fileset contains {len(vcf_samples)} sample(s) across {len(vcf_chroms)} contig(s)."
                        if vcf_samples
                        else "PLINK1 .fam file contains 0 samples.",
                    )
                )
            except Exception as err:
                checks.append(ValidationCheck("bfile", "fail", f"Failed to inspect PLINK1 fileset: {err}"))
    elif source_type == "pgen" and config.pgen:
        missing_exts = [ext for ext in ("pgen", "pvar", "psam") if not os.path.isfile(f"{config.pgen}.{ext}")]
        if missing_exts:
            checks.append(
                ValidationCheck("pgen", "fail", f"Missing PLINK2 file(s) for '{config.pgen}': {', '.join(missing_exts)}.")
            )
        else:
            checks.append(ValidationCheck("pgen", "pass", f"Found PLINK2 fileset '{config.pgen}.{{pgen,pvar,psam}}'."))
            try:
                vcf_samples = Processing.read_plink_samples(config.pgen, "pgen")
                from vcf2gwas.io_utils import Converter

                cl, _cn, _eff = Converter.read_plink_chroms(config.pgen, "pgen")
                vcf_chroms = set(cl)
                checks.append(
                    ValidationCheck(
                        "plink_samples",
                        "pass" if len(vcf_samples) > 0 else "fail",
                        f"PLINK2 fileset contains {len(vcf_samples)} sample(s) across {len(vcf_chroms)} contig(s)."
                        if vcf_samples
                        else "PLINK2 .psam file contains 0 samples.",
                    )
                )
            except Exception as err:
                checks.append(ValidationCheck("pgen", "fail", f"Failed to inspect PLINK2 fileset: {err}"))
    else:
        vcf_ok = False
        if not config.vcf:
            checks.append(ValidationCheck("vcf", "fail", "No genotype input provided (-v/--vcf, --bfile, or --pgen)."))
        elif not config.vcf.endswith((".vcf", ".vcf.gz")):
            checks.append(ValidationCheck("vcf", "fail", f"VCF file must end in .vcf or .vcf.gz (got '{config.vcf}')."))
        elif not os.path.isfile(config.vcf):
            checks.append(ValidationCheck("vcf", "fail", f"VCF file not found: '{config.vcf}'."))
        else:
            vcf_ok = True
            checks.append(ValidationCheck("vcf", "pass", f"Found VCF file '{config.vcf}'."))

        if vcf_ok:
            vcf_samples, vcf_chroms = _inspect_vcf_header(config.vcf)
            if vcf_samples is not None:
                checks.append(
                    ValidationCheck(
                        "vcf_samples",
                        "pass" if len(vcf_samples) > 0 else "fail",
                        f"VCF contains {len(vcf_samples)} sample(s) across {len(vcf_chroms)} contig(s)."
                        if len(vcf_samples) > 0
                        else "VCF header contains 0 samples.",
                    )
                )

    existing_pfiles: list[str] = []
    if not is_kinship_only:
        if not config.pfile:
            checks.append(ValidationCheck("phenotypes", "fail", "No phenotype file specified (-pf/--pfile)."))
        else:
            for pf in config.pfile:
                if not os.path.isfile(pf):
                    checks.append(ValidationCheck("phenotypes", "fail", f"Phenotype file not found: '{pf}'."))
                else:
                    existing_pfiles.append(pf)
            if len(existing_pfiles) == len(config.pfile):
                checks.append(
                    ValidationCheck("phenotypes", "pass", f"Found {len(existing_pfiles)} phenotype file(s).")
                )

    cfile_path: str | None = None
    if config.cfile and config.cfile.lower() != "pca":
        if not os.path.isfile(config.cfile):
            checks.append(ValidationCheck("covariates", "fail", f"Covariate file not found: '{config.cfile}'."))
        else:
            cfile_path = config.cfile
            checks.append(ValidationCheck("covariates", "pass", f"Found covariate file '{config.cfile}'."))

    if config.sex_file and not os.path.isfile(config.sex_file):
        checks.append(ValidationCheck("sex_file", "fail", f"Sex file not found: '{config.sex_file}'."))
    if config.relmatrix and not os.path.isfile(config.relmatrix):
        checks.append(ValidationCheck("relmatrix", "fail", f"Relatedness matrix file not found: '{config.relmatrix}'."))

    # 4. Sample overlap & phenotype sanity checks
    if existing_pfiles and not is_kinship_only:
        for pf in existing_pfiles:
            try:
                pheno_df = Processing.load_pheno(pf)
            except Exception as err:
                checks.append(ValidationCheck("pheno_parse", "fail", f"Failed to read '{pf}': {err}"))
                continue

            pheno_df.index = pheno_df.index.astype(str).str.strip()
            if vcf_samples is not None:
                vcf_set = set(vcf_samples)
                common_ids = [idx for idx in pheno_df.index if idx in vcf_set]
                if not common_ids:
                    checks.append(
                        ValidationCheck(
                            "sample_overlap",
                            "fail",
                            f"Zero overlapping sample IDs between '{os.path.basename(source_label)}' and '{os.path.basename(pf)}'. "
                            "Verify sample ID formatting matches the genotype sample headers.",
                        )
                    )
                    continue
                if len(common_ids) < 3:
                    checks.append(
                        ValidationCheck(
                            "sample_overlap",
                            "warn",
                            f"Only {len(common_ids)} overlapping sample(s) between VCF and '{os.path.basename(pf)}'; "
                            "GWAS requires more samples for stable estimation.",
                        )
                    )
                else:
                    checks.append(
                        ValidationCheck(
                            "sample_overlap",
                            "pass",
                            f"{len(common_ids)} overlapping sample(s) between VCF and '{os.path.basename(pf)}'.",
                        )
                    )
                sub_df = pheno_df.loc[common_ids]
            else:
                sub_df = pheno_df

            if config.allphenotypes or (config.PCA is not None and not config.ascovariate) or (
                config.UMAP is not None and not config.ascovariate
            ):
                sel_indices = [i + 1 for i in range(len(sub_df.columns))]
            elif config.pheno:
                try:
                    sel_indices = pheno_switcher([pf], list(config.pheno))
                except Exception as err:
                    checks.append(ValidationCheck("pheno_columns", "fail", f"Invalid -p selection for '{pf}': {err}"))
                    continue
            else:
                checks.append(
                    ValidationCheck(
                        "pheno_columns",
                        "fail",
                        "No phenotypes selected (pass -p/--pheno or -ap/--allphenotypes).",
                    )
                )
                continue

            for col_idx in sel_indices:
                if col_idx < 1 or col_idx > len(sub_df.columns):
                    checks.append(
                        ValidationCheck(
                            "pheno_columns",
                            "fail",
                            f"Selected phenotype index {col_idx} does not exist in '{os.path.basename(pf)}' ({len(sub_df.columns)} cols).",
                        )
                    )
                    continue
                col_name = str(sub_df.columns[col_idx - 1])
                raw_col = sub_df.iloc[:, col_idx - 1]
                num_vals = pd.to_numeric(raw_col, errors="coerce").dropna()
                if num_vals.empty:
                    checks.append(
                        ValidationCheck(
                            "pheno_values",
                            "fail",
                            f"Phenotype '{col_name}' in '{os.path.basename(pf)}' contains no valid numeric values.",
                        )
                    )
                    continue
                uniq = np.unique(num_vals.to_numpy(dtype=float))
                if uniq.size <= 1 or float(num_vals.std(ddof=0)) == 0.0:
                    checks.append(
                        ValidationCheck(
                            "pheno_variance",
                            "fail",
                            f"Phenotype '{col_name}' in '{os.path.basename(pf)}' is constant (zero variance) and will fail GWAS fitting.",
                        )
                    )
                    continue
                if config.binary:
                    if uniq.size != 2:
                        checks.append(
                            ValidationCheck(
                                "binary_trait",
                                "fail",
                                f"--binary requires exactly 2 unique values, but '{col_name}' has {uniq.size}.",
                            )
                        )
                    elif not set(uniq.tolist()).issubset({0.0, 1.0, 2.0}):
                        checks.append(
                            ValidationCheck(
                                "binary_trait",
                                "warn",
                                f"Binary trait '{col_name}' uses non-standard values {uniq.tolist()[:4]}; use 0/1 or 1/2 coding.",
                            )
                        )
                max_abs = float(np.max(np.abs(num_vals.to_numpy(dtype=float))))
                std_val = float(num_vals.std(ddof=0))
                if max_abs > 1e6 or std_val < 1e-6:
                    checks.append(
                        ValidationCheck(
                            "pheno_scale",
                            "warn",
                            f"Phenotype '{col_name}' has extreme scale (max|x|={max_abs:.3g}, std={std_val:.3g}); "
                            "consider '-t standardize' to avoid numerical/GSL errors.",
                        )
                    )

    if cfile_path is not None and not is_kinship_only:
        try:
            cov_df = Processing.load_pheno(cfile_path)
            cov_df.index = cov_df.index.astype(str).str.strip()
            if vcf_samples is not None:
                overlap_c = set(cov_df.index) & set(vcf_samples)
                if not overlap_c:
                    checks.append(
                        ValidationCheck(
                            "covar_overlap",
                            "fail",
                            f"Zero overlapping sample IDs between VCF and covariate file '{os.path.basename(cfile_path)}'.",
                        )
                    )
                else:
                    checks.append(
                        ValidationCheck(
                            "covar_overlap",
                            "pass",
                            f"{len(overlap_c)} overlapping sample(s) in covariate file '{os.path.basename(cfile_path)}'.",
                        )
                    )
            if config.covar and not config.allcovariates:
                sel_c = pheno_switcher([cfile_path], list(config.covar))
                bad_c = [idx for idx in sel_c if idx < 1 or idx > len(cov_df.columns)]
                if bad_c:
                    checks.append(
                        ValidationCheck(
                            "covar_columns",
                            "fail",
                            f"Selected covariate index/indices {bad_c} not found in '{os.path.basename(cfile_path)}'.",
                        )
                    )
        except Exception as err:
            checks.append(ValidationCheck("covar_parse", "fail", f"Failed to read covariate file '{cfile_path}': {err}"))

    # 5. Chromosome naming compatibility (-chr and -gf)
    if vcf_chroms and config.chromosome:
        req_chroms = set(config.chromosome)
        if not req_chroms.issubset(vcf_chroms):
            missing_chr = sorted(req_chroms - vcf_chroms)
            sample_vcf_chrs = ", ".join(sorted(vcf_chroms)[:5])
            checks.append(
                ValidationCheck(
                    "chromosomes",
                    "fail",
                    f"Requested chromosome(s) {missing_chr} not found in VCF contigs (e.g. {sample_vcf_chrs}). "
                    "Check 'chr1' vs '1' naming format.",
                )
            )
        else:
            checks.append(ValidationCheck("chromosomes", "pass", "Requested chromosomes match VCF contigs."))

    if config.genefile:
        for gf in config.genefile:
            if gf not in _BUILTIN_GENE_CODES and not os.path.isfile(gf):
                checks.append(ValidationCheck("genefile", "fail", f"Gene annotation file not found: '{gf}'."))
                continue
            try:
                gf_name, gdf = _resolve_gene_annotation_df(gf)
            except Exception as err:
                checks.append(ValidationCheck("genefile", "fail", f"Could not parse gene file '{gf}': {err}"))
                continue

            if vcf_chroms:
                try:
                    conv = Summary.chr_converter(gdf, sorted(vcf_chroms))
                    if conv.empty:
                        checks.append(
                            ValidationCheck(
                                "gene_chroms",
                                "fail",
                                f"No chromosomes in '{gf_name}' match VCF contigs ({', '.join(sorted(vcf_chroms)[:5])}).",
                            )
                        )
                    else:
                        checks.append(
                            ValidationCheck(
                                "gene_chroms",
                                "pass",
                                f"Gene file '{gf_name}' matched {len(conv)} gene interval(s) across VCF contigs.",
                            )
                        )
                except ValueError as err:
                    checks.append(
                        ValidationCheck(
                            "gene_chroms",
                            "fail",
                            f"Chromosome naming mismatch between VCF and '{gf_name}': {err}",
                        )
                    )

    return ValidationReport(checks=checks)
