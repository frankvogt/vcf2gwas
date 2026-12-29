from __future__ import annotations

import logging
import os
import shutil
import warnings
from typing import Any

from vcf2gwas.parsing import get_default_memory_mb, get_default_threads


def custom_warning(
    message: Warning | str,
    category: type[Warning],
    filename: str,
    lineno: int,
    file: Any = None,
    line: str | None = None,
) -> None:
    msg = f"{category.__name__}: {message}"
    print(msg)


warnings.simplefilter(action="ignore", category=FutureWarning)
warnings.showwarning = custom_warning


def raise_error(error: type[BaseException], msg: Any, Log: Any) -> None:
    Log.error_log(msg)
    raise error(msg)


def raise_warning(warning: type[Warning], msg: str, Log: Any) -> None:
    Log.warning_log(msg)
    warnings.warn(msg, warning, stacklevel=2)


def runtime_format(time_total: float) -> str:
    """Return runtime formatted to hour, minute, and second format."""
    h = m = s = ""
    if time_total >= 3600:
        n = time_total // 3600
        time_total = time_total - 3600 * n
        h = f"{int(n)} hours, "
        if n == 1:
            h = f"{int(n)} hour, "
    if time_total >= 60:
        n = time_total // 60
        time_total = time_total - 60 * n
        m = f"{int(n)} minutes, "
        if n == 1:
            m = f"{int(n)} minute, "
    time_total = round(time_total, 1)
    s = f"{time_total} seconds"
    if time_total == 1.0:
        s = f"{time_total} second"
    return h + m + s


def get_log_path(path: str, timestamp: str) -> str:
    log_path = path
    logs_root = os.path.join(path, "Logs")
    if os.path.isdir(logs_root):
        for dir_name in os.listdir(logs_root):
            if dir_name.endswith(timestamp):
                log_path = os.path.join(logs_root, dir_name)
    return log_path


def move_log(model: str | None, pc_prefix: str, snp_prefix: str, timestamp: str, path: str) -> str | None:
    if model != None:
        src = os.path.join(path, f"vcf2gwas{pc_prefix}.log.txt")
        dst = os.path.join(path, f"vcf2gwas_analysis_{snp_prefix}{pc_prefix}_{timestamp}.log.txt")
        shutil.move(src, dst)
        return dst
    return None


def change_model_dir_names(name: str) -> str:
    d = {
        "-lm": "Linear_Model",
        "-gk": "Relatedness_Matrix",
        "-eigen": "Eigen_Decomposition",
        "-lmm": "Linear_Mixed_Model",
        "-bslmm": "Bayesian_Sparse_Linear_Mixed_Model",
        "plink2_linear": "PLINK2_Linear",
        "plink2_logistic": "PLINK2_Logistic",
        "regenie_quantitative": "REGENIE_Quantitative",
        "regenie_binary": "REGENIE_Binary",
    }
    name2 = name.removeprefix("-")
    if name in d:
        name2 = d[name]
    return name2


def _join_list(items: Any, sep: str = " ") -> str:
    try:
        return sep.join(map(str, items))
    except Exception:
        return ""


class Logger:
    """Isolated file and console logger for vcf2gwas runs."""

    def __init__(
        self,
        pc_prefix: str,
        out_dir: str,
        quiet: bool = False,
        verbose: bool = False,
    ) -> None:
        os.makedirs(out_dir, exist_ok=True)
        self.quiet = quiet
        self.verbose = verbose
        self.log_file = os.path.join(out_dir, f"vcf2gwas{pc_prefix}.log.txt")
        self.logger = logging.getLogger(f"vcf2gwas.{pc_prefix}.{id(self)}")
        self.logger.setLevel(logging.DEBUG if verbose else logging.INFO)
        self.logger.propagate = False
        for handler in list(self.logger.handlers):
            self.logger.removeHandler(handler)
            handler.close()
        self._handler: logging.FileHandler | None = logging.FileHandler(
            self.log_file, mode="w", encoding="utf-8"
        )
        self._handler.setFormatter(logging.Formatter("%(message)s"))
        self.logger.addHandler(self._handler)

    def close(self) -> None:
        if self._handler is not None:
            self._handler.flush()
            self.logger.removeHandler(self._handler)
            self._handler.close()
            self._handler = None

    def __enter__(self) -> Logger:
        return self

    def __exit__(self, exc_type: Any, exc_val: Any, exc_tb: Any) -> None:
        self.close()

    def print_log(self, text: Any) -> None:
        """Print text to stdout (unless quiet) and write to log file."""
        if not self.quiet:
            print(text)
        self.logger.info(text)

    def debug_log(self, text: Any) -> None:
        """Log diagnostic message; print to stdout only when verbose=True and not quiet."""
        msg = f"[DEBUG] {text}"
        if self.verbose and not self.quiet:
            print(msg)
        self.logger.debug(msg)

    def just_log(self, text: Any) -> None:
        """Write text to log file only."""
        self.logger.info(text)

    def error_log(self, text: Any) -> None:
        """Write error to log file."""
        self.logger.error(text)

    def warning_log(self, text: Any) -> None:
        """Write warning to log file."""
        self.logger.warning(text)

    def summary(
        self,
        snp_file: Any,
        pheno_file: Any,
        covar_file: Any,
        X: Any,
        Y: Any,
        model: Any,
        N: Any,
        filename: Any,
        min_af: Any,
        A: Any,
        B: Any,
        pca: Any,
        keep: Any,
        memory: Any,
        threads: Any,
        n_top: Any,
        gene_file: Any,
        species: Any,
        gene_thresh: Any,
        multi: Any,
        umap_n: Any,
        umapmetric: Any,
        pca_n: Any,
        out_dir: Any,
        analysis_num: Any,
        sigval: Any,
        nolabel: Any,
        chr: Any,
        chr2: Any,
        chr_num: Any,
        X_names: Any,
        snp_total: Any,
        snp_sig: Any,
        sig_level: Any,
        geno_pca_switch: Any,
        burn: Any,
        sampling: Any,
        snpmax: Any,
        noqc: Any,
        input_str: Any,
        noplot: Any,
        ind_count: Any,
        gemma_count: Any,
        umap_switch2: Any,
        pca_switch2: Any,
        ascovariate: Any,
        transform_metric: Any,
        failed_count: Any,
        failed_list: Any,
        correction: str = "bonferroni",
        engine: str = "gemma",
        lambda_gc: dict[str, float] | None = None,
        geno_pca: int | None = None,
        geno: float | None = None,
        mind: float | None = None,
        hwe: float | None = None,
        clump: bool = False,
        heritability: dict[str, dict[str, float | None]] | None = None,
    ) -> None:
        """Write summary of input variables, parameters, and results."""
        a = b = c = d = e = f = g = h = i = j = k = l = m = n = o = p = q = r = s = t = u = ""
        v = w = x = y = z = aa = ab = ac = ad = ae = af = ag = ah = aj = ak = al = am = ""
        an = ao = ap = aq = ar = at = ""

        model_dict = {
            "lm": "linear model",
            "gk": "estimate relatedness matrix",
            "eigen": "eigen-decomposition of relatedness matrix",
            "lmm": "linear mixed model",
            "bslmm": "bayesian sparse linear mixed model",
            "plink2_linear": "PLINK2 linear GLM",
            "plink2_logistic": "PLINK2 logistic/Firth GLM",
            "regenie_quantitative": "REGENIE quantitative WGR",
            "regenie_binary": "REGENIE binary Firth WGR",
        }
        lmm_method_dict = {
            "1": "Wald test",
            "2": "likelihood ratio test",
            "3": "score test",
            "4": "Wald test, likelihood ratio test, score test",
        }
        bslmm_method_dict = {
            "1": "standard linear BSLMM",
            "2": "ridge regression/GBLUP",
            "3": "probit BSLMM",
        }
        gk_method_dict = {
            "1": "centered relatedness matrix",
            "2": "standardized relatedness matrix",
        }

        al = f"\n{input_str}"
        v = f"\n{out_dir}"
        w = f"\n{analysis_num}"
        if X_names != "":
            ab = f"({X_names})"
        z = f"\n{chr_num}"
        ac = chr2
        ad = snp_total
        ae = snp_sig
        af = sig_level
        an = ind_count
        ao = gemma_count
        a = f'\n- VCF file: "{snp_file}"'
        if pheno_file != None:
            b = f'\n- Phenotype file(s): "{pheno_file}"'
            if X == "":
                c = "\n  Phenotypes chosen: None"
            else:
                c = f"\n  Phenotypes chosen: {X}"
        if covar_file != None:
            d = f'\n- Covariate file: "{covar_file}"'
            if Y == "":
                e = "\n  Covariates chosen: None"
            else:
                e = f"\n  Covariates chosen: {Y}"
            if geno_pca_switch == True:
                d = f"\n- Covariates: principal components ({Y})"
                e = ""
            if umap_switch2 == True:
                d = f"\n- Covariates: UMAP embeddings of phenotype file ({Y})"
                e = ""
            if pca_switch2 == True:
                d = f"\n- Covariates: principal components of phenotype file ({Y})"
                e = ""
        if gene_file != None:
            q_parts = []
            for gf, s_ in zip(gene_file, species):
                if s_ == "":
                    q_parts.append(f'\n- Gene comparison file: "{gf}"')
                else:
                    q_parts.append(f"\n- Gene comparison with: {s_}")
            q = _join_list(q_parts)
            if gene_thresh != 100000:
                r = f"\n- Gene comparison threshold: {gene_thresh}"
        if model != None:
            f = f'\n- Model: "{model}" ({model_dict.get(model, model)})'
        if N != None:
            if model in ["lm", "lmm"]:
                g = f'\n- Test method: "{N}" ({lmm_method_dict.get(N, N)}) '
            if model == "gk":
                g = f'\n- Test method: "{N}" ({gk_method_dict.get(N, N)}) '
            if model == "bslmm":
                g = f'\n- Test method: "{N}" ({bslmm_method_dict.get(N, N)}) '
        if filename != None:
            h = f'\n- Relatedness matrix filename: "{filename}"'
        if min_af != 0.01:
            i = f"\n  --minaf {min_af}"
        if chr != None:
            aa = f"\n  --chromosome {chr2}"
        if n_top != 15:
            j = f"\n  --topsnp {n_top}"
        if memory != get_default_memory_mb():
            k = f"\n  --memory {memory}"
        if threads != get_default_threads():
            l = f"\n  --threads {threads}"
        if sigval != None:
            x = f"\n  --sigval {sigval}"
        if burn != 100000:
            ag = f"\n  --burn {burn}"
        if sampling != 1000000:
            ah = f"\n  --sampling {sampling}"
        if snpmax != 300:
            aj = f"\n  --snpmax {snpmax}"
        if A == True:
            m = "\n  --allphenotypes"
            c = "\n  Phenotypes chosen: all phenotypes"
        if B == True:
            if geno_pca_switch == False and umap_switch2 == False and pca_switch2 == False:
                n = "\n  --allcovariates"
                e = "\n  Covariates chosen: all covariates"
        if keep == True:
            o = "\n  --retain"
        if pca != None:
            p = f"\n  --kcpca (threshold: {pca})"
        if multi == True:
            s = "\n  --multi"
            f = f'\n- Model: "{model}" (multivariate linear mixed model)'
        if nolabel == True:
            y = "\n  --nolabel"
        if noqc == True:
            ak = "\n  --noqc"
        if noplot == True:
            am = "\n  --noplot"
        if umap_n != None:
            t = "\n  --UMAP"
            if umap_n != 2:
                t = f"\n  --UMAP {umap_n}"
            if umapmetric != "euclidean":
                ap = f"\n  --umapmetric {umapmetric}"
        if pca_n != None:
            u = "\n  --PCA"
            if pca_n != 2:
                u = f"\n  --PCA {pca_n}"
        if ascovariate == True:
            aq = "\n  --ascovariate"
        if transform_metric != None:
            ar = "\n  --transform"
            if transform_metric != "wisconsin":
                ar = f"\n  --transform {transform_metric}"
        au = ""
        if correction != "bonferroni":
            au += f"\n  --correction {correction}"
        if engine != "gemma":
            au += f"\n  --engine {engine}"
        if geno_pca is not None:
            au += f"\n  --geno-pca {geno_pca}"
        if geno is not None:
            au += f"\n  --geno {geno}"
        if mind is not None:
            au += f"\n  --mind {mind}"
        if hwe is not None:
            au += f"\n  --hwe {hwe}"
        if clump:
            au += "\n  --clump"
        if lambda_gc:
            lam_disp = ", ".join(f"{k_p}: {v_l:.4f}" for k_p, v_l in sorted(lambda_gc.items()))
            au += f"\n- Genomic inflation (lambda_GC): {lam_disp}"
        if heritability:
            h2_parts = []
            for k_p, h_info in sorted(heritability.items()):
                pve_v = h_info.get("pve")
                se_v = h_info.get("se")
                if pve_v is not None:
                    h2_parts.append(f"{k_p}: {pve_v:.4f}" + (f" ± {se_v:.4f}" if se_v is not None else ""))
            if h2_parts:
                au += f"\n- SNP heritability (PVE / h2): {', '.join(h2_parts)}"
        if failed_count > 0:
            at = f"\nGEMMA failed for {failed_count} phenotype(s) ({failed_list})"
        else:
            at = "\nGEMMA successful for all phenotypes"

        self.logger.info(
            f"\nSummary:\n\nOutput directory:{v}\n\nIndividuals analyzed:\nCleared for analysis: {an}\nAnalyzed by GEMMA: {ao}\n\nPhenotypes analyzed in total:{w} {ab}{at}\n\nChromosomes analyzed in total:{z} ({ac})\n\nVariants analyzed: \nTotal: {ad} \nSignificant: {ae} \nLevel of significance: {af} \n\n\nInput:\n\nCommand:{al}\n\nFiles:{a}{b}{c}{d}{e}{q}{r}{h}\n\nGEMMA parameters:{f}{g}\n\nOptions:{t}{ap}{u}{aq}{ar}{s}{i}{aa}{j}{k}{l}{x}{au}{ag}{ah}{aj}{m}{n}{y}{ak}{am}{o}{p}"
        )
