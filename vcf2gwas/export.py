from __future__ import annotations

import datetime
import hashlib
import os

import pandas as pd

from vcf2gwas import __version__
from vcf2gwas.io_utils import make_dir


def _md5_file(path: str) -> str:
    digest = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _yaml_escape(val: str) -> str:
    return val.replace("\\", "\\\\").replace('"', '\\"')


def export_gwas_ssf(
    assoc_path: str,
    pcol: str,
    out_dir: str,
    prefix: str,
    trait_name: str,
    engine: str = "gemma",
    n_samples: int | None = None,
    genome_assembly: str = "unknown",
) -> tuple[str, str]:
    """Export association results to GWAS Catalog SSF v1.0 (.ssf.tsv.gz + -meta.yaml)."""
    df = pd.read_csv(assoc_path, sep="\t")
    if pcol not in df.columns:
        raise ValueError(f"Association column '{pcol}' not found in '{assoc_path}'.")

    ssf = pd.DataFrame(
        {
            "chromosome": df["chr"].astype(str) if "chr" in df.columns else "",
            "base_pair_location": pd.to_numeric(df["ps"], errors="coerce").astype("Int64") if "ps" in df.columns else pd.NA,
            "effect_allele": df["allele1"].astype(str) if "allele1" in df.columns else "NA",
            "other_allele": df["allele0"].astype(str) if "allele0" in df.columns else "NA",
            "beta": pd.to_numeric(df["beta"], errors="coerce") if "beta" in df.columns else pd.NA,
            "standard_error": pd.to_numeric(df["se"], errors="coerce") if "se" in df.columns else pd.NA,
            "effect_allele_frequency": pd.to_numeric(df["af"], errors="coerce") if "af" in df.columns else pd.NA,
            "p_value": pd.to_numeric(df[pcol], errors="coerce"),
            "rsid": df["rs"].astype(str) if "rs" in df.columns else "NA",
        }
    )
    if n_samples is not None and n_samples > 0:
        ssf["n"] = int(n_samples)

    ssf = ssf.sort_values(["chromosome", "base_pair_location"], kind="mergesort", na_position="last").reset_index(drop=True)

    ssf_dir = os.path.join(out_dir, "ssf")
    make_dir(ssf_dir)
    out_tsv = os.path.join(ssf_dir, f"{prefix}_{pcol}.ssf.tsv.gz")
    ssf.to_csv(out_tsv, sep="\t", index=False, na_rep="NA", compression="gzip")

    md5_hex = _md5_file(out_tsv)
    today = datetime.date.today().isoformat()
    meta_yaml = os.path.join(ssf_dir, f"{prefix}_{pcol}.ssf.tsv.gz-meta.yaml")
    yaml_lines = [
        "# GWAS Catalog Summary Statistics Format (GWAS-SSF) metadata sidecar",
        f'date_metadata_last_modified: "{today}"',
        f'data_file_name: "{_yaml_escape(os.path.basename(out_tsv))}"',
        f'data_file_md5sum: "{md5_hex}"',
        'file_type: "GWAS-SSF v1.0"',
        f'genome_assembly: "{_yaml_escape(genome_assembly)}"',
        "coordinate_system: 1-based",
        "is_harmonised: false",
        "is_sorted: true",
        f'trait_description: "{_yaml_escape(str(trait_name))}"',
        f'analysis_software: "vcf2gwas v{__version__} ({_yaml_escape(engine)})"',
    ]
    if n_samples is not None and n_samples > 0:
        yaml_lines.append("samples:")
        yaml_lines.append(f"  - sample_size: {int(n_samples)}")
    with open(meta_yaml, "w", encoding="utf-8") as fh:
        fh.write("\n".join(yaml_lines) + "\n")

    return out_tsv, meta_yaml
