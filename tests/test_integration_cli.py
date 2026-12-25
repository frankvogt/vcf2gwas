import shutil
import subprocess
import sys
from pathlib import Path

import pytest


def test_cli_version_and_help():
    res_ver = subprocess.run([sys.executable, "-m", "vcf2gwas", "--version"], capture_output=True, text=True)
    assert res_ver.returncode == 0
    assert "1.0.0" in res_ver.stdout

    res_help = subprocess.run([sys.executable, "-m", "vcf2gwas", "--help"], capture_output=True, text=True)
    assert res_help.returncode == 0
    assert "--correction" in res_help.stdout
    assert "--sex-file" in res_help.stdout
    assert "--engine" in res_help.stdout
    assert "--geno-pca" in res_help.stdout
    assert "--html-report" in res_help.stdout
    assert "--resume" in res_help.stdout
    assert "--config" in res_help.stdout
    assert "--dry-run" in res_help.stdout
    assert "--example" in res_help.stdout


def test_import_utils_has_no_cli_side_effect():
    res = subprocess.run(
        [sys.executable, "-c", "import vcf2gwas.utils; print('ok')"],
        capture_output=True,
        text=True,
    )
    assert res.returncode == 0
    assert "ok" in res.stdout


def _has_gwas_binaries():
    return all(shutil.which(tool) is not None for tool in ("bcftools", "plink", "plink2", "gemma"))


@pytest.mark.integration
@pytest.mark.skipif(not _has_gwas_binaries(), reason="Requires bcftools, plink, plink2, and gemma on PATH")
def test_end_to_end_example_lmm_fdr(tmp_path):
    pkg_input = Path(__file__).resolve().parent.parent / "vcf2gwas" / "input"
    vcf = tmp_path / "example.vcf.gz"
    pheno = tmp_path / "example.csv"
    shutil.copy(pkg_input / "example.vcf.gz", vcf)
    shutil.copy(pkg_input / "example.csv", pheno)

    out_dir = tmp_path / "results"
    out_dir.mkdir()

    cmd = [
        sys.executable,
        "-m",
        "vcf2gwas",
        "-v",
        str(vcf),
        "-pf",
        str(pheno),
        "-p",
        "1",
        "-lmm",
        "-cm",
        "fdr",
        "-gf",
        "AT",
        "-nq",
        "-o",
        str(out_dir),
    ]
    res = subprocess.run(cmd, cwd=tmp_path, capture_output=True, text=True)
    assert res.returncode == 0, f"STDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
    lmm_dir = out_dir / "Output" / "Linear_Mixed_Model"
    assert lmm_dir.is_dir()
    assert list(lmm_dir.rglob("*.assoc.txt"))
    assert list(lmm_dir.rglob("*.png"))
