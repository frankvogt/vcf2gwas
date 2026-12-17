import os
import sys

import psutil
import pytest

from vcf2gwas import __version__
from vcf2gwas.parsing import (
    Parser,
    delete_string,
    get_default_memory_mb,
    get_default_threads,
    set_version_number,
)


def test_version_matches_package():
    assert __version__ == "0.11.0"
    assert set_version_number() == __version__


def test_default_memory_fallback_on_psutil_error(monkeypatch):
    def broken_vm():
        raise IndexError("list index out of range")

    monkeypatch.setattr(psutil, "virtual_memory", broken_vm)
    assert get_default_memory_mb() == 4000


def test_default_memory_clamped_minimum(monkeypatch):
    class TinyVM:
        total = 500_000_000

    monkeypatch.setattr(psutil, "virtual_memory", lambda: TinyVM())
    assert get_default_memory_mb() == 1000


def test_default_threads_minimum(monkeypatch):
    monkeypatch.setattr(os, "cpu_count", lambda: 1)
    assert get_default_threads() == 1
    monkeypatch.setattr(os, "cpu_count", lambda: None)
    assert get_default_threads() == 1
    monkeypatch.setattr(os, "cpu_count", lambda: 8)
    assert get_default_threads() == 7


def test_correction_and_sex_flags():
    p_default = Parser(["-v", "a.vcf.gz", "-lmm"])
    assert p_default.set_correction() == "bonferroni"
    assert p_default.set_sex_file() is None
    assert p_default.set_split_par() is None

    p_fdr = Parser(
        [
            "-v",
            "a.vcf.gz",
            "-lmm",
            "-cm",
            "fdr",
            "--sex-file",
            "sex.txt",
            "--split-par",
            "b38",
        ]
    )
    assert p_fdr.set_correction() == "fdr"
    assert p_fdr.set_sex_file() == "sex.txt"
    assert p_fdr.set_split_par() == "b38"


def test_invalid_correction_rejected():
    with pytest.raises(SystemExit):
        Parser(["-v", "a.vcf.gz", "-lmm", "-cm", "invalid"])


def test_mutually_exclusive_models_rejected():
    with pytest.raises(SystemExit):
        Parser(["-v", "a.vcf.gz", "-lm", "-lmm"])


def test_delete_string():
    args = ["-v", "in.vcf.gz", "--timestamp", "123", "-lmm"]
    assert delete_string(args, ["--timestamp"]) == ["-v", "in.vcf.gz", "-lmm"]


def test_main_invokes_run_gwas_in_process(monkeypatch, tmp_path):
    from vcf2gwas import __main__ as main_mod
    from vcf2gwas.config import GwasResult

    captured = {}

    def fake_run_gwas(config):
        captured["config"] = config
        return GwasResult(output_dir=str(tmp_path / "Output"), model_dir=str(tmp_path / "Output" / "Linear_Mixed_Model"))

    monkeypatch.setattr(main_mod, "run_gwas", fake_run_gwas)
    monkeypatch.setattr(sys, "argv", ["vcf2gwas", "-v", "a.vcf.gz", "-lmm", "-o", str(tmp_path)])
    rc = main_mod.main("20260101_000000")
    assert rc == 0
    assert captured["config"].vcf == "a.vcf.gz"
    assert captured["config"].lmm == 1
    assert captured["config"].timestamp == "20260101_000000"

    # Also verify -v test branch builds example GwasConfig in-process
    called_install = {"ok": False}

    def fake_install():
        called_install["ok"] = True

    monkeypatch.setattr(main_mod, "installer", fake_install)
    rc_test = main_mod.main("20260101_000001", ["-v", "test"])
    assert rc_test == 0
    assert called_install["ok"] is True
    assert captured["config"].lm == 1
    assert captured["config"].vcf.endswith("example.vcf.gz")

    # Non-GEMMA engines (plink2/regenie) allow -cf covariates without -lm/-lmm
    rc_reg = main_mod.main(
        "20260101_000002",
        ["-v", "a.vcf.gz", "-pf", "p.csv", "-p", "1", "-cf", "c.csv", "-ac", "--geno-pca", "2", "--engine", "regenie"],
    )
    assert rc_reg == 0
    assert captured["config"].engine == "regenie"
    assert captured["config"].cfile == "c.csv"
    assert captured["config"].geno_pca == 2
