from __future__ import annotations

import gzip
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from vcf2gwas import GwasConfig, ValidationReport, __version__, validate_config
from vcf2gwas import __main__ as main_mod
from vcf2gwas.gemma import Gemma
from vcf2gwas.install import main as install_main
from vcf2gwas.logging_utils import Logger
from vcf2gwas.parsing import getArgs


def _write_mini_vcf(path: Path, samples: list[str], chrom: str = "1") -> None:
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write(f"##contig=<ID={chrom}>\n")
        header = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *samples]
        fh.write("\t".join(header) + "\n")
        geno_cells = ["0/1" for _ in samples]
        fh.write("\t".join([chrom, "100", f"{chrom}:100", "A", "G", ".", "PASS", ".", "GT", *geno_cells]) + "\n")


def test_legacy_readme_pdf_removed():
    pkg_dir = Path(__file__).resolve().parent.parent / "vcf2gwas"
    assert not (pkg_dir / "README.pdf").exists()


def test_config_file_toml_json_and_cli_overrides(tmp_path):
    toml_flat = tmp_path / "flat.toml"
    toml_flat.write_text(
        'vcf = "toy.vcf.gz"\n'
        'pfile = "p.csv"\n'
        'pheno = ["1", "2"]\n'
        "lmm = 1\n"
        "geno-pca = 3\n"
        'correction = "fdr"\n'
        "dry-run = true\n"
    )
    cfg = GwasConfig.from_file(str(toml_flat), threads=2)
    assert cfg.vcf == "toy.vcf.gz"
    assert cfg.pfile == ["p.csv"]
    assert cfg.pheno == ["1", "2"]
    assert cfg.lmm == 1
    assert cfg.geno_pca == 3
    assert cfg.correction == "fdr"
    assert cfg.dry_run is True
    assert cfg.threads == 2
    assert cfg.config_file == str(toml_flat)

    # [vcf2gwas] table + CLI override precedence (list fields replaced cleanly, not appended)
    toml_sec = tmp_path / "section.toml"
    toml_sec.write_text(
        "[vcf2gwas]\n"
        'vcf = "from_toml.vcf.gz"\n'
        'pfile = ["a.csv"]\n'
        'pheno = ["1"]\n'
        "lmm = 1\n"
    )
    parsed = getArgs(["--config", str(toml_sec), "-p", "3", "-cm", "fdr"])
    assert parsed.vcf == "from_toml.vcf.gz"
    assert parsed.pfile == ["a.csv"]
    assert parsed.pheno == ["3"]
    assert parsed.correction == "fdr"

    json_cfg = tmp_path / "run.json"
    json_cfg.write_text(json.dumps({"vcf": "j.vcf.gz", "engine": "plink2", "binary": True}))
    cfg_j = GwasConfig.from_file(str(json_cfg))
    assert cfg_j.vcf == "j.vcf.gz"
    assert cfg_j.engine == "plink2"
    assert cfg_j.binary is True

    bad_cfg = tmp_path / "bad.toml"
    bad_cfg.write_text('vcf = "a.vcf.gz"\nunknown_key_xyz = 123\n')
    with pytest.raises(ValueError, match="Unknown configuration key"):
        GwasConfig.from_file(str(bad_cfg))

    with pytest.raises(SystemExit):
        getArgs(["-lmm"])  # missing -v / --config / --example


def test_validate_config_all_checks_and_dry_run_cli(tmp_path, monkeypatch, capsys):
    vcf = tmp_path / "mini.vcf.gz"
    _write_mini_vcf(vcf, ["s1", "s2", "s3", "s4"], chrom="1")
    pheno = tmp_path / "pheno.csv"
    pheno.write_text(",trait_ok,trait_const,trait_huge,trait_multi\ns1,1.0,5,1e8,0\ns2,2.0,5,2e8,1\ns3,3.0,5,3e8,2\ns4,4.0,5,4e8,0\n")
    covar = tmp_path / "covar.csv"
    covar.write_text(",age\ns1,20\ns2,30\ns3,40\ns4,50\n")
    gene_csv = tmp_path / "genes.csv"
    gene_csv.write_text("chr,start,stop,ID,name,comment\n1,50,200,G1,Gene1,test\n")

    monkeypatch.setattr("shutil.which", lambda tool: f"/usr/bin/{tool}")

    # Valid config
    ok_cfg = GwasConfig(
        vcf=str(vcf),
        pfile=[str(pheno)],
        cfile=str(covar),
        pheno=["1"],
        covar=["1"],
        genefile=[str(gene_csv)],
        lmm=1,
        output=str(tmp_path),
    )
    rep = validate_config(ok_cfg)
    assert isinstance(rep, ValidationReport)
    assert rep.ok is True
    assert rep.errors == []
    assert "Result: READY" in rep.format_report()

    # Missing binary failure
    monkeypatch.setattr("shutil.which", lambda tool: None if tool == "gemma" else f"/usr/bin/{tool}")
    rep_bin = validate_config(ok_cfg)
    assert rep_bin.ok is False
    assert any("gemma" in e for e in rep_bin.errors)
    monkeypatch.setattr("shutil.which", lambda tool: f"/usr/bin/{tool}")

    # Zero overlapping sample IDs
    bad_pheno = tmp_path / "mismatch.csv"
    bad_pheno.write_text(",t1\nx1,1.0\nx2,2.0\n")
    rep_ov = validate_config(GwasConfig(vcf=str(vcf), pfile=[str(bad_pheno)], pheno=["1"], lmm=1))
    assert rep_ov.ok is False
    assert any("Zero overlapping sample IDs" in e for e in rep_ov.errors)

    # Constant phenotype failure
    rep_const = validate_config(GwasConfig(vcf=str(vcf), pfile=[str(pheno)], pheno=["2"], lmm=1))
    assert rep_const.ok is False
    assert any("constant" in e for e in rep_const.errors)

    # Extreme scale warning (passes with warning)
    rep_huge = validate_config(GwasConfig(vcf=str(vcf), pfile=[str(pheno)], pheno=["3"], lmm=1))
    assert rep_huge.ok is True
    assert any("extreme scale" in w for w in rep_huge.warnings)

    # Binary trait with >2 unique values
    rep_bin_vals = validate_config(
        GwasConfig(vcf=str(vcf), pfile=[str(pheno)], pheno=["4"], engine="plink2", binary=True)
    )
    assert rep_bin_vals.ok is False
    assert any("--binary requires exactly 2 unique values" in e for e in rep_bin_vals.errors)

    # Chromosome mismatch in -chr and gene file
    bad_gene = tmp_path / "bad_genes.csv"
    bad_gene.write_text("chr,start,stop,ID,name,comment\nscaffold_X,10,50,G9,GX,desc\n")
    rep_chr = validate_config(
        GwasConfig(
            vcf=str(vcf),
            pfile=[str(pheno)],
            pheno=["1"],
            lmm=1,
            chromosome=["chr1"],
            genefile=[str(bad_gene)],
        )
    )
    assert rep_chr.ok is False
    assert any("chr1" in e for e in rep_chr.errors)

    # CLI --dry-run does NOT call run_gwas
    called = {"run": False}
    monkeypatch.setattr(main_mod, "run_gwas", lambda c: called.__setitem__("run", True))
    rc_ok = main_mod.main(
        "20261217_000000",
        ["-v", str(vcf), "-pf", str(pheno), "-p", "1", "-lmm", "--dry-run"],
    )
    assert rc_ok == 0
    assert called["run"] is False
    assert "READY" in capsys.readouterr().out

    rc_fail = main_mod.main(
        "20261217_000001",
        ["-v", str(vcf), "-pf", str(bad_pheno), "-p", "1", "-lmm", "--dry-run"],
    )
    assert rc_fail == 1
    assert called["run"] is False


def test_example_installer_no_cwd_clutter_and_verbosity(tmp_path, monkeypatch, capsys):
    # install.main copies bundled inputs cleanly without README.pdf or LICENSE
    dest = install_main(target_dir=str(tmp_path), quiet=True)
    assert Path(dest).is_dir()
    assert (tmp_path / "input" / "example.vcf.gz").is_file()
    assert (tmp_path / "input" / "example.csv").is_file()
    assert not (tmp_path / "README.pdf").exists()
    assert not (tmp_path / "LICENSE").exists()

    # --example triggers installer and builds example GwasConfig
    captured = {}
    monkeypatch.setattr(main_mod, "run_gwas", lambda c: captured.__setitem__("cfg", c))
    monkeypatch.setattr(sys, "argv", ["vcf2gwas", "--example", "-o", str(tmp_path), "--quiet"])
    rc = main_mod.main("20261217_010000", ["--example", "-o", str(tmp_path), "--quiet"])
    assert rc == 0
    assert captured["cfg"].lm == 1
    assert captured["cfg"].quiet is True
    assert captured["cfg"].vcf.endswith(os.path.join("input", "example.vcf.gz"))
    assert capsys.readouterr().out == ""

    # Logger quiet and verbose behavior
    with Logger("_qtest", str(tmp_path), quiet=True, verbose=True) as log_q:
        log_q.print_log("hidden on stdout")
        log_q.debug_log("debug entry")
    assert capsys.readouterr().out == ""
    log_contents = Path(str(tmp_path / "vcf2gwas_qtest.log.txt")).read_text(encoding="utf-8")
    assert "hidden on stdout" in log_contents
    assert "[DEBUG] debug entry" in log_contents

    with Logger("_vtest", str(tmp_path), quiet=False, verbose=True) as log_v:
        log_v.debug_log("visible debug")
    assert "[DEBUG] visible debug" in capsys.readouterr().out
    assert __version__ == "1.0.0"

    # Gemma._run_gemma_cmd redirects stdout to DEVNULL and mutes non-error stderr when Log.quiet=True
    seen_kwargs: list[dict] = []

    def fake_run(cmd, **kwargs):
        seen_kwargs.append(kwargs)

        class P:
            returncode = 0
            stderr = "warning line"

        return P()

    monkeypatch.setattr(subprocess, "run", fake_run)
    with Logger("_gemma_q", str(tmp_path), quiet=True) as q_log:
        Gemma._run_gemma_cmd(["gemma", "-h"], q_log)
    assert seen_kwargs[0]["stdout"] == subprocess.DEVNULL
    assert capsys.readouterr().err == ""
