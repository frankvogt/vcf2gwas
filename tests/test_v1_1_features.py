"""Tests for v1.1.0 features: INT transform, PVE parsing, auto-clumping,
LocusZoom plots, direct PLINK inputs, GWAS-SSF export, default-on rich HTML
reports, and Bioconda recipe metadata.
"""

from __future__ import annotations

import gzip
import hashlib
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd
import pytest

from vcf2gwas import (
    GwasConfig,
    __version__,
    run_gwas,
    validate_config,
)
from vcf2gwas.dimred import pheno_transformation
from vcf2gwas.export import export_gwas_ssf
from vcf2gwas.gemma import Gemma
from vcf2gwas.io_utils import Converter, Processing
from vcf2gwas.locus import plot_locus_region, select_lead_snps
from vcf2gwas.parsing import Parser
from vcf2gwas.postprocess import Post_analysis
from vcf2gwas.report import generate_html_report


# ---------------------------------------------------------------------------
# Rank-based Inverse Normal Transformation (-t int)
# ---------------------------------------------------------------------------


def test_int_transform_handles_negatives_ties_nans_and_constant(tmp_path: Path):
    df = pd.DataFrame(
        {
            "skewed": [-10.0, 0.0, 1.0, 1.0, np.nan, 1000.0],
            "const": [5.0, 5.0, 5.0, 5.0, 5.0, 5.0],
        },
        index=["S1", "S2", "S3", "S4", "S5", "S6"],
    )

    out = pheno_transformation.transform(df, "transformed.csv", str(tmp_path), method="int")
    assert (tmp_path / "transformed.csv").exists()

    # NaN preserved in skewed column
    assert pd.isna(out.loc["S5", "skewed"])
    valid = out["skewed"].dropna().to_numpy()
    assert len(valid) == 5
    # Approximately centered around 0 (small tie bias is expected with Blom's formula on n=5)
    assert abs(float(np.mean(valid))) < 0.05
    # Exact symmetry / zero mean for untied data
    untied = pheno_transformation.intTrans(pd.Series([-10.0, 0.0, 1.0, 5.0, 1000.0]))
    assert abs(float(untied.mean())) < 1e-12
    assert out.loc["S1", "skewed"] < out.loc["S2", "skewed"] < out.loc["S3", "skewed"] < out.loc["S6", "skewed"]
    # Tied values receive identical transformed values
    assert out.loc["S3", "skewed"] == pytest.approx(out.loc["S4", "skewed"])
    # Constant column transforms cleanly to 0.0
    assert np.allclose(out["const"].to_numpy(), 0.0)


def test_int_transform_single_observation():
    s = pd.Series([42.0, np.nan], name="solo")
    res = pheno_transformation.intTrans(s)
    assert res.iloc[0] == 0.0
    assert pd.isna(res.iloc[1])


def test_cli_accepts_int_transform():
    p = Parser(["-v", "x.vcf.gz", "-pf", "p.csv", "-p", "1", "-lm", "-t", "int"])
    assert p.set_transform() == "int"


# ---------------------------------------------------------------------------
# GEMMA SNP heritability (PVE / h^2)
# ---------------------------------------------------------------------------


def test_read_gemma_pve_lmm_log(tmp_path: Path):
    log_file = tmp_path / "trait_A.log.txt"
    log_file.write_text(
        "##\n"
        "## GEMMA Version    = 0.98.5\n"
        "## pve estimate in the null model = 0.4231\n"
        "## se(pve) in the null model = 0.0987\n"
        "##\n",
        encoding="utf-8",
    )
    pve, se = Gemma.read_gemma_pve(str(tmp_path), "trait_A")
    assert pve == pytest.approx(0.4231)
    assert se == pytest.approx(0.0987)


def test_read_gemma_pve_missing_file_returns_none(tmp_path: Path):
    pve, se = Gemma.read_gemma_pve(str(tmp_path), "nonexistent")
    assert pve is None
    assert se is None


# ---------------------------------------------------------------------------
# Smart automatic LD clumping
# ---------------------------------------------------------------------------


def test_should_auto_clump_logic():
    # Fewer than threshold -> False
    df_small = pd.DataFrame({"chr": ["1"] * 10, "ps": [i * 1000 for i in range(10)]})
    assert Post_analysis.should_auto_clump(df_small, auto_min=20, clump_kb=250) is False

    # >= 20 SNPs, all scattered > 250 kb apart -> False
    df_scattered = pd.DataFrame({"chr": ["1"] * 25, "ps": [i * 500_000 for i in range(25)]})
    assert Post_analysis.should_auto_clump(df_scattered, auto_min=20, clump_kb=250) is False

    # >= 20 SNPs with a pair within 250 kb on the same chromosome -> True
    positions = [i * 500_000 for i in range(24)] + [10_000]
    df_clustered = pd.DataFrame({"chr": ["1"] * 25, "ps": positions})
    assert Post_analysis.should_auto_clump(df_clustered, auto_min=20, clump_kb=250) is True

    # Disabled when auto_min == 0 -> False
    assert Post_analysis.should_auto_clump(df_clustered, auto_min=0, clump_kb=250) is False


def test_cli_clump_flags():
    p_default = Parser(["-v", "x.vcf.gz"])
    assert p_default.set_no_clump() is False
    assert p_default.set_clump_auto_min() == 20

    p_off = Parser(["-v", "x.vcf.gz", "--no-clump", "--clump-auto-min", "50"])
    assert p_off.set_no_clump() is True
    assert p_off.set_clump_auto_min() == 50


# ---------------------------------------------------------------------------
# LocusZoom-style regional LD + gene-track plots
# ---------------------------------------------------------------------------


def test_select_lead_snps_deduplicates_within_window():
    assoc = pd.DataFrame(
        {
            "chr": ["1", "1", "1", "2"],
            "rs": ["rs1", "rs2", "rs3", "rs4"],
            "ps": [100_000, 150_000, 900_000, 200_000],
            "p_wald": [1e-12, 1e-10, 1e-8, 1e-9],
        }
    )
    leads = select_lead_snps(assoc, pcol="p_wald", window_kb=250, max_loci=3)
    assert [row["rs"] for row in leads] == ["rs1", "rs4", "rs3"]


def test_plot_locus_region_with_and_without_genes(tmp_path: Path):
    assoc = pd.DataFrame(
        {
            "chr": ["1"] * 12,
            "rs": [f"rs{i}" for i in range(12)],
            "ps": [100_000 + i * 10_000 for i in range(12)],
            "p_wald": [1e-10, 1e-8, 5e-7, 1e-5, 2e-4, 0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5],
        }
    )
    genes = pd.DataFrame(
        {
            "chr": ["1", "1"],
            "start": [95_000, 130_000],
            "stop": [112_000, 155_000],
            "ID": ["G1", "G2"],
            "name": ["GENE1", "GENE2"],
        }
    )
    ld_map = {f"rs{i}": max(0.05, 1.0 - i * 0.09) for i in range(12)}

    out_png = plot_locus_region(
        assoc_df=assoc,
        pcol="p_wald",
        lead_snp="rs0",
        lead_chr="1",
        lead_pos=100_000,
        out_dir=str(tmp_path),
        prefix="locus_with_genes",
        ld_r2=ld_map,
        genes_df=genes,
        window_kb=250,
        sig_log10p=7.3,
        suggestive_log10p=5.0,
        plot_format="png",
    )
    out_svg = plot_locus_region(
        assoc_df=assoc,
        pcol="p_wald",
        lead_snp="rs0",
        lead_chr="1",
        lead_pos=100_000,
        out_dir=str(tmp_path),
        prefix="locus_no_genes",
        ld_r2=ld_map,
        genes_df=None,
        window_kb=250,
        plot_format="svg",
    )

    assert out_png and Path(out_png).exists() and out_png.endswith(".png")
    assert out_svg and Path(out_svg).exists() and out_svg.endswith(".svg")


# ---------------------------------------------------------------------------
# Direct PLINK1 (--bfile) and PLINK2 (--pgen) input support
# ---------------------------------------------------------------------------


def _make_fake_bfile(prefix: Path, samples: list[str] | None = None, chroms: list[str] | None = None) -> Path:
    samples = samples or ["S1", "S2", "S3", "S4"]
    chroms = chroms or ["1", "2"]
    prefix.with_suffix(".bed").write_bytes(b"\x6c\x1b\x01\x00")
    bim_lines = [f"{c}\trs_{c}_{i}\t0\t{1000 * i}\tA\tG\n" for i, c in enumerate(chroms, start=1)]
    prefix.with_suffix(".bim").write_text("".join(bim_lines), encoding="utf-8")
    fam_lines = [f"{s}\t{s}\t0\t0\t0\t-9\n" for s in samples]
    prefix.with_suffix(".fam").write_text("".join(fam_lines), encoding="utf-8")
    return prefix


def _make_fake_pgen(prefix: Path, samples: list[str] | None = None, chroms: list[str] | None = None) -> Path:
    samples = samples or ["S1", "S2", "S3", "S4"]
    chroms = chroms or ["1", "2"]
    prefix.with_suffix(".pgen").write_bytes(b"\x6c\x1b\x02")
    pvar_lines = ["#CHROM\tPOS\tID\tREF\tALT\n"] + [
        f"{c}\t{1000 * i}\trs_{c}_{i}\tA\tG\n" for i, c in enumerate(chroms, start=1)
    ]
    prefix.with_suffix(".pvar").write_text("".join(pvar_lines), encoding="utf-8")
    psam_lines = ["#FID\tIID\tSEX\n"] + [f"{s}\t{s}\t0\n" for s in samples]
    prefix.with_suffix(".psam").write_text("".join(psam_lines), encoding="utf-8")
    return prefix


def test_cli_bfile_pgen_parsing_and_mutual_exclusion():
    p_b = Parser(["--bfile", "cohort", "-pf", "p.csv", "-p", "1", "-lm"])
    assert p_b.set_bfile() == "cohort"
    assert p_b.set_pgen() is None

    p_p = Parser(["--pgen", "cohort_p2", "-pf", "p.csv", "-p", "1", "-lm"])
    assert p_p.set_pgen() == "cohort_p2"
    assert p_p.set_bfile() is None

    with pytest.raises(SystemExit):
        Parser(["-v", "a.vcf.gz", "--bfile", "cohort"])

    with pytest.raises(SystemExit):
        Parser(["--bfile", "cohort", "--pgen", "cohort_p2"])


def test_read_plink_samples_and_chroms(tmp_path: Path):
    bprefix = _make_fake_bfile(tmp_path / "bdata", samples=["A1", "A2", "A3"], chroms=["1", "1", "3"])
    assert Processing.read_plink_samples(str(bprefix), "bfile") == ["A1", "A2", "A3"]
    chr2, chr_num, chrom = Converter.read_plink_chroms(str(bprefix), "bfile")
    assert chr2 == ["1", "3"]
    assert chr_num == 2
    assert chrom == 3
    chr2_f, chr_num_f, _ = Converter.read_plink_chroms(str(bprefix), "bfile", chr_filter=["1"])
    assert chr2_f == ["1"]
    assert chr_num_f == 1

    pprefix = _make_fake_pgen(tmp_path / "pdata", samples=["B1", "B2"], chroms=["chr1", "chr2"])
    assert Processing.read_plink_samples(str(pprefix), "pgen") == ["B1", "B2"]
    chr2_p, chr_num_p, _ = Converter.read_plink_chroms(str(pprefix), "pgen")
    assert chr2_p == ["chr1", "chr2"]
    assert chr_num_p == 2


def test_validate_config_bfile_does_not_require_bcftools(tmp_path: Path):
    bprefix = _make_fake_bfile(tmp_path / "cohort", samples=["S1", "S2", "S3", "S4"], chroms=["1", "2"])
    pfile = tmp_path / "pheno.csv"
    pfile.write_text("ID,trait\nS1,1.0\nS2,2.0\nS3,3.0\nS4,4.0\n", encoding="utf-8")

    cfg = GwasConfig(bfile=str(bprefix), pfile=[str(pfile)], pheno=["1"], lm=1, no_clump=True)

    # Simulate bcftools missing while plink2 and gemma are present
    def fake_which(name: str) -> str | None:
        return None if name == "bcftools" else f"/usr/bin/{name}"

    with patch("shutil.which", side_effect=fake_which):
        report = validate_config(cfg)

    assert report.ok is True, report.format_report()
    bcftools_checks = [c for c in report.checks if "bcftools" in c.name]
    assert bcftools_checks == []


def test_prepare_plink_input_builds_expected_command(tmp_path: Path):
    bprefix = _make_fake_bfile(tmp_path / "cohort")
    out_prefix = str(tmp_path / "out" / "filtered")
    recorded: list[list[str]] = []

    class FakeProc:
        returncode = 0
        stderr = ""
        stdout = ""

        def check_returncode(self) -> None:
            return None

    def fake_run(cmd, **_kwargs):
        recorded.append(list(cmd))
        Path(f"{out_prefix}.bed").write_bytes(b"\x6c\x1b\x01\x00")
        Path(f"{out_prefix}.bim").write_text("1\trs1\t0\t1000\tA\tG\n", encoding="utf-8")
        Path(f"{out_prefix}.fam").write_text("S1\tS1\t0\t0\t0\t-9\nS2\tS2\t0\t0\t0\t-9\n", encoding="utf-8")
        return FakeProc()

    with patch("vcf2gwas.io_utils.subprocess.run", side_effect=fake_run):
        Converter.prepare_plink_input(
            source_prefix=str(bprefix),
            source_format="bfile",
            out_prefix=out_prefix,
            threads=2,
            memory=1000,
            min_af=0.05,
            geno=0.1,
            mind=0.2,
            hwe=1e-6,
            keep_samples=["S1", "S2"],
            chr_list=["1"],
        )

    assert recorded
    cmd = recorded[0]
    assert cmd[0] == "plink2"
    assert "--bfile" in cmd
    assert "--maf" in cmd and "0.05" in cmd
    assert "--geno" in cmd and "0.1" in cmd
    assert "--mind" in cmd and "0.2" in cmd
    assert "--hwe" in cmd and "1e-06" in cmd
    assert "--chr" in cmd and "1" in cmd
    # Temporary keep file cleaned up
    assert not Path(f"{out_prefix}.keep.tmp").exists()


def test_run_gwas_bfile_skips_bcftools(tmp_path: Path):
    bprefix = _make_fake_bfile(tmp_path / "cohort", samples=["S1", "S2", "S3", "S4"], chroms=["1"])
    pfile = tmp_path / "pheno.csv"
    pfile.write_text("ID,trait\nS1,1.0\nS2,2.0\nS3,3.0\nS4,4.0\n", encoding="utf-8")
    out_dir = tmp_path / "results"
    out_dir.mkdir()

    def fake_prepare_plink(source_prefix, source_format, out_prefix, **kwargs):
        Path(out_prefix).parent.mkdir(parents=True, exist_ok=True)
        Path(f"{out_prefix}.bed").write_bytes(b"\x6c\x1b\x01\x00")
        Path(f"{out_prefix}.bim").write_text("1\trs1\t0\t1000\tA\tG\n", encoding="utf-8")
        Path(f"{out_prefix}.fam").write_text(
            "S1\tS1\t0\t0\t0\t1.0\nS2\tS2\t0\t0\t0\t2.0\nS3\tS3\t0\t0\t0\t3.0\nS4\tS4\t0\t0\t0\t4.0\n",
            encoding="utf-8",
        )

    def fake_run_gemma(
        prefix, prefix2, model, n, N, path, Log, filename, filename2,
        pca, covar_file_name, i, i_list2, burn, sampling, snpmax, pc_prefix, dir_temp,
    ):
        assoc = Path(path) / f"{prefix2}.assoc.txt"
        assoc.parent.mkdir(parents=True, exist_ok=True)
        assoc.write_text(
            "chr\trs\tps\tn_miss\tallele1\tallele0\taf\tbeta\tse\tl_remle\tp_wald\n"
            "1\trs1\t1000\t0\tA\tG\t0.2\t0.5\t0.1\t1.0\t1e-8\n",
            encoding="utf-8",
        )
        Gemma.write_returncodes("0", pc_prefix, dir_temp)
        if dir_temp is not None:
            ind_file = Path(dir_temp) / "vcf2gwas_ind_gemma.txt"
            with ind_file.open("a", encoding="utf-8") as fh:
                fh.write("4\n")
        return "0"

    cfg = GwasConfig(
        bfile=str(bprefix),
        pfile=[str(pfile)],
        pheno=["1"],
        lm=1,
        noqc=True,
        noplot=True,
        no_clump=True,
        output=str(out_dir),
    )

    with (
        patch("vcf2gwas.pipeline.Converter.prepare_plink_input", side_effect=fake_prepare_plink),
        patch("vcf2gwas.pipeline.Converter.filter_snps", side_effect=AssertionError("bcftools should not run")),
        patch("vcf2gwas.pipeline.Gemma.run_gemma", side_effect=fake_run_gemma),
    ):
        res = run_gwas(cfg)

    assert res.snp_total == 1
    assert res.html_report is not None and Path(res.html_report).exists()


# ---------------------------------------------------------------------------
# GWAS-SSF export
# ---------------------------------------------------------------------------


def test_export_gwas_ssf_writes_gz_and_meta_yaml(tmp_path: Path):
    assoc_path = tmp_path / "avrRpm1.assoc.txt"
    pd.DataFrame(
        {
            "chr": ["2", "1"],
            "ps": [500, 100],
            "allele1": ["A", "C"],
            "allele0": ["G", "T"],
            "p_wald": [1e-4, 1e-9],
            "beta": [0.12, -0.35],
            "se": [0.03, 0.05],
            "af": [0.25, 0.40],
            "rs": ["rs2", "rs1"],
        }
    ).to_csv(assoc_path, sep="\t", index=False)

    ssf_path, meta_path = export_gwas_ssf(
        assoc_path=str(assoc_path),
        pcol="p_wald",
        out_dir=str(tmp_path),
        prefix="avrRpm1",
        trait_name="avrRpm1",
        engine="gemma",
        n_samples=120,
    )
    assert Path(ssf_path).exists() and ssf_path.endswith(".ssf.tsv.gz")
    assert Path(meta_path).exists() and meta_path.endswith("-meta.yaml")

    with gzip.open(ssf_path, "rt", encoding="utf-8") as fh:
        ssf_df = pd.read_csv(fh, sep="\t")

    expected_cols = [
        "chromosome",
        "base_pair_location",
        "effect_allele",
        "other_allele",
        "beta",
        "standard_error",
        "effect_allele_frequency",
        "p_value",
        "rsid",
        "n",
    ]
    assert list(ssf_df.columns) == expected_cols
    # Sorted by chromosome then base_pair_location
    assert list(ssf_df["chromosome"].astype(str)) == ["1", "2"]
    assert list(ssf_df["base_pair_location"]) == [100, 500]
    assert list(ssf_df["n"]) == [120, 120]

    actual_md5 = hashlib.md5(Path(ssf_path).read_bytes()).hexdigest()
    meta_text = Path(meta_path).read_text(encoding="utf-8")
    assert f'data_file_md5sum: "{actual_md5}"' in meta_text
    assert "data_file_name:" in meta_text
    assert "sample_size: 120" in meta_text


# ---------------------------------------------------------------------------
# Default-on rich HTML report
# ---------------------------------------------------------------------------


def test_html_report_default_on_and_override(tmp_path: Path):
    assert GwasConfig().html_report is True

    # Default CLI -> html_report True
    assert Parser(["-v", "x.vcf.gz"]).set_html_report() is True

    # --no-html-report -> False
    assert Parser(["-v", "x.vcf.gz", "--no-html-report"]).set_html_report() is False

    # Config html_report=false respected when no CLI flag passed
    cfg_toml = tmp_path / "config.toml"
    cfg_toml.write_text('vcf = "x.vcf.gz"\nhtml_report = false\n', encoding="utf-8")
    assert Parser(["--config", str(cfg_toml)]).set_html_report() is False

    # CLI --html-report overrides config html_report=false
    assert Parser(["--config", str(cfg_toml), "--html-report"]).set_html_report() is True


def test_generate_html_report_rich_sections(tmp_path: Path):
    dummy_png = tmp_path / "manh.png"
    dummy_png.write_bytes(
        b"\x89PNG\r\n\x1a\n\x00\x00\x00\rIHDR\x00\x00\x00\x01\x00\x00\x00\x01"
        b"\x08\x02\x00\x00\x00\x90wS\xde\x00\x00\x00\x0cIDATx\x9cc\xf8\x0f\x00"
        b"\x00\x01\x01\x00\x05\x18\xd8N\x00\x00\x00\x00IEND\xaeB`\x82"
    )
    summary_dir = tmp_path / "Summary"
    summary_dir.mkdir()
    pd.DataFrame(
        {
            "chr": ["1"],
            "rs": ["rs1"],
            "ps": [1000],
            "p_wald": [1e-9],
            "Phenotypes": ["trait1"],
            "Overlapping gene": ["AT1G01010"],
        }
    ).to_csv(summary_dir / "summarized_top_SNPs_demo.csv", index=False)
    pd.DataFrame({"Gene": ["AT1G01010"], "SNPs": ["rs1"], "Count": [1]}).to_csv(
        summary_dir / "gene_overview_overlapping_demo.csv", index=False
    )

    clump_csv = tmp_path / "trait1_clumped.csv"
    pd.DataFrame(
        {"CHR": ["1"], "SNP": ["rs1"], "BP": [1000], "P": [1e-9], "TOTAL": [5]}
    ).to_csv(clump_csv, index=False)

    ssf_file = tmp_path / "trait1.ssf.tsv.gz"
    ssf_file.write_bytes(b"fake")

    out_html = generate_html_report(
        out_dir=str(tmp_path),
        version=__version__,
        engine="gemma",
        model="Linear Mixed Model",
        correction="fdr",
        snp_prefix="demo",
        timestamp="20261225_140000",
        snp_total=1000,
        snp_sig=5,
        ind_count=60,
        runtime_seconds=12.5,
        lambda_gc={"trait1": 1.18},
        plot_paths=[str(dummy_png)],
        clump_files=[str(clump_csv)],
        summary_dir=str(summary_dir),
        command_str="vcf2gwas -v example.vcf.gz -pf example.csv -lmm",
        qc_funnel=[{"stage": "Initial VCF", "variants": 1200, "samples": 60}],
        pheno_metrics={
            "trait1": {
                "n_samples": 60,
                "snp_total": 1000,
                "snp_sig": 5,
                "sig_level": "5.00e-08",
                "lambda_gc": 1.18,
                "heritability": {"pve": 0.42, "se": 0.09},
                "top_snp": {"rs": "rs1", "p_value": 1e-9},
                "clump_loci_count": 1,
                "auto_clumped": True,
                "plots": {"locus": [str(dummy_png)]},
            }
        },
        heritability={"trait1": {"pve": 0.42, "se": 0.09}},
        locus_plots=[str(dummy_png)],
        qc_plots=[str(dummy_png)],
        ssf_files=[str(ssf_file)],
        failed_phenotypes=["trait_bad"],
        auto_clumped=["trait1"],
        run_params={"vcf": "example.vcf.gz", "clump_auto_min": 20},
    )

    html = Path(out_html).read_text(encoding="utf-8")
    assert "demo" in html
    assert "vcf2gwas -v example.vcf.gz -pf example.csv -lmm" in html
    assert "trait_bad" in html  # warning banner
    assert "Initial VCF" in html  # QC funnel
    assert "0.420" in html  # heritability
    assert "1.18" in html  # lambda_GC
    assert "trait1.ssf.tsv.gz" in html  # SSF export link
    assert "AT1G01010" in html  # gene annotation / overview
    assert "lightbox" in html.lower()  # click-to-zoom lightbox
    assert "QC Plots (1)" in html  # tabbed QC explorer
    assert "tab-ph-0" in html  # phenotype plot tab including locus plot


# ---------------------------------------------------------------------------
# Bioconda recipe metadata sanity check
# ---------------------------------------------------------------------------


def test_prepare_and_edit_fam_aligns_by_iid_when_fid_differs(tmp_path: Path):
    """Regression test: PLINK2 --vcf defaults to FID=0, so .fam must align by IID (col 1) while preserving FID (col 0)."""
    from types import SimpleNamespace

    dummy_log = SimpleNamespace(
        print_log=lambda *_a, **_kw: None,
        error_log=lambda *_a, **_kw: None,
    )
    fam_prefix = tmp_path / "cohort"
    fam_prefix.with_suffix(".fam").write_text("0 5837 0 0 0 -9\nFAM1 6009 0 0 0 -9\n", encoding="utf-8")

    # Phenotypes in reversed order, indexed by IID only
    pheno_df = pd.DataFrame({"trait": [20.5, 10.25]}, index=["6009", "5837"])

    fam = Processing.prepare_fam(str(fam_prefix))
    assert list(fam.index) == ["5837", "6009"]

    cols = Processing.edit_fam(fam.copy(), pheno_df, str(fam_prefix), [1], "p", "Phenotype", dummy_log)
    assert cols == ["trait"]

    written_lines = fam_prefix.with_suffix(".fam").read_text(encoding="utf-8").strip().splitlines()
    assert written_lines[0] == "0 5837 0 0 0 10.25"
    assert written_lines[1] == "FAM1 6009 0 0 0 20.5"

    cov_path = Processing.make_covarfile(fam.copy(), pheno_df, str(fam_prefix), [1], dummy_log)
    cov_lines = Path(cov_path).read_text(encoding="utf-8").strip().splitlines()
    assert cov_lines == ["1 10.25", "1 20.5"]

    # All-NaN phenotype must still raise ValueError
    nan_df = pd.DataFrame({"trait": [np.nan, np.nan]}, index=["5837", "6009"])
    with pytest.raises(ValueError):
        Processing.edit_fam(fam.copy(), nan_df, str(tmp_path / "cohort_nan"), [1], "p", "Phenotype", dummy_log)


def test_bioconda_recipe_metadata():
    meta_path = Path(__file__).resolve().parent.parent / "conda.recipe" / "meta.yaml"
    text = meta_path.read_text(encoding="utf-8")
    assert f'set version = "{__version__}"' in text
    assert "git_url:" not in text
    assert "https://pypi.org/packages/source/v/vcf2gwas/" in text
    assert "run_exports:" in text
    assert "recipe-maintainers:" in text
    assert "frankvogt" in text
    assert "doi:10.1093/bioinformatics/btab710" in text
