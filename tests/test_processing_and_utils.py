import gzip
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from vcf2gwas.utils import (
    QC,
    Converter,
    Processing,
    Summary,
    pheno_switcher,
    pheno_switcher2,
    pheno_transformation,
)


def test_processing_pheno_and_fam(tmp_path, dummy_log):
    pheno_csv = tmp_path / "pheno.csv"
    pheno_csv.write_text(",traitA,traitB\ns1,1.0,2.0\ns1,9.0,9.0\ns2,3.0,\n")
    df = Processing.load_pheno(str(pheno_csv))
    assert list(df.index) == ["s1", "s2"]
    assert df.loc["s1", "traitA"] == 1.0

    idx = Processing.pheno_index(df)
    assert idx == ["s1", "s2"]
    assert Processing.make_diff(["s1", "s2", "s3"], idx) == ["s3"]

    fam_path = tmp_path / "sub.fam"
    fam_path.write_text("s2 s2 0 0 0 -9\ns1 s1 0 0 0 -9\n")
    fam = Processing.prepare_fam(str(tmp_path / "sub"))
    cols = Processing.edit_fam(fam.copy(), df, str(tmp_path / "sub"), [1, 2], "p", "Phenotype", dummy_log)
    assert cols == ["traitA", "traitB"]
    fam_written = (tmp_path / "sub.fam").read_text()
    assert "NA" in fam_written

    # All-NaN selected phenotype must raise ValueError instead of silently passing "NA"
    nan_df = pd.DataFrame({"empty_trait": [np.nan, np.nan]}, index=["s1", "s2"])
    with pytest.raises(ValueError):
        Processing.edit_fam(fam.copy(), nan_df, str(tmp_path / "sub_nan"), [1], "p", "Phenotype", dummy_log)

    cov_name = Processing.make_covarfile(fam.copy(), df, str(tmp_path / "sub"), [1, 2], dummy_log)
    assert Path(cov_name).is_file()
    assert "NA" in Path(cov_name).read_text()


def test_pheno_switcher(tmp_path):
    csv_path = tmp_path / "p.csv"
    csv_path.write_text(",a,b,c\ns1,1,2,3\n")
    assert pheno_switcher([str(csv_path)], ["b", "c"]) == [2, 3]
    assert pheno_switcher([str(csv_path)], ["1", "3"]) == [1, 3]
    p2, names = pheno_switcher2([str(csv_path)], ["a", "c"], [1, 3])
    assert p2 == ["a", "c"]
    assert names == ["a", "c"]


def test_check_chrom_exemption_handles_digitless_chroms():
    assert Converter.check_chrom_exemption({"1", "2", "10"}) == 10
    assert Converter.check_chrom_exemption({"chr1", "chr2", "chr3"}) == 3
    assert Converter.check_chrom_exemption({"X", "Y", "MT"}) == 3


def test_make_bed_args_and_sex_hint(monkeypatch, capsys):
    calls = []

    class FakeProc:
        def __init__(self, rc, stderr=""):
            self.returncode = rc
            self.stderr = stderr
            self.stdout = ""

        def check_returncode(self):
            if self.returncode != 0:
                raise RuntimeError(f"rc={self.returncode}")

    def fake_run(cmd, capture_output=False, text=False):
        calls.append(cmd)
        return FakeProc(0)

    monkeypatch.setattr("vcf2gwas.utils.subprocess.run", fake_run)
    Converter.make_bed("sub", 30, 2000, 2, ["s1", "s2_a"], sex_file="sex.txt", split_par="b38")
    cmd = calls[0]
    assert "@:#$r,$a" in cmd
    assert "\\$" not in " ".join(cmd)
    assert "--chr-set" in cmd and "30" in cmd
    assert "--update-sex" in cmd and "sex.txt" in cmd
    assert "--split-par" in cmd and "b38" in cmd

    # >95 contigs clamps --chr-set to 95 instead of omitting it
    Converter.make_bed("sub2", 120, 2000, 2, ["s1"])
    cmd2 = calls[1]
    idx = cmd2.index("--chr-set")
    assert cmd2[idx + 1] == "95"

    # Sex error hint surfaced on stderr
    def fake_fail(cmd, capture_output=False, text=False):
        return FakeProc(1, stderr="Error: chrX is present, no sex information was provided")

    monkeypatch.setattr("vcf2gwas.utils.subprocess.run", fake_fail)
    with pytest.raises(RuntimeError):
        Converter.make_bed("sub3", 23, 2000, 2, ["s1"])
    captured = capsys.readouterr()
    assert "--sex-file" in captured.err


def test_qc_detects_info_fields_and_plots_short_scaffold(tmp_path, monkeypatch, dummy_log):
    example_vcf = Path(__file__).resolve().parent.parent / "vcf2gwas" / "input" / "example.vcf.gz"
    assert QC._detect_vcf_info_fields(str(example_vcf)) == []

    synth_vcf = tmp_path / "synth.vcf.gz"
    with gzip.open(synth_vcf, "wt") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write("##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n")
        fh.write("##INFO=<ID=MQ,Number=1,Type=Float,Description=\"Mapping Quality\">\n")
        fh.write("##INFO=<ID=NUMALT,Number=A,Type=Integer,Description=\"Count\">\n")
        fh.write("##INFO=<ID=numalt,Number=A,Type=Integer,Description=\"Lowercase collision\">\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

    assert QC._detect_vcf_info_fields(str(synth_vcf)) == ["DP", "MQ"]

    class FakeProc:
        returncode = 0
        stdout = "1000\t20\t60.0\n2500\t35\t55.0\n4000\t.\t50.0\n"
        stderr = ""

    monkeypatch.setattr("vcf2gwas.utils.subprocess.run", lambda *a, **kw: FakeProc())
    qc_dir = tmp_path / "qc"
    qc_dir.mkdir()
    QC.geno_QC(str(synth_vcf), str(tmp_path), str(qc_dir), ["scaffold_1"], dummy_log)

    assert (qc_dir / "scaffold_1" / "VD_scaffold_1.png").is_file()
    assert (qc_dir / "scaffold_1" / "DP_scaffold_1.png").is_file()
    assert (qc_dir / "scaffold_1" / "MQ_scaffold_1.png").is_file()
    assert not (qc_dir / "scaffold_1" / "QD_scaffold_1.png").exists()

    # Empty position array is a clean no-op
    QC.plot_windowed_variant_density(np.array([]), 100000, "empty", str(qc_dir))


def test_pheno_transformations(tmp_path):
    df = pd.DataFrame({"t1": [1.0, 2.0, 4.0], "t2": [2.0, 4.0, 8.0]}, index=["s1", "s2", "s3"])
    for method in ["total", "max", "normalize", "range", "standardize", "hellinger", "log", "logp1", "pa", "wisconsin"]:
        out = pheno_transformation.transform(df, f"out_{method}.csv", str(tmp_path), method=method)
        assert out.shape == df.shape
        assert (tmp_path / f"out_{method}.csv").is_file()


def test_summary_gff_chr_summarizer_and_gene_compare(tmp_path, dummy_log):
    gff = tmp_path / "genes.gff"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\tsrc\tgene\t1000\t2000\t.\t+\t.\tID=G1;Name=GeneOne;Note=Test gene\n"
    )
    gdf = Summary.gff_converter(str(gff))
    assert list(gdf["name"]) == ["GeneOne"]
    conv = Summary.chr_converter(gdf.copy(), ["1"])
    assert list(conv["chr"]) == ["1"]

    # Create two top_SNPs MultiIndex CSVs for Summary.summarizer (no globals/eval)
    top_dir = tmp_path / "top_SNPs"
    top_dir.mkdir()
    out_dir = tmp_path / "summary"
    out_dir.mkdir()

    cols1 = pd.MultiIndex.from_product([["trait1"], ["chr", "SNP_ID", "SNP_pos", "p_value"]])
    df1 = pd.DataFrame([["1", "1:2500", "2500", "1e-7"], ["1", "1:5000", "5000", "1e-5"]], columns=cols1)
    df1.to_csv(top_dir / "top_SNPs_p1_geno.csv")

    cols2 = pd.MultiIndex.from_product([["trait2"], ["chr", "SNP_ID", "SNP_pos", "p_value"]])
    df2 = pd.DataFrame([["1", "1:2500", "2500", "2e-7"]], columns=cols2)
    df2.to_csv(top_dir / "top_SNPs_p2_geno.csv")

    filenames, str_list = Summary.summarizer(
        str(top_dir), str(out_dir), "_p2", "geno", 5, dummy_log, ["_p1", "_p2"]
    )
    assert any("summarized_top_SNPs_complete" in f for f in filenames)

    # gene_compare + gene_occurrence
    gene_csv = tmp_path / "genes.csv"
    gene_csv.write_text("chr,start,stop,ID,name,comment\n1,1000,2000,G1,GeneOne,desc\n")
    compared_files, _ = Summary.gene_compare(
        filenames,
        str_list,
        ["genes.csv"],
        [str(gene_csv)],
        10000,
        str(out_dir),
        "geno",
        ["1"],
        dummy_log,
    )
    assert len(compared_files) >= 1
    Summary.gene_occurrence(compared_files)
    assert any((out_dir / "genes").glob("Overview_*.csv"))
