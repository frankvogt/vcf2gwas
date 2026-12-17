import gzip
import os
import subprocess
import numpy as np
import pandas as pd
import pytest

from vcf2gwas import GwasConfig, GwasResult, run_gwas
from vcf2gwas.annotation import Summary
from vcf2gwas.checkpoint import CheckpointManager
from vcf2gwas.engines import Plink2Engine, RegenieEngine, get_engine
from vcf2gwas.gemma import Gemma
from vcf2gwas.io_utils import Converter, Processing
from vcf2gwas.parsing import Parser, getArgs
from vcf2gwas.plotting import compute_lambda_gc, format_data, manh_plot, qq_plot
from vcf2gwas.postprocess import Lin_models, Post_analysis
from vcf2gwas.report import generate_html_report


def test_phase4_cli_flags_and_config():
    args = getArgs(
        [
            "-v",
            "in.vcf.gz",
            "-pf",
            "p.csv",
            "-cf",
            "cov.csv",
            "--geno-pca",
            "4",
            "--geno",
            "0.05",
            "--mind",
            "0.1",
            "--hwe",
            "1e-6",
            "--suggestive",
            "1e-5",
            "--clump",
            "--clump-p1",
            "1e-4",
            "--clump-r2",
            "0.3",
            "--clump-kb",
            "500",
            "--engine",
            "plink2",
            "--binary",
            "--plot-format",
            "svg",
            "--html-report",
            "--resume",
        ]
    )
    cfg = GwasConfig.from_namespace(args, timestamp="20261215_000000")
    assert cfg.geno_pca == 4
    assert cfg.geno == 0.05
    assert cfg.mind == 0.1
    assert cfg.hwe == 1e-6
    assert cfg.suggestive == 1e-5
    assert cfg.clump is True
    assert cfg.clump_p1 == 1e-4
    assert cfg.clump_r2 == 0.3
    assert cfg.clump_kb == 500
    assert cfg.engine == "plink2"
    assert cfg.binary is True
    assert cfg.plot_format == "svg"
    assert cfg.html_report is True
    assert cfg.resume is True

    p = Parser(["-v", "in.vcf.gz", "--engine", "regenie", "--binary"])
    assert p.set_engine() == "regenie"
    assert p.set_binary() is True


def test_merge_covar_and_pca_collision_and_overlap(tmp_path):
    cov_csv = tmp_path / "cov.csv"
    cov_csv.write_text(",age,PC1\ns1,42,0.9\ns2,38,0.8\ns3,50,0.7\n")
    pca_csv = tmp_path / "pca.csv"
    pca_csv.write_text(",PC1,PC2\ns2,0.1,-0.2\ns3,0.3,0.4\ns4,0.5,0.6\n")
    out_csv = tmp_path / "merged.csv"

    path, cols = Processing.merge_covar_and_pca(str(cov_csv), str(pca_csv), str(out_csv), selected_covar_cols=[1, 2])
    assert os.path.isfile(path)
    assert cols == ["age", "PC1", "geno_PC1", "PC2"]
    merged = pd.read_csv(path, index_col=0)
    assert list(merged.index) == ["s2", "s3"]
    assert merged.loc["s2", "age"] == 38
    assert pytest.approx(merged.loc["s2", "geno_PC1"]) == 0.1

    empty_pca = tmp_path / "empty_pca.csv"
    empty_pca.write_text(",PC1\ns99,0.1\n")
    with pytest.raises(ValueError, match="No overlapping samples"):
        Processing.merge_covar_and_pca(str(cov_csv), str(empty_pca), str(tmp_path / "fail.csv"))


def test_make_bed_qc_flags_validation_and_vcf_counting(tmp_path, monkeypatch):
    calls = []

    class FakeProc:
        returncode = 0
        stdout = ""
        stderr = ""

        def check_returncode(self):
            pass

    def fake_run(cmd, capture_output=False, text=False):
        calls.append(cmd)
        return FakeProc()

    monkeypatch.setattr(subprocess, "run", fake_run)
    Converter.make_bed("sub", 22, 2000, 2, ["s1"], geno=0.05, mind=0.1, hwe=1e-6)
    cmd = calls[0]
    assert "--geno" in cmd and "0.05" in cmd
    assert "--mind" in cmd and "0.1" in cmd
    assert "--hwe" in cmd and "1e-06" in cmd

    with pytest.raises(ValueError, match="--geno"):
        Converter.make_bed("sub", 22, 2000, 2, ["s1"], geno=1.5)
    with pytest.raises(ValueError, match="--hwe"):
        Converter.make_bed("sub", 22, 2000, 2, ["s1"], hwe=0.0)

    vcf = tmp_path / "mini.vcf.gz"
    with gzip.open(vcf, "wt") as fh:
        fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        fh.write("1\t100\t1:100\tA\tG\t.\tPASS\t.\n1\t200\t1:200\tC\tT\t.\tPASS\t.\n")
    assert Converter.count_variants_vcf(str(vcf)) == 2
    placeholder = tmp_path / "mock.vcf.gz"
    placeholder.write_text("placeholder")
    assert Converter.count_variants_vcf(str(placeholder)) is None


def test_lambda_gc_suggestive_plot_formats_and_fdr_padj(tmp_path, dummy_log):
    rng = np.random.default_rng(7)
    uniform_p = rng.uniform(0.0, 1.0, size=5000)
    lam = compute_lambda_gc(uniform_p)
    assert lam is not None and 0.90 < lam < 1.15
    assert compute_lambda_gc([np.nan, -1.0]) is None

    df = pd.DataFrame(
        {
            "chr": [1, 1, 1, 2],
            "rs": ["1:10", "1:20", "1:30", "2:40"],
            "ps": [10, 20, 30, 40],
            "p_wald": [1e-7, 0.04, 0.2, 0.8],
        }
    )
    assoc_path = tmp_path / "toy.assoc.txt"
    df.to_csv(assoc_path, sep="\t", index=False)

    ranked = Lin_models.get_p_values(df, "p_wald", "toy", str(tmp_path), correction="fdr")
    assert "p_adj" in ranked.columns
    top_sig, top_all, merge_all = [], [], []
    sig_csv = Post_analysis.make_top_list(
        ranked, top_sig, top_all, merge_all, 2, 1, "p_wald", "trait1", str(tmp_path), "toy", None
    )
    assert sig_csv is not None
    sig_df = pd.read_csv(sig_csv)
    assert "p_adj" in sig_df.columns

    for fmt in ("pdf", "svg"):
        grouped = format_data("toy", "assoc", "p_wald", str(tmp_path))
        n_sig = manh_plot(
            grouped,
            None,
            dummy_log,
            "toy",
            "p_wald",
            str(tmp_path),
            None,
            4,
            False,
            refSNP="rs",
            correction="fdr",
            suggestive=1e-5,
            plot_format=fmt,
        )
        assert n_sig == 1
        assert (tmp_path / "manhattan" / f"p_wald_manh_toy.{fmt}").is_file()
        qq_lam = qq_plot(df, "p_wald", "toy", str(tmp_path), dummy_log, plot_format=fmt)
        assert qq_lam is not None
        assert (tmp_path / "QQ" / f"p_wald_qq_toy.{fmt}").is_file()


def test_overlapping_genes_and_gtf_gzip_support(tmp_path, dummy_log):
    gtf_gz = tmp_path / "genes.gtf.gz"
    with gzip.open(gtf_gz, "wt") as fh:
        fh.write("##description: test GTF\n")
        fh.write('chr1\tsrc\tgene\t1000\t2000\t.\t+\t.\tgene_id "G1"; gene_name "BodyGene"; gene_biotype "protein_coding";\n')
        fh.write('chr1\tsrc\texon\t1100\t1200\t.\t+\t.\tgene_id "G1";\n')
        fh.write('chr1\tsrc\tgene\t5000\t6000\t.\t-\t.\tgene_id "G2"; gene_name "DownGene"; gene_biotype "lncRNA";\n')

    parsed = Summary.gff_converter(str(gtf_gz))
    assert list(parsed["ID"]) == ["G1", "G2"]
    assert list(parsed["name"]) == ["BodyGene", "DownGene"]
    assert list(parsed["comment"]) == ["protein_coding", "lncRNA"]

    snps_df = pd.DataFrame(
        {
            "SNP_ID": ["1:1000", "1:1500", "1:2000", "1:3500"],
            "SNP_pos": [1000, 1500, 2000, 3500],
            "chr": ["1", "1", "1", "1"],
            "p_value": [1e-6, 1e-7, 1e-5, 1e-4],
            "phenotypes": ["t1", "t1", "t1", "t1"],
        }
    )
    snp_csv = tmp_path / "summarized_top_SNPs_geno.csv"
    snps_df.to_csv(snp_csv, index=False)

    out_dir = tmp_path / "out"
    out_dir.mkdir()
    files, _ = Summary.gene_compare(
        [str(snp_csv)],
        [["top_SNPs"], ["Top SNPs"], [""]],
        ["genes.gtf.gz"],
        [str(gtf_gz)],
        5000,
        str(out_dir),
        "geno",
        ["1"],
        dummy_log,
    )
    assert len(files) == 1
    Summary.gene_occurrence(files)
    assert any((out_dir / "genes").glob("Overview_*.csv"))

    df = pd.read_csv(files[0], header=[0, 1])
    df.columns = pd.MultiIndex.from_tuples(
        [("" if str(c[0]).startswith("Unnamed:") else c[0], c[1]) for c in df.columns]
    )
    by_snp = {row[("", "SNP ID")]: row for _, row in df.iterrows()}
    for sid in ("1:1000", "1:1500", "1:2000"):
        assert by_snp[sid][("Overlapping gene", "ID")] == "G1"
        assert int(by_snp[sid][("Overlapping gene", "Distance")]) == 0
    assert pd.isna(by_snp["1:3500"][("Overlapping gene", "ID")])


def test_ld_clumping_command_and_csv_parsing(tmp_path, monkeypatch, dummy_log):
    assoc = tmp_path / "t1.assoc.txt"
    assoc.write_text("chr\trs\tps\tp_wald\n1\t1:100\t100\t1e-6\n1\t1:120\t120\t1e-4\n")
    calls = []

    def fake_run(cmd, capture_output=False, text=False):
        calls.append(cmd)
        out_prefix = cmd[cmd.index("--out") + 1]
        with open(f"{out_prefix}.clumped", "w") as fh:
            fh.write("CHR F SNP BP P TOTAL NSIG S05 S01 S001 S0001 SP2\n1 1 1:100 100 1e-6 1 0 0 0 0 1 1:120(1)\n")

        class Proc:
            returncode = 0

            def check_returncode(self):
                pass

        return Proc()

    monkeypatch.setattr(subprocess, "run", fake_run)
    csv_out = Post_analysis.run_clumping(
        str(tmp_path / "bfile"), str(assoc), "p_wald", str(tmp_path), "p1", 2000, 2, 1, 1e-4, 0.5, 250, dummy_log
    )
    assert csv_out is not None and os.path.isfile(csv_out)
    assert "--clump-p1" in calls[0] and "--clump-r2" in calls[0] and "--clump-kb" in calls[0]
    clumped_df = pd.read_csv(csv_out)
    assert list(clumped_df["SNP"]) == ["1:100"]


def test_plink2_and_regenie_engines_and_normalization(tmp_path, monkeypatch, dummy_log):
    # Normalize PLINK2 linear & logistic.hybrid outputs
    glm_lin = tmp_path / "res.PHENO.glm.linear"
    glm_lin.write_text(
        "#CHROM POS ID REF ALT A1 A1_FREQ TEST OBS_CT BETA SE P\n"
        "1 100 1:100 A G G 0.25 ADD 50 0.42 0.10 1e-5\n"
        "1 100 1:100 A G G 0.25 COVAR1 50 0.1 0.2 0.5\n"
    )
    out_lin = tmp_path / "lin.assoc.txt"
    n_obs = Plink2Engine.normalize_glm_output(str(glm_lin), str(out_lin), binary=False)
    assert n_obs == 50
    lin_df = pd.read_csv(out_lin, sep="\t")
    assert len(lin_df) == 1 and lin_df.loc[0, "allele0"] == "A" and pytest.approx(lin_df.loc[0, "p_wald"]) == 1e-5

    glm_log = tmp_path / "res.PHENO.glm.logistic.hybrid"
    glm_log.write_text(
        "#CHROM POS ID REF ALT A1 A1_FREQ TEST OBS_CT OR LOG(OR)_SE P\n"
        "2 200 2:200 C T T 0.30 ADD 120 2.0 0.25 1e-6\n"
    )
    out_log = tmp_path / "log.assoc.txt"
    n_obs_log = Plink2Engine.normalize_glm_output(str(glm_log), str(out_log), binary=True)
    assert n_obs_log == 120
    log_df = pd.read_csv(out_log, sep="\t")
    assert pytest.approx(log_df.loc[0, "beta"], rel=1e-4) == np.log(2.0)

    # Normalize REGENIE output
    reg_file = tmp_path / "step2_PHENO.regenie"
    reg_file.write_text(
        "CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ N TEST BETA SE CHISQ LOG10P EXTRA\n"
        "1 300 1:300 A T 0.4 200 ADD 0.3 0.05 36.0 6.0 NA\n"
    )
    out_reg = tmp_path / "reg.assoc.txt"
    n_reg = RegenieEngine.normalize_regenie_output(str(reg_file), str(out_reg))
    assert n_reg == 200
    reg_df = pd.read_csv(out_reg, sep="\t")
    assert pytest.approx(reg_df.loc[0, "p_wald"]) == 1e-6

    # Missing binary error with install hint
    monkeypatch.setattr("shutil.which", lambda name: None)
    with pytest.raises(FileNotFoundError, match="regenie"):
        get_engine("regenie").validate_binary()

    # Check Plink2Engine adds --1 for 0/1 binary trait
    bfile = tmp_path / "geno"
    pd.DataFrame(
        [["s1", "s1", "0", "0", "0", "0"], ["s2", "s2", "0", "0", "0", "1"]]
    ).to_csv(f"{bfile}.fam", sep=" ", header=False, index=False)

    monkeypatch.setattr("shutil.which", lambda name: "/usr/bin/plink2")
    captured_cmds = []

    def fake_plink2(cmd, **kwargs):
        captured_cmds.append(cmd)
        raw_out = cmd[cmd.index("--out") + 1]
        with open(f"{raw_out}.PHENO.glm.logistic.hybrid", "w") as fh:
            fh.write("#CHROM POS ID REF ALT A1 A1_FREQ TEST OBS_CT OR LOG(OR)_SE P\n1 10 1:10 A G G 0.5 ADD 2 1.5 0.3 1e-3\n")

        class Proc:
            returncode = 0
            stderr = ""
            stdout = ""

        return Proc()

    monkeypatch.setattr(subprocess, "run", fake_plink2)
    rc = get_engine("plink2").run_association(
        bfile_prefix=str(bfile),
        prefix2="trait1_sub",
        out_path=str(tmp_path),
        Log=dummy_log,
        pheno_label="trait1",
        pheno_col_idx=1,
        covar_file_name=None,
        pc_prefix="_p",
        dir_temp=None,
        memory=2000,
        threads=1,
        chrom=1,
        binary=True,
    )
    assert rc == "0"
    assert "--1" in captured_cmds[0] and "firth-fallback" in captured_cmds[0]

    # Also auto-enables --1 and firth-fallback for 0/1 trait even when binary=False
    rc_auto = get_engine("plink2").run_association(
        bfile_prefix=str(bfile),
        prefix2="trait1_auto",
        out_path=str(tmp_path),
        Log=dummy_log,
        pheno_label="trait1",
        pheno_col_idx=1,
        covar_file_name=None,
        pc_prefix="_p",
        dir_temp=None,
        memory=2000,
        threads=1,
        chrom=1,
        binary=False,
    )
    assert rc_auto == "0"
    assert "--1" in captured_cmds[1] and "firth-fallback" in captured_cmds[1]

    # RegenieEngine also auto-enables --bt / --firth on 0/1 traits and surfaces stdout errors
    monkeypatch.setattr("shutil.which", lambda name: "/usr/bin/regenie")
    reg_cmds = []

    def fake_regenie(cmd, **kwargs):
        reg_cmds.append(cmd)
        if "--step" in cmd and cmd[cmd.index("--step") + 1] == "2":
            out_p = cmd[cmd.index("--out") + 1]
            with open(f"{out_p}_PHENO.regenie", "w") as fh:
                fh.write("CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ N TEST BETA SE CHISQ LOG10P EXTRA\n1 10 1:10 A G 0.5 2 ADD 0.2 0.1 4.0 2.0 NA\n")

        class Proc:
            returncode = 0
            stderr = ""
            stdout = ""

        return Proc()

    monkeypatch.setattr(subprocess, "run", fake_regenie)
    rc_reg = get_engine("regenie").run_association(
        bfile_prefix=str(bfile),
        prefix2="trait1_reg",
        out_path=str(tmp_path),
        Log=dummy_log,
        pheno_label="trait1",
        pheno_col_idx=1,
        covar_file_name=None,
        pc_prefix="_p",
        dir_temp=None,
        memory=2000,
        threads=1,
        chrom=1,
        binary=False,
    )
    assert rc_reg == "0"
    assert "--bt" in reg_cmds[0] and "--bt" in reg_cmds[1] and "--firth" in reg_cmds[1]

    def fake_regenie_fail(cmd, **kwargs):
        class Proc:
            returncode = 1
            stderr = ""
            stdout = "ERROR: synthetic stdout-only failure\n"

        return Proc()

    monkeypatch.setattr(subprocess, "run", fake_regenie_fail)
    rc_fail = get_engine("regenie").run_association(
        bfile_prefix=str(bfile),
        prefix2="trait1_fail",
        out_path=str(tmp_path),
        Log=dummy_log,
        pheno_label="trait1",
        pheno_col_idx=1,
        covar_file_name=None,
        pc_prefix="_p",
        dir_temp=None,
        memory=2000,
        threads=1,
        chrom=1,
        binary=False,
    )
    assert rc_fail == "1"
    assert any("synthetic stdout-only failure" in m for m in dummy_log.errors)


def test_checkpoint_resume_combined_pca_plink2_and_html_report(monkeypatch, tmp_path):
    vcf_path = tmp_path / "toy.vcf.gz"
    vcf_path.write_text("placeholder")
    pheno_path = tmp_path / "pheno.csv"
    pheno_path.write_text(",case_ctrl\ns1,0\ns2,1\ns3,0\n")
    covar_path = tmp_path / "covar.csv"
    covar_path.write_text(",age\ns1,30\ns2,45\ns3,50\n")

    counters = {"filter": 0, "pca": 0, "bed": 0, "assoc": 0}

    monkeypatch.setattr(Converter, "index_vcf", staticmethod(lambda p: None))
    monkeypatch.setattr(Converter, "check_chrom", staticmethod(lambda p, c: (["1"], 1)))
    monkeypatch.setattr(Converter, "set_chrom", staticmethod(lambda p, switch=True: (1, {"1"})))

    def fake_filter_snps(min_af, src, dst, chr_str):
        counters["filter"] += 1
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        with open(dst, "w") as f:
            f.write("filtered")

    def fake_pca2(snp_file, n, memory, threads, chrom, list1, dir_temp):
        counters["pca"] += 1
        pd.DataFrame({"PC1": [0.1, 0.2, 0.3], "PC2": [-0.1, 0.0, 0.1]}, index=["s1", "s2", "s3"]).to_csv(
            os.path.join(dir_temp, "vcf2gwas_geno_pca.csv")
        )
        return ["PC1", "PC2"]

    def fake_make_bed(subset2, chrom, memory, threads, list1, sex_file=None, split_par=None, geno=None, mind=None, hwe=None):
        counters["bed"] += 1
        for ext in ("bed", "bim"):
            with open(f"{subset2}.{ext}", "w") as f:
                f.write("1\t1:100\t0\t100\tA\tG\n")
        with open(f"{subset2}.fam", "w") as f:
            f.write("s1 s1 0 0 0 -9\ns2 s2 0 0 0 -9\ns3 s3 0 0 0 -9\n")

    monkeypatch.setattr(Converter, "filter_snps", staticmethod(fake_filter_snps))
    monkeypatch.setattr(Converter, "make_bed", staticmethod(fake_make_bed))
    monkeypatch.setattr(Processing, "process_snp_file", staticmethod(lambda p: ["s1", "s2", "s3"]))
    monkeypatch.setattr(Processing, "pca_analysis2", staticmethod(fake_pca2))
    monkeypatch.setattr(
        Processing,
        "rm_geno",
        staticmethod(lambda diff, subset, snp_file: open(f"{subset}.vcf.gz", "w").close()),
    )

    def fake_plink2_run(self, **kwargs):
        counters["assoc"] += 1
        out_path = kwargs["out_path"]
        prefix2 = kwargs["prefix2"]
        # Verify merged covariates (age + PC1 + PC2) reached the worker
        with open(kwargs["covar_file_name"]) as fh:
            first_row = fh.readline().strip().split()
            assert len(first_row) == 4  # intercept 1 + age + PC1 + PC2
        pd.DataFrame(
            {
                "chr": [1, 1, 1],
                "rs": ["1:100", "1:200", "1:300"],
                "ps": [100, 200, 300],
                "n_miss": [0, 0, 0],
                "allele1": ["G", "T", "A"],
                "allele0": ["A", "C", "G"],
                "af": [0.2, 0.3, 0.4],
                "beta": [0.5, 0.1, 0.01],
                "se": [0.1, 0.2, 0.3],
                "p_wald": [1e-6, 0.2, 0.7],
            }
        ).to_csv(os.path.join(out_path, f"{prefix2}.assoc.txt"), sep="\t", index=False)
        Gemma.write_returncodes("0", kwargs["pc_prefix"], kwargs["dir_temp"])
        with open(os.path.join(kwargs["dir_temp"], "vcf2gwas_ind_gemma.txt"), "a") as fh:
            fh.write("3\n")
        return "0"

    monkeypatch.setattr(Plink2Engine, "run_association", fake_plink2_run)

    cfg = GwasConfig(
        vcf=str(vcf_path),
        pfile=[str(pheno_path)],
        cfile=str(covar_path),
        geno_pca=2,
        pheno=["1"],
        engine="plink2",
        binary=True,
        correction="fdr",
        suggestive=1e-4,
        noqc=True,
        html_report=True,
        resume=True,
        output=str(tmp_path),
        threads=2,
        memory=2000,
        timestamp="20261215_010000",
    )
    res1 = run_gwas(cfg)
    assert isinstance(res1, GwasResult)
    assert res1.engine == "plink2"
    assert res1.snp_sig == 1
    assert "case_ctrl" in res1.lambda_gc
    assert res1.html_report is not None and os.path.isfile(res1.html_report)
    html_text = open(res1.html_report, encoding="utf-8").read()
    assert "data:image/png;base64," in html_text
    assert "case_ctrl" in html_text and "1:100" in html_text
    assert counters == {"filter": 1, "pca": 1, "bed": 1, "assoc": 1}

    # Re-run with --resume -> cached stages are reused without re-running filter/pca/make_bed
    cfg_resume = GwasConfig(
        vcf=str(vcf_path),
        pfile=[str(pheno_path)],
        cfile=str(covar_path),
        geno_pca=2,
        pheno=["1"],
        engine="plink2",
        binary=True,
        noqc=True,
        resume=True,
        output=str(tmp_path),
        threads=2,
        memory=2000,
        timestamp="20261215_020000",
    )
    run_gwas(cfg_resume)
    assert counters == {"filter": 1, "pca": 1, "bed": 1, "assoc": 2}

    # Change minaf -> cache key changes, triggering fresh filter + pca + make_bed
    cfg_changed = GwasConfig(
        vcf=str(vcf_path),
        pfile=[str(pheno_path)],
        cfile=str(covar_path),
        geno_pca=2,
        pheno=["1"],
        minaf=0.05,
        engine="plink2",
        binary=True,
        noqc=True,
        resume=True,
        output=str(tmp_path),
        threads=2,
        memory=2000,
        timestamp="20261215_030000",
    )
    run_gwas(cfg_changed)
    assert counters == {"filter": 2, "pca": 2, "bed": 2, "assoc": 3}

    # Verify disabled CheckpointManager creates nothing
    noop = CheckpointManager(str(tmp_path / "noop"), enabled=False)
    assert noop.get_cached_file("filtered_vcf", "abc", "x") is None
    assert not (tmp_path / "noop").exists()

    # Standalone generate_html_report escaping test
    rep = generate_html_report(
        out_dir=str(tmp_path),
        version="0.11.0",
        engine="gemma",
        model="lmm",
        correction="bonferroni",
        snp_prefix="test<script>",
        timestamp="20261215",
        snp_total=10,
        snp_sig=2,
        ind_count=5,
        runtime_seconds=1.5,
        lambda_gc={"t1": 1.02},
        plot_paths=[],
        clump_files=[],
        summary_dir=None,
    )
    assert "&lt;script&gt;" in open(rep, encoding="utf-8").read()
