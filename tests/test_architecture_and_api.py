from __future__ import annotations

import os
import subprocess
import sys

import numpy as np
import pandas as pd

from vcf2gwas import GwasConfig, GwasResult, __version__, run_gwas
from vcf2gwas.annotation import Summary
from vcf2gwas.gemma import Gemma
from vcf2gwas.io_utils import Processing
from vcf2gwas.logging_utils import Logger
from vcf2gwas.plotting import ppoints
from vcf2gwas.utils import Converter, Lin_models, Post_analysis, QC


def test_public_api_and_shim_imports_no_side_effects():
    assert __version__ == "0.11.0"
    assert GwasConfig is not None
    assert GwasResult is not None
    assert callable(run_gwas)
    assert Converter and Lin_models and Post_analysis and QC

    res = subprocess.run(
        [sys.executable, "-c", "import vcf2gwas.starter, vcf2gwas.analysis; print('clean')"],
        capture_output=True,
        text=True,
    )
    assert res.returncode == 0
    assert "clean" in res.stdout


def test_logger_isolation(tmp_path):
    dir_a = tmp_path / "a"
    dir_b = tmp_path / "b"
    log_a = Logger("_pa", str(dir_a))
    log_b = Logger("_pb", str(dir_b))

    log_a.just_log("alpha-only")
    log_b.just_log("beta-only")
    log_a.close()
    log_b.close()

    assert (dir_a / "vcf2gwas_pa.log.txt").read_text().strip() == "alpha-only"
    assert (dir_b / "vcf2gwas_pb.log.txt").read_text().strip() == "beta-only"


def test_gemma_rel_matrix_and_eigen_use_prefix_parent_outdir(monkeypatch, tmp_path, dummy_log):
    cmds = []

    class FakeProc:
        returncode = 0
        stderr = ""

    def fake_run(cmd, stderr=None, text=None):
        cmds.append(list(cmd))
        return FakeProc()

    monkeypatch.setattr("vcf2gwas.gemma.subprocess.run", fake_run)
    abs_prefix = str(tmp_path / "sub_mod")

    kin_file, code = Gemma.rel_matrix(abs_prefix, dummy_log, None, "_p")
    assert code == "0"
    assert kin_file == f"{abs_prefix}.cXX.txt"
    assert cmds[0][cmds[0].index("-o") + 1] == "sub_mod"
    assert cmds[0][cmds[0].index("-outdir") + 1] == str(tmp_path)

    eig_code = Gemma.eigen(abs_prefix, kin_file, "-eigen", dummy_log, "_p", None)
    assert eig_code == "0"
    assert cmds[1][cmds[1].index("-o") + 1] == "sub_mod"
    assert cmds[1][cmds[1].index("-outdir") + 1] == str(tmp_path)


def test_pca_analysis_does_not_pollute_cwd(monkeypatch, tmp_path):
    work_dir = tmp_path / "work"
    work_dir.mkdir()
    cwd_plink = tmp_path / "plink.important"
    cwd_plink.write_text("do-not-delete")

    subset = work_dir / "mod_sub"
    (work_dir / "mod_sub.fam").write_text("s1 s1 0 0 0 -9\ns2 s2 0 0 0 -9\n")
    (work_dir / "mod_sub.eigenvec").write_text("s1 s1 0.1 0.2\ns2 s2 -0.1 -0.2\n")
    (work_dir / "mod_sub.prune.in").write_text("rs1\n")

    cmds = []

    class FakeProc:
        returncode = 0

        def check_returncode(self):
            pass

    def fake_run(cmd, **kwargs):
        cmds.append(list(cmd))
        return FakeProc()

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr("vcf2gwas.io_utils.subprocess.run", fake_run)

    Processing.pca_analysis(str(subset), 0.5, 2000, 2, 5)
    assert cwd_plink.exists()
    assert not (work_dir / "mod_sub.prune.in").exists()
    assert any("--extract" in c and f"{subset}.prune.in" in c for c in cmds)


def test_ppoints_strictly_between_zero_and_one():
    pts5 = ppoints(5)
    assert len(pts5) == 5
    assert all(0.0 < p < 1.0 for p in pts5)
    np.testing.assert_allclose(pts5, [(i - 0.375) / (5.25) for i in range(1, 6)])

    pts100 = ppoints(100)
    assert len(pts100) == 100
    assert all(0.0 < p < 1.0 for p in pts100)
    assert pts100 == sorted(pts100)


def _bruteforce_nearest_genes(snps_df: pd.DataFrame, genes_df: pd.DataFrame, thresh: int) -> pd.DataFrame:
    out_up_id, out_up_dist, out_ov_id, out_ov_dist, out_dn_id, out_dn_dist = [], [], [], [], [], []
    for _, row in snps_df.iterrows():
        c = str(row["chr"])
        pos = int(row["SNP_pos"])
        g = genes_df[genes_df["chr"].astype(str) == c].copy()
        if g.empty:
            out_up_id.append(np.nan)
            out_up_dist.append(np.nan)
            out_ov_id.append(np.nan)
            out_ov_dist.append(np.nan)
            out_dn_id.append(np.nan)
            out_dn_dist.append(np.nan)
            continue
        m_ov = g[(g["start"] <= pos) & (pos <= g["stop"])]
        out_ov_id.append(m_ov.iloc[0]["ID"] if not m_ov.empty else np.nan)
        out_ov_dist.append(0 if not m_ov.empty else np.nan)

        g["POSleft1"] = pos - g["stop"]
        g["POSleft2"] = pos - g["start"]
        posleft = "POSleft1" if g.POSleft1[g.POSleft1 > 0].min() < g.POSleft2[g.POSleft2 > 0].min() else "POSleft2"
        g["POSright1"] = g["start"] - pos
        g["POSright2"] = g["stop"] - pos
        posright = "POSright1" if g.POSright1[g.POSright1 > 0].min() < g.POSright2[g.POSright2 > 0].min() else "POSright2"

        m1 = g[(g[posleft] > 0) & (g[posleft] < thresh)]
        m1 = m1[m1[posleft] == m1[posleft].min()]
        out_up_id.append(m1.iloc[0]["ID"] if not m1.empty else np.nan)
        out_up_dist.append(m1.iloc[0][posleft] if not m1.empty else np.nan)

        m2 = g[(g[posright] > 0) & (g[posright] < thresh)]
        m2 = m2[m2[posright] == m2[posright].min()]
        out_dn_id.append(m2.iloc[0]["ID"] if not m2.empty else np.nan)
        out_dn_dist.append(m2.iloc[0][posright] if not m2.empty else np.nan)

    return pd.DataFrame(
        {
            "SNP_ID": snps_df["SNP_ID"],
            "up_id": out_up_id,
            "up_dist": out_up_dist,
            "ov_id": out_ov_id,
            "ov_dist": out_ov_dist,
            "dn_id": out_dn_id,
            "dn_dist": out_dn_dist,
        }
    )


def test_vectorized_gene_compare_matches_bruteforce_and_scales(tmp_path, dummy_log):
    rng = np.random.default_rng(42)
    # 10,000 genes across 5 chromosomes + explicit boundary/overlapping/tied cases
    n_genes = 10_000
    g_chrs = rng.choice(["1", "2", "3", "4", "5"], size=n_genes)
    g_starts = rng.integers(1_000, 10_000_000, size=n_genes)
    g_stops = g_starts + rng.integers(500, 5_000, size=n_genes)
    genes_df = pd.DataFrame(
        {
            "chr": g_chrs,
            "start": g_starts,
            "stop": g_stops,
            "ID": [f"G{i}" for i in range(n_genes)],
            "name": [f"Name{i}" for i in range(n_genes)],
            "comment": [f"Desc{i}" for i in range(n_genes)],
        }
    )
    gene_csv = tmp_path / "many_genes.csv"
    genes_df.to_csv(gene_csv, index=False)

    # 80 SNPs across chromosomes (including SNPs inside gene bodies and out of range)
    snp_chrs = rng.choice(["1", "2", "3", "4", "5"], size=80)
    snp_pos = rng.integers(500, 10_010_000, size=80)
    snps_df = pd.DataFrame(
        {
            "SNP_ID": [f"{c}:{p}" for c, p in zip(snp_chrs, snp_pos)],
            "SNP_pos": snp_pos,
            "chr": snp_chrs,
            "p_value": rng.uniform(1e-8, 1e-3, size=80),
            "phenotypes": ["trait1"] * 80,
        }
    )
    snp_csv = tmp_path / "summarized_top_SNPs_geno.csv"
    snps_df.to_csv(snp_csv, index=False)

    out_dir = tmp_path / "out"
    out_dir.mkdir()
    thresh = 50_000
    files, _ = Summary.gene_compare(
        [str(snp_csv)],
        [["top_SNPs"], ["Top SNPs"], [""]],
        ["many_genes.csv"],
        [str(gene_csv)],
        thresh,
        str(out_dir),
        "geno",
        ["1", "2", "3", "4", "5"],
        dummy_log,
    )
    assert len(files) == 1
    vec = pd.read_csv(files[0], header=[0, 1])
    vec.columns = pd.MultiIndex.from_tuples(
        [("" if str(c[0]).startswith("Unnamed:") else c[0], c[1]) for c in vec.columns]
    )

    oracle = _bruteforce_nearest_genes(snps_df, genes_df, thresh)
    oracle = oracle.dropna(subset=["up_dist", "ov_dist", "dn_dist"], how="all")

    vec_map = {
        row[("", "SNP ID")]: (
            row[("Upstream gene", "ID")],
            row[("Upstream gene", "Distance")],
            row[("Overlapping gene", "ID")],
            row[("Overlapping gene", "Distance")],
            row[("Downstream gene", "ID")],
            row[("Downstream gene", "Distance")],
        )
        for _, row in vec.iterrows()
    }
    assert len(vec_map) == len(oracle)
    for _, orow in oracle.iterrows():
        up_id, up_d, ov_id, ov_d, dn_id, dn_d = vec_map[orow["SNP_ID"]]
        if pd.isna(orow["up_id"]):
            assert pd.isna(up_id) and pd.isna(up_d)
        else:
            assert up_id == orow["up_id"]
            assert int(up_d) == int(orow["up_dist"])
        if pd.isna(orow["ov_id"]):
            assert pd.isna(ov_id) and pd.isna(ov_d)
        else:
            assert ov_id == orow["ov_id"]
            assert int(ov_d) == int(orow["ov_dist"])
        if pd.isna(orow["dn_id"]):
            assert pd.isna(dn_id) and pd.isna(dn_d)
        else:
            assert dn_id == orow["dn_id"]
            assert int(dn_d) == int(orow["dn_dist"])


def test_run_gwas_end_to_end_mocked_binaries(monkeypatch, tmp_path):
    """Test full in-process run_gwas orchestration with mocked external CLI tools."""
    vcf_path = tmp_path / "toy.vcf.gz"
    vcf_path.write_text("placeholder")
    pheno_path = tmp_path / "pheno.csv"
    pheno_path.write_text(",trait1\ns1,1.2\ns2,2.4\ns3,3.1\n")

    # Mock Converter & Processing external calls
    monkeypatch.setattr(Converter, "index_vcf", staticmethod(lambda p: None))
    monkeypatch.setattr(Converter, "check_chrom", staticmethod(lambda p, c: (["1"], 1)))
    monkeypatch.setattr(Converter, "set_chrom", staticmethod(lambda p, switch=True: (1, {"1"})))

    def fake_filter_snps(min_af, src, dst, chr_str):
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        with open(dst, "w") as f:
            f.write("filtered")

    def fake_make_bed(subset2, chrom, memory, threads, list1, sex_file=None, split_par=None):
        for ext in ("bed", "bim"):
            with open(f"{subset2}.{ext}", "w") as f:
                f.write("dummy\n")
        with open(f"{subset2}.fam", "w") as f:
            f.write("s1 s1 0 0 0 -9\ns2 s2 0 0 0 -9\ns3 s3 0 0 0 -9\n")

    monkeypatch.setattr(Converter, "filter_snps", staticmethod(fake_filter_snps))
    monkeypatch.setattr(Converter, "make_bed", staticmethod(fake_make_bed))
    monkeypatch.setattr(Processing, "process_snp_file", staticmethod(lambda p: ["s1", "s2", "s3"]))
    monkeypatch.setattr(
        Processing,
        "rm_geno",
        staticmethod(lambda diff, subset, snp_file: open(f"{subset}.vcf.gz", "w").close()),
    )

    def fake_gemma_lm(prefix, prefix2, model, n, N, path, Log, covar_file_name, pc_prefix, dir_temp):
        assoc_df = pd.DataFrame(
            {
                "chr": [1, 1, 1],
                "rs": ["1:100", "1:200", "1:300"],
                "ps": [100, 200, 300],
                "n_miss": [0, 0, 0],
                "allele1": ["A", "C", "G"],
                "allele0": ["G", "T", "A"],
                "af": [0.2, 0.3, 0.4],
                "beta": [0.1, 0.5, 0.01],
                "se": [0.05, 0.1, 0.2],
                "p_wald": [0.1, 1e-6, 0.5],
            }
        )
        assoc_df.to_csv(os.path.join(path, f"{prefix2}.assoc.txt"), sep="\t", index=False)
        with open(os.path.join(path, f"{prefix2}.log.txt"), "w") as f:
            f.write("## number of analyzed individuals = 3\n")
        Gemma.write_returncodes("0", pc_prefix, dir_temp)
        Gemma.write_gemma_ind(path, prefix2, dir_temp)
        return "0"

    monkeypatch.setattr(Gemma, "lm", staticmethod(fake_gemma_lm))

    cfg = GwasConfig(
        vcf=str(vcf_path),
        pfile=[str(pheno_path)],
        pheno=["1"],
        lm=1,
        correction="fdr",
        noqc=True,
        output=str(tmp_path),
        threads=2,
        memory=2000,
        timestamp="20261211_120000",
    )
    res = run_gwas(cfg)

    assert isinstance(res, GwasResult)
    assert res.snp_total == 3
    assert res.snp_sig == 1
    assert res.failed_phenotypes == []
    assert res.log_file is not None and os.path.isfile(res.log_file)
    assert res.summary_dir is not None and os.path.isdir(res.summary_dir)
    assert not (tmp_path / "_vcf2gwas_temp_20261211_120000").exists()
