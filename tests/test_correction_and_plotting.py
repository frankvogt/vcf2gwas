import numpy as np
import pandas as pd

from vcf2gwas.utils import Lin_models, Post_analysis, benjamini_hochberg


def test_benjamini_hochberg_properties():
    assert benjamini_hochberg([]).size == 0
    np.testing.assert_allclose(benjamini_hochberg([0.02]), [0.02])

    pvals = np.array([0.001, 0.004, 0.03, 0.2, np.nan])
    qvals = benjamini_hochberg(pvals)
    assert np.isnan(qvals[-1])
    # Rank 1 (0.001): 0.001 * 4 / 1 = 0.004
    # Rank 2 (0.004): 0.004 * 4 / 2 = 0.008
    # Rank 3 (0.03): 0.03 * 4 / 3 = 0.04
    # Rank 4 (0.2): 0.2 * 4 / 4 = 0.2
    np.testing.assert_allclose(qvals[:4], [0.004, 0.008, 0.04, 0.2])
    assert np.all((qvals[:4] >= 0.0) & (qvals[:4] <= 1.0))


def test_format_data_keeps_ultra_low_pvalues(tmp_path):
    assoc = pd.DataFrame(
        {
            "chr": [1, 1, 2, 2],
            "rs": ["rs1", "rs2", "rs3", "rs4"],
            "ps": [100, 200, 300, 400],
            "p_wald": [1e-50, 0.05, 0.0, np.nan],
        }
    )
    assoc.to_csv(tmp_path / "test.assoc.txt", sep="\t", index=False)

    data, _grouped = Lin_models.format_data("test", "assoc", "p_wald", str(tmp_path))
    assert "rs1" in set(data["rs"])
    assert "rs2" in set(data["rs"])
    assert "rs3" not in set(data["rs"])
    assert "rs4" not in set(data["rs"])
    rs1_logp = data.loc[data["rs"] == "rs1", "-log10(p_value)"].iloc[0]
    assert np.isclose(rs1_logp, 50.0)


def _make_assoc_df(pvals):
    n = len(pvals)
    return pd.DataFrame(
        {
            "chr": [1 if i < n // 2 else 2 for i in range(n)],
            "rs": [f"rs{i + 1}" for i in range(n)],
            "ps": [(i + 1) * 1000 for i in range(n)],
            "p_wald": pvals,
        }
    )


def test_manh_plot_bonferroni_and_fdr(tmp_path, dummy_log):
    dir_temp = tmp_path / "temp"
    dir_temp.mkdir()

    # Case 1: Bonferroni (x=100 -> 0.05/100 = 5e-4): 1e-6 passes, 0.01 fails
    df_raw = _make_assoc_df([1e-6, 0.01, 0.2, 0.8])
    df_raw.to_csv(tmp_path / "bonf.assoc.txt", sep="\t", index=False)
    df_fmt = Lin_models.format_data("bonf", "assoc", "p_wald", str(tmp_path))
    n_bonf = Lin_models.manh_plot(
        df_fmt,
        str(dir_temp),
        dummy_log,
        "bonf",
        "p_wald",
        str(tmp_path),
        sigval=None,
        x=100,
        nolabel=False,
        refSNP="rs",
        correction="bonferroni",
    )
    assert n_bonf == 1
    assert (tmp_path / "manhattan" / "p_wald_manh_bonf.png").is_file()

    # Case 2: FDR with 2 significant hits (q <= 0.05)
    df_fdr = _make_assoc_df([1e-5, 2e-5, 0.5, 0.8])
    df_fdr.to_csv(tmp_path / "fdr_hit.assoc.txt", sep="\t", index=False)
    df_fdr_fmt = Lin_models.format_data("fdr_hit", "assoc", "p_wald", str(tmp_path))
    n_fdr = Lin_models.manh_plot(
        df_fdr_fmt,
        str(dir_temp),
        dummy_log,
        "fdr_hit",
        "p_wald",
        str(tmp_path),
        sigval=None,
        x=4,
        nolabel=True,
        refSNP="rs",
        correction="fdr",
    )
    assert n_fdr == 2
    assert (tmp_path / "manhattan" / "p_wald_manh_fdr_hit.png").is_file()

    # Case 3: FDR with NO hits must yield n == 0 (regression test for PR #48 bug)
    df_no_hit = _make_assoc_df([0.02, 0.5, 0.7, 0.9])
    df_no_hit.to_csv(tmp_path / "fdr_none.assoc.txt", sep="\t", index=False)
    df_no_hit_fmt = Lin_models.format_data("fdr_none", "assoc", "p_wald", str(tmp_path))
    n_none = Lin_models.manh_plot(
        df_no_hit_fmt,
        str(dir_temp),
        dummy_log,
        "fdr_none",
        "p_wald",
        str(tmp_path),
        sigval=None,
        x=4,
        nolabel=False,
        refSNP="rs",
        correction="fdr",
    )
    assert n_none == 0

    # Case 4: sigval=0 disables threshold
    n_zero = Lin_models.manh_plot(
        df_fmt,
        str(dir_temp),
        dummy_log,
        "disabled",
        "p_wald",
        str(tmp_path),
        sigval=0,
        x=4,
        nolabel=False,
        refSNP="rs",
        correction="bonferroni",
    )
    assert n_zero == 0


def test_qq_plot_creates_png(tmp_path, dummy_log):
    df = _make_assoc_df([1e-25, 1e-4, 0.05, 0.3, 0.7])
    Lin_models.qq_plot(df, "p_wald", "qqtest", str(tmp_path), dummy_log)
    assert (tmp_path / "QQ" / "p_wald_qq_qqtest.png").is_file()


def test_bslmm_uses_param_snp_count_not_hyp_rows(tmp_path, dummy_log):
    dir_temp = tmp_path / "temp"
    dir_temp.mkdir()

    # 15 MCMC rows in .hyp.txt vs 5 SNPs in .param.txt
    hyp_lines = ["h \t pve \t rho \t pge \t pi \t n_gamma"]
    for i in range(15):
        hyp_lines.append(f"0.{10 + i}\t0.5\t0.3\t0.4\t0.01\t2")
    (tmp_path / "bsl.hyp.txt").write_text("\n".join(hyp_lines) + "\n")

    param_df = pd.DataFrame(
        {
            "chr": [1, 1, 2, 2, 3],
            "rs": ["s1", "s2", "s3", "s4", "s5"],
            "ps": [10, 20, 30, 40, 50],
            "n_miss": [0, 0, 0, 0, 0],
            "alpha": [0.01] * 5,
            "beta": [0.5, 0.1, 0.0, 0.2, 0.0],
            "gamma": [0.8, 0.2, 0.0, 0.05, 0.0],
        }
    )
    param_df.to_csv(tmp_path / "bsl.param.txt", sep="\t", index=False)

    top_ten, top_sig, top_all = [], [], []
    Post_analysis.run_postprocessing(
        top_ten,
        top_sig,
        top_all,
        dummy_log,
        "-bslmm",
        "1",
        "bsl",
        str(tmp_path),
        3,
        "trait1",
        sigval=0,
        nolabel=True,
        noplot=True,
        dir_temp=str(dir_temp),
    )

    snpcount_text = (dir_temp / "vcf2gwas_snpcount_total.txt").read_text().strip()
    assert snpcount_text == "5"
    assert (tmp_path / "hyperparameters" / "bsl_hyperparameters.csv").is_file()
    assert (tmp_path / "high_PIP" / "bsl_pip1%.csv").is_file()
