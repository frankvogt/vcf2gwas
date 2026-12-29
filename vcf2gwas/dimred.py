from __future__ import annotations

import os
import random
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from sklearn.decomposition import PCA

from vcf2gwas.logging_utils import raise_error
from vcf2gwas.plotting import _adjust_plot_texts, get_font_sizes


def label_point(x: pd.Series, y: pd.Series, val: pd.Series, texts: list[Any]) -> None:
    """Append matplotlib text labels for scatter plot points."""
    a = pd.concat({"x": x, "y": y, "val": val}, axis=1)
    for _idx, point in a.iterrows():
        texts.append(
            plt.text(
                point["x"],
                point["y"] + np.random.random() / 100,
                str(point["val"]),
                fontsize="medium",
                fontweight="bold",
            )
        )


def umap_calc(
    df: pd.DataFrame,
    pheno_file: str,
    n: int,
    seed: bool,
    pheno_path: str,
    metric: str,
    Log: Any,
) -> None:
    """Perform dimensionality reduction via UMAP."""
    fs = get_font_sizes()
    df = df.replace("NA", np.nan).dropna(how="any")
    if df.empty:
        raise_error(ValueError, "Too many missing values to perform UMAP!", Log)
    x = df.values
    y = df.index.tolist()
    rand = random.randint(1, 1000) if seed else 322
    emb_list = [f"Emb{i + 1}" for i in range(n)]

    try:
        import umap
    except ModuleNotFoundError as exc:
        raise ImportError(
            "umap-learn is required for -U/--UMAP. Install it with 'pip install umap-learn' or via conda."
        ) from exc
    reducer = umap.UMAP(random_state=rand, min_dist=0.1, n_components=n, n_neighbors=5, metric=metric)
    embedding = reducer.fit_transform(x)
    embeddingDf = pd.DataFrame(data=embedding, columns=emb_list)
    embeddingDf["host"] = y

    if n == 2:
        texts: list[Any] = []
        plt.subplots(figsize=(12, 12))
        sns.scatterplot(x="Emb1", y="Emb2", data=embeddingDf)
        sns.despine(offset=10)
        label_point(embeddingDf.Emb1, embeddingDf.Emb2, embeddingDf.host, texts)
        plt.title("UMAP embeddings", fontsize=fs["fontsize"])
        plt.xticks(fontsize=fs["fontsize2"], fontweight="bold")
        plt.yticks(fontsize=fs["fontsize2"], fontweight="bold")
        plt.xlabel("Embedding 1", fontsize=fs["fontsize"], fontweight="bold")
        plt.ylabel("Embedding 2", fontsize=fs["fontsize"], fontweight="bold")
        _adjust_plot_texts(
            texts,
            embeddingDf["Emb1"].values,
            embeddingDf["Emb2"].values,
            expand_text=(1.02, 1.02),
            expand_align=(1.02, 1.02),
            force_text=(0, 0.7),
            lim=250,
            arrowprops=dict(arrowstyle="-", color="k", lw=0.5, alpha=0.6),
        )
        plt.savefig(os.path.join(pheno_path, f'{pheno_file.removesuffix(".csv")}.png'))
        plt.close()

    embeddingDf = embeddingDf.set_index("host", drop=True)
    embeddingDf.index.name = None
    embeddingDf.to_csv(os.path.join(pheno_path, pheno_file))


def pca_calc(
    df: pd.DataFrame,
    pheno_file: str,
    n: int,
    pheno_path: str,
    Log: Any,
) -> None:
    """Perform Principal Component Analysis on phenotypes."""
    fs = get_font_sizes()
    df = df.replace("NA", np.nan).dropna(how="any")
    if df.empty:
        raise_error(ValueError, "Too many missing values to perform PCA!", Log)
    x = df.values
    y = df.index.tolist()

    pc_list = [f"PC{i + 1}" for i in range(n)]
    pca = PCA(n_components=n)
    embedding = pca.fit_transform(x)
    embeddingDf = pd.DataFrame(data=embedding, columns=pc_list)
    embeddingDf["host"] = y

    df_scree = pd.DataFrame({"var": pca.explained_variance_ratio_, "PC": pc_list})
    plt.subplots(figsize=(16, 12))
    sns.barplot(x="PC", y="var", data=df_scree, color="b")
    plt.title("Scree plot", fontsize=fs["fontsize"])
    plt.xticks(fontsize=fs["fontsize2"], fontweight="bold")
    plt.yticks(fontsize=fs["fontsize2"], fontweight="bold")
    plt.xlabel("Principal Components", fontsize=fs["fontsize"], fontweight="bold")
    plt.ylabel("Variance Explained", fontsize=fs["fontsize"], fontweight="bold")
    plt.savefig(os.path.join(pheno_path, f'{pheno_file.removesuffix(".csv")}_scree.png'))
    plt.close()

    if n == 2:
        texts: list[Any] = []
        plt.subplots(figsize=(12, 12))
        sns.scatterplot(x="PC1", y="PC2", data=embeddingDf)
        sns.despine(offset=10)
        label_point(embeddingDf.PC1, embeddingDf.PC2, embeddingDf.host, texts)
        plt.title("Principal components", fontsize=fs["fontsize"])
        plt.xticks(fontsize=fs["fontsize2"], fontweight="bold")
        plt.yticks(fontsize=fs["fontsize2"], fontweight="bold")
        plt.xlabel("Principal Component 1", fontsize=fs["fontsize"], fontweight="bold")
        plt.ylabel("Principal Component 2", fontsize=fs["fontsize"], fontweight="bold")
        _adjust_plot_texts(
            texts,
            embeddingDf["PC1"].values,
            embeddingDf["PC2"].values,
            expand_text=(1.02, 1.02),
            expand_align=(1.02, 1.02),
            force_text=(0, 0.7),
            lim=250,
            arrowprops=dict(arrowstyle="-", color="k", lw=0.5, alpha=0.6),
        )
        plt.savefig(os.path.join(pheno_path, f'{pheno_file.removesuffix(".csv")}.png'))
        plt.close()

    embeddingDf = embeddingDf.set_index("host", drop=True)
    embeddingDf.index.name = None
    embeddingDf.to_csv(os.path.join(pheno_path, pheno_file))


class pheno_transformation:
    """Phenotype matrix transformations adapted from ecopy."""

    @staticmethod
    def transform(
        x: pd.DataFrame,
        pheno_file: str,
        pheno_path: str,
        method: str = "wisconsin",
        axis: int = 1,
        breakNA: bool = True,
    ) -> pd.DataFrame:
        if not isinstance(breakNA, bool):
            raise ValueError("breakNA must be boolean")
        if not isinstance(x, pd.DataFrame):
            raise ValueError("x must be a pandas dataframe")
        if axis not in [0, 1]:
            raise ValueError("Axis argument must be either 0 or 1")
        accepted = [
            "total",
            "max",
            "normalize",
            "range",
            "standardize",
            "hellinger",
            "log",
            "logp1",
            "pa",
            "wisconsin",
            "int",
        ]
        if method not in accepted:
            raise ValueError(f"{method} not an accepted method")

        if method != "int":
            if breakNA and x.isnull().any().any():
                raise ValueError("DataFrame contains null values")
            if (x < 0).any().any():
                raise ValueError("DataFrame contains negative values")

        z = x.copy()
        if method == "int":
            data = z.apply(pheno_transformation.intTrans, axis=0)
        elif method == "total":
            data = z.apply(pheno_transformation.totalTrans, axis=axis)
        elif method == "max":
            data = z.apply(pheno_transformation.maxTrans, axis=axis)
        elif method == "normalize":
            data = z.apply(pheno_transformation.normTrans, axis=axis)
        elif method == "range":
            data = z.apply(pheno_transformation.rangeTrans, axis=axis)
        elif method == "standardize":
            data = z.apply(pheno_transformation.standTrans, axis=axis)
        elif method == "pa":
            z[z > 0] = 1
            data = z
        elif method == "hellinger":
            data = np.sqrt(z.apply(pheno_transformation.totalTrans, axis=axis))
        elif method == "log":
            if ((z > 0) & (z < 1)).any().any():
                raise ValueError(
                    "Log of values between 0 and 1 will return negative numbers\n"
                    "which cannot be used in subsequent distance calculations"
                )
            data = np.log1p(z)
        elif method == "logp1":
            if ((z > 0) & (z < 1)).any().any():
                raise ValueError(
                    "Log of values between 0 and 1 will return negative numbers\n"
                    "which cannot be used in subsequent distance calculations"
                )
            data = pd.DataFrame(
                np.where(z > 0, np.log(np.where(z > 0, z, 1.0)) + 1.0, 0.0),
                index=z.index,
                columns=z.columns,
            )
        else:  # wisconsin
            data = z.apply(pheno_transformation.maxTrans, axis=0)
            data = data.apply(pheno_transformation.totalTrans, axis=1)

        data.to_csv(os.path.join(pheno_path, pheno_file))
        return data

    @staticmethod
    def totalTrans(y: Any) -> Any:
        return y / np.nansum(y)

    @staticmethod
    def maxTrans(y: Any) -> Any:
        return y / np.nanmax(y)

    @staticmethod
    def normTrans(y: Any) -> Any:
        denom = np.sqrt(np.nansum(y**2))
        return y / denom

    @staticmethod
    def rangeTrans(y: Any) -> Any:
        return (y - np.nanmin(y)) / (np.nanmax(y) - np.nanmin(y))

    @staticmethod
    def standTrans(y: Any) -> Any:
        return (y - np.nanmean(y)) / np.nanstd(y, ddof=1)

    @staticmethod
    def intTrans(y: Any) -> Any:
        """Apply Blom's rank-based inverse normal transformation preserving NaNs."""
        from scipy.stats import norm, rankdata

        arr = pd.to_numeric(pd.Series(y), errors="coerce").to_numpy(dtype=float)
        out = np.full(arr.shape, np.nan, dtype=float)
        valid = np.isfinite(arr)
        n = int(np.sum(valid))
        if n == 0:
            return pd.Series(out, index=getattr(y, "index", None))
        if n == 1 or np.nanstd(arr[valid]) == 0.0:
            out[valid] = 0.0
            return pd.Series(out, index=getattr(y, "index", None))
        ranks = rankdata(arr[valid], method="average")
        out[valid] = norm.ppf((ranks - 0.375) / (n + 0.25))
        return pd.Series(out, index=getattr(y, "index", None))
