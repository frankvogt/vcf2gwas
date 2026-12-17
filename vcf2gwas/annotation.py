from __future__ import annotations

import os
import re
from collections import Counter
from collections.abc import Sequence
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from vcf2gwas.io_utils import listtostring, make_dir
from vcf2gwas.logging_utils import raise_error
from vcf2gwas.plotting import get_font_sizes


def _prepare_gene_index(gene_df: pd.DataFrame) -> dict[str, dict[str, Any]]:
    """Pre-index gene coordinates and metadata per chromosome for vectorized binary search."""
    indexed: dict[str, dict[str, Any]] = {}
    has_id = "ID" in gene_df.columns
    has_name = "name" in gene_df.columns
    has_comment = "comment" in gene_df.columns

    for chrom_key, grp in gene_df.groupby("chr", sort=False):
        starts = grp["start"].to_numpy(dtype=np.int64)
        stops = grp["stop"].to_numpy(dtype=np.int64)
        stops_order = np.argsort(stops, kind="mergesort")
        starts_order = np.argsort(starts, kind="mergesort")
        stops_by_start = stops[starts_order]
        prefix_max_stop = np.maximum.accumulate(stops_by_start) if len(stops_by_start) > 0 else stops_by_start
        indexed[str(chrom_key)] = {
            "starts_sorted": starts[starts_order],
            "starts_order": starts_order,
            "stops_sorted": stops[stops_order],
            "stops_order": stops_order,
            "stops_by_start": stops_by_start,
            "prefix_max_stop": prefix_max_stop,
            "ids": grp["ID"].to_numpy(dtype=object) if has_id else None,
            "names": grp["name"].to_numpy(dtype=object) if has_name else None,
            "comments": grp["comment"].to_numpy(dtype=object) if has_comment else None,
        }
    return indexed


def _overlapping_genes_for_chrom(
    pos_arr: np.ndarray,
    chrom_idx: dict[str, Any],
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Find genes containing each SNP position (start <= pos <= stop, distance == 0)."""
    m = len(pos_arr)
    nan_obj = np.full(m, np.nan, dtype=object)
    starts_sorted: np.ndarray = chrom_idx["starts_sorted"]
    starts_order: np.ndarray = chrom_idx["starts_order"]
    stops_by_start: np.ndarray = chrom_idx["stops_by_start"]
    prefix_max_stop: np.ndarray = chrom_idx["prefix_max_stop"]

    if len(starts_sorted) == 0 or m == 0:
        return nan_obj.copy(), nan_obj.copy(), nan_obj.copy(), nan_obj.copy()

    idx_right = np.searchsorted(starts_sorted, pos_arr, side="right") - 1
    out_dist = nan_obj.copy()
    best_rows = np.full(m, -1, dtype=np.int64)

    for k in range(m):
        i_r = int(idx_right[k])
        pos = int(pos_arr[k])
        if i_r < 0 or int(prefix_max_stop[i_r]) < pos:
            continue
        chosen = -1
        j = i_r
        while j >= 0 and int(prefix_max_stop[j]) >= pos:
            if int(stops_by_start[j]) >= pos:
                orig_idx = int(starts_order[j])
                if chosen < 0 or orig_idx < chosen:
                    chosen = orig_idx
            j -= 1
        if chosen >= 0:
            out_dist[k] = 0
            best_rows[k] = chosen

    ok_mask = best_rows >= 0

    def _gather(col_arr: np.ndarray | None) -> np.ndarray:
        out = nan_obj.copy()
        if col_arr is not None and np.any(ok_mask):
            out[ok_mask] = col_arr[best_rows[ok_mask]]
        return out

    return (
        out_dist,
        _gather(chrom_idx["ids"]),
        _gather(chrom_idx["names"]),
        _gather(chrom_idx["comments"]),
    )


def _nearest_genes_for_chrom(
    pos_arr: np.ndarray,
    chrom_idx: dict[str, Any],
    gene_thresh: int,
) -> tuple[
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
]:
    """Compute nearest upstream and downstream genes for all SNPs on one chromosome."""
    m = len(pos_arr)
    nan_obj = np.full(m, np.nan, dtype=object)

    starts_sorted: np.ndarray = chrom_idx["starts_sorted"]
    starts_order: np.ndarray = chrom_idx["starts_order"]
    stops_sorted: np.ndarray = chrom_idx["stops_sorted"]
    stops_order: np.ndarray = chrom_idx["stops_order"]
    g_count = len(starts_sorted)
    if g_count == 0 or m == 0:
        return (
            nan_obj.copy(),
            nan_obj.copy(),
            nan_obj.copy(),
            nan_obj.copy(),
            nan_obj.copy(),
            nan_obj.copy(),
            nan_obj.copy(),
            nan_obj.copy(),
        )

    big_sentinel = np.iinfo(np.int64).max

    # Upstream: largest stop < pos (POSleft1 = pos - stop) vs largest start < pos (POSleft2 = pos - start)
    idx_s1 = np.searchsorted(stops_sorted, pos_arr, side="left") - 1
    valid_s1 = idx_s1 >= 0
    safe_s1 = np.where(valid_s1, idx_s1, 0)
    first_s1 = np.searchsorted(stops_sorted, stops_sorted[safe_s1], side="left")
    d_s1 = np.where(valid_s1, pos_arr - stops_sorted[safe_s1], big_sentinel)

    idx_s2 = np.searchsorted(starts_sorted, pos_arr, side="left") - 1
    valid_s2 = idx_s2 >= 0
    safe_s2 = np.where(valid_s2, idx_s2, 0)
    first_s2 = np.searchsorted(starts_sorted, starts_sorted[safe_s2], side="left")
    d_s2 = np.where(valid_s2, pos_arr - starts_sorted[safe_s2], big_sentinel)

    use_stop_left = valid_s1 & ((~valid_s2) | (d_s1 < d_s2))
    dist_left = np.where(use_stop_left, d_s1, d_s2)
    ok_left = ((use_stop_left & valid_s1) | ((~use_stop_left) & valid_s2)) & (dist_left > 0) & (dist_left < gene_thresh)
    row_left = np.where(use_stop_left, stops_order[first_s1], starts_order[first_s2])

    # Downstream: smallest start > pos (POSright1 = start - pos) vs smallest stop > pos (POSright2 = stop - pos)
    idx_r1 = np.searchsorted(starts_sorted, pos_arr, side="right")
    valid_r1 = idx_r1 < g_count
    safe_r1 = np.where(valid_r1, idx_r1, 0)
    d_r1 = np.where(valid_r1, starts_sorted[safe_r1] - pos_arr, big_sentinel)

    idx_r2 = np.searchsorted(stops_sorted, pos_arr, side="right")
    valid_r2 = idx_r2 < g_count
    safe_r2 = np.where(valid_r2, idx_r2, 0)
    d_r2 = np.where(valid_r2, stops_sorted[safe_r2] - pos_arr, big_sentinel)

    use_start_right = valid_r1 & ((~valid_r2) | (d_r1 < d_r2))
    dist_right = np.where(use_start_right, d_r1, d_r2)
    ok_right = (
        ((use_start_right & valid_r1) | ((~use_start_right) & valid_r2))
        & (dist_right > 0)
        & (dist_right < gene_thresh)
    )
    row_right = np.where(use_start_right, starts_order[safe_r1], stops_order[safe_r2])

    def _gather(col_arr: np.ndarray | None, row_idx: np.ndarray, mask: np.ndarray) -> np.ndarray:
        out = nan_obj.copy()
        if col_arr is not None and np.any(mask):
            out[mask] = col_arr[row_idx[mask]]
        return out

    out_dist_left = nan_obj.copy()
    if np.any(ok_left):
        out_dist_left[ok_left] = dist_left[ok_left]

    out_dist_right = nan_obj.copy()
    if np.any(ok_right):
        out_dist_right[ok_right] = dist_right[ok_right]

    return (
        out_dist_left,
        _gather(chrom_idx["ids"], row_left, ok_left),
        _gather(chrom_idx["names"], row_left, ok_left),
        _gather(chrom_idx["comments"], row_left, ok_left),
        out_dist_right,
        _gather(chrom_idx["ids"], row_right, ok_right),
        _gather(chrom_idx["names"], row_right, ok_right),
        _gather(chrom_idx["comments"], row_right, ok_right),
    )


class Summary:
    """Functions for summarizing top SNPs and comparing them to gene annotations."""

    @staticmethod
    def summarizer(
        path: str,
        path2: str,
        pc_prefix: str,
        snp_prefix: str,
        n: int,
        Log: Any,
        prefix_list: Sequence[str],
        plot_format: str = "png",
    ) -> tuple[list[str], list[list[str]]]:
        """Read per-phenotype top_SNPs CSVs and produce cross-phenotype summaries."""
        Log.print_log("Summarizing SNPs..")
        fs = get_font_sizes()
        str_list: list[list[str]] = [[], [], []]
        filenames: list[str] = []

        for s, t in zip(
            ["top_SNPs", "sig_SNPs", "merge_SNPs"],
            ["Top SNPs", "Significant SNPs", "Merged (top + significant) SNPs"],
        ):
            dfs: list[pd.DataFrame] = []
            file_count = 0
            for prefix in prefix_list:
                for file in os.listdir(path):
                    if file == f"{s}{prefix}_{snp_prefix}.csv":
                        file_count += 1
                        filename = os.path.join(path, file)
                        try:
                            df_item = pd.read_csv(filename, header=[0, 1], index_col=0, sep=",").astype(object)
                            temp = list(df_item.columns.get_level_values(1))
                            df_item.loc[len(df_item)] = temp
                            dfs.append(df_item)
                        except Exception:
                            Log.print_log(f"No SNPs in {file}")
            if not dfs:
                Log.print_log("No files to summarize!")
            else:
                dfx = dfs[0] if len(dfs) == 1 else pd.concat(dfs)
                cols = dfx.columns
                num = len(cols)
                x1 = np.arange(0, num, 4)
                x2 = np.arange(1, num + 1, 4)
                x3 = np.arange(2, num + 2, 4)
                x4 = np.arange(3, num + 3, 4)
                l2: list[str] = []
                l3: list[str] = []
                l4: list[str] = []
                l5: list[str] = []
                for idx_col in x1:
                    l2.extend(dfx.iloc[:, idx_col].dropna().astype(str).tolist())
                for idx_col in x2:
                    l3.extend(dfx.iloc[:, idx_col].dropna().astype(str).tolist())
                for idx_col in x3:
                    l4.extend(dfx.iloc[:, idx_col].dropna().astype(str).tolist())
                for idx_col in x4:
                    l5.extend(dfx.iloc[:, idx_col].dropna().astype(str).tolist())

                na_tokens = {"nan", "NaN", "None", "<NA>"}
                l2 = [item for item in l2 if item not in na_tokens]
                l3 = [item for item in l3 if item not in na_tokens]
                l4 = [item for item in l4 if item not in na_tokens]
                l5 = [item for item in l5 if item not in na_tokens]

                l2_corr: list[str] = []
                l3_corr: list[str] = []
                l4_corr: list[str] = []
                l5_corr: list[str] = []
                for bucket in (l2, l3, l4, l5):
                    if "chr" in bucket:
                        l2_corr = [x for x in bucket if x != "chr"]
                    if "SNP_ID" in bucket:
                        l3_corr = [x for x in bucket if x != "SNP_ID"]
                    if "SNP_pos" in bucket:
                        l4_corr = [x for x in bucket if x != "SNP_pos"]
                    if "p_value" in bucket:
                        l5_corr = [x for x in bucket if x != "p_value"]

                l = np.array([l3_corr, l4_corr, l2_corr, l5_corr], dtype=object)
                values = pd.DataFrame(l.T)
                try:
                    values[1] = pd.to_numeric(values[1]).astype(int)
                except Exception:
                    raise_error(ValueError, "Non-numerical values of SNP positions", Log)
                try:
                    values[2] = pd.to_numeric(values[2]).astype(int)
                except Exception:
                    pass
                try:
                    values[3] = pd.to_numeric(values[3])
                except Exception:
                    raise_error(ValueError, "Non-numerical values of p-values", Log)
                values.columns = pd.Index(["SNP_ID", "SNP_pos", "chr", "p_value"])
                values = values.dropna()
                if values.empty:
                    Log.print_log("No SNPs in the summarized files!")
                values_list: list[pd.DataFrame] = []
                if len(x1) == 1 and len(dfs) == 1:
                    values_list.append(values)
                else:
                    values["count"] = values["SNP_ID"].map(values["SNP_ID"].value_counts())
                    values = values.drop_duplicates(subset="SNP_ID")
                    values.loc[values["count"] > 1, "p_value"] = np.nan
                    values2 = values.dropna(how="all").reset_index(drop=True)
                    values_list.append(values2)

                    values = values.where(values["count"] > 1).dropna(how="all").reset_index(drop=True)
                    try:
                        values[["SNP_pos", "count"]] = values[["SNP_pos", "count"]].astype(int)
                    except Exception:
                        raise_error(ValueError, "Couldn't format values as integer", Log)
                    try:
                        values["chr"] = values["chr"].astype(int)
                    except Exception:
                        pass
                    try:
                        y = values["count"]
                        plt.figure(figsize=(16, 12))
                        sns.scatterplot(data=values, x="SNP_ID", y="count", s=(fs["fontsize"] * 2))
                        sns.despine(offset=10)
                        plt.xticks(rotation=45, fontsize=fs["fontsize4"], fontweight="bold")
                        plt.xlabel("SNP ID", fontsize=fs["fontsize"], fontweight="bold")
                        plt.yticks(np.arange(0, max(y) + 2, 1), fontsize=fs["fontsize2"], fontweight="bold")
                        plt.ylabel("Occurrence of SNP", fontsize=fs["fontsize"], fontweight="bold")
                        plt.savefig(os.path.join(path2, f"summarized_{s}{pc_prefix}_{snp_prefix}.{plot_format}"))
                        plt.close()
                        values_list.append(values)
                    except Exception:
                        Log.print_log("No SNP occurred more than once")

                addstring = ["_complete", ""]
                for c, value in enumerate(values_list):
                    names = []
                    for row_idx in range(len(value)):
                        xy = value.iloc[row_idx, 0]
                        dfx2 = dfx.where(dfx.isin([xy]))
                        name_cols = dfx2.dropna(axis=1, how="all").columns.get_level_values(0).astype(str).to_list()
                        names.append(listtostring(name_cols, ", ") or "")
                    value["phenotypes"] = names
                    if file_count == 1:
                        out_name = f"summarized_{s}{addstring[c]}{pc_prefix}_{snp_prefix}.csv"
                    else:
                        out_name = f"summarized_{s}{addstring[c]}_{snp_prefix}.csv"
                    value.to_csv(os.path.join(path2, out_name), index=False, sep=",")
                    Log.print_log(f'{t} summarized and saved as "{out_name}" in {path2}')
                    filenames.append(os.path.join(path2, out_name))
                    str_list[0].append(s)
                    str_list[1].append(t)
                    str_list[2].append(addstring[c])
        return filenames, str_list

    @staticmethod
    def gff_converter(f: str) -> pd.DataFrame:
        """Parse GFF3/GTF (optionally .gz) file and extract gene intervals plus ID, Name, and Note/Description."""
        df = pd.read_csv(
            f,
            sep="\t",
            header=None,
            names=["chr", "source", "type", "start", "stop", "score", "strand", "phase", "attributes"],
            comment="#",
            compression="infer",
        )
        df = df[df["type"] == "gene"].dropna(how="any").copy()
        l_id: list[Any] = []
        l_note: list[Any] = []
        l_name: list[Any] = []
        l_descr: list[Any] = []
        gtf_kv_re = re.compile(r'([A-Za-z0-9_]+)\s+"([^"]*)"')

        for attr_str in df["attributes"].astype(str):
            gid: Any = np.nan
            note: Any = np.nan
            gname: Any = np.nan
            descr: Any = np.nan
            if "=" in attr_str and 'gene_id "' not in attr_str:
                for part in attr_str.split(";"):
                    part = part.strip()
                    if part.startswith("ID="):
                        gid = part[3:]
                    elif part.startswith("Note="):
                        note = part[5:]
                    elif part.startswith("Name="):
                        gname = part[5:]
                    elif part.lower().startswith("description="):
                        descr = part.split("=", 1)[1]
            else:
                gtf_map = {k.lower(): v for k, v in gtf_kv_re.findall(attr_str)}
                gid = gtf_map.get("gene_id", gtf_map.get("id", np.nan))
                gname = gtf_map.get("gene_name", gtf_map.get("name", gid))
                note = gtf_map.get("note", gtf_map.get("gene_biotype", gtf_map.get("gene_type", np.nan)))
                descr = gtf_map.get("description", np.nan)
            l_id.append(gid)
            l_note.append(note)
            l_name.append(gname)
            l_descr.append(descr)

        has_notes = any(not (isinstance(v, float) and np.isnan(v)) for v in l_note)
        df["ID"] = l_id
        df["comment"] = l_note if has_notes else l_descr
        df["name"] = l_name
        df = df.drop("attributes", axis=1)
        df[["start", "stop"]] = df[["start", "stop"]].round().astype("int")
        return df.reset_index(drop=True)

    @staticmethod
    def chr_converter(df: pd.DataFrame, chr: Sequence[str]) -> pd.DataFrame:
        """Align gene chromosome names to the VCF chromosome naming convention."""
        df = df.copy()
        df["chr"] = df["chr"].astype("str")
        chr_dict: dict[str, str] = {}
        chr_set = set(chr)
        chr2_set = set(df["chr"].tolist())

        if not chr_set.intersection(chr2_set):
            for elem in chr_set:
                for c in chr2_set:
                    if elem.lower() in c.lower() or c.lower() in elem.lower():
                        chr_dict[c] = elem
            if not chr_dict:
                raise ValueError("Please make sure that the chromosomes in the VCF and gene file have the same format")

        df["chr"] = df["chr"].replace(chr_dict)
        return df[df["chr"].isin(chr_set)]

    @staticmethod
    def gene_compare(
        filenames: Sequence[str],
        str_list: Sequence[Sequence[str]],
        gene_files: Sequence[str],
        gene_file_paths: Sequence[str],
        gene_thresh: int,
        path: str,
        snp_prefix: str,
        chr_list: Sequence[str],
        Log: Any,
    ) -> tuple[list[str], tuple[list[str], list[str]]]:
        """Compare summarized SNPs against genes using vectorized binary search per chromosome."""
        Log.print_log("\nComparing SNPs to genes..")
        name_list: list[str] = []
        name_list2: list[str] = []
        files: list[str] = []
        T, S, C = str_list[0], str_list[1], str_list[2]

        for gene_file, gene_file_path in zip(gene_files, gene_file_paths):
            Log.print_log(f"Checking {gene_file}..")
            lower_path = gene_file_path.lower()
            gff_exts = (".gff", ".gff3", ".gtf", ".gff.gz", ".gff3.gz", ".gtf.gz")
            if lower_path.endswith(gff_exts):
                df_raw = Summary.gff_converter(gene_file_path)
                gene_file_name = gene_file
                for ext in (".gff3.gz", ".gff.gz", ".gtf.gz", ".gff3", ".gff", ".gtf"):
                    if gene_file_name.lower().endswith(ext):
                        gene_file_name = gene_file_name[: -len(ext)]
                        break
            else:
                df_raw = pd.read_csv(gene_file_path, sep=",", compression="infer")
                gene_file_name = gene_file
                for ext in (".csv.gz", ".csv"):
                    if gene_file_name.lower().endswith(ext):
                        gene_file_name = gene_file_name[: -len(ext)]
                        break

            path2 = os.path.join(path, gene_file_name)
            make_dir(path2)
            try:
                df_conv = Summary.chr_converter(df_raw, chr_list)
                df_conv = df_conv.dropna(subset=["start", "stop"]).copy()
                df_conv[["start", "stop"]] = df_conv[["start", "stop"]].astype("int64")
                df_conv["chr"] = df_conv["chr"].astype("str")
            except ValueError as err:
                if "chromosomes in the VCF" in str(err):
                    Log.print_log(f'Error: Please make sure that "{gene_file}" is formatted correctly')
                else:
                    Log.print_log(
                        f'Could not parse contents of "{gene_file}".\nPlease provide the file in the right format.'
                    )
                continue
            except Exception:
                Log.print_log(
                    f'Could not parse contents of "{gene_file}".\nPlease provide the file in the right format.'
                )
                continue

            gene_index = _prepare_gene_index(df_conv)

            for filename, t, s, c in zip(filenames, T, S, C):
                values = pd.read_csv(filename)
                if os.path.split(filename)[1] == "temp_summary.csv" and gene_file == gene_files[-1]:
                    os.remove(filename)
                if values.empty:
                    Log.print_log("No SNPs present to compare to genes")
                    continue

                n_snps = len(values)
                gene_dist_left = np.full(n_snps, np.nan, dtype=object)
                gene_id_left = np.full(n_snps, np.nan, dtype=object)
                gene_annot_left = np.full(n_snps, np.nan, dtype=object)
                gene_comment_left = np.full(n_snps, np.nan, dtype=object)
                gene_dist_ov = np.full(n_snps, np.nan, dtype=object)
                gene_id_ov = np.full(n_snps, np.nan, dtype=object)
                gene_annot_ov = np.full(n_snps, np.nan, dtype=object)
                gene_comment_ov = np.full(n_snps, np.nan, dtype=object)
                gene_dist_right = np.full(n_snps, np.nan, dtype=object)
                gene_id_right = np.full(n_snps, np.nan, dtype=object)
                gene_annot_right = np.full(n_snps, np.nan, dtype=object)
                gene_comment_right = np.full(n_snps, np.nan, dtype=object)

                snp_chrs = values["chr"].astype("str").to_numpy()
                snp_pos = values["SNP_pos"].to_numpy(dtype=np.int64)

                for chrom_val in np.unique(snp_chrs):
                    chrom_idx = gene_index.get(str(chrom_val))
                    if chrom_idx is None:
                        continue
                    mask = snp_chrs == chrom_val
                    pos_slice = snp_pos[mask]
                    (
                        dl,
                        idl,
                        nl,
                        cl,
                        dr,
                        idr,
                        nr,
                        cr,
                    ) = _nearest_genes_for_chrom(pos_slice, chrom_idx, gene_thresh)
                    ov_d, ov_id, ov_n, ov_c = _overlapping_genes_for_chrom(pos_slice, chrom_idx)
                    gene_dist_left[mask] = dl
                    gene_id_left[mask] = idl
                    gene_annot_left[mask] = nl
                    gene_comment_left[mask] = cl
                    gene_dist_ov[mask] = ov_d
                    gene_id_ov[mask] = ov_id
                    gene_annot_ov[mask] = ov_n
                    gene_comment_ov[mask] = ov_c
                    gene_dist_right[mask] = dr
                    gene_id_right[mask] = idr
                    gene_annot_right[mask] = nr
                    gene_comment_right[mask] = cr

                pos_col = values["SNP_pos"].to_list()
                values = values.drop("SNP_pos", axis=1)
                pval_col = values["p_value"].to_list()
                values = values.drop("p_value", axis=1)
                values["p-value"] = pval_col
                values["gene_ID(up)"] = gene_id_left.tolist()
                values["gene_comment(up)"] = gene_comment_left.tolist()
                values["gene_name(up)"] = gene_annot_left.tolist()
                values["gene_distance(up)"] = gene_dist_left.tolist()
                values["SNP_pos"] = pos_col
                values["gene_ID(overlap)"] = gene_id_ov.tolist()
                values["gene_comment(overlap)"] = gene_comment_ov.tolist()
                values["gene_name(overlap)"] = gene_annot_ov.tolist()
                values["gene_distance(overlap)"] = gene_dist_ov.tolist()
                values["gene_distance(down)"] = gene_dist_right.tolist()
                values["gene_name(down)"] = gene_annot_right.tolist()
                values["gene_comment(down)"] = gene_comment_right.tolist()
                values["gene_ID(down)"] = gene_id_right.tolist()

                values = values.sort_values(
                    by=["gene_distance(overlap)", "gene_distance(up)", "gene_distance(down)"],
                    na_position="last",
                )
                values = values.dropna(
                    subset=["gene_distance(overlap)", "gene_distance(up)", "gene_distance(down)"],
                    how="all",
                )
                for col_name in ("gene_distance(up)", "gene_distance(overlap)", "gene_distance(down)"):
                    try:
                        values[col_name] = values[col_name].astype("Int32")
                    except Exception:
                        pass
                try:
                    values["count"] = values["count"].astype("int32")
                    has_count = True
                except Exception:
                    has_count = False

                if len(values.columns) == 17:
                    if not has_count:
                        subcols = [
                            "SNP ID", "Chr", "Phenotype", "p-value",
                            "ID", "Comment", "Name", "Distance", "SNP position",
                            "ID", "Comment", "Name", "Distance",
                            "Distance", "Name", "Comment", "ID",
                        ]
                    else:
                        subcols = [
                            "SNP ID", "Chr", "Count", "Phenotype",
                            "ID", "Comment", "Name", "Distance", "SNP position",
                            "ID", "Comment", "Name", "Distance",
                            "Distance", "Name", "Comment", "ID",
                        ]
                    top_cols = (
                        ["", "", "", ""]
                        + ["Upstream gene"] * 4
                        + [""]
                        + ["Overlapping gene"] * 4
                        + ["Downstream gene"] * 4
                    )
                    values.columns = pd.MultiIndex.from_arrays([top_cols, subcols])
                elif len(values.columns) == 18:
                    top_cols = (
                        ["", "", "", "", ""]
                        + ["Upstream gene"] * 4
                        + [""]
                        + ["Overlapping gene"] * 4
                        + ["Downstream gene"] * 4
                    )
                    subcols = [
                        "SNP ID", "Chr", "Count", "Phenotype", "p-value",
                        "ID", "Comment", "Name", "Distance", "SNP position",
                        "ID", "Comment", "Name", "Distance",
                        "Distance", "Name", "Comment", "ID",
                    ]
                    values.columns = pd.MultiIndex.from_arrays([top_cols, subcols])

                if values.empty:
                    Log.print_log("Info: No SNPs could be compared to genes, please check the species or gene file selection")
                else:
                    name = os.path.join(path2, f"compared_summarized_{t}{c}_{gene_file_name}_{snp_prefix}.csv")
                    values.to_csv(name, index=False)
                    files.append(name)
                    name_list.append(gene_file_name)
                    if s != "temp":
                        Log.print_log(
                            f'{s} compared to genes and saved as "compared_summarized_{t}{c}_{gene_file_name}_{snp_prefix}.csv" in {path}'
                        )
                    else:
                        name_list2.append(name)
        return files, (name_list, name_list2)

    @staticmethod
    def pheno_summary(
        filenames: Sequence[str],
        filenames2: Sequence[str],
        str_list: Sequence[Sequence[str]],
        path: str,
        phenos: Sequence[str],
        name_list: Sequence[str],
        snp_prefix: str,
    ) -> None:
        filenames2_list = list(set(filenames2))
        name_list_unique = list(set(name_list))
        name_list2: list[list[str]] = []
        results1: list[str] = []
        results2: list[int] = []
        results3: list[list[int]] = []
        name = ""
        filenames2_list = [f for f in filenames2_list if "sig_SNPs" in f and "_complete" in f]
        if not filenames2_list:
            filenames2_list.append("")
        df2_ind = False
        for filename2 in filenames2_list:
            temp = [n for n in name_list_unique if f"complete_{n}_{snp_prefix}" in filename2]
            name_list2.append(temp)
            T, S, C = str_list[0], str_list[1], str_list[2]
            df2_ind = False
            l1: list[Any] = []
            l2: list[Any] = []
            for filename, t, _s, c in zip(filenames, T, S, C):
                if t == "sig_SNPs" and c == "_complete":
                    df1 = pd.read_csv(filename)
                    name = filename
                    l1 = list(df1.phenotypes)
                    if filename2 != "":
                        df2 = pd.read_csv(filename2, header=[0, 1])
                        df2.columns = df2.columns.droplevel(0)
                        l2 = list(df2.Phenotype)
                        df2_ind = True
            results1 = []
            results2 = []
            results3_temp = []
            for p in phenos:
                x1 = sum(1 for item in l1 if p in str(item))
                x2 = sum(1 for item in l2 if p in str(item))
                results1.append(p)
                results2.append(x1)
                results3_temp.append(x2)
            results3.append(results3_temp)

        if name != "":
            name_new = f"Summary_{os.path.split(name)[1]}"
            df_new = pd.DataFrame([results1, results2]).T
            df_new.columns = pd.Index(["Phenotype", "Significant SNPs"])
            if df2_ind:
                flat_names = [item for sublist in name_list2 for item in sublist]
                for lst, n_lst in zip(results3, flat_names):
                    df_new[f"Gene hits ({n_lst})"] = lst
                    name_new = f"Summary_compared+{os.path.split(name)[1]}"
            df_new.to_csv(os.path.join(path, name_new), index=False)

    @staticmethod
    def ind_summary(
        path: str,
        filenames: list[str],
        str_list: list[list[str]],
        dir_temp: str,
    ) -> tuple[tuple[list[str], list[list[str]]], dict[str, str]]:
        with open(os.path.join(dir_temp, "vcf2gwas_summary_paths.txt")) as file:
            files = list(set(line.rstrip() for line in file if line.rstrip()))

        list1: list[list[str]] = []
        list2: list[list[str]] = []
        list3: list[list[str]] = []
        list4: list[list[str]] = []
        list5: list[list[str]] = []
        file_dict: dict[str, str] = {}

        for f in files:
            df = pd.read_csv(f)
            list1.append(df["chr"].astype(str).tolist())
            list2.append(df["SNP_ID"].astype(str).tolist())
            list3.append(df["SNP_pos"].astype(str).tolist())
            list4.append(df["p_value"].astype(str).tolist())
            p_list = df["phenotype"].astype(str).tolist()
            p_list_set = list(set(p_list))
            if p_list_set:
                file_dict[f] = p_list_set[0]
            list5.append(p_list)

        l_full = [
            [item for sublist in col for item in sublist]
            for col in (list2, list3, list1, list4, list5)
        ]
        df_new = pd.DataFrame(l_full).T
        df_new.columns = pd.Index(["SNP_ID", "SNP_pos", "chr", "p_value", "phenotype"])
        filename = os.path.join(path, "temp_summary.csv")
        df_new.to_csv(filename, index=False)
        filenames.append(filename)
        str_list[0].append("temp")
        str_list[1].append("temp")
        str_list[2].append("")

        return (filenames, str_list), file_dict

    @staticmethod
    def pheno_compare_split(
        filenames: Sequence[str],
        file_dict: dict[str, str],
        name_list: Sequence[str],
        name_list2: Sequence[str],
    ) -> None:
        unique_names = list(dict.fromkeys(name_list).keys())
        unique_files = list(dict.fromkeys(name_list2).keys())
        for name, name2 in zip(unique_names, unique_files):
            for file in filenames:
                if file == name2:
                    df = pd.read_csv(file, header=[0, 1])
                    os.remove(file)
                    for key, pheno_val in file_dict.items():
                        df_new = df.copy()
                        df_new = df_new.drop(
                            df_new[df_new.loc[:, pd.IndexSlice[:, "Phenotype"]].values != pheno_val].index
                        )
                        for col_lvl0 in df_new.columns.get_level_values(0):
                            if str(col_lvl0).startswith("Unnamed"):
                                df_new = df_new.rename(columns={col_lvl0: ""})
                        file_name_path, file_name = os.path.split(key)
                        df_new.to_csv(os.path.join(file_name_path, f"compared_{name}_{file_name}"), index=False)

    @staticmethod
    def gene_occurrence(filenames: Sequence[str]) -> None:
        for name in filenames:
            df = pd.read_csv(name, header=1)
            l1: list[Any] = []
            l2: list[Any] = []
            l3: list[Any] = []
            if "ID" in df.columns:
                l1 = df["ID"].dropna().to_list()
            if "ID.1" in df.columns:
                l2 = df["ID.1"].dropna().to_list()
            if "ID.2" in df.columns:
                l3 = df["ID.2"].dropna().to_list()
            counts = Counter(list(set(l1 + l2 + l3)))
            sorted_counts = dict(sorted(counts.items(), key=lambda item: item[1], reverse=True))
            df2 = pd.DataFrame([list(sorted_counts.keys()), list(sorted_counts.values())]).T
            df2.columns = pd.Index(["ID", "occurrence"])
            path_dir, name_new = os.path.split(name)
            df2.to_csv(os.path.join(path_dir, f"Overview_{name_new}"), index=False)
