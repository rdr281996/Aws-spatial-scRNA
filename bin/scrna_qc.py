#!/usr/bin/env python3

import argparse
import scanpy as sc
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import os
import gc
import warnings

warnings.filterwarnings("ignore")

# =========================================================
# SETTINGS
# =========================================================

sc.settings.n_jobs = 4

os.environ["NUMBA_CACHE_DIR"] = "/tmp"

# =========================================================
# MAIN
# =========================================================

def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--input",
        required=True,
        help="Input scRNA file (.h5ad/.h5/mtx)"
    )

    parser.add_argument(
        "--output_dir",
        required=True,
        help="Output directory"
    )

    args = parser.parse_args()

    os.makedirs(
        args.output_dir,
        exist_ok=True
    )

    # =====================================================
    # LOAD DATA
    # =====================================================

    print("Loading dataset...")

    if args.input.endswith(".h5ad"):

        adata = sc.read_h5ad(
            args.input
        )

    elif args.input.endswith(".h5"):

        adata = sc.read_10x_h5(
            args.input
        )

    else:

        adata = sc.read_10x_mtx(
            args.input
        )

    adata.var_names_make_unique()

    print(f"Initial shape: {adata.shape}")

    # =====================================================
    # MITOCHONDRIAL GENES
    # =====================================================

    adata.var["mt"] = (

        adata.var_names
        .str.upper()
        .str.startswith("MT-")

    )

    # =====================================================
    # QC METRICS
    # =====================================================

    print("Calculating QC metrics...")

    sc.pp.calculate_qc_metrics(

        adata,

        qc_vars=["mt"],

        percent_top=None,

        log1p=False,

        inplace=True
    )

    # =====================================================
    # BEFORE QC PLOT
    # =====================================================

    print("Generating pre-QC plots...")

    sc.pl.violin(

        adata,

        [
            "n_genes_by_counts",
            "total_counts",
            "pct_counts_mt"
        ],

        jitter=0.4,

        multi_panel=True,

        show=False
    )

    plt.savefig(

        f"{args.output_dir}/"
        "qc_violin_before.png",

        dpi=300,

        bbox_inches="tight"
    )

    plt.close()

    # =====================================================
    # MAD FILTERING
    # =====================================================

    print("Applying MAD filtering...")

    # -----------------------------------------------------
    # GENE COUNTS
    # -----------------------------------------------------

    m_genes = np.median(
        adata.obs.n_genes_by_counts
    )

    mad_genes = np.median(

        np.abs(
            adata.obs.n_genes_by_counts
            - m_genes
        )
    )

    lower_genes = max(
        m_genes - 3 * mad_genes,
        200
    )

    upper_genes = (
        m_genes + 3 * mad_genes
    )

    # -----------------------------------------------------
    # UMI COUNTS
    # -----------------------------------------------------

    m_umi = np.median(
        adata.obs.total_counts
    )

    mad_umi = np.median(

        np.abs(
            adata.obs.total_counts
            - m_umi
        )
    )

    lower_umi = max(
        m_umi - 3 * mad_umi,
        0
    )

    upper_umi = (
        m_umi + 3 * mad_umi
    )

    # =====================================================
    # FILTER CELLS
    # =====================================================

    before_cells = adata.n_obs

    adata = adata[

        (
            adata.obs.n_genes_by_counts
            > lower_genes
        ) &

        (
            adata.obs.n_genes_by_counts
            < upper_genes
        ) &

        (
            adata.obs.total_counts
            > lower_umi
        ) &

        (
            adata.obs.total_counts
            < upper_umi
        ) &

        (
            adata.obs.pct_counts_mt
            < 5
        )

    ].copy()

    after_cells = adata.n_obs

    removed_cells = (
        before_cells - after_cells
    )

    print(f"Retained cells: {after_cells}")

    print(f"Removed cells: {removed_cells}")

    # =====================================================
    # NORMALIZATION
    # =====================================================

    print("Normalizing...")

    sc.pp.normalize_total(

        adata,

        target_sum=1e4
    )

    sc.pp.log1p(adata)

    adata.raw = adata

    # =====================================================
    # AFTER QC PLOT
    # =====================================================

    print("Generating post-QC plots...")

    sc.pl.violin(

        adata,

        [
            "n_genes_by_counts",
            "total_counts",
            "pct_counts_mt"
        ],

        jitter=0.4,

        multi_panel=True,

        show=False
    )

    plt.savefig(

        f"{args.output_dir}/"
        "qc_violin_after.png",

        dpi=300,

        bbox_inches="tight"
    )

    plt.close()

    # =====================================================
    # SAVE H5AD
    # =====================================================

    output_h5ad = (

        f"{args.output_dir}/"
        "scrna_qc.h5ad"
    )

    adata.write(
        output_h5ad
    )

    print(f"Saved: {output_h5ad}")

    # =====================================================
    # QC SUMMARY
    # =====================================================

    summary_path = (

        f"{args.output_dir}/"
        "qc_metrics_summary.txt"
    )

    with open(summary_path, "w") as f:

        f.write(
            f"Initial cells: "
            f"{before_cells}\n"
        )

        f.write(
            f"Final cells: "
            f"{after_cells}\n"
        )

        f.write(
            f"Removed cells: "
            f"{removed_cells}\n"
        )

        f.write(
            f"Final genes: "
            f"{adata.n_vars}\n"
        )

        f.write(
            f"Gene MAD lower: "
            f"{lower_genes}\n"
        )

        f.write(
            f"Gene MAD upper: "
            f"{upper_genes}\n"
        )

        f.write(
            f"UMI MAD lower: "
            f"{lower_umi}\n"
        )

        f.write(
            f"UMI MAD upper: "
            f"{upper_umi}\n"
        )

    print(f"Saved: {summary_path}")

    # =====================================================
    # CLEANUP
    # =====================================================

    gc.collect()

    print("QC COMPLETE")

# =========================================================
# RUN
# =========================================================

if __name__ == "__main__":

    main()