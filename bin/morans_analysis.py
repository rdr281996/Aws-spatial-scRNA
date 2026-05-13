#!/usr/bin/env python3

import argparse
import os
import gc
import warnings

warnings.filterwarnings("ignore")

import scanpy as sc
import pandas as pd
import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import squidpy as sq


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--input",
        required=True,
        help="Input spatial h5ad"
    )

    parser.add_argument(
        "--output_dir",
        required=True,
        help="Output directory"
    )

    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    # =====================================================
    # LOAD
    # =====================================================

    print("Loading spatial object...")

    adata = sc.read_h5ad(args.input)

    print(adata)

    # =====================================================
    # VALIDATE SPATIAL COORDINATES
    # =====================================================

    if "spatial" not in adata.obsm:
        raise ValueError(
            "Missing spatial coordinates in adata.obsm['spatial']"
        )

    # =====================================================
    # COMPUTE SPATIAL GRAPH
    # =====================================================

    print("Computing spatial neighbors...")

    sq.gr.spatial_neighbors(
        adata,
        coord_type="generic"
    )

    # =====================================================
    # MORAN'S I
    # =====================================================

    print("Running Moran's I...")

    sq.gr.spatial_autocorr(
        adata,
        mode="moran"
    )

    if "moranI" not in adata.uns:
        raise ValueError(
            "Moran's I results not found in adata.uns"
        )

    # =====================================================
    # EXTRACT RESULTS
    # =====================================================

    moran_df = adata.uns["moranI"].copy()

    moran_df = moran_df.sort_values(
        by="I",
        ascending=False
    )

    # =====================================================
    # SAVE COMPLETE TABLE
    # =====================================================

    moran_csv = os.path.join(
        args.output_dir,
        "morans_i.csv"
    )

    moran_df.to_csv(
        moran_csv,
        index=True
    )

    print(f"Saved: {moran_csv}")

    # =====================================================
    # TOP 20 GENES
    # =====================================================

    top_genes = moran_df.head(20)

    top_csv = os.path.join(
        args.output_dir,
        "top_spatial_genes_table.csv"
    )

    top_genes.to_csv(
        top_csv,
        index=True
    )

    print(f"Saved: {top_csv}")

    # =====================================================
    # PLOT
    # =====================================================

    plt.figure(
        figsize=(10, 7)
    )

    gene_labels = list(
        top_genes.index[::-1]
    )

    gene_scores = list(
        top_genes["I"][::-1]
    )

    plt.barh(
        gene_labels,
        gene_scores
    )

    plt.xlabel("Moran's I")

    plt.ylabel("Genes")

    plt.title(
        "Top Spatially Variable Genes"
    )

    plt.tight_layout()

    plot_path = os.path.join(
        args.output_dir,
        "morans_top_genes.png"
    )

    plt.savefig(
        plot_path,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close()

    print(f"Saved: {plot_path}")

    # =====================================================
    # SAVE FINAL OBJECT
    # =====================================================

    final_h5ad = os.path.join(
        args.output_dir,
        "final_spatial_analysis_complete.h5ad"
    )

    adata.write(
        final_h5ad
    )

    print(f"Saved: {final_h5ad}")

    # =====================================================
    # CLEANUP
    # =====================================================

    gc.collect()

    print("MORANS ANALYSIS COMPLETE")


if __name__ == "__main__":
    main()