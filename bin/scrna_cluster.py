#!/usr/bin/env python3

import argparse
import scanpy as sc
from sklearn.metrics import silhouette_score
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import gc
import os
import warnings

warnings.filterwarnings("ignore")

# =========================================================
# MAIN
# =========================================================

def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--input",
        required=True,
        help="Input QC-filtered h5ad"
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
    # LOAD
    # =====================================================

    print("Loading dataset...")

    adata = sc.read_h5ad(
        args.input
    )

    print(f"Input shape: {adata.shape}")

    # =====================================================
    # UNIQUE GENE NAMES
    # =====================================================

    adata.var_names_make_unique()

    # =====================================================
    # NORMALIZATION
    # =====================================================

    print("Normalizing...")

    sc.pp.normalize_total(
        adata,
        target_sum=1e4
    )

    sc.pp.log1p(adata)

    # =====================================================
    # HVGs
    # =====================================================

    print("Finding highly variable genes...")

    sc.pp.highly_variable_genes(
        adata,
        n_top_genes=2000,
        flavor="seurat_v3"
    )

    adata = adata[
        :,
        adata.var.highly_variable
    ].copy()

    print(
        f"HVG filtered shape: {adata.shape}"
    )

    # =====================================================
    # SCALE
    # =====================================================

    print("Scaling...")

    sc.pp.scale(
        adata,
        max_value=10
    )

    # =====================================================
    # PCA
    # =====================================================

    print("Running PCA...")

    sc.tl.pca(
        adata,
        svd_solver="arpack"
    )

    # =====================================================
    # NEIGHBORS
    # =====================================================

    print("Computing neighbors...")

    n_pcs = min(
        40,
        adata.obsm["X_pca"].shape[1]
    )

    sc.pp.neighbors(
        adata,
        n_neighbors=15,
        n_pcs=n_pcs
    )

    # =====================================================
    # UMAP
    # =====================================================

    print("Running UMAP...")

    sc.tl.umap(
        adata,
        min_dist=0.3
    )

    # =====================================================
    # LEIDEN CLUSTERING
    # =====================================================

    print("Running Leiden clustering...")

    sc.tl.leiden(
        adata,
        resolution=0.5,
        flavor="igraph",
        n_iterations=2
    )

    # =====================================================
    # CLUSTER COUNT
    # =====================================================

    n_clusters = len(
        adata.obs["leiden"].unique()
    )

    print(f"Clusters detected: {n_clusters}")

    # =====================================================
    # UMAP PLOT
    # =====================================================

    print("Generating UMAP plot...")

    sc.pl.umap(
        adata,
        color=["leiden"],
        title="Leiden Clusters",
        frameon=False,
        show=False
    )

    plt.savefig(
        f"{args.output_dir}/umap_leiden.png",
        dpi=300,
        bbox_inches="tight"
    )

    plt.close()

    # =====================================================
    # SILHOUETTE SCORE
    # =====================================================

    print("Calculating silhouette score...")

    try:

        sil_avg = silhouette_score(
            adata.obsm["X_pca"],
            adata.obs["leiden"]
        )

    except Exception as e:

        print(f"Silhouette failed: {e}")

        sil_avg = np.nan

    # =====================================================
    # SAVE METRICS
    # =====================================================

    metrics_path = (
        f"{args.output_dir}/"
        "silhouette_score.txt"
    )

    with open(metrics_path, "w") as f:

        f.write(
            f"Silhouette Score: "
            f"{sil_avg}\n"
        )

        f.write(
            f"Clusters: "
            f"{n_clusters}\n"
        )

        f.write(
            f"Cells: "
            f"{adata.n_obs}\n"
        )

        f.write(
            f"Genes: "
            f"{adata.n_vars}\n"
        )

    print(f"Metrics saved: {metrics_path}")

    # =====================================================
    # SAVE H5AD
    # =====================================================

    output_h5ad = (
        f"{args.output_dir}/"
        "scrna_clustered.h5ad"
    )

    adata.write(
        output_h5ad
    )

    print(f"Saved: {output_h5ad}")

    # =====================================================
    # CLEANUP
    # =====================================================

    gc.collect()

    print("CLUSTERING COMPLETE")

# =========================================================
# RUN
# =========================================================

if __name__ == "__main__":

    main()