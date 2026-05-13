#!/usr/bin/env python3

import argparse
import scanpy as sc
import gc
import warnings
import os

warnings.filterwarnings("ignore")

def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--spatial",
        required=True,
        help="Input spatial h5ad"
    )

    parser.add_argument(
        "--scrna",
        required=True,
        help="Input scRNA h5ad"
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

    print("Loading datasets...")

    adata = sc.read_h5ad(
        args.spatial
    )

    adata_sc = sc.read_h5ad(
        args.scrna
    )

    print(f"Spatial shape: {adata.shape}")
    print(f"scRNA shape: {adata_sc.shape}")

    # =====================================================
    # VALIDATE CELL TYPE
    # =====================================================

    CELLTYPE_COL = "cell_type"

    if CELLTYPE_COL not in adata_sc.obs.columns:

        raise ValueError(
            f"{CELLTYPE_COL} not found in scRNA object"
        )

    # =====================================================
    # UNIQUE GENE NAMES
    # =====================================================

    adata.var_names_make_unique()

    adata_sc.var_names_make_unique()

    # =====================================================
    # SHARED GENES
    # =====================================================

    shared_genes = adata.var_names.intersection(
        adata_sc.var_names
    ).tolist()

    if len(shared_genes) == 0:

        raise ValueError(
            "No shared genes found between datasets"
        )

    print(f"Shared genes: {len(shared_genes)}")

    # =====================================================
    # SUBSET SHARED GENES
    # =====================================================

    adata = adata[
        :,
        shared_genes
    ].copy()

    adata_sc = adata_sc[
        :,
        shared_genes
    ].copy()

    # =====================================================
    # NORMALIZE SPATIAL
    # =====================================================

    print("Normalizing spatial dataset...")

    sc.pp.normalize_total(
        adata,
        target_sum=1e4
    )

    sc.pp.log1p(adata)

    # =====================================================
    # USE EXISTING HVGs
    # =====================================================

    if "highly_variable" in adata_sc.var.columns:

        hvg_genes = adata_sc.var_names[
            adata_sc.var["highly_variable"]
        ].tolist()

        if len(hvg_genes) > 0:

            adata_sc = adata_sc[
                :,
                hvg_genes
            ].copy()

            adata = adata[
                :,
                hvg_genes
            ].copy()

            print(
                f"Using existing HVGs: {len(hvg_genes)}"
            )

        else:

            print(
                "HVG column exists but no genes marked highly variable"
            )

    else:

        print("No HVGs found")
        print("Using all shared genes")

    # =====================================================
    # FINAL SUMMARY
    # =====================================================

    print(f"Final spatial shape: {adata.shape}")
    print(f"Final scRNA shape: {adata_sc.shape}")

    # =====================================================
    # SAVE
    # =====================================================

    spatial_out = (
        f"{args.output_dir}/"
        "spatial_preprocessed.h5ad"
    )

    scrna_out = (
        f"{args.output_dir}/"
        "scrna_preprocessed.h5ad"
    )

    adata.write(
        spatial_out,
        compression="gzip"
    )

    adata_sc.write(
        scrna_out,
        compression="gzip"
    )

    gc.collect()

    print("SPATIAL PREPROCESS COMPLETE")
    print(f"Saved: {spatial_out}")
    print(f"Saved: {scrna_out}")

if __name__ == "__main__":
    main()