#!/usr/bin/env python3

import argparse
import scanpy as sc
import tangram as tg
import torch
import gc
import warnings
import os
import numpy as np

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
        help="Input annotated scRNA h5ad"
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
            "No shared genes found"
        )

    print(f"Shared genes: {len(shared_genes)}")

    # =====================================================
    # SUBSET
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
    # REMOVE NaN / INF
    # =====================================================

    if not np.isfinite(
        adata.X.data
        if hasattr(adata.X, "data")
        else adata.X
    ).all():

        raise ValueError(
            "Spatial matrix contains NaN or Inf"
        )

    if not np.isfinite(
        adata_sc.X.data
        if hasattr(adata_sc.X, "data")
        else adata_sc.X
    ).all():

        raise ValueError(
            "scRNA matrix contains NaN or Inf"
        )

    # =====================================================
    # DEVICE
    # =====================================================

    device = (
        "cuda"
        if torch.cuda.is_available()
        else "cpu"
    )

    print(f"Using device: {device}")

    if device == "cuda":

        print(
            f"GPU: {torch.cuda.get_device_name(0)}"
        )

    # =====================================================
    # PREPARE TANGRAM
    # =====================================================

    print("Preparing Tangram datasets...")

    tg.pp_adatas(
        adata_sc,
        adata
    )

    # =====================================================
    # MAP CELLS
    # =====================================================

    print("Running Tangram mapping...")

    ad_map = tg.map_cells_to_space(
        adata_sc,
        adata,
        mode="clusters",
        cluster_label=CELLTYPE_COL,
        density_prior="rna_count_based",
        device=device
    )

    print("Tangram mapping completed")

    # =====================================================
    # SAVE OUTPUTS
    # =====================================================

    tangram_out = (
        f"{args.output_dir}/"
        "tangram_map.h5ad"
    )

    ad_map.write(
        tangram_out,
        compression="gzip"
    )

    # =====================================================
    # METRICS
    # =====================================================

    with open(
        f"{args.output_dir}/mapping_summary.txt",
        "w"
    ) as f:

        f.write(
            f"Spatial shape: {adata.shape}\n"
        )

        f.write(
            f"scRNA shape: {adata_sc.shape}\n"
        )

        f.write(
            f"Shared genes: {len(shared_genes)}\n"
        )

        f.write(
            f"Device used: {device}\n"
        )

        f.write(
            f"Cell types: "
            f"{adata_sc.obs[CELLTYPE_COL].nunique()}\n"
        )

    # =====================================================
    # CLEANUP
    # =====================================================

    gc.collect()

    if torch.cuda.is_available():

        torch.cuda.empty_cache()

    print("TANGRAM COMPLETE")
    print(f"Saved: {tangram_out}")

if __name__ == "__main__":
    main()