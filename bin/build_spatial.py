#!/usr/bin/env python3

import argparse
import scanpy as sc
import anndata as ad
import pandas as pd
import scipy.sparse as sp
import h5py
import numpy as np
import os
import gc

# =====================================================
# MAIN
# =====================================================

def main():

    parser = argparse.ArgumentParser(
        description="Build spatial AnnData object"
    )

    parser.add_argument(
        "--expression",
        required=True,
        help="10X Visium expression matrix h5"
    )

    parser.add_argument(
        "--coordinates",
        required=True,
        help="Spatial coordinates CSV"
    )

    parser.add_argument(
        "--output",
        required=True,
        help="Output h5ad"
    )

    args = parser.parse_args()

    # =====================================================
    # VALIDATION
    # =====================================================

    if not os.path.exists(args.expression):
        raise FileNotFoundError(
            f"Expression file not found: {args.expression}"
        )

    if not os.path.exists(args.coordinates):
        raise FileNotFoundError(
            f"Coordinates file not found: {args.coordinates}"
        )

    print("\nLoading coordinates...")

    # =====================================================
    # LOAD COORDINATES
    # =====================================================

    coord = pd.read_csv(
        args.coordinates,
        header=None
    )

    coord.columns = [
        "barcode",
        "in_tissue",
        "array_row",
        "array_col",
        "pxl_row_in_fullres",
        "pxl_col_in_fullres"
    ]

    coord["barcode"] = coord["barcode"].astype(str)

    print(f"Coordinates loaded: {coord.shape}")

    # =====================================================
    # LOAD EXPRESSION MATRIX
    # =====================================================

    print("\nLoading expression matrix...")

    with h5py.File(args.expression, "r") as h5:

        data = h5["matrix/data"][:]

        indices = h5["matrix/indices"][:]

        indptr = h5["matrix/indptr"][:]

        shape = tuple(
            h5["matrix/shape"][:]
        )

        # ---------------------------------------------
        # SAFE GENE NAMES
        # ---------------------------------------------

        if "features" in h5["matrix"]:

            feature_group = h5["matrix/features"]

            if "name" in feature_group:
                gene_names = [
                    x.decode("utf-8")
                    for x in feature_group["name"][:]
                ]

            elif "gene_names" in feature_group:
                gene_names = [
                    x.decode("utf-8")
                    for x in feature_group["gene_names"][:]
                ]

            else:
                raise ValueError(
                    "Gene names not found in H5 file"
                )

        else:
            raise ValueError(
                "features group missing in H5"
            )

        # ---------------------------------------------
        # BARCODES
        # ---------------------------------------------

        barcodes = [
            x.decode("utf-8")
            for x in h5["matrix/barcodes"][:]
        ]

    print(f"Raw matrix shape: {shape}")

    # =====================================================
    # BUILD SPARSE MATRIX
    # =====================================================

    expr = sp.csc_matrix(
        (data, indices, indptr),
        shape=shape
    )

    # genes x spots -> spots x genes
    expr = expr.T

    print(f"Transposed matrix shape: {expr.shape}")

    # =====================================================
    # BUILD ANNDATA
    # =====================================================

    print("\nCreating AnnData object...")

    adata = ad.AnnData(
        X=expr,
        dtype=np.float32
    )

    # =====================================================
    # FIX NAMES
    # =====================================================

    adata.var_names = pd.Index(gene_names).astype(str)

    adata.obs_names = pd.Index(barcodes).astype(str)

    adata.var_names_make_unique()

    # =====================================================
    # ALIGN COORDINATES
    # =====================================================

    coord = coord.set_index("barcode")

    shared = adata.obs_names.intersection(
        coord.index
    )

    if len(shared) == 0:
        raise ValueError(
            "No matching barcodes between expression and coordinates"
        )

    adata = adata[shared].copy()

    coord = coord.loc[shared]

    adata.obs = coord.copy()

    # =====================================================
    # SPATIAL COORDINATES
    # =====================================================

    adata.obsm["spatial"] = coord[
        [
            "pxl_col_in_fullres",
            "pxl_row_in_fullres"
        ]
    ].values.astype(np.float32)

    # =====================================================
    # METADATA
    # =====================================================

    adata.uns["pipeline"] = {
        "workflow": "Spatial Transcriptomics",
        "platform": "AWS HealthOmics",
        "engine": "Nextflow DSL2",
        "integration": "Tangram"
    }

    # =====================================================
    # SAVE
    # =====================================================

    print("\nSaving spatial object...")

    adata.write_h5ad(
        args.output,
        compression="gzip"
    )

    print(f"\nSaved: {args.output}")

    print("\nFINAL OBJECT")
    print(adata)

    # =====================================================
    # CLEANUP
    # =====================================================

    del expr
    gc.collect()

    print("\nBUILD SPATIAL COMPLETED")

# =====================================================
# ENTRY
# =====================================================

if __name__ == "__main__":
    main()