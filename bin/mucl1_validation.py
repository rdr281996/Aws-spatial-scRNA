#!/usr/bin/env python3

# =========================================================
# IMPORTS
# =========================================================

import argparse
import os
import gc
import warnings

warnings.filterwarnings("ignore")

import scanpy as sc

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt

import tifffile as tiff
import numpy as np
import pandas as pd

# =========================================================
# MAIN
# =========================================================

def main():

    # =====================================================
    # ARGPARSE
    # =====================================================

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--input",
        required=True,
        help="Input final spatial h5ad"
    )

    parser.add_argument(
        "--image",
        required=True,
        help="Spatial TIFF image"
    )

    parser.add_argument(
        "--markers",
        required=True,
        help="Marker genes CSV"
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

    print("Loading AnnData object...")

    adata = sc.read_h5ad(
        args.input
    )

    print(adata)

    print("Loading TIFF image...")

    img_raw = tiff.imread(
        args.image
    )

    # =====================================================
    # VALIDATIONS
    # =====================================================

    if "spatial" not in adata.obsm:
        raise ValueError(
            "Missing spatial coordinates in adata.obsm['spatial']"
        )

    if "cell_type" not in adata.obs.columns:
        raise ValueError(
            "Missing 'cell_type' column in adata.obs"
        )

    if "MUCL1" not in adata.var_names:
        raise ValueError(
            "MUCL1 gene not found in dataset"
        )

    # =====================================================
    # FORMAT IMAGE
    # =====================================================

    print("Formatting image...")

    percentile_val = np.percentile(
        img_raw,
        98
    )

    if percentile_val == 0:
        percentile_val = 1

    img_8bit = np.clip(
        img_raw / percentile_val * 255,
        0,
        255
    ).astype(np.uint8)

    # =====================================================
    # RGB CONVERSION
    # =====================================================

    if len(img_8bit.shape) == 2:

        img_rgb = np.stack(
            [img_8bit] * 3,
            axis=-1
        )

    else:

        img_rgb = img_8bit

    # =====================================================
    # SPATIAL METADATA
    # =====================================================

    LIBRARY_ID = "sample_01"

    adata.uns["spatial"] = {
        LIBRARY_ID: {
            "images": {
                "hires": img_rgb
            },
            "scalefactors": {
                "tissue_hires_scalef": 1.0,
                "spot_diameter_fullres": 60.0
            }
        }
    }

    print("Spatial metadata attached")

    # =====================================================
    # VALIDATE EPITHELIAL LABEL
    # =====================================================

    available_groups = (
        adata.obs["cell_type"]
        .astype(str)
        .unique()
        .tolist()
    )

    epithelial_group = None

    for g in available_groups:

        if "epithelial" in g.lower():
            epithelial_group = g
            break

    if epithelial_group is None:
        raise ValueError(
            "No epithelial cell type found"
        )

    print(
        f"Using epithelial group: {epithelial_group}"
    )

    # =====================================================
    # PLOTTING
    # =====================================================

    print("Generating MUCL1 validation figure...")

    fig, axes = plt.subplots(
        1,
        2,
        figsize=(16, 8),
        dpi=300
    )

    # =====================================================
    # PANEL A
    # =====================================================

    sc.pl.spatial(
        adata,
        color="cell_type",
        groups=[epithelial_group],
        library_id=LIBRARY_ID,
        img_key="hires",
        alpha_img=1.0,
        spot_size=60,
        title="A) Epithelial Cell Localization",
        ax=axes[0],
        show=False
    )

    # =====================================================
    # PANEL B
    # =====================================================

    sc.pl.spatial(
        adata,
        color="MUCL1",
        cmap="magma",
        library_id=LIBRARY_ID,
        img_key="hires",
        alpha_img=1.0,
        spot_size=60,
        title="B) MUCL1 Spatial Expression",
        ax=axes[1],
        show=False
    )

    plt.tight_layout()

    # =====================================================
    # SAVE FIGURES
    # =====================================================

    png_path = os.path.join(
        args.output_dir,
        "MUCL1_alignment_check.png"
    )

    tif_path = os.path.join(
        args.output_dir,
        "MUCL1_alignment_check.tif"
    )

    plt.savefig(
        png_path,
        dpi=300,
        bbox_inches="tight"
    )

    plt.savefig(
        tif_path,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close()

    print(f"Saved: {png_path}")
    print(f"Saved: {tif_path}")

    # =====================================================
    # COPY MARKER CSV
    # =====================================================

    result_df = pd.read_csv(
        args.markers
    )

    marker_out = os.path.join(
        args.output_dir,
        "epithelial_marker_genes.csv"
    )

    result_df.to_csv(
        marker_out,
        index=False
    )

    print(f"Saved: {marker_out}")

    # =====================================================
    # CLEANUP
    # =====================================================

    gc.collect()

    print("MUCL1 VALIDATION COMPLETE")


if __name__ == "__main__":
    main()