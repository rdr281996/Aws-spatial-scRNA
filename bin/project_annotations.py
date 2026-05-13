#!/usr/bin/env python3

import argparse
import os
import gc
import warnings

warnings.filterwarnings("ignore")

import scanpy as sc
import tangram as tg
import tifffile as tiff
import numpy as np


def main():

    # =====================================================
    # ARGPARSE
    # =====================================================

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--spatial",
        required=True,
        help="Spatial h5ad"
    )

    parser.add_argument(
        "--tangram",
        required=True,
        help="Tangram mapping h5ad"
    )

    parser.add_argument(
        "--image",
        required=True,
        help="Spatial TIFF image"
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

    print("Loading spatial object...")

    adata = sc.read_h5ad(
        args.spatial
    )

    print(adata)

    print("Loading Tangram map...")

    ad_map = sc.read_h5ad(
        args.tangram
    )

    print(ad_map)

    # =====================================================
    # VALIDATION
    # =====================================================

    if "spatial" not in adata.obsm:
        raise ValueError(
            "Missing spatial coordinates in adata.obsm['spatial']"
        )

    if "cell_type" not in ad_map.obs.columns:
        raise ValueError(
            "Missing 'cell_type' in Tangram reference"
        )

    # =====================================================
    # PROJECT CELL TYPES
    # =====================================================

    print("Projecting cell annotations...")

    tg.project_cell_annotations(
        ad_map,
        adata,
        annotation="cell_type"
    )

    # =====================================================
    # VALIDATE OUTPUT
    # =====================================================

    if "tangram_ct_pred" not in adata.obsm:
        raise ValueError(
            "Tangram prediction matrix missing"
        )

    # =====================================================
    # DOMINANT CELL TYPE
    # =====================================================

    print("Assigning dominant cell types...")

    adata.obs["cell_type"] = (
        adata.obsm["tangram_ct_pred"]
        .idxmax(axis=1)
        .astype("category")
    )

    print(
        adata.obs["cell_type"]
        .value_counts()
    )

    # =====================================================
    # LOAD TIFF
    # =====================================================

    print("Loading TIFF image...")

    img_raw = tiff.imread(
        args.image
    )

    # =====================================================
    # NORMALIZATION
    # =====================================================

    if img_raw.dtype == np.uint16:

        img_8bit = np.clip(
            img_raw / 256,
            0,
            255
        ).astype(np.uint8)

    else:

        percentile_val = np.percentile(
            img_raw,
            99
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
    # ATTACH IMAGE
    # =====================================================

    print("Attaching image metadata...")

    LIBRARY_ID = "sample_01"

    adata.uns["spatial"] = {
        LIBRARY_ID: {
            "images": {
                "hires": img_rgb
            },
            "scalefactors": {
                "tissue_hires_scalef": 1.0,
                "spot_diameter_fullres": 50.0
            }
        }
    }

    # =====================================================
    # SAVE FINAL OBJECT
    # =====================================================

    output_path = os.path.join(
        args.output_dir,
        "spatial_mapped.h5ad"
    )

    adata.write(
        output_path
    )

    print(f"Saved: {output_path}")

    # =====================================================
    # CLEANUP
    # =====================================================

    gc.collect()

    print("TANGRAM PROJECTION COMPLETE")


if __name__ == "__main__":
    main()