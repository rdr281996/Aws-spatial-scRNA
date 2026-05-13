#!/usr/bin/env python3

import argparse
import squidpy as sq
import scanpy as sc
import tifffile as tiff
import numpy as np
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import warnings
import gc
import os

warnings.filterwarnings("ignore")

def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--input",
        required=True,
        help="Input spatial mapped h5ad"
    )

    parser.add_argument(
        "--image",
        required=True,
        help="Input TIFF image"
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

    print("Loading data...")

    adata = sc.read_h5ad(
        args.input
    )

    img_raw = tiff.imread(
        args.image
    )

    print(f"AnnData shape: {adata.shape}")
    print(f"Image shape: {img_raw.shape}")

    # =====================================================
    # VALIDATE CELL TYPE
    # =====================================================

    if "cell_type" not in adata.obs.columns:

        raise ValueError(
            "cell_type column missing in adata.obs"
        )

    # =====================================================
    # FORMAT IMAGE
    # =====================================================

    if img_raw.dtype == np.uint16:

        img_8bit = (
            img_raw / 256
        ).astype(np.uint8)

    else:

        img_8bit = img_raw.astype(np.uint8)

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
                "spot_diameter_fullres": 50.0
            }
        }
    }

    # =====================================================
    # SPATIAL PLOT
    # =====================================================

    print("Generating Squidpy spatial plot...")

    fig = sq.pl.spatial_scatter(
        adata,
        library_id=LIBRARY_ID,
        color="cell_type",
        img=True,
        img_res_key="hires",
        size=1.5,
        img_alpha=0.7,
        return_ax=True
    )

    plt.savefig(
        f"{args.output_dir}/squidpy_thesis_plot.png",
        dpi=300,
        bbox_inches="tight"
    )

    plt.savefig(
        f"{args.output_dir}/squidpy_thesis_plot.tif",
        dpi=300,
        bbox_inches="tight"
    )

    plt.close()

    # =====================================================
    # SPATIAL NEIGHBORS
    # =====================================================

    print("Computing spatial neighbors...")

    sq.gr.spatial_neighbors(
        adata,
        coord_type="generic"
    )

    # =====================================================
    # NEIGHBORHOOD ENRICHMENT
    # =====================================================

    print("Running neighborhood enrichment...")

    sq.gr.nhood_enrichment(
        adata,
        cluster_key="cell_type"
    )

    sq.pl.nhood_enrichment(
        adata,
        cluster_key="cell_type",
        title="Neighborhood Enrichment Heatmap"
    )

    caption = (
        "Neighborhood enrichment analysis "
        "identified spatial interaction "
        "patterns among mapped cell types."
    )

    plt.figtext(
        0.5,
        -0.08,
        caption,
        wrap=True,
        horizontalalignment="center",
        fontsize=10,
        style="italic"
    )

    plt.savefig(
        f"{args.output_dir}/neighborhood_enrichment_caption.png",
        dpi=300,
        bbox_inches="tight"
    )

    plt.savefig(
        f"{args.output_dir}/neighborhood_enrichment_caption.tif",
        dpi=300,
        bbox_inches="tight"
    )

    plt.close()

    # =====================================================
    # MORAN'S I
    # =====================================================

    print("Running Moran's I analysis...")

    sq.gr.spatial_autocorr(
        adata,
        mode="moran"
    )

    # =====================================================
    # SAVE MORAN TABLE
    # =====================================================

    if "moranI" in adata.uns:

        moran_df = adata.uns["moranI"]

        moran_df.to_csv(
            f"{args.output_dir}/top_spatial_genes_table.csv",
            index=True
        )

        print("Saved Moran's I results")

    # =====================================================
    # SAVE FINAL OBJECT
    # =====================================================

    adata.write(
        f"{args.output_dir}/final_spatial_analysis_complete.h5ad",
        compression="gzip"
    )

    gc.collect()

    print("SQUIDPY ANALYSIS COMPLETE")

if __name__ == "__main__":
    main()