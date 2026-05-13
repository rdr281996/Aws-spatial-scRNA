#!/usr/bin/env python3

import argparse
import numpy as np
import cv2
import tifffile as tiff
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from skimage.segmentation import find_boundaries
import gc
import os

def main():

    parser = argparse.ArgumentParser()

    parser.add_argument("--image", required=True)
    parser.add_argument("--masks", required=True)
    parser.add_argument("--output_dir", required=True)

    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    # =====================================================
    # LOAD
    # =====================================================

    img_clean = np.load(
        args.image,
        mmap_mode="r"
    )

    masks = np.load(
        args.masks,
        mmap_mode="r"
    )

    # =====================================================
    # NORMALIZE
    # =====================================================

    img_16bit = cv2.normalize(
        img_clean,
        None,
        0,
        65535,
        cv2.NORM_MINMAX
    ).astype(np.uint16)

    img_8bit = (
        img_16bit / 256
    ).astype(np.uint8)

    # =====================================================
    # BOUNDARIES
    # =====================================================

    boundary = find_boundaries(
        masks,
        mode="outer"
    )

    boundary_mask = (
        boundary * 255
    ).astype(np.uint8)

    overlay = np.dstack(
        [img_8bit] * 3
    )

    overlay[boundary] = [255, 0, 0]

    # =====================================================
    # SAVE TIFFS
    # =====================================================

    tiff.imwrite(
        f"{args.output_dir}/cell_labels.tif",
        masks.astype(np.uint32),
        compression="zlib"
    )

    tiff.imwrite(
        f"{args.output_dir}/cell_boundaries.tif",
        boundary_mask,
        compression="zlib"
    )

    tiff.imwrite(
        f"{args.output_dir}/spatial_image.tif",
        img_16bit,
        compression="zlib"
    )

    tiff.imwrite(
        f"{args.output_dir}/overlay_qc.tif",
        overlay,
        compression="zlib"
    )

    # =====================================================
    # PNG SEGMENTATION
    # =====================================================

    mask_vis = masks.astype(np.float32)

    mask_vis = cv2.normalize(
        mask_vis,
        None,
        0,
        255,
        cv2.NORM_MINMAX
    )

    mask_vis = mask_vis.astype(np.uint8)

    mask_color = cv2.applyColorMap(
        mask_vis,
        cv2.COLORMAP_TURBO
    )

    mask_color = cv2.cvtColor(
        mask_color,
        cv2.COLOR_BGR2RGB
    )

    plt.figure(figsize=(10, 10), dpi=300)

    plt.imshow(mask_color)

    plt.axis("off")

    plt.title("Cell Segmentation Output")

    plt.savefig(
        f"{args.output_dir}/segmentation_result.png",
        dpi=300,
        bbox_inches="tight",
        pad_inches=0
    )

    plt.close()

    # =====================================================
    # THESIS FIGURE
    # =====================================================

    row, col = 2000, 2000
    patch_size = 400

    img_patch = img_clean[
        row:row+patch_size,
        col:col+patch_size
    ]

    mask_patch = masks[
        row:row+patch_size,
        col:col+patch_size
    ]

    bound_patch = find_boundaries(
        mask_patch,
        mode="outer"
    )

    img_patch_norm = cv2.normalize(
        img_patch,
        None,
        0,
        255,
        cv2.NORM_MINMAX
    ).astype(np.uint8)

    overlay_patch = cv2.merge(
        [img_patch_norm]*3
    )

    overlay_patch[bound_patch] = [255, 0, 0]

    fig, axes = plt.subplots(
        1,
        3,
        figsize=(15, 5),
        dpi=300
    )

    axes[0].imshow(
        img_patch,
        cmap='gray'
    )

    axes[0].set_title("A) Raw Signal")
    axes[0].axis("off")

    axes[1].imshow(
        mask_patch,
        cmap='nipy_spectral'
    )

    axes[1].set_title("B) Segmentation")
    axes[1].axis("off")

    axes[2].imshow(
        overlay_patch
    )

    axes[2].set_title("C) Boundaries")
    axes[2].axis("off")

    plt.tight_layout()

    plt.savefig(
        f"{args.output_dir}/segmentation_thesis_figure.png",
        dpi=300,
        bbox_inches="tight"
    )

    plt.close()

    gc.collect()

    print("SEGMENTATION EXPORT COMPLETE")

if __name__ == "__main__":
    main()