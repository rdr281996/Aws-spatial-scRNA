#!/usr/bin/env python3

import argparse
import numpy as np
import cv2
import tifffile as tiff
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from skimage.segmentation import find_boundaries
import warnings
import gc
import os

warnings.filterwarnings("ignore")

# =====================================================
# MAIN
# =====================================================

def main():

    parser = argparse.ArgumentParser(
        description="Export spatial segmentation outputs"
    )

    parser.add_argument(
        "--image",
        required=True,
        help="Cleaned image numpy file"
    )

    parser.add_argument(
        "--masks",
        required=True,
        help="Cellpose masks numpy file"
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
    # VALIDATION
    # =====================================================

    if not os.path.exists(args.image):
        raise FileNotFoundError(
            f"Image file not found: {args.image}"
        )

    if not os.path.exists(args.masks):
        raise FileNotFoundError(
            f"Mask file not found: {args.masks}"
        )

    print("\nLoading image...")

    # =====================================================
    # LOAD IMAGE
    # =====================================================

    img_clean = np.load(
        args.image,
        mmap_mode="r"
    )

    print(f"Image shape: {img_clean.shape}")

    # =====================================================
    # LOAD MASKS
    # =====================================================

    print("\nLoading masks...")

    masks = np.load(
        args.masks,
        mmap_mode="r"
    )

    print(f"Masks shape: {masks.shape}")

    # =====================================================
    # VALIDATE SHAPES
    # =====================================================

    if img_clean.shape != masks.shape:
        raise ValueError(
            "Image and mask dimensions do not match"
        )

    # =====================================================
    # NORMALIZATION
    # =====================================================

    print("\nNormalizing image...")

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
    # COMPUTE BOUNDARIES
    # =====================================================

    print("\nComputing segmentation boundaries...")

    boundary = find_boundaries(
        masks,
        mode="outer"
    )

    boundary_mask = (
        boundary.astype(np.uint8) * 255
    )

    # =====================================================
    # OVERLAY
    # =====================================================

    overlay = np.dstack(
        [img_8bit] * 3
    )

    overlay[boundary] = [255, 0, 0]

    # =====================================================
    # SAVE TIFF FILES
    # =====================================================

    print("\nSaving TIFF files...")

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
    # SEGMENTATION PNG
    # =====================================================

    print("\nGenerating segmentation PNG...")

    mask_vis = masks.astype(np.float32)

    mask_vis = cv2.normalize(
        mask_vis,
        None,
        0,
        255,
        cv2.NORM_MINMAX
    ).astype(np.uint8)

    mask_color = cv2.applyColorMap(
        mask_vis,
        cv2.COLORMAP_TURBO
    )

    mask_color = cv2.cvtColor(
        mask_color,
        cv2.COLOR_BGR2RGB
    )

    plt.figure(
        figsize=(10, 10),
        dpi=300
    )

    plt.imshow(mask_color)

    plt.axis("off")

    plt.title(
        "Cell Segmentation Output",
        fontsize=14
    )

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

    print("\nGenerating thesis figure...")

    H, W = img_clean.shape

    # ---------------------------------------------
    # SAFE PATCH POSITION
    # ---------------------------------------------

    patch_size = 400

    row = min(2000, max(0, H - patch_size - 1))
    col = min(2000, max(0, W - patch_size - 1))

    # ---------------------------------------------
    # PATCHES
    # ---------------------------------------------

    img_patch = img_clean[
        row:row + patch_size,
        col:col + patch_size
    ]

    mask_patch = masks[
        row:row + patch_size,
        col:col + patch_size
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
        [img_patch_norm] * 3
    )

    overlay_patch[bound_patch] = [255, 0, 0]

    # =====================================================
    # FIGURE
    # =====================================================

    fig, axes = plt.subplots(
        1,
        3,
        figsize=(15, 5),
        dpi=300
    )

    # ---------------------------------------------
    # RAW
    # ---------------------------------------------

    axes[0].imshow(
        img_patch,
        cmap="gray"
    )

    axes[0].set_title(
        "A) Raw Signal"
    )

    axes[0].axis("off")

    # ---------------------------------------------
    # SEGMENTATION
    # ---------------------------------------------

    axes[1].imshow(
        mask_patch,
        cmap="nipy_spectral"
    )

    axes[1].set_title(
        "B) Segmentation"
    )

    axes[1].axis("off")

    # ---------------------------------------------
    # OVERLAY
    # ---------------------------------------------

    axes[2].imshow(
        overlay_patch
    )

    axes[2].set_title(
        "C) Boundaries"
    )

    axes[2].axis("off")

    plt.tight_layout()

    plt.savefig(
        f"{args.output_dir}/segmentation_thesis_figure.png",
        dpi=300,
        bbox_inches="tight"
    )

    plt.close()

    # =====================================================
    # METADATA TXT
    # =====================================================

    with open(
        f"{args.output_dir}/segmentation_metadata.txt",
        "w"
    ) as f:

        f.write(
            "Spatial segmentation completed\n"
        )

        f.write(
            f"Image shape: {img_clean.shape}\n"
        )

        f.write(
            f"Total segmented objects: "
            f"{len(np.unique(masks)) - 1}\n"
        )

    # =====================================================
    # CLEANUP
    # =====================================================

    del img_clean
    del masks
    del overlay

    gc.collect()

    print("\nSEGMENTATION EXPORT COMPLETE")

# =====================================================
# ENTRY
# =====================================================

if __name__ == "__main__":
    main()