#!/usr/bin/env python3

import argparse
import tifffile as tiff
import numpy as np
import cv2
import gc
import os
import warnings

warnings.filterwarnings("ignore")

def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--input_tiff",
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
    # LOAD TIFF
    # =====================================================

    print("Loading TIFF image...")

    img = tiff.imread(
        args.input_tiff
    )

    print(f"Original shape: {img.shape}")
    print(f"Original dtype: {img.dtype}")

    # =====================================================
    # VALIDATE IMAGE
    # =====================================================

    if img is None:

        raise ValueError(
            "Failed to load TIFF image"
        )

    if img.size == 0:

        raise ValueError(
            "Input TIFF image is empty"
        )

    # =====================================================
    # RGB → GRAYSCALE
    # =====================================================

    if len(img.shape) == 3:

        print("Converting RGB image to grayscale...")

        if img.shape[-1] == 3:

            gray = cv2.cvtColor(
                img,
                cv2.COLOR_RGB2GRAY
            )

        elif img.shape[-1] == 4:

            gray = cv2.cvtColor(
                img,
                cv2.COLOR_RGBA2GRAY
            )

        else:

            raise ValueError(
                "Unsupported channel format"
            )

    else:

        gray = img

    del img
    gc.collect()

    print(f"Gray image shape: {gray.shape}")

    # =====================================================
    # SAVE RAW IMAGE
    # =====================================================

    raw_out = (
        f"{args.output_dir}/"
        "gray_raw.npy"
    )

    np.save(
        raw_out,
        gray
    )

    print(f"Saved raw grayscale: {raw_out}")

    # =====================================================
    # FLOAT32 CONVERSION
    # =====================================================

    img_float = gray.astype(
        np.float32
    )

    del gray
    gc.collect()

    # =====================================================
    # DENOISE
    # =====================================================

    print("Applying Gaussian blur...")

    img_float = cv2.GaussianBlur(
        img_float,
        (3, 3),
        0
    )

    # =====================================================
    # NORMALIZATION
    # =====================================================

    print("Normalizing image...")

    img_float = cv2.normalize(
        img_float,
        None,
        0,
        255,
        cv2.NORM_MINMAX
    )

    clean_img = img_float.astype(
        np.uint8
    )

    del img_float
    gc.collect()

    # =====================================================
    # SAVE CLEAN IMAGE
    # =====================================================

    clean_out = (
        f"{args.output_dir}/"
        "img_fidelity_clean.npy"
    )

    np.save(
        clean_out,
        clean_img
    )

    print(f"Saved cleaned image: {clean_out}")

    # =====================================================
    # QC METRICS
    # =====================================================

    with open(
        f"{args.output_dir}/preprocess_summary.txt",
        "w"
    ) as f:

        f.write(
            f"Image shape: {clean_img.shape}\n"
        )

        f.write(
            f"Image dtype: {clean_img.dtype}\n"
        )

        f.write(
            f"Min intensity: {clean_img.min()}\n"
        )

        f.write(
            f"Max intensity: {clean_img.max()}\n"
        )

        f.write(
            f"Mean intensity: "
            f"{clean_img.mean():.2f}\n"
        )

    print("TIFF PREPROCESS COMPLETE")

if __name__ == "__main__":
    main()