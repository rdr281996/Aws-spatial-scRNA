#!/usr/bin/env python3

import argparse
import numpy as np
import torch
import time
import gc
import os
from cellpose import models

# =========================================================
# MAIN
# =========================================================

def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--input",
        required=True,
        help="Input preprocessed numpy image"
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
    # LOAD IMAGE
    # =====================================================

    print("Loading image...")

    img = np.load(
        args.input,
        mmap_mode="r"
    )

    H, W = img.shape

    print(f"Image shape: {H} x {W}")

    # =====================================================
    # GPU CHECK
    # =====================================================

    use_gpu = torch.cuda.is_available()

    print(f"GPU Available: {use_gpu}")

    if use_gpu:
        print(torch.cuda.get_device_name(0))

    # =====================================================
    # CELLPOSE MODEL
    # =====================================================

    model = models.CellposeModel(
        gpu=use_gpu,
        model_type="cyto2"
    )

    # =====================================================
    # TILE SETTINGS
    # =====================================================

    TILE = 1024

    OVERLAP = 64

    STRIDE = TILE - OVERLAP

    # safer batch size for AWS GPU
    BATCH_SIZE = 8 if use_gpu else 2

    print(f"TILE SIZE: {TILE}")
    print(f"BATCH SIZE: {BATCH_SIZE}")

    # =====================================================
    # TILE COORDINATES
    # =====================================================

    coords = [

        (
            y,
            x,
            min(y + TILE, H),
            min(x + TILE, W)
        )

        for y in range(0, H, STRIDE)
        for x in range(0, W, STRIDE)
    ]

    print(f"Total tiles: {len(coords)}")

    # =====================================================
    # OUTPUT MASK
    # =====================================================

    full_mask = np.zeros(
        (H, W),
        dtype=np.uint32
    )

    mask_offset = 1

    start_time = time.time()

    # =====================================================
    # TILE LOOP
    # =====================================================

    for i in range(
        0,
        len(coords),
        BATCH_SIZE
    ):

        batch_coords = coords[
            i:i+BATCH_SIZE
        ]

        batch_images = []

        # -------------------------------------------------
        # BUILD BATCH
        # -------------------------------------------------

        for (
            y,
            x,
            y2,
            x2
        ) in batch_coords:

            tile = np.asarray(
                img[y:y2, x:x2]
            ).astype(np.float32)

            # ---------------------------------------------
            # NORMALIZATION
            # ---------------------------------------------

            t_min = tile.min()

            t_max = tile.max()

            if t_max > t_min:

                tile = (
                    tile - t_min
                ) / (
                    t_max - t_min + 1e-8
                )

            batch_images.append(tile)

        # -------------------------------------------------
        # RUN CELLPOSE
        # -------------------------------------------------

        try:

            masks, flows, styles = model.eval(

                batch_images,

                diameter=30,

                channels=[0, 0],

                batch_size=BATCH_SIZE,

                flow_threshold=0.4,

                cellprob_threshold=0.0,

                normalize=False,

                resample=False
            )

        except RuntimeError as e:

            print(f"GPU ERROR: {e}")

            if use_gpu:

                torch.cuda.empty_cache()

            gc.collect()

            continue

        # -------------------------------------------------
        # MERGE TILES
        # -------------------------------------------------

        for j, m in enumerate(masks):

            y, x, y2, x2 = batch_coords[j]

            m = m.astype(np.uint32)

            if m.max() > 0:

                m[m > 0] += mask_offset

                mask_offset = m.max() + 1

                region = full_mask[
                    y:y2,
                    x:x2
                ]

                region[m > 0] = m[m > 0]

        # -------------------------------------------------
        # CLEAN MEMORY
        # -------------------------------------------------

        del batch_images
        del masks
        del flows
        del styles

        gc.collect()

        if use_gpu:

            torch.cuda.empty_cache()

        # -------------------------------------------------
        # PROGRESS
        # -------------------------------------------------

        done = min(
            i + BATCH_SIZE,
            len(coords)
        )

        percent = (
            done / len(coords)
        ) * 100

        elapsed = (
            time.time() - start_time
        ) / 60

        print(
            f"Progress: {percent:.1f}% "
            f"| Elapsed: {elapsed:.2f} min"
        )

    # =====================================================
    # SAVE
    # =====================================================

    output_path = (
        f"{args.output_dir}/masks.npy"
    )

    np.save(
        output_path,
        full_mask
    )

    # =====================================================
    # FINAL STATS
    # =====================================================

    total_cells = (
        np.unique(full_mask).shape[0] - 1
    )

    total_time = (
        time.time() - start_time
    ) / 60

    print("\nSEGMENTATION COMPLETE")
    print(f"Detected cells: {total_cells}")
    print(f"Runtime: {total_time:.2f} min")
    print(f"Saved: {output_path}")

# =========================================================
# RUN
# =========================================================

if __name__ == "__main__":

    main()