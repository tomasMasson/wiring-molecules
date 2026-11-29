#!/usr/bin/env python3

"""
Split a Leica .lif file into a TIFF stack for each image series.

Each output TIFF is a hyperstack with axes TZCYX and keeps the XY pixel size
and Z-step from the .lif metadata.
"""


import argparse
from pathlib import Path
import numpy as np
import tifffile
from readlif.reader import LifFile


def split_lif(lif_path: Path, out_dir: Path) -> None:
    # Load images in .lif format
    lif = LifFile(str(lif_path))
    # Create output folder
    out_dir.mkdir(parents=True, exist_ok=True)
    # Iterate over all images
    for idx, img in enumerate(lif.get_iter_image()):
        # Store the dimensions and channels number
        nz, nt, nm, nc = img.dims.z, img.dims.t, img.dims.m, img.channels
        # Get pixel size for x, y and z coordinates
        sx, sy, sz = (list(img.scale) + [None] * 3)[:3]
        for m in range(nm):
            # Build an individual image stack for each image
            stack = np.stack([
                np.stack([
                    np.stack([np.asarray(img.get_frame(z=z, t=t, c=c, m=m))
                              for c in range(nc)])
                    for z in range(nz)])
                for t in range(nt)])
            # Check that datatype is int or float
            if stack.dtype not in (np.uint8, np.uint16, np.float32):
                stack = stack.astype(np.float32)
            # Save image metadata
            metadata = {"axes": "TZCYX", "unit": "um"}
            if sz:
                metadata["spacing"] = 1.0 / sz
            # Numbered output file names
            fname = f"{idx:02d}_{img.name}"
            # For tiled images
            if nm > 1:
                fname += f"_tile{m:03d}"
            # Add output folder
            out_file = out_dir / f"{fname}.tif"
            # Write tif file for the whole stack
            tifffile.imwrite(
                out_file,
                stack,
                imagej=True,
                resolution=(sx, sy) if sx and sy else None,
                metadata=metadata
            )
            print(f" [{idx}] {img.name}  Z={nz} T={nt} C={nc}  -> {out_file.name}")


def main() -> None:
    # Command line argument parser
    parser = argparse.ArgumentParser(description="Split .lif file into single TIFF stacks.")
    parser.add_argument("path", help=".lif file or a folder containing .lif files")
    parser.add_argument("-o", "--outdir", help="Output folder")
    args = parser.parse_args()
    # Create files list
    path = Path(args.path)
    lif_files = sorted(path.glob("*.lif")) if path.is_dir() else [path]
    if not lif_files:
        raise SystemExit("No .lif files found.")
    # Process each file
    for lif_path in lif_files:
        out_dir = Path(args.outdir) / lif_path.stem if args.outdir else lif_path.with_suffix("")
        split_lif(lif_path, out_dir)


if __name__ == "__main__":
    main()
