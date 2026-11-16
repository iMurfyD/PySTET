"""Initialize several field lines at once, then run each one.

    python 02_multiple_lines.py --L 3 4 6

All lines must be passed to the single pystet.init() call; pystet.run(i)
then solves line i (1-based). Each line takes ~40 s. Every line writes its
own STET_1D/Fluxes/OmniIono files, but StatePlot.out has no line number,
so each line's run gets its own subfolder to keep them apart.
"""
import argparse
import os

import numpy as np

import pystet
from _common import default_out_dir, find_output, lat_from_L


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("--L", type=float, nargs="+", default=[3.0, 4.0, 6.0])
    p.add_argument("--f107", type=float, default=60.0)
    p.add_argument("--ap", type=float, default=4.0)
    p.add_argument("--out-dir", default=default_out_dir("02_multiple_lines"))
    args = p.parse_args()

    coords = np.array([[lat_from_L(L), 0.0] for L in args.L],
                      dtype=np.float32, order="F")
    print("Field lines (lat, lon):")
    for L, (lat, lon) in zip(args.L, coords):
        print(f"  L={L:<5} {lat:7.3f} {lon:6.1f}")

    pystet.init(coords, np.full(7, args.ap, dtype=np.float32),
                args.f107, args.f107, 43200.0, out_dir=args.out_dir)

    for iline, L in enumerate(args.L, start=1):
        line_dir = os.path.join(args.out_dir, f"line{iline}_L{L:g}")
        print(f"\nRunning line {iline} (L={L}) -> {line_dir}")
        pystet.run(iline, isopen=False, docouplepwom=False, out_dir=line_dir)

    print("\nPeak suprathermal electron density per line:")
    for iline, L in enumerate(args.L, start=1):
        line_dir = os.path.join(args.out_dir, f"line{iline}_L{L:g}")
        out = pystet.io.read_stet_output(find_output(line_dir, "STET_1D_iLine"))
        nse = out["Nse[/cc]"]
        print(f"  L={L:<5} max Nse = {nse.max():.3e} /cc  "
              f"(file {os.path.basename(out.path)})")


if __name__ == "__main__":
    main()
