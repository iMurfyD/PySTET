"""Run STET on one dipole field line and list the files it writes.

    python 01_single_field_line.py                  # L=4, quiet, local noon
    python 01_single_field_line.py --L 6 --f107 150 --ap 15 --open

Takes ~40 s. Outputs go to examples/output/01_single_field_line/ unless
--out-dir is given. Each run of this script is a separate process, which
is required: pystet.init() can only be called once per process.
"""
import argparse
import os

import numpy as np

import pystet
from _common import default_out_dir, lat_from_L


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("--L", type=float, default=4.0,
                   help="dipole L-shell of the field line (default 4)")
    p.add_argument("--lon", type=float, default=0.0,
                   help="footpoint magnetic longitude [deg] (default 0)")
    p.add_argument("--f107", type=float, default=60.0,
                   help="daily F10.7 solar flux (default 60)")
    p.add_argument("--f107a", type=float, default=None,
                   help="81-day mean F10.7 (default: same as --f107)")
    p.add_argument("--ap", type=float, default=4.0,
                   help="Ap index, used for all 7 MSIS Ap slots (default 4)")
    p.add_argument("--time", type=float, default=43200.0,
                   help="time [s] (default 43200, i.e. 12 h)")
    p.add_argument("--open", action="store_true",
                   help="treat the line as open (only the first footpoint "
                        "is an ionosphere)")
    p.add_argument("--out-dir", default=default_out_dir("01_single_field_line"))
    args = p.parse_args()

    lat = lat_from_L(args.L)
    coord = np.array([[lat, args.lon]], dtype=np.float32, order="F")
    ap = np.full(7, args.ap, dtype=np.float32)
    f107a = args.f107 if args.f107a is None else args.f107a

    print(f"L={args.L} -> footpoint latitude {lat:.3f} deg, "
          f"F10.7={args.f107}, Ap={args.ap}, open={args.open}")
    pystet.init(coord, ap, args.f107, f107a, args.time, out_dir=args.out_dir)
    pystet.run(1, isopen=args.open, docouplepwom=False, out_dir=args.out_dir)

    print(f"\nOutputs in {args.out_dir}:")
    for name in sorted(os.listdir(args.out_dir)):
        size = os.path.getsize(os.path.join(args.out_dir, name))
        print(f"  {name:28s} {size / 1024:8.0f} KiB")


if __name__ == "__main__":
    main()
