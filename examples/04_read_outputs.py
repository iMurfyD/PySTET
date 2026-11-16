"""Summarize every STET output file in a folder using pystet.io.

    python 04_read_outputs.py [OUTPUT_DIR]

Defaults to examples/output/01_single_field_line (run 01 first). Never
calls STET itself, so it is fast and safe to run on any output folder.
"""
import glob
import os
import sys

import numpy as np

import pystet.io
from _common import default_out_dir


def describe(path):
    frames = pystet.io.read_frames(path)
    out = frames[-1]
    shape = " x ".join(f"{n} {name}" for n, name in
                       zip(out.grid_shape, out.coord_names))
    print(f"\n{os.path.basename(path)}  '{out.title}'")
    print(f"  frames={len(frames)}  step={out.step}  time={out.time:g} s  "
          f"grid: {shape}  params={out.params}")
    for name in out.var_names:
        values = out.variables[name]
        finite = np.isfinite(values)
        if finite.any():
            lo, hi = values[finite].min(), values[finite].max()
            rng = f"[{lo: .3e}, {hi: .3e}]"
        else:
            rng = "[no finite values]"
        note = "" if finite.all() else f"  ({(~finite).sum()} non-finite)"
        print(f"    {name:26s} {rng}{note}")


def main():
    out_dir = (sys.argv[1] if len(sys.argv) > 1
               else default_out_dir("01_single_field_line"))
    paths = sorted(glob.glob(os.path.join(out_dir, "*.out")))
    if not paths:
        sys.exit(f"no .out files in {out_dir}; run 01_single_field_line.py "
                 "first or pass a folder")
    for path in paths:
        describe(path)

    # The same data as a table, for anything pandas-shaped.
    try:
        one = pystet.io.read_stet_output(
            next(p for p in paths if "STET_1D" in os.path.basename(p)))
        print("\nSTET_1D as a DataFrame:\n",
              one.to_dataframe()[["S", "Ne[/cc]", "Nse[/cc]",
                                  "IonRate[/cm3/s]"]].head())
    except (ImportError, StopIteration):
        pass


if __name__ == "__main__":
    main()
