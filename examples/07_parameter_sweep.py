"""Sweep F10.7 by running STET once per value in its own process.

    python 07_parameter_sweep.py --f107 70 150 220 [--show]

pystet.init() can only run once per process, so changing an init()
input (solar flux, Ap, time, field lines) means starting a new process.
This launches 01_single_field_line.py for each value, one at a time
(~40 s each). Do not run them in parallel: pystet works inside its
install directory while STET runs, so concurrent runs share one
scratch folder and overwrite each other's files.
"""
import argparse
import os
import subprocess
import sys

import pystet.io
from _common import EXAMPLES_DIR, default_out_dir, find_output


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("--f107", type=float, nargs="+", default=[70.0, 150.0, 220.0])
    p.add_argument("--L", type=float, default=4.0)
    p.add_argument("--out-dir", default=default_out_dir("07_parameter_sweep"))
    p.add_argument("--show", action="store_true", help="open a plot window")
    args = p.parse_args()

    runner = os.path.join(EXAMPLES_DIR, "01_single_field_line.py")
    results = {}
    for f107 in args.f107:
        run_dir = os.path.join(args.out_dir, f"f107_{f107:g}")
        print(f"F10.7={f107:g} -> {run_dir}", flush=True)
        proc = subprocess.run(
            [sys.executable, runner, "--L", str(args.L), "--f107", str(f107),
             "--out-dir", run_dir],
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        # A Fortran error (CON_stop) can exit with code 0, so check for the
        # output file rather than trusting the return code.
        try:
            results[f107] = pystet.io.read_stet_output(
                find_output(run_dir, "STET_1D_iLine"))
        except FileNotFoundError:
            print(proc.stdout[-3000:])
            sys.exit(f"run with F10.7={f107:g} failed")

    import matplotlib
    if not args.show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 1, figsize=(8, 7), sharex=True)
    for f107, out in results.items():
        axes[0].plot(out["S"], out["Nse[/cc]"], label=f"F10.7={f107:g}")
        axes[1].plot(out["S"], out["IonRate[/cm3/s]"], label=f"F10.7={f107:g}")
    axes[0].set_ylabel("Suprathermal $N_{se}$ [cm$^{-3}$]")
    axes[1].set_ylabel("Ionization rate\n[cm$^{-3}$ s$^{-1}$]")
    axes[1].set_xlabel("Distance along field line $S$ [planet radii]")
    for ax in axes:
        ax.set_yscale("log")
        ax.legend()
        ax.grid(True, which="both", ls="--", alpha=0.5)
    axes[0].set_title(f"Solar flux sweep, L={args.L:g}")
    fig.tight_layout()
    png = os.path.join(args.out_dir, "f107_sweep.png")
    fig.savefig(png, dpi=150)
    print(f"Saved {png}")

    print("\n F10.7   max Nse [/cc]   max IonRate [/cm3/s]")
    for f107, out in results.items():
        print(f"{f107:6g}   {out['Nse[/cc]'].max():12.3e}   "
              f"{out['IonRate[/cm3/s]'].max():12.3e}")
    if args.show:
        plt.show()


if __name__ == "__main__":
    main()
