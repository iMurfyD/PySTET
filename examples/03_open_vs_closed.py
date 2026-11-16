"""Compare an open and a closed field line.

    python 03_open_vs_closed.py [--L 4] [--show]

isopen is an argument of run(), not init(), but each case still gets its
own process (via 01_single_field_line.py): running the same line twice in
one process carries state over. An open run after a closed one keeps the
closed run's Nse on the far half of the line, where a fresh open run has
none. Takes ~80 s.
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
    p.add_argument("--L", type=float, default=4.0)
    p.add_argument("--out-dir", default=default_out_dir("03_open_vs_closed"))
    p.add_argument("--show", action="store_true", help="open a plot window")
    args = p.parse_args()

    runner = os.path.join(EXAMPLES_DIR, "01_single_field_line.py")
    results = {}
    for label, extra in (("closed", []), ("open", ["--open"])):
        run_dir = os.path.join(args.out_dir, label)
        print(f"Running {label} line -> {run_dir}", flush=True)
        proc = subprocess.run(
            [sys.executable, runner, "--L", str(args.L), "--out-dir", run_dir]
            + extra, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            text=True)
        # A Fortran error (CON_stop) can exit with code 0, so check for the
        # output file rather than trusting the return code.
        try:
            results[label] = pystet.io.read_stet_output(
                find_output(run_dir, "STET_1D_iLine"))
        except FileNotFoundError:
            print(proc.stdout[-3000:])
            sys.exit(f"{label} run failed")

    import matplotlib
    if not args.show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 1, figsize=(8, 7), sharex=True)
    for label, out in results.items():
        axes[0].plot(out["S"], out["Nse[/cc]"], label=label)
        axes[1].plot(out["S"], out["Fse[/cm2/s]"], label=label)
    axes[0].set_yscale("log")
    axes[0].set_ylabel("Suprathermal $N_{se}$ [cm$^{-3}$]")
    axes[1].set_yscale("symlog", linthresh=1e3)
    axes[1].set_ylabel("Suprathermal flux $F_{se}$\n[cm$^{-2}$ s$^{-1}$]")
    axes[1].set_xlabel("Distance along field line $S$ [planet radii]")
    for ax in axes:
        ax.legend()
        ax.grid(True, which="both", ls="--", alpha=0.5)
    axes[0].set_title(f"Open vs closed field line, L={args.L:g}")
    fig.tight_layout()
    png = os.path.join(args.out_dir, "open_vs_closed.png")
    fig.savefig(png, dpi=150)
    print(f"Saved {png}")

    n = len(results["closed"]["S"])
    for label, out in results.items():
        nse = out["Nse[/cc]"]
        print(f"  {label:6s}  Nse at S/4 = {nse[n // 4]:.3e} /cc, "
              f"at 3S/4 = {nse[3 * n // 4]:.3e} /cc")
    if args.show:
        plt.show()


if __name__ == "__main__":
    main()
