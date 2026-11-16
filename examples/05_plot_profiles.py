"""Plot density, ionization rate and flux profiles along the field line.

    python 05_plot_profiles.py [OUTPUT_DIR] [--show]

Reads STET_1D_iLine*.out from OUTPUT_DIR (default: the output of
01_single_field_line.py) and saves STET_profiles.png next to it.
"""
import argparse
import os

import pystet.io
from _common import default_out_dir, find_output


def plot_profiles(out, title):
    import matplotlib.pyplot as plt

    S = out["S"]
    fig, axes = plt.subplots(3, 1, figsize=(8, 10), sharex=True)

    # Densities span many orders of magnitude, hence the log scale.
    axes[0].plot(S, out["Ne[/cc]"], label="Thermal $N_e$", color="black",
                 lw=2)
    axes[0].plot(S, out["Nse[/cc]"], label="Suprathermal $N_{se}$",
                 color="tab:red", lw=2)
    axes[0].set_yscale("log")
    axes[0].set_ylabel("Density [cm$^{-3}$]")
    axes[0].legend()
    axes[0].set_title(title)

    axes[1].plot(S, out["IonRate[/cm3/s]"], color="tab:blue", lw=2)
    axes[1].set_yscale("log")
    axes[1].set_ylabel("Ionization rate\n[cm$^{-3}$ s$^{-1}$]")

    # Flux changes sign (up in one hemisphere, down in the other).
    axes[2].plot(S, out["Fse[/cm2/s]"], color="tab:green", lw=2)
    axes[2].set_yscale("symlog", linthresh=1e3)
    axes[2].set_ylabel("Suprathermal flux\n[cm$^{-2}$ s$^{-1}$]")
    axes[2].set_xlabel("Distance along field line $S$ [planet radii]")

    for ax in axes:
        ax.grid(True, which="both", ls="--", alpha=0.5)
    fig.tight_layout()
    return fig


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("out_dir", nargs="?",
                   default=default_out_dir("01_single_field_line"))
    p.add_argument("--show", action="store_true", help="open a plot window")
    args = p.parse_args()

    import matplotlib
    if not args.show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    path = find_output(args.out_dir, "STET_1D_iLine")
    out = pystet.io.read_stet_output(path)
    fig = plot_profiles(out, f"STET 1D profiles ({os.path.basename(path)})")
    png = os.path.join(args.out_dir, "STET_profiles.png")
    fig.savefig(png, dpi=150)
    print(f"Saved {png}")
    if args.show:
        plt.show()


if __name__ == "__main__":
    main()
