"""Plot energy-altitude spectra of the ionospheric photoelectrons.

    python 06_plot_spectra.py [OUTPUT_DIR] [--show]

Left: photoelectron production (ephotoprod_iLine*.out). Right: steady-state
omnidirectional flux in the first ionosphere (OmniIono1_*.out). Saves
STET_spectra.png in OUTPUT_DIR (default: output of 01_single_field_line).
"""
import argparse
import os

import numpy as np

import pystet.io
from _common import default_out_dir, find_output


def log_panel(ax, fig, out, name, label):
    import matplotlib.colors as mcolors

    values = out[name]
    positive = values[values > 0]
    if positive.size == 0:
        ax.set_title(f"{label}\n(all zero)")
        return
    # Floor the color scale 6 decades below the peak so the tails stay visible.
    norm = mcolors.LogNorm(vmin=max(positive.min(), positive.max() * 1e-6),
                           vmax=positive.max())
    mesh = ax.pcolormesh(out["E[eV]"], out["Alt[km]"],
                         np.where(values > 0, values, np.nan),
                         norm=norm, shading="auto", cmap="viridis")
    fig.colorbar(mesh, ax=ax, label=name)
    ax.set_xscale("log")
    ax.set_xlabel("Energy [eV]")
    ax.set_title(label)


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

    prod = pystet.io.read_stet_output(
        find_output(args.out_dir, "ephotoprod_iLine"))
    iono = pystet.io.read_stet_output(find_output(args.out_dir, "OmniIono1_"))

    fig, axes = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
    log_panel(axes[0], fig, prod, "eProd1[cm-3eV-1s-1sr-1]",
              "Photoelectron production")
    log_panel(axes[1], fig, iono, "Omni[cm-3eV-1s-1]",
              "Omnidirectional flux (ionosphere 1)")
    axes[0].set_ylabel("Altitude [km]")
    fig.tight_layout()
    png = os.path.join(args.out_dir, "STET_spectra.png")
    fig.savefig(png, dpi=150)
    print(f"Saved {png}")

    # Energy spectrum at the altitude of peak total flux.
    omni = iono["Omni[cm-3eV-1s-1]"]
    i_alt = int(np.argmax(omni.sum(axis=0)))
    alt = iono["Alt[km]"][0, i_alt]
    print(f"Peak total flux at {alt:.0f} km; spectrum there:")
    for e in (5, 10, 20, 50, 100, 200):
        i_e = int(np.argmin(np.abs(iono["E[eV]"][:, 0] - e)))
        print(f"  {e:4d} eV : {omni[i_e, i_alt]:.3e} cm^-3 eV^-1 s^-1")
    if args.show:
        plt.show()


if __name__ == "__main__":
    main()
