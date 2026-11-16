"""Plot density, ionization rate and suprathermal flux from a STET_1D output.

    python plot_stet.py [OUT_DIR] [--show] [-o OUTPUT.png]

Reads STET_1D_iLine*.out from OUT_DIR (default: the output of
01_single_field_line.py) and saves a 3-panel profile plot next to it.
Works with the output/ folder of any example that produces a STET_1D
file (01, 02, 03, 07, 08, ...).
"""
import argparse
import os

import pandas as pd
import matplotlib.pyplot as plt

from _common import default_out_dir, find_output


def load_stet_1d(filename):
    """Parses a STET_1D_iLine*.out file into a Pandas DataFrame."""
    if not os.path.exists(filename):
        raise FileNotFoundError(f"Could not find {filename}")

    header_line = 0
    columns = []

    # 1. Scan the file to find the column headers
    with open(filename, 'r') as f:
        for i, line in enumerate(f):
            if line.startswith('S Pot[eV]'):
                header_line = i
                # The header string has 13 words, but there are only 11 data columns.
                # We slice the first 11 to match the data exactly.
                columns = line.strip().split()[:11]
                break

    # 2. Load the data using pandas, skipping the metadata rows
    df = pd.read_csv(
        filename,
        sep=r'\s+',
        skiprows=header_line + 1,
        names=columns
    )
    return df


def plot_results(df, title):
    """Generates a 3-panel plot of key physics variables against S."""
    # Create a figure with 3 stacked subplots sharing the X-axis
    fig, axes = plt.subplots(3, 1, figsize=(8, 10), sharex=True)

    # Independent variable: S (Distance along the field line)
    S = df['S']

    # --- Panel 1: Densities ---
    # Log scale is used because Ne and Nse span many orders of magnitude
    axes[0].plot(S, df['Ne[/cc]'], label='Background $N_e$', color='black', linewidth=2)
    axes[0].plot(S, df['Nse[/cc]'], label='Suprathermal $N_{se}$', color='red', linewidth=2)
    axes[0].set_yscale('log')
    axes[0].set_ylabel('Density [cm$^{-3}$]')
    axes[0].legend()
    axes[0].grid(True, which="both", ls="--", alpha=0.5)
    axes[0].set_title(title)

    # --- Panel 2: Ionization Rate ---
    axes[1].plot(S, df['IonRate[/cm3/s]'], color='blue', linewidth=2)
    axes[1].set_yscale('log')
    axes[1].set_ylabel('Ionization Rate\n[cm$^{-3}$ s$^{-1}$]')
    axes[1].grid(True, which="both", ls="--", alpha=0.5)

    # --- Panel 3: Suprathermal Flux ---
    # We use a 'symlog' (symmetrical log) scale because flux goes negative (downward)
    axes[2].plot(S, df['Fse[/cm2/s]'], color='green', linewidth=2)
    axes[2].set_yscale('symlog', linthresh=1e3)
    axes[2].set_ylabel('Suprathermal Flux\n[cm$^{-2}$ s$^{-1}$]')
    axes[2].set_xlabel('Distance along field line $S$')
    axes[2].grid(True, which="both", ls="--", alpha=0.5)

    fig.tight_layout()
    return fig


def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("out_dir", nargs="?",
                   default=default_out_dir("01_single_field_line"),
                   help="folder containing a STET_1D_iLine*.out file "
                        "(default: %(default)s)")
    p.add_argument("-o", "--output", default=None,
                   help="output PNG path (default: STET_Profile_Plot.png "
                        "inside out_dir)")
    p.add_argument("--show", action="store_true", help="open a plot window")
    args = p.parse_args()

    filename = find_output(args.out_dir, "STET_1D_iLine")
    print(f"Loading {filename}...")
    df = load_stet_1d(filename)

    print("Generating plot...")
    fig = plot_results(df, f"STET 1D Output Profiles ({os.path.basename(filename)})")

    png = args.output or os.path.join(args.out_dir, "STET_Profile_Plot.png")
    fig.savefig(png, dpi=300)
    print(f"Plot saved as '{png}'")
    if args.show:
        plt.show()


if __name__ == "__main__":
    main()
