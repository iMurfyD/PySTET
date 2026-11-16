"""Run STET on a field line with a Gaussian field-aligned potential
structure (a simplified auroral/topside-ionosphere acceleration region)
and plot the resulting E|| and potential-energy profiles alongside the
suprathermal electron density they reshape.

    python 08_potential_structure.py
    python 08_potential_structure.py --L 6 --epar-peak 2e-4

WARNING: doincludepotentialin=True is MUCH slower than the ~40 s baseline
of the other examples -- budget 30+ minutes. See KNOWN_ISSUES.md issue 4.
Outputs go to examples/output/08_potential_structure/ unless --out-dir is
given.

Physical basis: a localized, Gaussian-shaped parallel electric field is
the standard simplified representation of a quasi-static ionospheric or
auroral acceleration region in kinetic suprathermal-electron transport
models (Chiu & Schulz 1978, JGR 83, 629). STET's own mu0/potential-energy
grid remapping follows Liemohn et al. (1997); see KNOWN_ISSUES.md. Because
STET's suprathermal energy grid only spans 2-300 eV, the default
parameters here (peak E|| ~1 uV/m, width ~300 km, centered ~1000 km above
the ionosphere) give a total potential drop of order 1 eV -- a weak
topside-ionosphere/polar-wind-scale ambipolar structure, not a kV-scale
auroral arc (which would fall outside this model's energy range). A
stronger field (e.g. the originally intended 0.1 mV/m) makes the
potential solver fail to converge on this build; see KNOWN_ISSUES.md
issue 4.
"""
import argparse
import glob
import os

import numpy as np

import pystet
from _common import default_out_dir, lat_from_L


def plot_potential_structure(out, title):
    import matplotlib.pyplot as plt

    s = out["S"]
    fig, axes = plt.subplots(3, 1, figsize=(8, 10), sharex=True)

    axes[0].plot(s, out["E[V/m]"], color="tab:purple", lw=2)
    axes[0].set_ylabel(r"$E_\parallel$ [V/m]")
    axes[0].set_title(title)

    axes[1].plot(s, out["Pot[eV]"], color="tab:orange", lw=2)
    axes[1].set_ylabel("Potential energy [eV]")

    axes[2].plot(s, out["Nse[/cc]"], color="tab:red", lw=2)
    axes[2].set_yscale("log")
    axes[2].set_ylabel("Suprathermal $N_{se}$\n[cm$^{-3}$]")
    axes[2].set_xlabel("Distance along field line $S$ [planet radii]")

    for ax in axes:
        ax.grid(True, which="both", ls="--", alpha=0.5)
    fig.tight_layout()
    return fig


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
    p.add_argument("--epar-peak", type=float, default=1e-6,
                   help="peak field-aligned E [V/m] (default 1e-6, "
                        "i.e. 1 uV/m; see KNOWN_ISSUES.md issue 4 -- "
                        "1e-4 makes the potential solver fail to converge)")
    p.add_argument("--epar-alt", type=float, default=1e8,
                   help="altitude of the structure's center above the "
                        "ionosphere [cm] (default 1e8, i.e. 1000 km)")
    p.add_argument("--epar-width", type=float, default=3e7,
                   help="1-sigma width of the structure [cm] "
                        "(default 3e7, i.e. 300 km)")
    p.add_argument("--out-dir",
                   default=default_out_dir("08_potential_structure"))
    p.add_argument("--show", action="store_true", help="open a plot window")
    args = p.parse_args()

    lat = lat_from_L(args.L)
    coord = np.array([[lat, args.lon]], dtype=np.float32, order="F")
    ap = np.full(7, args.ap, dtype=np.float32)
    f107a = args.f107 if args.f107a is None else args.f107a

    print(f"L={args.L} -> footpoint latitude {lat:.3f} deg, "
          f"F10.7={args.f107}, Ap={args.ap}")
    print(f"Gaussian E|| structure: peak={args.epar_peak:.3g} V/m, "
          f"centered {args.epar_alt / 1e5:.0f} km above the ionosphere, "
          f"width {args.epar_width / 1e5:.0f} km")
    print("doincludepotentialin=True is MUCH slower than a non-potential "
          "run -- budget 30+ minutes (see KNOWN_ISSUES.md issue 4).")

    pystet.init(coord, ap, args.f107, f107a, args.time,
                doincludepotentialin=True,
                epar_peak=args.epar_peak, epar_alt=args.epar_alt,
                epar_width=args.epar_width, out_dir=args.out_dir)
    pystet.run(1, isopen=False, docouplepwom=False, out_dir=args.out_dir)

    path = glob.glob(os.path.join(args.out_dir, "STET_1D_iLine*.out"))[0]
    out = pystet.io.read_stet_output(path)

    import matplotlib
    if not args.show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig = plot_potential_structure(
        out, f"Gaussian field-aligned potential ({os.path.basename(path)})")
    png = os.path.join(args.out_dir, "potential_structure.png")
    fig.savefig(png, dpi=150)
    print(f"Saved {png}")
    if args.show:
        plt.show()


if __name__ == "__main__":
    main()
