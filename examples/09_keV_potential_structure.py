"""Run STET with a ~1 keV field-aligned potential structure, on an energy
grid sized to actually hold suprathermal electrons above that barrier, and
plot the resulting E||, potential-energy and Nse profiles.

    python 09_keV_potential_structure.py
    python 09_keV_potential_structure.py --target-pot 500 --margin 500

VERIFIED (2026-11-23): the default --target-pot 1000 configuration (peak
E|| ~4e-4 V/m, width 1000 km, n_energy=1298, energy_max=1300.5) runs to
completion on this build and produces fully finite output throughout
(STET_1D, background, ephotoprod, OmniIono1/2, Fluxes -- no NaN/Inf in any
of them), with Pot[eV] reaching a plateau of ~839 eV (the shortfall from
the 1000 eV target matches the known overestimate in the sizing formula
below plus the grid-spacing/Gaussian-sampling effect noted in
KNOWN_ISSUES.md issue 4's follow-up). See examples/output/
09_keV_potential_structure/ for the resulting STET_profiles.png,
STET_spectra.png and keV_potential_structure.png. This is still well into
the "auroral arc" scale that KNOWN_ISSUES.md issue 4's follow-up had
previously found to fail to converge at a *narrower* 300 km width and
--epar-peak=1e-4 (close to this script's own default field strength) --
so convergence here is not guaranteed for other --target-pot/--epar-width
combinations, only confirmed for the current default. Run time was not
timed precisely this session, but expect well over an hour: run time
scales roughly with nEnergy (KNOWN_ISSUES.md issue 4's "Performance
note"), and this script's default energy grid is ~4x wider than
08_potential_structure.py's. Watch stdout for "No convergence" or a NaN
cascade if you change the parameters (process exit code 1, no Python
exception -- see CLAUDE.md's "Fortran errors kill the process").

Physical basis: see 08_potential_structure.py's docstring (Chiu & Schulz
1978; Liemohn et al. 1997). The difference here is scale: 08's default
field-aligned structure gives a ~1 eV potential drop, deliberately kept
inside STET's default 2-300 eV energy grid. This script targets a
kV-scale drop instead, which only makes physical sense if the energy grid
is widened to match -- otherwise every suprathermal electron would need
more total energy than the grid can represent just to reach the top of
the barrier, before any kinetic energy is left for transport. The energy
grid is widened with pystet.init()'s n_energy/energy_max/delta_e
(src/pystet/__init__.py), following the "energy grid for precipitation"
(nEnergy=999, EnergyMax=1000.5) that was commented out as an alternative
in fortran_src/stet_init.f90 before those became configurable.

Sizing the fields:
- calc_potential (fortran_src/ModGrid.f90) integrates -E|| along the field
  line from the ionosphere to give the potential-energy profile in eV; for
  a Gaussian E|| of peak magnitude `epar_peak` [V/m] and 1-sigma width
  `epar_width` [cm], the total drop across the structure is approximately
  epar_peak * epar_width[m] * sqrt(2*pi) volts (eV, numerically, for a
  singly-charged electron) -- confirmed against 08's own default (1e-6
  V/m, 300 km -> ~0.75 eV, matching the ~0.75-1 eV KNOWN_ISSUES.md
  reports). --epar-peak is back-solved from --target-pot using this
  formula unless given explicitly.
- Sizing the grid: the energy grid must reach somewhat above --target-pot
  so there is a margin of kinetic energy for electrons that do cross the
  barrier (see set_energy_bounds, ModGrid.f90, which excludes energy bins
  that can't overcome |DeltaPot_IC|+KineticEnergyMin at a given altitude).
  --margin [eV] controls that headroom; energy_max = target_pot + margin,
  with the original grid's 1 eV steps and ~1.5 eV minimum kept fixed.

Outputs go to examples/output/09_keV_potential_structure/ unless
--out-dir is given.
"""
import argparse
import glob
import math
import os

import numpy as np

import pystet
from _common import default_out_dir, lat_from_L

#: fortran_src/ModGrid.f90's calc_energy_grid, 'ConstDE' case: with
#: DeltaE=1.0, EnergyMin = EnergyMax - nEnergy*DeltaE is pinned at 1.5 eV
#: in the original hardcoded grid; reproduce that here when widening it.
_ENERGY_MIN_EV = 1.5


def epar_peak_for_target_potential(target_pot_ev, epar_width_cm):
    """Peak field [V/m] of a Gaussian E|| structure of 1-sigma width
    `epar_width_cm` [cm] whose total line-integrated potential drop is
    approximately `target_pot_ev` eV. See calc_potential (ModGrid.f90)
    and this script's docstring for the derivation and its limits (the
    full Gaussian integral is a slight overestimate of what calc_potential
    actually captures, which truncates at the field line's ends)."""
    width_m = epar_width_cm / 100.0
    return target_pot_ev / (width_m * math.sqrt(2.0 * math.pi))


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
    p.add_argument("--target-pot", type=float, default=1000.0,
                   help="approximate target potential drop [eV] (default "
                        "1000, i.e. 1 keV); sets --epar-peak and the "
                        "energy grid's upper end unless overridden")
    p.add_argument("--epar-peak", type=float, default=None,
                   help="peak field-aligned E [V/m]; default: back-solved "
                        "from --target-pot and --epar-width")
    p.add_argument("--epar-alt", type=float, default=1e8,
                   help="altitude of the structure's center above the "
                        "ionosphere [cm] (default 1e8, i.e. 1000 km)")
    p.add_argument("--epar-width", type=float, default=1e8,
                   help="1-sigma width of the structure [cm] (default "
                        "1e8, i.e. 1000 km -- wider than "
                        "08_potential_structure.py's 300 km default, to "
                        "keep --epar-peak as small as possible for a "
                        "given --target-pot)")
    p.add_argument("--margin", type=float, default=300.0,
                   help="energy headroom above --target-pot to keep in "
                        "the grid [eV] (default 300, matching the "
                        "original 2-300 eV photoelectron range)")
    p.add_argument("--out-dir",
                   default=default_out_dir("09_keV_potential_structure"))
    p.add_argument("--show", action="store_true", help="open a plot window")
    args = p.parse_args()

    epar_peak = args.epar_peak
    if epar_peak is None:
        epar_peak = epar_peak_for_target_potential(
            args.target_pot, args.epar_width)

    energy_max = args.target_pot + args.margin
    n_energy = round(energy_max - _ENERGY_MIN_EV)

    lat = lat_from_L(args.L)
    coord = np.array([[lat, args.lon]], dtype=np.float32, order="F")
    ap = np.full(7, args.ap, dtype=np.float32)
    f107a = args.f107 if args.f107a is None else args.f107a

    print(f"L={args.L} -> footpoint latitude {lat:.3f} deg, "
          f"F10.7={args.f107}, Ap={args.ap}")
    print(f"Target potential drop ~{args.target_pot:.0f} eV -> "
          f"epar_peak={epar_peak:.3g} V/m, width={args.epar_width / 1e5:.0f} km, "
          f"centered {args.epar_alt / 1e5:.0f} km above the ionosphere")
    print(f"Energy grid widened to cover it: n_energy={n_energy}, "
          f"energy_max={energy_max:.1f} eV (default is 299, 300.5 eV)")
    print("WARNING: this field strength is comparable to the 1e-4 V/m "
          "value KNOWN_ISSUES.md issue 4 reports as failing to converge "
          "at the default (smaller) width -- this configuration is "
          "UNVERIFIED. It may take well over an hour, or stop early with "
          "'No convergence' / a NaN cascade. See this script's docstring.")

    pystet.init(coord, ap, args.f107, f107a, args.time,
                doincludepotentialin=True,
                epar_peak=epar_peak, epar_alt=args.epar_alt,
                epar_width=args.epar_width,
                n_energy=n_energy, energy_max=energy_max,
                out_dir=args.out_dir)
    pystet.run(1, isopen=False, docouplepwom=False, out_dir=args.out_dir)

    path = glob.glob(os.path.join(args.out_dir, "STET_1D_iLine*.out"))[0]
    out = pystet.io.read_stet_output(path)

    import matplotlib
    if not args.show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig = plot_potential_structure(
        out, f"~{args.target_pot:.0f} eV field-aligned potential "
             f"({os.path.basename(path)})")
    png = os.path.join(args.out_dir, "keV_potential_structure.png")
    fig.savefig(png, dpi=150)
    print(f"Saved {png}")
    if args.show:
        plt.show()


if __name__ == "__main__":
    main()
