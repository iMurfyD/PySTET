"""Regenerate tests/data/baseline_L4.npz from a fresh STET run.

    python tests/make_baseline.py               # run STET, then save
    python tests/make_baseline.py OUTPUT_DIR    # save from an existing run

Only regenerate after checking a change in results is intended. The
baseline excludes the STET_1D columns listed in SUSPECT_1D below.
"""
import os
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from conftest import (BASELINE, REFERENCE_CASE, _load_from_source,  # noqa: E402
                      reference_script, run_stet)

# STET_1D columns affected by test_reference.TestKnownBuildIssues.
# PYSTET CHANGE: all four were dropped from this set once the fortran_src
# fixes for KNOWN_ISSUES.md #1-3 (zero-initializing DeltaPot_IC and
# iLineGlobal_I in ModGrid.f90, and the KE1 fallback in ModSeState.f90)
# made them finite/deterministic. Kept as an empty set, rather than removed,
# so this is still the one place to list a column if a future build issue
# needs to be excluded from the regression baseline again.
SUSPECT_1D = set()

FILES = {
    "1d": "STET_1D_iLine*.out",
    "background": "background_iLine*.out",
    "ephotoprod": "ephotoprod_iLine*.out",
    "iono1": "OmniIono1_*.out",
    "iono2": "OmniIono2_*.out",
    "fluxes": "Fluxes_*.out",
}


def collect(outputs):
    """Flatten the regression-checked arrays of `outputs` (as produced by
    the conftest.reference_outputs fixture) into a {key: float32 array}."""
    arrays = {}
    for kind in FILES:
        out = outputs[kind]
        for name in out.coord_names:
            grid = out.coords[name]
            # 2D coords are constant along the other axis; keep one slice.
            arrays[f"{kind}/{name}"] = (grid if grid.ndim == 1 else
                                        grid[:, 0] if name == "E[eV]" else
                                        grid[0, :])
        for name in out.var_names:
            if kind == "1d" and name in SUSPECT_1D:
                continue
            if kind == "fluxes" and name != "Omni[cm-3eV-1s-1]":
                continue  # up/down are covered by the iono files
            arrays[f"{kind}/{name}"] = out.variables[name]
    return {k: np.asarray(v, dtype=np.float32) for k, v in arrays.items()}


def load_outputs(out_dir):
    import glob
    stet_io = _load_from_source("pystet_src_io", "io.py")
    outputs = {}
    for kind, pattern in FILES.items():
        matches = sorted(glob.glob(os.path.join(out_dir, pattern)))
        if not matches:
            sys.exit(f"no {pattern} in {out_dir}")
        outputs[kind] = stet_io.read_stet_output(matches[0])
    return outputs


def main(argv):
    if len(argv) > 1:
        out_dir = argv[1]
    else:
        work = tempfile.mkdtemp(prefix="pystet_baseline_")
        out_dir = os.path.join(work, "output")
        print(f"Running reference case in {work} ...")
        proc = run_stet(reference_script(out_dir), work)
        if "PYSTET_RUN_COMPLETE" not in proc.stdout:
            sys.exit("STET run failed:\n" + proc.stdout[-4000:])

    arrays = collect(load_outputs(out_dir))
    arrays.update({f"case/{k}": np.float64(v)
                   for k, v in REFERENCE_CASE.items()})
    os.makedirs(os.path.dirname(BASELINE), exist_ok=True)
    np.savez_compressed(BASELINE, **arrays)
    print(f"Wrote {len(arrays)} arrays to {BASELINE} "
          f"({os.path.getsize(BASELINE) / 1024:.0f} KiB)")


if __name__ == "__main__":
    main(sys.argv)
