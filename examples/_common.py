"""Small helpers shared by the numbered example scripts."""
import glob
import math
import os

EXAMPLES_DIR = os.path.dirname(os.path.abspath(__file__))


def lat_from_L(L):
    """Footpoint magnetic latitude [deg] of a dipole field line of shell L
    (cos^2(lat) = 1/L at the planet's surface)."""
    if L <= 1.0:
        raise ValueError(f"L must be > 1, got {L}")
    return math.degrees(math.acos(math.sqrt(1.0 / L)))


def default_out_dir(name):
    """examples/output/<name>, so each example keeps its own files."""
    return os.path.join(EXAMPLES_DIR, "output", name)


def find_output(out_dir, prefix):
    """Path of the single STET output in `out_dir` starting with `prefix`
    (e.g. 'STET_1D_iLine'). The line number in STET's file names is not
    always the line index (see tests/test_reference.py), so match by
    prefix rather than building the exact name."""
    matches = sorted(glob.glob(os.path.join(out_dir, prefix + "*.out")))
    if not matches:
        raise FileNotFoundError(
            f"no {prefix}*.out in {out_dir}; run an example that produces "
            "it first (e.g. 01_single_field_line.py)")
    if len(matches) > 1:
        print(f"note: several {prefix}*.out in {out_dir}, using "
              f"{os.path.basename(matches[-1])}")
    return matches[-1]
