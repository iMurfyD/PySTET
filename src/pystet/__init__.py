import os
import sys
import contextlib
import glob
import shutil

import numpy as np

# --- Windows DLL Resolution Fix ---
# PYSTET_DLL_DIR (if set) points at the folder holding msmpi.dll and
# libgfortran-5.dll; otherwise fall back to the usual MSYS2 locations.
if sys.platform == "win32":
    ucrt64_bin = r"C:\msys64\ucrt64\bin"
    custom_ucrt64_bin = r"C:\Users\idesjard\msys2\ucrt64\bin"
    env_dll_dir = os.environ.get("PYSTET_DLL_DIR")

    if env_dll_dir and os.path.exists(env_dll_dir):
        os.add_dll_directory(env_dll_dir)
    elif os.path.exists(custom_ucrt64_bin):
        os.add_dll_directory(custom_ucrt64_bin)
    elif os.path.exists(ucrt64_bin):
        os.add_dll_directory(ucrt64_bin)
# ----------------------------------

from . import _stet_core
from . import io

__version__ = "0.1.0"

# Number of field lines passed to init(), or None before init() is called.
# Mirrors the Fortran-side guards so misuse raises a catchable Python
# exception instead of CON_stop killing the whole process.
_nline = None

@contextlib.contextmanager
def _bundled_data_dir(out_dir=None):
    """
    Temporarily changes the working directory to the package installation path
    so STET can find the PW/ data. Once finished, it moves any generated
    .out files to `out_dir` (defaults to the user's original execution directory).
    """
    current_dir = os.getcwd()

    # Resolve the absolute path of the destination BEFORE we change directories
    if out_dir is not None:
        dest_dir = os.path.abspath(out_dir)
        os.makedirs(dest_dir, exist_ok=True) # Create the folder if it doesn't exist
    else:
        dest_dir = current_dir

    pkg_dir = os.path.dirname(os.path.abspath(__file__))
    os.chdir(pkg_dir)
    try:
        yield
    finally:
        # Move all generated .out files to the chosen destination
        for out_file in glob.glob("*.out"):
            dest = os.path.join(dest_dir, out_file)
            shutil.move(out_file, dest)

        # Switch back to the user's original directory
        os.chdir(current_dir)

def _as_coord_array(coord_id):
    """Coerce coordinates to the (nLine, 2) float32 Fortran-ordered array
    f2py expects; a single (lat, lon) pair is accepted as one line."""
    coord = np.asarray(coord_id, dtype=np.float32)
    if coord.ndim == 1 and coord.shape == (2,):
        coord = coord.reshape(1, 2)
    if coord.ndim != 2 or coord.shape[1] != 2 or coord.shape[0] < 1:
        raise ValueError(
            "coord_id must have shape (nLine, 2) of [lat, lon] in degrees, "
            f"got shape {coord.shape}")
    return np.asfortranarray(coord)

def _as_line_array(value, nline, name):
    """Coerce a per-line potential-structure parameter to a float32 array
    of length `nline`; a scalar is broadcast to every line."""
    arr = np.asarray(value, dtype=np.float32).ravel()
    if arr.shape == (1,):
        arr = np.full(nline, arr[0], dtype=np.float32)
    if arr.shape != (nline,):
        raise ValueError(
            f"{name} must be a scalar or have {nline} elements (one per "
            f"line), got shape {arr.shape}")
    return np.asfortranarray(arr)

def init(coord_id, ap_i, f107, f107a, time, nameplanet="EARTH",
         doincludepotentialin=False, epar_peak=None, epar_alt=None,
         epar_width=None, out_dir=None):
    """Initialize STET for the field lines in `coord_id`.

    May only be called once per process (the Fortran state cannot be reset).

    `epar_peak`, `epar_alt`, `epar_width` optionally define a Gaussian
    field-aligned potential structure (a simplified auroral acceleration
    region / double layer, per Chiu & Schulz 1978 and Ergun et al. 2000):
    a parallel E-field of peak magnitude `epar_peak` [V/m], centered
    `epar_alt` [cm] above the top of the ionosphere, with 1-sigma width
    `epar_width` [cm]. Each may be a scalar (applied to every line) or an
    array with one value per line. They are ignored unless
    `doincludepotentialin=True`; leaving them at the default (None) with
    the potential on reproduces the old all-zero E-field.
    """
    global _nline
    if _nline is not None:
        raise RuntimeError(
            "pystet.init() has already been called in this process; STET "
            "cannot be re-initialized. Start a new process for a new setup.")
    coord = _as_coord_array(coord_id)
    ap = np.asarray(ap_i, dtype=np.float32).ravel()
    if ap.shape != (7,):
        raise ValueError(f"ap_i must have 7 elements, got {ap.size}")
    nline = coord.shape[0]

    kwargs = dict(nameplanet=nameplanet,
                  doincludepotentialin=doincludepotentialin)
    if epar_peak is not None or epar_alt is not None or epar_width is not None:
        if epar_peak is None or epar_alt is None or epar_width is None:
            raise ValueError(
                "epar_peak, epar_alt and epar_width must be given together")
        kwargs["eparpeakin_i"] = _as_line_array(epar_peak, nline, "epar_peak")
        kwargs["eparaltin_i"] = _as_line_array(epar_alt, nline, "epar_alt")
        kwargs["eparwidthin_i"] = _as_line_array(epar_width, nline, "epar_width")

    with _bundled_data_dir(out_dir=out_dir):
        _stet_core.stet.init(coord, ap, f107, f107a, time, **kwargs)
    _nline = nline

def run(iline, isopen=False, docouplepwom=False, out_dir=None):
    """Run STET to steady state on field line `iline` (1-based)."""
    if _nline is None:
        raise RuntimeError("pystet.run() called before pystet.init()")
    if not 1 <= int(iline) <= _nline:
        raise ValueError(
            f"iline must be between 1 and {_nline} (1-based), got {iline}")
    with _bundled_data_dir(out_dir=out_dir):
        _stet_core.stet.run(int(iline), isopen, docouplepwom)
