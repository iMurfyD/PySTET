"""
Shared fixtures for the pystet test suite.

Two constraints from the Fortran core shape everything here:

* ``init()`` may only be called once per process, and
* any Fortran error calls CON_stop, which aborts the whole process (often
  with exit code 0) instead of raising.

So every test that touches the compiled extension runs STET in a fresh
subprocess (``run_stet``) and inspects its stdout and the files it wrote.
Pure-Python pieces (``pystet.io``, the ``__init__`` wrapper) are loaded
straight from ``src/`` so they can be tested without a build.

The tests must run serially (no pytest-xdist): pystet chdirs into its
install directory while STET runs, so concurrent runs share one scratch
directory and would clobber each other's .out files.
"""
import importlib.util
import os
import pathlib
import subprocess
import sys
import textwrap
import types

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC_PKG = os.path.join(ROOT, "src", "pystet")
DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
BASELINE = os.path.join(DATA_DIR, "baseline_L4.npz")

# Where the full-run fixtures (reference_run, TestPotentialStructure's
# potential_outputs) leave their .out files and a diagnostic plot, so they
# can be inspected after the test run instead of living only in pytest's
# ephemeral tmp_path. Overwritten on each run; not cleaned up automatically.
TESTS_OUTPUT_DIR = pathlib.Path(os.path.dirname(os.path.abspath(__file__))) / "output"

# The reference case used by the baseline, the smoke tests and the examples:
# a closed dipole field line at L=4, quiet conditions, local noon.
REFERENCE_CASE = dict(L=4.0, lon=0.0, ap=4.0, f107=60.0, f107a=60.0,
                      time=43200.0)

RUN_TIMEOUT = 600  # seconds; a single L=4 init+run takes ~40 s


def _load_from_source(name, filename):
    spec = importlib.util.spec_from_file_location(
        name, os.path.join(SRC_PKG, filename))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _core_available():
    try:
        import pystet  # noqa: F401
    except ImportError:
        return False
    return True


HAS_CORE = _core_available()


def pytest_collection_modifyitems(config, items):
    if HAS_CORE:
        return
    skip = pytest.mark.skip(reason="pystet._stet_core is not built/importable")
    for item in items:
        if "fortran" in item.keywords:
            item.add_marker(skip)


@pytest.fixture(scope="session")
def stet_io():
    """pystet.io loaded from the source tree (no compiled extension needed)."""
    return _load_from_source("pystet_src_io", "io.py")


class FakeStet:
    """Stand-in for ``_stet_core.stet`` that records calls and can write a
    fake .out file into the working directory it was called from."""

    def __init__(self):
        self.calls = []
        self.write_file = None
        self.raise_exc = None

    def _record(self, name, args, kwargs):
        self.calls.append((name, args, kwargs, os.getcwd()))
        if self.write_file:
            with open(self.write_file, "w") as f:
                f.write("fake\n")
        if self.raise_exc:
            raise self.raise_exc

    def init(self, *args, **kwargs):
        self._record("init", args, kwargs)

    def run(self, *args, **kwargs):
        self._record("run", args, kwargs)


@pytest.fixture
def wrapper(stet_io):
    """A fresh copy of src/pystet/__init__.py wired to a FakeStet core.

    Returns (module, fake_stet). Each test gets its own module object, so
    the once-per-process init guard starts clean.
    """
    pkg_name = "pystet_under_test"
    fake = FakeStet()
    core = types.ModuleType(pkg_name + "._stet_core")
    core.stet = fake
    saved = {k: sys.modules.get(k) for k in
             (pkg_name, pkg_name + "._stet_core", pkg_name + ".io")}
    sys.modules[pkg_name + "._stet_core"] = core
    sys.modules[pkg_name + ".io"] = stet_io

    spec = importlib.util.spec_from_file_location(
        pkg_name, os.path.join(SRC_PKG, "__init__.py"),
        submodule_search_locations=[SRC_PKG])
    module = importlib.util.module_from_spec(spec)
    sys.modules[pkg_name] = module
    spec.loader.exec_module(module)
    try:
        yield module, fake
    finally:
        for k, v in saved.items():
            if v is None:
                sys.modules.pop(k, None)
            else:
                sys.modules[k] = v


def run_stet(script, cwd, timeout=RUN_TIMEOUT):
    """Run `script` (Python source) in a fresh interpreter inside `cwd`.

    Returns the CompletedProcess with stdout and stderr merged into
    ``.stdout``. Unbuffered so Fortran/Python output interleaves in order
    and nothing is lost when CON_stop aborts the process.
    """
    path = os.path.join(cwd, "_stet_script.py")
    with open(path, "w") as f:
        f.write(textwrap.dedent(script))
    env = dict(os.environ, PYTHONUNBUFFERED="1", GFORTRAN_UNBUFFERED_ALL="1")
    return subprocess.run(
        [sys.executable, "-u", path], cwd=cwd, env=env, timeout=timeout,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)


def save_profile_plot(out_dir, out, title, potential=False,
                      png_name="STET_profiles.png"):
    """Save a diagnostic plot of one STET_1D output (density/ionization/flux,
    or E-field/potential/density for a potential-structure run) into
    ``out_dir``. Mirrors examples/05_plot_profiles.py and
    examples/08_potential_structure.py so test-run plots look like the
    example ones. Best-effort: used by fixtures, not asserted on.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    S = out["S"]
    fig, axes = plt.subplots(3, 1, figsize=(8, 10), sharex=True)

    if potential:
        axes[0].plot(S, out["E[V/m]"], color="tab:purple", lw=2)
        axes[0].set_ylabel(r"$E_\parallel$ [V/m]")
        axes[1].plot(S, out["Pot[eV]"], color="tab:orange", lw=2)
        axes[1].set_ylabel("Potential energy [eV]")
        axes[2].plot(S, out["Nse[/cc]"], color="tab:red", lw=2)
        axes[2].set_yscale("log")
        axes[2].set_ylabel("Suprathermal $N_{se}$\n[cm$^{-3}$]")
    else:
        axes[0].plot(S, out["Ne[/cc]"], label="Thermal $N_e$", color="black",
                     lw=2)
        axes[0].plot(S, out["Nse[/cc]"], label="Suprathermal $N_{se}$",
                     color="tab:red", lw=2)
        axes[0].set_yscale("log")
        axes[0].set_ylabel("Density [cm$^{-3}$]")
        axes[0].legend()
        axes[1].plot(S, out["IonRate[/cm3/s]"], color="tab:blue", lw=2)
        axes[1].set_yscale("log")
        axes[1].set_ylabel("Ionization rate\n[cm$^{-3}$ s$^{-1}$]")
        axes[2].plot(S, out["Fse[/cm2/s]"], color="tab:green", lw=2)
        axes[2].set_yscale("symlog", linthresh=1e3)

    axes[0].set_title(title)
    axes[2].set_xlabel("Distance along field line $S$ [planet radii]")
    for ax in axes:
        ax.grid(True, which="both", ls="--", alpha=0.5)
    fig.tight_layout()
    png = os.path.join(str(out_dir), png_name)
    fig.savefig(png, dpi=150)
    plt.close(fig)
    return png


def reference_script(out_dir, isopen=False):
    c = REFERENCE_CASE
    return f"""
        import math
        import numpy as np
        import pystet

        lat = math.degrees(math.acos(math.sqrt(1.0 / {c['L']})))
        coord = np.array([[lat, {c['lon']}]], dtype=np.float32, order='F')
        ap = np.full(7, {c['ap']}, dtype=np.float32)
        pystet.init(coord, ap, {c['f107']}, {c['f107a']}, {c['time']},
                    out_dir=r'{out_dir}')
        pystet.run(1, isopen={isopen}, docouplepwom=False,
                   out_dir=r'{out_dir}')
        print('PYSTET_RUN_COMPLETE')
    """


@pytest.fixture(scope="session")
def reference_run(tmp_path_factory):
    """One full STET run of REFERENCE_CASE, shared by the whole session.

    Outputs land in tests/output/reference_run/ (overwritten each run, not
    auto-cleaned) rather than pytest's ephemeral tmp_path, so they and the
    diagnostic plot added in reference_outputs can be inspected afterward.

    Returns (out_dir, completed_process).
    """
    if not HAS_CORE:
        pytest.skip("pystet._stet_core is not built/importable")
    work = tmp_path_factory.mktemp("reference_run")
    out_dir = TESTS_OUTPUT_DIR / "reference_run"
    out_dir.mkdir(parents=True, exist_ok=True)
    proc = run_stet(reference_script(out_dir), str(work))
    if "PYSTET_RUN_COMPLETE" not in proc.stdout:
        pytest.fail("reference STET run did not complete:\n"
                    + proc.stdout[-4000:])
    return out_dir, proc


@pytest.fixture(scope="session")
def reference_outputs(reference_run, stet_io):
    """Parsed outputs of the reference run, keyed by file kind."""
    out_dir, _ = reference_run

    def one(pattern):
        matches = sorted(out_dir.glob(pattern))
        assert matches, f"no {pattern} in {out_dir}"
        return stet_io.read_stet_output(matches[0])

    outputs = {
        "1d": one("STET_1D_iLine*.out"),
        "background": one("background_iLine*.out"),
        "ephotoprod": one("ephotoprod_iLine*.out"),
        "iono1": one("OmniIono1_*.out"),
        "iono2": one("OmniIono2_*.out"),
        "fluxes": one("Fluxes_*.out"),
        "state": one("StatePlot.out"),
    }
    save_profile_plot(out_dir, outputs["1d"],
                      "STET 1D profiles (reference case, L=4)")
    return outputs
