"""Smoke tests and Fortran-side guards for the compiled _stet_core.

Each test runs in its own interpreter (see conftest.run_stet) because
init() is once-per-process and CON_stop aborts the process. The exit code
is not asserted on: CON_stop returns 0 when MPI was never initialized and
1 after MPI_abort. Instead the tests check for STET's 'ERROR:' message and
that execution never reached the line after the failing call.
"""
import pytest

from conftest import run_stet

pytestmark = pytest.mark.fortran

# Calls _stet_core directly (bypassing the Python-side guards in
# pystet.init/run) from the package dir so STET can find PW/.
CORE_PRELUDE = """
    import os
    import numpy as np
    import pystet
    from pystet import _stet_core

    os.chdir(os.path.dirname(pystet.__file__))
    coord = np.array([[60.0, 0.0]], dtype=np.float32, order='F')
    ap = np.full(7, 4.0, dtype=np.float32)
"""


def assert_stopped(proc, message):
    assert f"ERROR: {message}" in proc.stdout, proc.stdout[-2000:]
    assert "AFTER" not in proc.stdout


class TestImport:

    def test_extension_exposes_init_and_run(self, tmp_path):
        proc = run_stet("""
            import pystet
            print('INIT_DOC', pystet._stet_core.stet.init.__doc__.split('(')[0])
            print('RUN_DOC', pystet._stet_core.stet.run.__doc__.split('(')[0])
        """, str(tmp_path))
        assert proc.returncode == 0, proc.stdout
        assert "INIT_DOC init" in proc.stdout
        assert "RUN_DOC run" in proc.stdout

    def test_bundled_data_installed(self, tmp_path):
        proc = run_stet("""
            import os
            import pystet
            pw = os.path.join(os.path.dirname(pystet.__file__), 'PW')
            for name in ['phidratesH2.dat', 'phidratesCH4.dat',
                         'strobel_HeI.dat', 'strobel_HeII.dat',
                         'strobel_LyAlpha.dat', 'strobel_LyBeta.dat',
                         os.path.join('IRI_DATA', 'ccir.cofcnts'),
                         os.path.join('IRI_DATA', 'ursi.cofcnts')]:
                path = os.path.join(pw, name)
                print('OK' if os.path.getsize(path) > 0 else 'EMPTY', name)
        """, str(tmp_path))
        assert proc.returncode == 0, proc.stdout
        assert "EMPTY" not in proc.stdout
        assert proc.stdout.count("OK ") == 8

    def test_no_stray_outputs_in_package_dir(self, tmp_path):
        # Left-over .out files mean an earlier run was killed by CON_stop
        # inside _bundled_data_dir; they would be swept into the next
        # caller's out_dir.
        proc = run_stet("""
            import glob, os
            import pystet
            print('STRAY', glob.glob(
                os.path.join(os.path.dirname(pystet.__file__), '*.out')))
        """, str(tmp_path))
        assert "STRAY []" in proc.stdout, proc.stdout


class TestInit:

    @pytest.mark.parametrize("planet", ["EARTH", "earth", "Earth"])
    def test_planet_name_case_insensitive(self, tmp_path, planet):
        proc = run_stet(f"""
            import numpy as np
            import pystet
            pystet.init(np.array([[60.0, 0.0]]), np.full(7, 4.0),
                        60.0, 60.0, 43200.0, nameplanet='{planet}')
            print('INIT_OK')
        """, str(tmp_path))
        assert "INIT_OK" in proc.stdout, proc.stdout[-2000:]
        assert "ERROR" not in proc.stdout

    def test_multiple_lines(self, tmp_path):
        proc = run_stet("""
            import numpy as np
            import pystet
            coords = np.array([[60.0, 0.0], [65.0, 0.0], [70.0, 90.0]])
            pystet.init(coords, np.full(7, 4.0), 60.0, 60.0, 43200.0)
            print('INIT_OK')
        """, str(tmp_path))
        assert "INIT_OK" in proc.stdout, proc.stdout[-2000:]
        assert "ERROR" not in proc.stdout

    def test_python_guard_prevents_double_init_abort(self, tmp_path):
        # The wrapper turns the Fortran double-init abort into a catchable
        # exception, so the process keeps running.
        proc = run_stet("""
            import numpy as np
            import pystet
            args = (np.array([[60.0, 0.0]]), np.full(7, 4.0),
                    60.0, 60.0, 43200.0)
            pystet.init(*args)
            try:
                pystet.init(*args)
            except RuntimeError as exc:
                print('CAUGHT', exc)
            print('STILL_ALIVE')
        """, str(tmp_path))
        assert "CAUGHT" in proc.stdout, proc.stdout[-2000:]
        assert "STILL_ALIVE" in proc.stdout


class TestFortranGuards:
    """The guards in ModPyStet.f90 itself, reached by calling _stet_core
    directly. These abort the process by design."""

    def test_run_before_init(self, tmp_path):
        proc = run_stet(CORE_PRELUDE + """
    _stet_core.stet.run(1, False, False)
    print('AFTER')
""", str(tmp_path))
        assert_stopped(proc, "pystet.stet.run: call init() first")

    def test_init_twice(self, tmp_path):
        proc = run_stet(CORE_PRELUDE + """
    _stet_core.stet.init(coord, ap, 60.0, 60.0, 43200.0)
    _stet_core.stet.init(coord, ap, 60.0, 60.0, 43200.0)
    print('AFTER')
""", str(tmp_path))
        assert_stopped(proc, "pystet.stet.init: already initialized")

    @pytest.mark.parametrize("iline", [0, 2])
    def test_iline_out_of_range(self, tmp_path, iline):
        proc = run_stet(CORE_PRELUDE + f"""
    _stet_core.stet.init(coord, ap, 60.0, 60.0, 43200.0)
    _stet_core.stet.run({iline}, False, False)
    print('AFTER')
""", str(tmp_path))
        assert_stopped(proc, "pystet.stet.run: iLine out of range")
