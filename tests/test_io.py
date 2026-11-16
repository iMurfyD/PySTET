"""Tests for pystet.io, the pure-Python reader for STET .out files."""
import os

import numpy as np
import pytest

from conftest import DATA_DIR


def write(tmp_path, text, name="test.out"):
    path = tmp_path / name
    path.write_text(text)
    return path


def header(title, step, time, ndim, nparam, nvar):
    # Same fixed-width layout as ModPlotFile: (i10,es18.10,3i3)
    return f"{title}\n{step:10d}{time:18.10E}{ndim:3d}{nparam:3d}{nvar:3d}\n"


ONE_D = (header("Integrated output", 1, 43200.0, 1, 2, 2)
         + "       3\n"
         + "  1.6000000238E+00  1.0000000000E+00\n"
         + "S A B g r\n"
         + "  1.0E+00  1.0E+01  -Infinity\n"
         + "  2.0E+00  2.0E+01  NaN\n"
         + "  3.0E+00  3.0E+01  3.0E+02\n")


class TestSampleFiles:
    """Real STET output copied from a reference run."""

    def test_integrated_output(self, stet_io):
        out = stet_io.read_stet_output(
            os.path.join(DATA_DIR, "sample_STET_1D.out"))
        assert out.title == "Integrated output"
        assert out.step == 1
        assert out.time == 43200.0
        assert out.grid_shape == (200,)
        assert out.coord_names == ["S"]
        assert out.var_names == [
            "Pot[eV]", "Qe[eV/cm3/s]", "QeLC[eV/cm3/s]", "Nse[/cc]",
            "Fse[/cm2/s]", "E[V/m]", "IonRate[/cm3/s]", "Ne[/cc]", "B[G]",
            "IntQB0/B"]
        assert out.params == pytest.approx({"g": 1.6, "r": 1.0})
        assert out["Ne[/cc]"].shape == (200,)
        assert out["Ne[/cc]"][0] == pytest.approx(7.8914375e3)

    def test_background(self, stet_io):
        out = stet_io.read_stet_output(
            os.path.join(DATA_DIR, "sample_background.out"))
        assert out.title == "background output"
        assert out.step == 5
        assert out.var_names == ["ne", "te", "nO", "nO2", "nN2"]
        assert out.data.shape == (200, 6)

    def test_shared_grid(self, stet_io):
        a = stet_io.read_stet_output(
            os.path.join(DATA_DIR, "sample_STET_1D.out"))
        b = stet_io.read_stet_output(
            os.path.join(DATA_DIR, "sample_background.out"))
        np.testing.assert_array_equal(a["S"], b["S"])
        np.testing.assert_array_equal(a["Ne[/cc]"], b["ne"])


class TestFormat:

    def test_non_finite_values(self, stet_io, tmp_path):
        out = stet_io.read_stet_output(write(tmp_path, ONE_D))
        b = out["B"]
        assert b[0] == -np.inf
        assert np.isnan(b[1])
        assert b[2] == 300.0

    def test_no_params(self, stet_io, tmp_path):
        text = (header("no params", 0, 0.0, 1, 0, 1)
                + "       2\nX V\n  1.0  5.0\n  2.0  6.0\n")
        out = stet_io.read_stet_output(write(tmp_path, text))
        assert out.params == {}
        np.testing.assert_array_equal(out["V"], [5.0, 6.0])

    def test_two_dimensional_is_fortran_ordered(self, stet_io, tmp_path):
        # First grid index (E) varies fastest, as in Fluxes_*.out.
        rows = []
        for alt in (100.0, 200.0):
            for e in (1.0, 2.0, 3.0):
                rows.append(f"  {e}  {alt}  {e * alt}\n")
        text = (header("SE output", 5, 1.0, 2, 0, 1)
                + "       3       2\nE Alt F\n" + "".join(rows))
        out = stet_io.read_stet_output(write(tmp_path, text))
        assert out.grid_shape == (3, 2)
        np.testing.assert_array_equal(out["E"][:, 0], [1.0, 2.0, 3.0])
        np.testing.assert_array_equal(out["Alt"][0, :], [100.0, 200.0])
        np.testing.assert_array_equal(out["F"], out["E"] * out["Alt"])

    def test_duplicate_coord_and_var_name(self, stet_io, tmp_path):
        # StatePlot.out lists 'PA' both as a coordinate and as a variable.
        text = (header("SE output", 5, 1.0, 2, 0, 1)
                + "       1       2\nS PA PA\n"
                + "  1.0  0.1  9.0\n  1.0  0.2  8.0\n")
        out = stet_io.read_stet_output(write(tmp_path, text))
        np.testing.assert_array_equal(out.coords["PA"], [[0.1, 0.2]])
        np.testing.assert_array_equal(out.variables["PA"], [[9.0, 8.0]])
        np.testing.assert_array_equal(out["PA"], [[9.0, 8.0]])

    def test_multiple_frames(self, stet_io, tmp_path):
        second = ONE_D.replace(" 4.3200000000E+04", " 4.3260000000E+04")
        path = write(tmp_path, ONE_D + second)
        frames = stet_io.read_frames(path)
        assert [f.time for f in frames] == [43200.0, 43260.0]
        assert stet_io.read_stet_output(path).time == 43260.0
        assert stet_io.read_stet_output(path, frame=0).time == 43200.0

    def test_three_digit_exponent_without_e(self, stet_io, tmp_path):
        text = (header("big", 0, 0.0, 1, 0, 1)
                + "       1\nX V\n  1.0000000000E+00  2.5000000000+100\n")
        out = stet_io.read_stet_output(write(tmp_path, text))
        assert out["V"][0] == pytest.approx(2.5e100)

    def test_counts_running_together(self, stet_io, tmp_path):
        # (3i3) leaves no space once nVar >= 100.
        names = " ".join(f"v{i}" for i in range(100))
        row = "  0.0" + "  1.0" * 100 + "\n"
        text = ("wide\n" + f"{0:10d}{0.0:18.10E}  1  0100\n"
                + "       1\n" + f"X {names}\n" + row)
        out = stet_io.read_stet_output(write(tmp_path, text))
        assert len(out.var_names) == 100

    def test_negative_ndim_means_non_cartesian(self, stet_io, tmp_path):
        text = (header("gen", 0, 0.0, -1, 0, 1)
                + "       2\nX V\n  1.0  5.0\n  2.0  6.0\n")
        out = stet_io.read_stet_output(write(tmp_path, text))
        assert out.grid_shape == (2,)
        assert not out.is_cartesian

    def test_truncated_file(self, stet_io, tmp_path):
        text = ONE_D.rsplit("\n", 2)[0] + "\n"  # drop the last data row
        with pytest.raises(ValueError, match="truncated"):
            stet_io.read_stet_output(write(tmp_path, text))

    def test_empty_file(self, stet_io, tmp_path):
        with pytest.raises(ValueError, match="no frames"):
            stet_io.read_stet_output(write(tmp_path, "\n\n"))

    def test_unknown_name(self, stet_io, tmp_path):
        out = stet_io.read_stet_output(write(tmp_path, ONE_D))
        assert "A" in out and "S" in out and "nope" not in out
        with pytest.raises(KeyError, match="nope"):
            out["nope"]

    def test_to_dataframe(self, stet_io, tmp_path):
        pytest.importorskip("pandas")
        df = stet_io.read_stet_output(write(tmp_path, ONE_D)).to_dataframe()
        assert list(df.columns) == ["S", "A", "B"]
        assert len(df) == 3
