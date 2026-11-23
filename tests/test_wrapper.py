"""Tests for the Python wrapper in src/pystet/__init__.py.

The compiled core is replaced by a FakeStet (see conftest.wrapper), so these
run without a build and exercise only the Python-side behaviour: argument
coercion, the once-per-process guards, and the working-directory juggling
that lets STET find its bundled PW/ data.
"""
import os

import numpy as np
import pytest

from conftest import SRC_PKG

COORD = [[60.0, 0.0]]
AP = [4.0] * 7


def init_args():
    return (COORD, AP, 60.0, 60.0, 43200.0)


class TestArguments:

    def test_coord_coerced_to_fortran_float32(self, wrapper):
        pystet, fake = wrapper
        pystet.init(np.array(COORD, dtype=np.float64), AP, 60.0, 60.0, 0.0)
        coord = fake.calls[0][1][0]
        assert coord.dtype == np.float32
        assert coord.flags.f_contiguous
        assert coord.shape == (1, 2)

    def test_c_ordered_multi_line_keeps_shape(self, wrapper):
        pystet, fake = wrapper
        coords = np.array([[60.0, 0.0], [65.0, 10.0], [70.0, 20.0]],
                          order="C")
        pystet.init(coords, AP, 60.0, 60.0, 0.0)
        passed = fake.calls[0][1][0]
        assert passed.shape == (3, 2)
        np.testing.assert_array_equal(passed, coords.astype(np.float32))

    def test_single_pair_promoted_to_one_line(self, wrapper):
        pystet, fake = wrapper
        pystet.init([60.0, 0.0], AP, 60.0, 60.0, 0.0)
        assert fake.calls[0][1][0].shape == (1, 2)

    @pytest.mark.parametrize("bad", [[[60.0, 0.0, 1.0]], [60.0], [[]],
                                     np.zeros((2, 2, 2))])
    def test_bad_coord_shape(self, wrapper, bad):
        pystet, fake = wrapper
        with pytest.raises(ValueError, match="coord_id"):
            pystet.init(bad, AP, 60.0, 60.0, 0.0)
        assert fake.calls == []

    def test_ap_must_have_seven(self, wrapper):
        pystet, fake = wrapper
        with pytest.raises(ValueError, match="7 elements"):
            pystet.init(COORD, [4.0] * 6, 60.0, 60.0, 0.0)
        assert fake.calls == []

    def test_defaults_and_keywords_forwarded(self, wrapper):
        pystet, fake = wrapper
        pystet.init(*init_args())
        _, args, kwargs, _ = fake.calls[0]
        assert args[2:] == (60.0, 60.0, 43200.0)
        assert kwargs == {"nameplanet": "EARTH",
                          "doincludepotentialin": False}

    def test_run_arguments_forwarded(self, wrapper):
        pystet, fake = wrapper
        pystet.init(*init_args())
        pystet.run(1, isopen=True)
        assert fake.calls[1][:2] == ("run", (1, True, False))


class TestEnergyGrid:

    def test_omitted_by_default(self, wrapper):
        """Energy-grid kwargs are left out entirely when not given, so the
        Fortran side's own hardcoded defaults (2-300 eV, 1 eV steps) apply
        -- see test_defaults_and_keywords_forwarded for the full kwargs set
        in the all-defaults case."""
        pystet, fake = wrapper
        pystet.init(*init_args())
        _, _, kwargs, _ = fake.calls[0]
        assert "nenergyin" not in kwargs
        assert "energymaxin" not in kwargs
        assert "deltaein" not in kwargs
        assert "typegridein" not in kwargs

    def test_forwarded_when_given(self, wrapper):
        pystet, fake = wrapper
        pystet.init(*init_args(), n_energy=99, energy_max=100.5, delta_e=1.0,
                    type_grid_e="ConstDE")
        _, _, kwargs, _ = fake.calls[0]
        assert kwargs["nenergyin"] == 99
        assert isinstance(kwargs["nenergyin"], int)
        assert kwargs["energymaxin"] == pytest.approx(100.5)
        assert kwargs["deltaein"] == pytest.approx(1.0)
        assert kwargs["typegridein"] == "ConstDE"

    def test_n_energy_must_be_positive(self, wrapper):
        pystet, fake = wrapper
        with pytest.raises(ValueError, match="n_energy"):
            pystet.init(*init_args(), n_energy=0)
        assert fake.calls == []

    def test_delta_e_must_be_positive(self, wrapper):
        pystet, fake = wrapper
        with pytest.raises(ValueError, match="delta_e"):
            pystet.init(*init_args(), delta_e=-1.0)
        assert fake.calls == []

    def test_bad_type_grid_e_rejected(self, wrapper):
        pystet, fake = wrapper
        with pytest.raises(ValueError, match="type_grid_e"):
            pystet.init(*init_args(), type_grid_e="NotAThing")
        assert fake.calls == []


class TestGuards:

    def test_run_before_init(self, wrapper):
        pystet, fake = wrapper
        with pytest.raises(RuntimeError, match="before pystet.init"):
            pystet.run(1)
        assert fake.calls == []

    def test_init_twice(self, wrapper):
        pystet, fake = wrapper
        pystet.init(*init_args())
        with pytest.raises(RuntimeError, match="already been called"):
            pystet.init(*init_args())
        assert len(fake.calls) == 1

    @pytest.mark.parametrize("iline", [0, 2, -1])
    def test_iline_out_of_range(self, wrapper, iline):
        pystet, fake = wrapper
        pystet.init(*init_args())
        with pytest.raises(ValueError, match="between 1 and 1"):
            pystet.run(iline)
        assert len(fake.calls) == 1

    def test_failed_init_can_be_retried(self, wrapper):
        pystet, fake = wrapper
        fake.raise_exc = RuntimeError("boom")
        with pytest.raises(RuntimeError, match="boom"):
            pystet.init(*init_args())
        fake.raise_exc = None
        pystet.init(*init_args())
        assert len(fake.calls) == 2


class TestWorkingDirectory:

    def test_core_runs_in_package_dir(self, wrapper, tmp_path, monkeypatch):
        pystet, fake = wrapper
        monkeypatch.chdir(tmp_path)
        pystet.init(*init_args())
        called_from = fake.calls[0][3]
        assert os.path.samefile(called_from, SRC_PKG)
        assert os.path.isdir(os.path.join(called_from, "PW"))
        assert os.path.samefile(os.getcwd(), tmp_path)

    def test_outputs_moved_to_out_dir(self, wrapper, tmp_path, monkeypatch):
        pystet, fake = wrapper
        monkeypatch.chdir(tmp_path)
        fake.write_file = "_pystet_test_fake.out"
        out = tmp_path / "nested" / "out"
        pystet.init(*init_args(), out_dir=str(out))
        assert (out / fake.write_file).exists()
        assert not os.path.exists(os.path.join(SRC_PKG, fake.write_file))

    def test_relative_out_dir_resolved_from_caller(self, wrapper, tmp_path,
                                                   monkeypatch):
        pystet, fake = wrapper
        monkeypatch.chdir(tmp_path)
        fake.write_file = "_pystet_test_fake.out"
        pystet.init(*init_args(), out_dir="rel")
        assert (tmp_path / "rel" / fake.write_file).exists()

    def test_outputs_default_to_cwd(self, wrapper, tmp_path, monkeypatch):
        pystet, fake = wrapper
        monkeypatch.chdir(tmp_path)
        fake.write_file = "_pystet_test_fake.out"
        pystet.init(*init_args())
        assert (tmp_path / fake.write_file).exists()

    def test_cwd_restored_and_files_moved_on_error(self, wrapper, tmp_path,
                                                   monkeypatch):
        pystet, fake = wrapper
        monkeypatch.chdir(tmp_path)
        fake.write_file = "_pystet_test_fake.out"
        fake.raise_exc = RuntimeError("boom")
        with pytest.raises(RuntimeError):
            pystet.init(*init_args(), out_dir="out")
        assert os.path.samefile(os.getcwd(), tmp_path)
        assert (tmp_path / "out" / fake.write_file).exists()
