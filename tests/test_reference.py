"""Checks on one full STET run of the reference case (see conftest).

The run itself happens once per session in the ``reference_run`` fixture
(~40 s); every test here reads its outputs.

* TestGrid / TestPhysics: structural and physical sanity checks.
* TestRegression: compare against tests/data/baseline_L4.npz
  (regenerate with ``python tests/make_baseline.py``).
* TestKnownBuildIssues: expected failures for symptoms that do not occur
  on the reference machine's build, so are believed to come from this
  build setup (uninitialized memory) rather than the Fortran source.
"""
import os

import numpy as np
import pytest

from conftest import (BASELINE, REFERENCE_CASE, TESTS_OUTPUT_DIR, run_stet,
                     save_profile_plot)
# SUSPECT_1D: columns of STET_1D_iLine*.out affected by TestKnownBuildIssues;
# they are excluded from the other checks until those are resolved.
from make_baseline import SUSPECT_1D, collect

pytestmark = [pytest.mark.fortran, pytest.mark.slow]

# Values from set_grid_dimensions_default in stet_init.f90 (EARTH).
N_ENERGY = 299
N_IONO = 12 + 10 + 10 + 2
N_POINT = 200
N_PITCH_ANGLE = 270


class TestGrid:

    def test_field_line_grid(self, reference_outputs):
        one = reference_outputs["1d"]
        assert one.grid_shape == (N_POINT,)
        assert np.all(np.diff(one["S"]) > 0)

    def test_files_share_field_line_grid(self, reference_outputs):
        np.testing.assert_array_equal(reference_outputs["1d"]["S"],
                                      reference_outputs["background"]["S"])

    @pytest.mark.parametrize("kind,n_alt", [("iono1", N_IONO),
                                            ("iono2", N_IONO),
                                            ("ephotoprod", N_IONO),
                                            ("fluxes", N_POINT)])
    def test_energy_grid(self, reference_outputs, kind, n_alt):
        out = reference_outputs[kind]
        assert out.grid_shape == (N_ENERGY, n_alt)
        energy = out["E[eV]"][:, 0]
        assert energy[0] == 2.0
        assert energy[-1] == 300.0
        np.testing.assert_allclose(np.diff(energy), 1.0)

    def test_ionosphere_starts_at_90km(self, reference_outputs):
        for kind in ("iono1", "ephotoprod"):
            alt = reference_outputs[kind]["Alt[km]"][0]
            assert alt[0] == pytest.approx(90.0)
            assert np.all(np.diff(alt) > 0)

    def test_state_plot_grid(self, reference_outputs):
        st = reference_outputs["state"]
        assert st.grid_shape == (N_POINT, N_PITCH_ANGLE)
        pa = st.coords["PA"]
        assert pa.min() >= 0.0 and pa.max() <= np.pi + 1e-6

    def test_output_time_matches_input(self, reference_outputs):
        for out in reference_outputs.values():
            assert out.time == 43200.0


class TestPhysics:

    def test_all_values_finite(self, reference_outputs):
        for kind, out in reference_outputs.items():
            for name in out.var_names:
                if kind == "1d" and name in SUSPECT_1D:
                    continue
                assert np.isfinite(out[name]).all(), f"{kind}:{name}"

    def test_densities_positive(self, reference_outputs):
        one = reference_outputs["1d"]
        assert np.all(one["Ne[/cc]"] > 0)
        assert np.all(one["Nse[/cc]"] >= 0)
        assert np.all(one["IonRate[/cm3/s]"] >= 0)
        assert one["Nse[/cc]"].max() > 0
        bg = reference_outputs["background"]
        assert np.all(bg["ne"] > 0)
        assert np.all(bg["te"] > 0)
        for species in ("nO", "nO2", "nN2"):
            assert np.all(bg[species] >= 0)

    def test_dipole_field_strength(self, reference_outputs):
        # Closed dipole line: equal |B| at both footpoints, weakest inside.
        b = reference_outputs["1d"]["B[G]"]
        assert np.all(b > 0)
        assert b[0] == pytest.approx(b[-1], rel=1e-4)
        assert 0 < np.argmin(b) < len(b) - 1
        assert b.min() < 0.05 * b[0]

    def test_no_electric_field_without_potential(self, reference_outputs):
        np.testing.assert_array_equal(reference_outputs["1d"]["E[V/m]"], 0.0)

    @pytest.mark.parametrize("kind", ["iono1", "iono2", "fluxes"])
    def test_omni_flux_is_up_plus_down(self, reference_outputs, kind):
        out = reference_outputs[kind]
        up = out["OmniUp[cm-3eV-1s-1]"]
        down = out["OmniDn[cm-3eV-1s-1]"]
        assert np.all(up >= 0)
        assert np.all(down <= 0)  # downward flux is written with sign < 0
        np.testing.assert_allclose(out["Omni[cm-3eV-1s-1]"], up - down,
                                   rtol=1e-5, atol=1e-3)

    def test_photoelectron_production(self, reference_outputs):
        out = reference_outputs["ephotoprod"]
        for name in out.var_names:
            assert np.all(out[name] >= 0)
            assert out[name].max() > 0


@pytest.fixture(scope="module")
def baseline():
    with np.load(BASELINE) as data:
        return dict(data)


@pytest.mark.skipif(not os.path.exists(BASELINE),
                    reason="no baseline; run tests/make_baseline.py")
class TestRegression:
    RTOL = float(os.environ.get("PYSTET_REGRESSION_RTOL", "1e-4"))

    def test_baseline_case_matches(self, baseline):
        stored = {k[len("case/"):]: float(v) for k, v in baseline.items()
                  if k.startswith("case/")}
        assert stored == REFERENCE_CASE

    def test_outputs_match_baseline(self, reference_outputs, baseline):
        current = collect(reference_outputs)
        expected = {k: v for k, v in baseline.items()
                    if not k.startswith("case/")}
        assert sorted(current) == sorted(expected)
        mismatched = []
        for key, want in expected.items():
            got = current[key]
            atol = 1e-6 * float(np.max(np.abs(want))) if want.size else 0.0
            if got.shape != want.shape or not np.allclose(
                    got, want, rtol=self.RTOL, atol=atol):
                mismatched.append(key)
        assert not mismatched, f"differs from baseline: {mismatched}"


class TestKnownBuildIssues:

    def test_output_files_named_by_line_index(self, reference_run):
        out_dir, _ = reference_run
        for name in ("STET_1D_iLine0001.out", "Fluxes_0001.out",
                     "OmniIono1_0001.out", "OmniIono2_0001.out",
                     "background_iLine0001.out", "ephotoprod_iLine0001.out"):
            assert (out_dir / name).exists(), name

    def test_potential_zero_without_potential(self, reference_outputs):
        np.testing.assert_array_equal(reference_outputs["1d"]["Pot[eV]"],
                                      0.0)

    def test_heating_rates_finite(self, reference_outputs):
        one = reference_outputs["1d"]
        for name in ("Qe[eV/cm3/s]", "QeLC[eV/cm3/s]", "IntQB0/B"):
            assert np.isfinite(one[name]).all(), name


# A Gaussian field-aligned potential structure (see pystet.init's
# epar_peak/epar_alt/epar_width and examples/08_potential_structure.py).
# epar_peak=1e-4 (the originally intended value) makes update_se_state_pot's
# inner iteration loop hit its 2500-iteration cap and STOP with "No
# convergence" at one energy bin, within under a minute -- confirmed
# 2026-10-28. epar_peak=1e-6 (100x weaker) converges cleanly in 8 outer
# steps and still gives a finite, nonzero field and potential drop well
# inside the 2-300 eV suprathermal energy grid. See KNOWN_ISSUES.md issue 4.
POTENTIAL_CASE = dict(REFERENCE_CASE, epar_peak=1e-6, epar_alt=1e8,
                      epar_width=3e7)

# doincludepotentialin=True is far slower than the ~40 s non-potential
# baseline (observed ~1 outer convergence step per 2-3 min); see
# KNOWN_ISSUES.md issue 4. Not yet root-caused or optimized.
POTENTIAL_RUN_TIMEOUT = 3600


def potential_script(out_dir):
    c = POTENTIAL_CASE
    return f"""
        import math
        import numpy as np
        import pystet

        lat = math.degrees(math.acos(math.sqrt(1.0 / {c['L']})))
        coord = np.array([[lat, {c['lon']}]], dtype=np.float32, order='F')
        ap = np.full(7, {c['ap']}, dtype=np.float32)
        pystet.init(coord, ap, {c['f107']}, {c['f107a']}, {c['time']},
                    doincludepotentialin=True,
                    epar_peak={c['epar_peak']}, epar_alt={c['epar_alt']},
                    epar_width={c['epar_width']},
                    out_dir=r'{out_dir}')
        pystet.run(1, isopen=False, docouplepwom=False, out_dir=r'{out_dir}')
        print('PYSTET_RUN_COMPLETE')
    """


@pytest.mark.potential
class TestPotentialStructure:
    """A field-aligned Gaussian potential structure. Excluded from the
    default `pytest` run (see pyproject.toml's addopts); run explicitly
    with `pytest -m potential`.
    """

    @pytest.fixture(scope="class")
    def potential_outputs(self, tmp_path_factory, stet_io):
        # Outputs land in tests/output/potential_run/ (overwritten each run,
        # not auto-cleaned) rather than pytest's ephemeral tmp_path, so they
        # and the diagnostic plot below can be inspected afterward.
        work = tmp_path_factory.mktemp("potential_run")
        out_dir = TESTS_OUTPUT_DIR / "potential_run"
        out_dir.mkdir(parents=True, exist_ok=True)
        proc = run_stet(potential_script(out_dir), str(work),
                        timeout=POTENTIAL_RUN_TIMEOUT)
        if "PYSTET_RUN_COMPLETE" not in proc.stdout:
            pytest.fail("potential STET run did not complete:\n"
                        + proc.stdout[-4000:])
        matches = sorted(out_dir.glob("STET_1D_iLine*.out"))
        assert matches, f"no STET_1D_iLine*.out in {out_dir}"
        out = stet_io.read_stet_output(matches[0])
        save_profile_plot(out_dir, out,
                          "Gaussian field-aligned potential (test case, "
                          f"epar_peak={POTENTIAL_CASE['epar_peak']:.3g} V/m)",
                          potential=True)
        return out

    def test_efield_nonzero_and_finite(self, potential_outputs):
        efield = potential_outputs["E[V/m]"]
        assert np.isfinite(efield).all()
        assert np.any(efield != 0.0)
        # The field-line grid near the structure (~0.06 planet radii between
        # points at L=4) is coarser than epar_width (300 km), so the nearest
        # grid point under-samples the true Gaussian peak -- confirmed
        # 2026-10-28 at ~90.5% of epar_peak for this case, independent of
        # epar_peak's magnitude. rel=1e-2 is too tight for that geometric
        # effect; rel=0.15 allows for it while still catching a badly wrong
        # amplitude.
        assert np.max(np.abs(efield)) == pytest.approx(
            POTENTIAL_CASE["epar_peak"], rel=0.15)

    def test_potential_drop_within_energy_grid(self, potential_outputs):
        # STET's suprathermal energy grid only covers 2-300 eV (see
        # set_grid_dimensions_default in stet_init.f90), so a physically
        # sane potential structure must stay well inside that range.
        pot = potential_outputs["Pot[eV]"]
        assert np.isfinite(pot).all()
        assert np.any(pot != 0.0)
        assert 0 < np.max(np.abs(pot)) < 300.0

    def test_all_values_finite(self, potential_outputs):
        for name in potential_outputs.var_names:
            assert np.isfinite(potential_outputs[name]).all(), name
