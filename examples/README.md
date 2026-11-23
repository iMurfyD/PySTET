# pystet examples

Run these from this folder, with pystet installed:

```bash
cd examples
python 01_single_field_line.py
```

Each script writes into its own `output/<script name>/` folder and takes `--help`.

| Script | What it shows | Runtime |
|---|---|---|
| `01_single_field_line.py` | The basic `init()` + `run()` call on one dipole line. Options for L, F10.7, Ap, time, open/closed. | ~40 s |
| `02_multiple_lines.py` | Several field lines in one `init()`, then one `run()` per line. | ~40 s per line |
| `03_open_vs_closed.py` | An open and a closed line, each in its own process, plotted together. | ~80 s |
| `04_read_outputs.py` | Reading every `.out` file with `pystet.io` and printing a summary of each. | instant |
| `05_plot_profiles.py` | Profiles of Ne, Nse, ionization rate and flux along the field line. | instant |
| `06_plot_spectra.py` | Energy–altitude maps of photoelectron production and ionospheric flux. | instant |
| `07_parameter_sweep.py` | A F10.7 sweep with one process per value, comparing the profiles. | ~40 s per value |
| `08_potential_structure.py` | A Gaussian field-aligned potential structure (`epar_peak`/`epar_alt`/`epar_width`) and the E\|\|, potential-energy and Nse profiles it produces. | 30+ min |
| `09_keV_potential_structure.py` | Same idea scaled to a ~1 keV potential drop, with the energy grid (`n_energy`/`energy_max`) widened to match. **Verified** to converge at the default `--target-pot 1000` (reaches a ~839 eV plateau, fully finite output) -- see its docstring; other parameter combinations are not guaranteed to converge. | well over an hour |

Scripts 04–06 read the output of 01 by default. You can also pass them any
output folder, for example `python 05_plot_profiles.py output/02_multiple_lines/line2_L4`.

`plot_stet.py` is the maintainer's original 3-panel profile plot (Ne/Nse,
ionization rate, suprathermal flux), kept on purpose. It now takes an
optional output-folder argument the same way scripts 04–06 do, so it works
against any example's output, not just a hard-coded file in the current
folder:

```bash
python plot_stet.py output/02_multiple_lines/line2_L4 --show
```

`05_plot_profiles.py` covers the same plot using `pystet.io` instead of a
hand-rolled parser; `example_run.py`, the other original script, has been
removed in favor of `01_single_field_line.py`.

## Things to know when using pystet

- **`init()` runs once per process.** STET cannot be re-initialized. To
  change anything passed to `init()` (field lines, F10.7, Ap, time), start
  a new Python process, as `07_parameter_sweep.py` does. Calling it twice
  raises `RuntimeError`.
- **Run each line only once per process.** STET accepts a second `run()`
  on the same line, but state carries over. An open run after a closed
  one keeps the closed run's Nse on the far half of the line, where a
  fresh open run has none. For a clean comparison, use separate processes,
  as `03_open_vs_closed.py` does. Running different lines (`run(1)`,
  `run(2)`, ...) in one process looks fine: the L=4 line in
  `02_multiple_lines.py` reaches the same peak Nse as running it alone.
- **Run one STET process at a time.** While STET runs, pystet works inside
  its install folder (so the Fortran can find `PW/`) and moves the `.out`
  files out afterwards. Two processes running at once share that folder.
- **Fortran errors kill the process.** STET errors print `ERROR: ...` and
  abort, often with exit code 0, and they can't be caught with `try`. Check
  that the output files exist instead of trusting the exit code.
- **Output file names.** On the current Windows build the line number in a
  file name is not always the line index (`STET_1D_iLine0067.out` instead
  of `...0001.out`). Find files by prefix, as `_common.find_output` does.
- **`doincludepotentialin=True` is much slower.** Budget 30+ minutes, not
  ~40 s, for `08_potential_structure.py`; see `KNOWN_ISSUES.md` issue 4.
- **The energy grid is configurable but defaults to 2-300 eV.** Pass
  `n_energy`/`energy_max`/`delta_e`/`type_grid_e` to `init()` to widen it
  -- required for a potential structure whose drop is comparable to or
  bigger than the grid's span, as in `09_keV_potential_structure.py`. A
  wider grid also means a (roughly proportionally) slower run when
  `doincludepotentialin=True`; see `KNOWN_ISSUES.md` issue 4's
  performance note.
