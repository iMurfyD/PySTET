# PySTET

Python bindings for the STET ionospheric model (SuperThermal Electron
Transport).

## Installation
```bash
pip install .
```

## Quick start
```python
import glob
import math
import numpy as np
import pystet

lat = math.degrees(math.acos(math.sqrt(1 / 4.0)))      # footpoint of L=4
pystet.init([[lat, 0.0]], np.full(7, 4.0),             # [lat, lon] per line; Ap x7
            60.0, 60.0, 43200.0, out_dir="output")     # F10.7, F10.7A, time [s]
pystet.run(1, isopen=False, out_dir="output")          # ~40 s

# The line number in the file name is not always 0001 on the current build.
out = pystet.io.read_stet_output(glob.glob("output/STET_1D_iLine*.out")[0])
print(out.var_names)
print(out["Nse[/cc]"].max())
```

`init()` can be called only once per process. See [examples/](examples/README.md)
for more examples and the main things to watch out for.

## Tests
```bash
pip install ".[test]"
pytest                    # everything; one full STET run, ~1 minute
pytest -m "not fortran"   # parser and wrapper only; no build needed
pytest -m potential       # opt-in: a doincludepotentialin=True run, 30+ min
```


## Attribution
The Fortran source code in this repository was modified from the PWOM release. It was originally authored by George Khazanov, Alex Glocer, Mike Liemohn, and others. The PWOM code (including this source code) can be found [here](https://github.com/nasa/PWOM).