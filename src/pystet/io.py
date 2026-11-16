"""
Readers for the ASCII ``.out`` files STET writes (via ModPlotFile's
``save_plot_file`` with TypeFile='ascii').

Every file is a sequence of one or more frames (``plot_along_field`` and
friends append a new frame on every call after the first), each laid out as:

    line 1   free-text title, e.g. 'Integrated output'
    line 2   nStep, Time, nDim, nParam, nVar      -- format (i10,es18.10,3i3)
    line 3   grid size along each dimension       -- format (3i8)
    line 4   nParam parameter values              -- only if nParam > 0
    line 5   names: nDim coords, nVar vars, nParam params
    data     prod(grid) rows of nDim coords followed by nVar variables,
             first grid index varying fastest (Fortran order)

This module is pure Python/NumPy and does not import the compiled extension,
so it can be used to inspect results on machines without a STET build.
"""
import os
import re
from dataclasses import dataclass, field

import numpy as np

__all__ = ["StetOutput", "read_frames", "read_stet_output"]

# Fortran drops the 'E' for 3-digit exponents (e.g. '1.0000000000+100').
_MISSING_E = re.compile(r"(?<=\d)([+-]\d{3})(?!\d)")


@dataclass
class StetOutput:
    """One frame of a STET ``.out`` file."""

    path: str
    title: str
    step: int
    time: float
    grid_shape: tuple
    params: dict
    coord_names: list
    var_names: list
    data: np.ndarray  # (nPoint, nDim + nVar), rows exactly as in the file
    is_cartesian: bool = True
    coords: dict = field(init=False, repr=False)
    variables: dict = field(init=False, repr=False)

    def __post_init__(self):
        ndim = len(self.coord_names)
        self.coords = {
            name: self._grid(self.data[:, i])
            for i, name in enumerate(self.coord_names)
        }
        # Names can repeat between coords and vars (StatePlot.out has 'PA'
        # in both), so variables are kept in their own dict.
        self.variables = {
            name: self._grid(self.data[:, ndim + i])
            for i, name in enumerate(self.var_names)
        }

    def _grid(self, column):
        return column.reshape(self.grid_shape, order="F")

    @property
    def ndim(self):
        return len(self.grid_shape)

    def __getitem__(self, name):
        """Look up a variable by name, falling back to coordinates."""
        if name in self.variables:
            return self.variables[name]
        if name in self.coords:
            return self.coords[name]
        raise KeyError(
            f"{name!r} not in {os.path.basename(self.path)}; "
            f"coords={self.coord_names}, vars={self.var_names}"
        )

    def __contains__(self, name):
        return name in self.variables or name in self.coords

    def to_dataframe(self):
        """Return the rows as a pandas DataFrame (requires pandas)."""
        import pandas as pd

        columns = list(self.coord_names) + [
            f"{v}_var" if v in self.coord_names else v for v in self.var_names
        ]
        return pd.DataFrame(self.data, columns=columns)


def _parse_counts(line):
    # Fixed-width first: the i3 fields run together once a count exceeds 99.
    try:
        return (int(line[0:10]), float(line[10:28]), int(line[28:31]),
                int(line[31:34]), int(line[34:37]))
    except ValueError:
        step, time, ndim, nparam, nvar = line.split()[:5]
        return int(step), float(time), int(ndim), int(nparam), int(nvar)


def _to_floats(tokens):
    try:
        return np.array(tokens, dtype=float)
    except ValueError:
        return np.array([_MISSING_E.sub(r"E\1", t) for t in tokens],
                        dtype=float)


def _read_frame(lines, pos, path):
    title = lines[pos].strip()
    step, time, ndim_raw, nparam, nvar = _parse_counts(lines[pos + 1])
    ndim = abs(ndim_raw)
    pos += 2

    sizes = []
    while len(sizes) < ndim:
        sizes += [int(s) for s in lines[pos].split()]
        pos += 1
    grid_shape = tuple(sizes[:ndim])

    param_values = []
    while len(param_values) < nparam:
        param_values += _to_floats(lines[pos].split()).tolist()
        pos += 1

    names = lines[pos].split()
    pos += 1
    coord_names = names[:ndim]
    var_names = names[ndim:ndim + nvar]
    param_names = names[ndim + nvar:ndim + nvar + nparam]
    # Pad in case the name line is short; never silently drop a value.
    param_names += [f"param{i}" for i in range(len(param_names), nparam)]

    npoint = int(np.prod(grid_shape))
    ncol = ndim + nvar
    block = lines[pos:pos + npoint]
    if len(block) < npoint:
        raise ValueError(
            f"{path}: frame at step {step} expects {npoint} rows, "
            f"found {len(block)} (truncated file?)"
        )
    values = _to_floats(" ".join(block).split())
    if values.size != npoint * ncol:
        raise ValueError(
            f"{path}: expected {npoint}x{ncol} values, got {values.size}"
        )

    frame = StetOutput(
        path=path,
        title=title,
        step=step,
        time=time,
        grid_shape=grid_shape,
        params=dict(zip(param_names, param_values)),
        coord_names=coord_names,
        var_names=var_names,
        data=values.reshape(npoint, ncol),
        is_cartesian=ndim_raw > 0,
    )
    return frame, pos + npoint


def read_frames(path):
    """Read every frame in a STET ``.out`` file, in file order."""
    path = os.fspath(path)
    with open(path, "r") as f:
        lines = f.read().splitlines()

    frames = []
    pos = 0
    while pos < len(lines):
        if not lines[pos].strip():
            pos += 1
            continue
        frame, pos = _read_frame(lines, pos, path)
        frames.append(frame)
    if not frames:
        raise ValueError(f"{path}: no frames found (empty file?)")
    return frames


def read_stet_output(path, frame=-1):
    """Read a single frame (default: the last one) of a STET ``.out`` file."""
    return read_frames(path)[frame]
