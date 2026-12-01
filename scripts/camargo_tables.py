"""Read the single MATLAB MCOS table layout used in the original Camargo release.

This is deliberately not a general MATLAB object reader. Unsupported layouts fail
explicitly. SciPy 1.16.3 is pinned because reading the embedded workspace requires
its MAT v5 reader. Numeric values are retained in the original units.
"""
import io
from pathlib import Path

import numpy as np
from scipy.io import loadmat
from scipy.io.matlab._mio5 import MatFile5Reader
from scipy.io.matlab._mio5_params import MatlabOpaque


def read_table(path):
    content = loadmat(Path(path), squeeze_me=True, struct_as_record=False)
    objects = [v for k, v in content.items() if not k.startswith("__") and isinstance(v, MatlabOpaque)]
    if len(objects) != 1 or objects[0].size != 1 or objects[0][0]["s2"] != b"table":
        raise ValueError(f"Expected exactly one Camargo MATLAB table: {path}")
    table_name = objects[0][0]["s0"].decode()
    workspace = content["__function_workspace__"].tobytes()
    if workspace[:4] != b"\x00\x01IM":
        raise ValueError(f"Unsupported workspace header: {path}")
    stream = io.BytesIO(b" " * 124 + workspace[:4] + workspace[8:])
    reader = MatFile5Reader(stream, squeeze_me=True, struct_as_record=False)
    reader.initialize_read()
    reader.read_file_header()
    header, _ = reader.read_var_header()
    subsystem = reader.read_var_array(header)
    wrapper = subsystem.MCOS
    if wrapper.size != 1 or wrapper[0]["s2"] != b"FileWrapper__":
        raise ValueError(f"Unsupported MCOS wrapper: {path}")
    cells = wrapper[0]["arr"].ravel()
    if len(cells) != 11 or float(cells[3]) != 2:
        raise ValueError(f"Unsupported table property layout: {path}")
    names = np.atleast_1d(cells[7]).ravel()
    values = np.atleast_1d(cells[2]).ravel()
    nrows, ncols = int(cells[4]), int(cells[6])
    if len(names) != ncols or len(values) != ncols or len(set(names)) != ncols:
        raise ValueError(f"Invalid table columns: {path}")
    table = {str(name): np.atleast_1d(value).ravel() for name, value in zip(names, values)}
    if any(len(value) != nrows for value in table.values()):
        raise ValueError(f"Invalid table row count: {path}")
    metadata = {k: v for k, v in content.items()
                if not k.startswith("__") and not isinstance(v, MatlabOpaque)}
    return table_name, table, metadata


def read_subjects(path):
    _, table, _ = read_table(path)
    return {str(s): dict(age_years=float(a), sex=str(g), height_m=float(h), mass_kg=float(m))
            for s, a, g, h, m in zip(table["Subject"], table["Age"], table["Gender"],
                                    table["Height"], table["Weight"])}
