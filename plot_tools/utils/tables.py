# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""Access to the lookup tables for the plot tools (NetCDF <table>.nc, or 1-moment text tables not converted).

Uses operadar/read/table_io.py of this repository (not the installed operadar package, which may be another
version or another copy of the code), so that the plot tools always read the tables as the code next to them."""
import importlib.util
import os

_TABLE_IO = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "operadar", "read", "table_io.py")
_spec = importlib.util.spec_from_file_location("_plot_tools_table_io", _TABLE_IO)
_table_io = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_table_io)
table_path, read_table_params = _table_io.table_path, _table_io.read_table_params
read_table_dataframe, open_table = _table_io.read_table_dataframe, _table_io.open_table


def table_exists(path: str) -> bool:
    """True if the table exists as <path>.nc or as the text file <path>."""
    return os.path.isfile(path) or os.path.isfile(path + ".nc")


def is_per_particle(df) -> bool:
    """True for a table of layout per_particle (2-moment species and pristine ice): coefficients of one particle
    per m3 as a function of the mean mass Mmean = M/N."""
    return "Mmean" in df


def at_concentration(name: str, values, N: float):
    """Value of the variable `name` (Zh, Zdr, Rhohv, Kdp, Ah, Av: names of the plot tools) of a per_particle
    table for N particles per m3 (the coefficients of N particles of mean mass M/N are N times those of one
    particle): Zh + 10 log10(N), Kdp, Ah, Av times N, Zdr and Rhohv unchanged. The content is M = N Mmean."""
    import numpy as np
    if name == "Zh":
        return values + 10.0 * np.log10(N)
    if name in ("Kdp", "Ah", "Av"):
        return values * N
    return values
