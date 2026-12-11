#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""
Reading and writing of the lookup tables (NetCDF format).

Text tables (3 header lines: parameter names, parameter values, column names):
  * TmatCoefDiff_<band><type>             scattering coefficients of one particle, written by Tmat,
                                          rows ordered Tc > ELEV > Fw > D, columns separated by spaces
  * TmatCoefInt_<micro>_1M_<band><type> integrated over the size distribution, written by the Fortran
                                          TmatInt before 12/2026, rows ordered Tc > ELEV > Fw > M, columns
                                          separated by ';' (third column named Fw when the table is read or
                                          converted). The 2-moment tables and pristine ice of TmatInt had a
                                          concentration axis N: they are no longer read or converted, and are
                                          made again per particle by tmat_integration.py.

generate_tables.sh converts the TmatCoefDiff table to NetCDF (same name + '.nc') and deletes the text file;
tmat_integration.py writes the TmatCoefInt tables in NetCDF directly.
In the NetCDF file each column is a variable on the regular grid of the table:
  * TmatCoefDiff: dims (Tc, ELEV, Fw, D)
  * TmatCoefInt : dims (Tc, ELEV, Fw, M) for 1-moment species, M in kg/m3, and (Tc, ELEV, Fw, Mmean) for
    2-moment species and pristine ice (attribute layout = per_particle): coefficients of one particle per m3
    as a function of the mean mass Mmean = M/N (kg).
The header parameters (Tcmin, ELEVstep, expMmax, LAM, canting, ...) are global attributes, and the three
original header lines are kept (attributes header_line1/2/3).

Examples
--------
>>> import xarray as xr
>>> ds = xr.open_dataset("TmatCoefInt_ICE3_1M_Crr.nc")
>>> ds.zdr.sel(Tc=10, ELEV=0, Fw=0).plot(x="M", xscale="log")

Command line:
    python table_io.py to-netcdf TABLE [TABLE ...] [--keep-text]
"""

import os
import sys
import numpy as np
import pandas as pd

# The Fortran programs write 'Infinity' (rhohv of cells with an extremely small signal, see the wiki):
# read as NaN, as operadar always did
_TEXT_OPTIONS = dict(skipinitialspace=True, na_values=["Infinity", "-Infinity", "NaN"])


# ----------------------------------------------------------------------------------------------
# Paths and header
# ----------------------------------------------------------------------------------------------
def table_path(path: str) -> str:
    """Return the existing file for a table given with or without '.nc'
    (the NetCDF file is preferred, the text file is the fallback for tables not converted)."""
    base = path[:-3] if path.endswith(".nc") else path
    for candidate in (base + ".nc", base):
        if os.path.isfile(candidate):
            return candidate
    raise FileNotFoundError(f"Lookup table not found: {base}(.nc)")


def is_netcdf(path: str) -> bool:
    with open(path, "rb") as f:
        magic = f.read(4)
    return magic[:3] == b"CDF" or magic == b"\x89HDF"


def _convert(value: str):
    value = value.strip()
    try:
        return float(value)
    except ValueError:
        return value


def _read_text_header(path: str):
    with open(path) as f:
        lines = [f.readline().rstrip("\n") for _ in range(3)]
    sep = ";" if ";" in lines[0] else None
    names = lines[0].split(sep)
    values = lines[1].split(sep)
    params = {n.strip(): _convert(v) for n, v in zip(names, values)}
    columns = [c.strip() for c in lines[2].split(sep) if c.strip()]
    kind = "Int" if sep == ";" else "Diff"
    if kind == "Int":
        name = os.path.basename(path)
        if "_2M_" in name or name.endswith("ii"):
            raise ValueError(f"{path}: 2-moment (or pristine ice) text table of the Fortran TmatInt, with a "
                             "concentration axis N, no longer read: make the table again per particle from the "
                             "TmatCoefDiff table with tables_generator/src/tmat_integration.py (or "
                             "generate_tables.sh)")
        # third grid column of the integrated text tables (generic name in the Fortran TmatInt files): Fw
        columns[2] = "Fw"
        lines[2] = sep.join(columns)
    return kind, sep, lines, params, columns


# ----------------------------------------------------------------------------------------------
# Text -> NetCDF
# ----------------------------------------------------------------------------------------------
def _grid_shape(kind: str, path: str, params: dict) -> tuple[list[str], list[int]]:
    """Dimensions and size of the table grid from the header parameters."""
    def n(prefix):
        return int(round((params[prefix + "max"] - params[prefix + "min"]) / params[prefix + "step"])) + 1
    if kind == "Diff":
        return ["Tc", "ELEV", "Fw", "D"], [n("Tc"), n("ELEV"), n("Fw"), n("expD")]
    return ["Tc", "ELEV", "Fw", "M"], [n("Tc"), n("ELEV"), n("Fw"), n("expM")]


def text_to_netcdf(path: str, ncpath: str | None = None, complevel: int = 4) -> str:
    """Convert a text table (TmatCoefDiff or TmatCoefInt) to NetCDF. Returns the NetCDF path.
    The file is read by blocks of temperatures, so the memory used is about the size of the NetCDF
    arrays (4 bytes per value)."""
    import xarray as xr

    kind, sep, lines, params, columns = _read_text_header(path)
    ncpath = ncpath or path + ".nc"
    dims, shape = _grid_shape(kind, path, params)
    grid = dims  # the grid columns of the text table have the names of the dimensions
    block = int(np.prod(shape[1:]))  # rows of one temperature
    values = {c: np.empty(shape, dtype=np.float32) for c in columns if c not in grid}
    coords = {d: None for d in dims}
    reader = pd.read_csv(path, sep=r"\s+" if sep is None else sep, skiprows=3, header=None, names=columns,
                         dtype=np.float64, engine="c", chunksize=block, **_TEXT_OPTIONS)
    it = -1
    for it, chunk in enumerate(reader):
        if it >= shape[0] or len(chunk) != block:
            raise ValueError(f"{path}: more rows than the {' x '.join(map(str, shape))} grid of the header, "
                             "or a temperature with missing rows (incomplete table?)")
        sub = shape[1:]
        # grid columns: the rows must be ordered Tc > ELEV > Fw > M (or D) on the grid of the header
        tc = chunk[grid[0]].to_numpy()
        if not np.all(tc == tc[0]):
            raise ValueError(f"{path}: rows are not ordered by temperature blocks")
        if it == 0:
            coords[dims[0]] = []
            for axis, (col, dim) in enumerate(zip(grid[1:], dims[1:])):
                index = [0, 0, 0]
                index[axis] = slice(None)
                coords[dim] = chunk[col].to_numpy().reshape(sub)[tuple(index)].copy()
        for axis, (col, dim) in enumerate(zip(grid[1:], dims[1:])):
            expected = np.expand_dims(coords[dim], [a for a in range(3) if a != axis])
            if not np.array_equal(chunk[col].to_numpy().reshape(sub), np.broadcast_to(expected, sub)):
                raise ValueError(f"{path}: rows are not ordered {' > '.join(grid)} on a regular grid")
        coords[dims[0]].append(tc[0])
        for c in values:
            v = chunk[c].to_numpy().reshape(sub)
            v32 = v.astype(np.float32)
            lost = ((v32 == 0) & (v != 0)) | (np.isinf(v32) & np.isfinite(v))
            if lost.any() and values[c].dtype == np.float32:
                values[c] = values[c].astype(np.float64)  # float32 cannot store a value: keep float64
            values[c][it] = v if values[c].dtype == np.float64 else v32
    if it + 1 != shape[0]:
        raise ValueError(f"{path}: {it + 1} temperatures, {shape[0]} expected from the header (incomplete table?)")
    coords[dims[0]] = np.array(coords[dims[0]])

    encoding = {c: {"zlib": True, "complevel": complevel, "shuffle": True} for c in values}
    attrs = dict(params)
    attrs.update(header_line1=lines[0], header_line2=lines[1], header_line3=lines[2],
                 table_kind="TmatCoef" + kind, columns=" ".join(columns),
                 source_text_file=os.path.basename(path))
    ds = xr.Dataset({c: (dims, v) for c, v in values.items()}, coords=coords, attrs=attrs)
    units = {"Tc": "degC", "ELEV": "degree", "Fw": "1", "M": "kg m-3", "D": "mm"}
    for dim in dims:
        ds[dim].attrs["units"] = units[dim]
    tmp = ncpath + ".part"
    ds.to_netcdf(tmp, encoding=encoding, format="NETCDF4")
    os.replace(tmp, ncpath)
    return ncpath


# ----------------------------------------------------------------------------------------------
# Reading (operadar and plot tools)
# ----------------------------------------------------------------------------------------------
def read_table_params(path: str) -> dict:
    """Header parameters of a table (Tcmin, Tcstep, ..., LAM, canting ...), NetCDF or text."""
    path = table_path(path)
    if is_netcdf(path):
        import xarray as xr
        with xr.open_dataset(path) as ds:
            return {k: (v.item() if hasattr(v, "item") else v) for k, v in ds.attrs.items()
                    if not k.startswith("header_line") and k not in ("columns", "table_kind", "source_text_file")}
    return _read_text_header(path)[3]


def read_table_columns(path: str, columns: list[str] | None = None, inf_to_nan: bool = True) -> dict:
    """Read the requested columns of a table as 1D float arrays in the row order of the text
    tables (Tc > ELEV > Fw > M, Mmean or D). Only these columns are read from a NetCDF file.
    The grid columns have the names of the dimensions of the table: 'Tc', 'ELEV', 'Fw', 'M', 'Mmean' or 'D'.
    columns=None reads all the columns (grid, then variables)."""
    path = table_path(path)
    out = {}
    if is_netcdf(path):
        import xarray as xr
        with xr.open_dataset(path) as ds:
            dims = [d for d in ("Tc", "ELEV", "Fw", "D", "M", "Mmean") if d in ds.dims]
            if columns is None:
                columns = dims + list(ds.data_vars)
            if any(c in dims for c in columns):
                grids = dict(zip(dims, np.meshgrid(*[ds[d].values for d in dims], indexing="ij")))
            for c in columns:
                if c in dims:
                    out[c] = grids[c].ravel()
                elif c in ds:
                    out[c] = ds[c].transpose(*dims).values.ravel()
                else:
                    raise KeyError(f"Column '{c}' not in {path}")
    else:
        kind, sep, lines, params, all_columns = _read_text_header(path)
        if columns is None:
            columns = all_columns
        df = pd.read_csv(path, sep=r"\s+" if sep is None else sep, skiprows=3, header=None,
                         names=all_columns, usecols=list(dict.fromkeys(columns)), dtype=np.float64,
                         **_TEXT_OPTIONS)
        out = {c: df[c].to_numpy() for c in columns}
    if inf_to_nan:
        for c, v in out.items():
            if v.dtype.kind == "f":
                bad = np.isinf(v)
                if bad.any():
                    if not v.flags.writeable:
                        v = out[c] = v.copy()
                    v[bad] = np.nan
    return out


def read_table_dataframe(path: str, columns: list[str] | None = None) -> pd.DataFrame:
    """Table as a pandas DataFrame with the same columns as the text tables (for the plot tools)."""
    return pd.DataFrame(read_table_columns(path, columns))


def open_table(path: str):
    """Table as an xarray Dataset (NetCDF tables only)."""
    import xarray as xr
    return xr.open_dataset(table_path(path))


# ----------------------------------------------------------------------------------------------
# Command line
# ----------------------------------------------------------------------------------------------
def _main(argv):
    import argparse
    parser = argparse.ArgumentParser(description="Convert text lookup tables to NetCDF.")
    sub = parser.add_subparsers(dest="cmd", required=True)
    p1 = sub.add_parser("to-netcdf", help="text table(s) -> TABLE.nc (deletes the text file unless --keep-text)")
    p1.add_argument("tables", nargs="+")
    p1.add_argument("--keep-text", action="store_true")
    args = parser.parse_args(argv)
    for t in args.tables:
        nc = text_to_netcdf(t)
        if not args.keep_text:
            os.remove(t)
        print(f"{t} -> {nc}")


if __name__ == "__main__":
    _main(sys.argv[1:])
