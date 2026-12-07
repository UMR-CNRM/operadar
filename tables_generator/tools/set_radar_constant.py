# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""Recompute zhh and zhhR of existing lookup tables (TmatCoefDiff_*.nc, TmatCoefInt_*.nc) with the conventional
|K|^2 of the radar band (operadar/radar/dielectric_factor.py), from sighh and sighhR. The other variables do
not depend on |K|^2 (Zdr is a ratio of cross sections). Tables generated before 12/2026 used |K|^2 of water at
each temperature (complex refractive index in Tmat, real part only in TmatInt).

    python tables_generator/tools/set_radar_constant.py FOLDER [FOLDER ...]

FOLDER: a folder of tables_generator/tables/ or a path. Tables that already have the attribute K2 are skipped.
"""
import os
import sys
from pathlib import Path

import numpy as np
import xarray as xr

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from operadar.radar.dielectric_factor import conventional_K2, radar_constant  # noqa: E402


def round_sig(x, n):
    with np.errstate(all="ignore"):
        e = np.floor(np.log10(np.abs(x)))
        f = 10.0 ** (n - 1 - np.where(np.isfinite(e), e, 0))
        return np.where((x == 0) | ~np.isfinite(x), x, np.round(x * f) / f)


def update(path):
    with xr.open_dataset(path) as ds:
        if "K2" in ds.attrs:
            return False
        ds = ds.load()
    lam = float(ds.attrs["LAM"])
    k2 = conventional_K2(lam)
    rc = radar_constant(lam, k2)
    for z, s in (("zhh", "sighh"), ("zhhR", "sighhR")):
        if z not in ds or s not in ds:
            continue
        sig = ds[s].values.astype(np.float64)
        with np.errstate(all="ignore"):
            new = np.where(sig > 0, 10 * np.log10(rc * sig), ds[z].values)
        if ds.attrs.get("table_kind") == "TmatCoefInt":
            new = round_sig(new, 4)  # 4 significant digits as the other columns
        ds[z].values = new.astype(ds[z].dtype)
    ds.attrs.update(K2=k2, K2_convention="zhh, zhhR: radar constant with the conventional |K|^2 of the band")
    enc = {v: {"zlib": True, "complevel": 4, "shuffle": True} for v in ds.data_vars}
    tmp = str(path) + ".part"
    ds.to_netcdf(tmp, encoding=enc, format="NETCDF4")
    os.replace(tmp, path)
    return True


def main(folders):
    for folder in folders:
        d = Path(folder)
        if not d.is_dir():
            d = REPO / "tables_generator" / "tables" / folder
        files = sorted(f for f in d.glob("TmatCoef*.nc") if not f.is_symlink())
        n = sum(update(f) for f in files)
        print(f"{d}: {n} table(s) updated, {len(files) - n} already done", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
