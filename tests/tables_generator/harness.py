# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""Helpers to build and run the table generator in an isolated sandbox.

  * Tmat (Fortran, run from <root>/src) reads ../param/tmp_config and ../param/ICE3_constants.txt
    and writes ../tables/<type>/TmatCoefDiff_<band><type> (text)
  * the integration over the PSD (tables_generator/src/tmat_integration.py) reads the NetCDF version of that
    table (operadar/read/table_io.py to-netcdf) and writes TmatCoefInt_<scheme>_<n>M_<band><type>.nc
so every test builds a throw-away <root> tree that mimics tables_generator/. The integration is run with the
Python of the tests (numpy, scipy, xarray, netCDF4).
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
GEN = REPO / "tables_generator"
SRC = GEN / "src"
PARAM = GEN / "param"

# Order and fixed-column layout expected by the READ statements of Tmatrix.f
# (key, Fortran edit descriptor of the value). The prefix "key:" is skipped with nX.
PARAM_LAYOUT = [
    ("type", "A2"), ("band", "A2"), ("canting", "A6"), ("sigbeta", "F4.1"),
    ("DIEL", "A7"), ("ARfunc", "A4"), ("ARcnst", "F4.2"), ("DSTYfunc", "A4"),
    ("Frim", "F5.1"), ("LAM", "F5.1"), ("ELEVmin", "F4.1"), ("ELEVmax", "F4.1"),
    ("ELEVstep", "F4.1"), ("Tcmin", "F5.1"), ("Tcmax", "F5.1"), ("Tcstep", "F5.1"),
    ("expDmin", "F5.4"), ("expDmax", "F5.4"), ("expDstep", "F5.2"),
    ("Fwmin", "F4.2"), ("Fwstep", "F4.2"), ("Fwmax", "F4.2"),
]
MICRO_KEYS = ["ICE3", "LIMA", "ICJW", "LIMC"]

# Wavelengths (mm) used in the *_David2025AMT parameter files
LAM_MM = {"L": 190.4, "S": 106.2, "C": 53.2, "X": 31.9, "Ku": 20.0, "K": 15.0, "Ka": 8.4, "W": 3.15}


def lapack_dir() -> Path | None:
    """Directory holding liblapack.a and librefblas.a (env LAPACK_DIR or src/libFortran/lapack)."""
    candidates = [os.environ.get("LAPACK_DIR"), str(SRC / "libFortran" / "lapack")]
    for c in candidates:
        if c and (Path(c) / "liblapack.a").exists() and (Path(c) / "librefblas.a").exists():
            return Path(c)
    return None


def build(outdir: Path) -> Path:
    """Compile Tmat into outdir (needs gfortran + LAPACK)."""
    outdir.mkdir(parents=True, exist_ok=True)
    for f in ("Tmatrix.f", "ampld.par.f"):
        shutil.copy(SRC / f, outdir / f)
    lap = lapack_dir()
    subprocess.run(["gfortran", "-O2", "-w", "Tmatrix.f", f"-L{lap}", "-llapack", "-lrefblas", "-o", "Tmat"],
                   cwd=outdir, check=True, capture_output=True)
    return outdir / "Tmat"


def format_param(p: dict) -> str:
    """Write a TmatParam file with the same text layout as the files in param/."""
    def fmt(key, val):
        if isinstance(val, str):
            return val
        if key in ("ARcnst", "Fwmin", "Fwstep", "Fwmax"):
            return f"{val:.2f}"
        if key in ("expDmin", "expDmax", "expDstep") or key == "LAM":
            return f"{val:g}" if "." in f"{val:g}" else f"{val:.1f}"
        return f"{val:.1f}"
    lines = [f"{k}:{fmt(k, p[k])}" for k, _ in PARAM_LAYOUT]
    lines += [f"{k}:{p.get(k, '1M')}" for k in MICRO_KEYS]
    return "\n".join(lines) + "\n"


def default_param(**over) -> dict:
    p = dict(type="rr", band="S", canting="nocant", sigbeta=0.0, DIEL="Liebe91", ARfunc="BR02", ARcnst=1.0,
             DSTYfunc="RHOX", Frim=1.0, LAM=LAM_MM["S"], ELEVmin=0.0, ELEVmax=0.0, ELEVstep=1.0,
             Tcmin=10.0, Tcmax=10.0, Tcstep=1.0, expDmin=-1.0, expDmax=0.9, expDstep=0.1,
             Fwmin=0.0, Fwstep=0.1, Fwmax=0.0)
    if "band" in over and "LAM" not in over:
        over["LAM"] = LAM_MM[over["band"]]
    p.update(over)
    return p


class Sandbox:
    """A throw-away copy of the tables_generator tree, with the compiled Tmat."""

    def __init__(self, root: Path, tmat: Path):
        self.root = root
        (root / "src").mkdir(parents=True)
        (root / "tables").mkdir()
        shutil.copytree(PARAM, root / "param", ignore=shutil.ignore_patterns("TmatParam_*", "tmp_config"))
        shutil.copy(tmat, root / "src" / "Tmat")

    def run_tmat(self, param: dict) -> Path:
        typeh, band = param["type"], param["band"]
        (self.root / "param" / "tmp_config").write_text(format_param(param))
        (self.root / "tables" / typeh).mkdir(exist_ok=True)
        r = subprocess.run(["./Tmat"], cwd=self.root / "src", capture_output=True, text=True, timeout=int(os.environ.get("TMAT_TIMEOUT", "600")))
        out = self.root / "tables" / typeh / f"TmatCoefDiff_{band}{typeh}"
        self.last_stderr = r.stderr  # messages of the last Tmat run (warnings)
        if r.returncode != 0 or not out.exists():
            raise RuntimeError(f"Tmat failed ({r.returncode}):\n{r.stderr[-2000:]}")
        return out

    def integrate(self, coefdiff: Path, repo: str, typeh: str, band: str, scheme="ICE3", moment="1M",
                  snow_psd: str | None = None) -> Path:
        """Integrate a TmatCoefDiff text table over the PSD with tmat_integration.py (as generate_tables.sh):
        conversion to NetCDF in tables/<repo>/, then TmatCoefInt_<scheme>_<moment>_<band><type>.nc."""
        d = self.root / "tables" / repo
        d.mkdir(exist_ok=True)
        text = d / f"TmatCoefDiff_{band}{typeh}"
        if coefdiff != text:
            shutil.copy(coefdiff, text)
        subprocess.run([sys.executable, str(REPO / "operadar" / "read" / "table_io.py"), "to-netcdf", str(text),
                        "--keep-text"], check=True, capture_output=True)
        name = f"{scheme}-{snow_psd}" if snow_psd else scheme
        out = d / f"TmatCoefInt_{name}_{moment}_{band}{typeh}.nc"
        cmd = [sys.executable, str(SRC / "tmat_integration.py"), str(d), typeh, band, scheme, moment, "--out",
               str(out)] + (["--snow-psd", snow_psd] if snow_psd else [])
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
        if r.returncode != 0 or not out.exists():
            raise RuntimeError(f"tmat_integration.py failed ({r.returncode}):\n{r.stderr[-2000:]}")
        return out


def read_coefdiff(path: Path) -> list[dict]:
    """Rows of a TmatCoefDiff file (3 header lines, whitespace separated)."""
    lines = path.read_text().splitlines()
    names = lines[2].split()
    return [dict(zip(names, map(float, l.split()))) for l in lines[3:] if l.strip()]


def read_coefdiff_header(path: Path) -> dict:
    lines = path.read_text().splitlines()
    return dict(zip(lines[0].split(), lines[1].split()))


def read_coefint(path: Path) -> tuple[dict, list[dict]]:
    """(attributes, rows) of a TmatCoefInt NetCDF table: one row per (Tc, ELEV, Fw, M or Mmean), with the
    columns Tc, ELEV, Fw, M (content, kg m-3; mean mass, kg, for a 2-moment table) and the variables."""
    import numpy as np
    import xarray as xr
    with xr.open_dataset(path) as ds:
        attrs = dict(ds.attrs)
        mname = "Mmean" if "Mmean" in ds.dims else "M"
        grid = np.meshgrid(*(ds[d].values.astype(float) for d in ("Tc", "ELEV", "Fw", mname)), indexing="ij")
        cols = dict(zip(("Tc", "ELEV", "Fw", "M"), (g.ravel() for g in grid)))
        cols.update({v: ds[v].values.astype(float).ravel() for v in ds.data_vars})
    names = list(cols)
    return attrs, [dict(zip(names, map(float, vals))) for vals in zip(*cols.values())]
