# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""Tests of the lookup-table generator (tables_generator/ + generate_tables.sh).

Run from the repository root with:
    LAPACK_DIR=<folder with liblapack.a and librefblas.a> pytest tests/tables_generator
then open tests/tables_generator/report/test_report.html (see README.md in this folder).

Fortran tests need gfortran and a LAPACK/refBLAS build (LAPACK_DIR, default
tables_generator/src/libFortran/lapack); they are skipped otherwise. The integration over the PSD
(tables_generator/src/tmat_integration.py) needs numpy, scipy, xarray and netCDF4.

Tests marked xfail(strict=True) document known bugs: they fail until the bug is fixed,
then are reported as "BUG FIXED?" as a reminder to remove the marker. (None at the moment.)
"""
from __future__ import annotations

import math
import os
import sys
import re
import shutil
import stat
import subprocess
from pathlib import Path

import numpy as np
import pytest

from harness import (LAM_MM, MICRO_KEYS, PARAM, PARAM_LAYOUT, REPO, SRC, Sandbox, build, default_param,
                     format_param, lapack_dir, read_coefdiff, read_coefdiff_header, read_coefint)

RHOI = 916.0  # solid ice density used in Tmatrix.f (kg/m3)

needs_fortran = pytest.mark.skipif(shutil.which("gfortran") is None or lapack_dir() is None,
                                   reason="gfortran or LAPACK (LAPACK_DIR) not available")


# ---------------------------------------------------------------------------------------------
# Fixtures and helpers
# ---------------------------------------------------------------------------------------------
@pytest.fixture(scope="session")
def binaries(tmp_path_factory):
    if shutil.which("gfortran") is None or lapack_dir() is None:
        pytest.skip("gfortran or LAPACK (LAPACK_DIR) not available")
    return build(tmp_path_factory.mktemp("build"))


@pytest.fixture
def sandbox(tmp_path, binaries):
    return Sandbox(tmp_path / "gen", binaries)


def water_K2(tk, freq):
    """|K|^2 of liquid water (Liebe et al. 1991, complex refractive index)."""
    theta = 1 - 300.0 / tk
    ez = 77.66 - 103.3 * theta
    einf = 0.066 * ez
    eps = einf + (ez - einf) / (1.0 - 1j * freq / ((20.27 + 146.5 * theta + 314.0 * theta ** 2) * 1e9))
    return abs((eps - 1) / (eps + 2)) ** 2


def band_K2(lam_mm):
    sys.path.insert(0, str(REPO))
    from operadar.radar.dielectric_factor import conventional_K2
    return conventional_K2(lam_mm)


def tmat_rows(sandbox, **param):
    return read_coefdiff(sandbox.run_tmat(default_param(**param)))


def resu_rows(sandbox, typeh, band):
    """D, RHOP from the TmatResu side file written by Tmat."""
    lines = (sandbox.root / "tables" / typeh / f"TmatResu_{band}{typeh}").read_text().splitlines()[1:]
    return [dict(D=float(l.split()[0]), RHOP=float(l.split()[4])) for l in lines]


def col(rows, key):
    return [r[key] for r in rows]


# =============================================================================================
PARAM_FILES = sorted(p for p in PARAM.glob("TmatParam_*") if not p.name.endswith(".ref"))
KNOWN_BAD: dict[str, str] = {}  # file name -> reason (strict xfail) for known-defective parameter files
PARAM_CASES = [pytest.param(p, id=p.name, marks=pytest.mark.xfail(strict=True, reason=KNOWN_BAD[p.name]))
               if p.name in KNOWN_BAD else pytest.param(p, id=p.name) for p in PARAM_FILES]
PREDEFINED_FILES = [p for p in PARAM_FILES if p.name.endswith(("_David2025AMT", "_David2026PhD"))]


class TestParameterFiles:
    """1. Parameter files (param/TmatParam_*, *_constants.txt)

    Tmat reads its parameter file line by line with fixed Fortran formats, so a missing
    line or a value that does not fit silently shifts or truncates everything after it.
    These checks only need Python.
    """

    @staticmethod
    def parse(path: Path) -> dict:
        lines = path.read_text().splitlines()
        out = {}
        for (key, fmt), line in zip(PARAM_LAYOUT, lines):
            k, _, v = line.partition(":")
            assert k == key, f"{path.name}: expected key '{key}' got '{k}' (Tmatrix.f reads lines by position)"
            width = int(re.match(r"[AF](\d+)", fmt).group(1))
            assert len(v) <= width, f"{path.name}: '{line}' does not fit the Fortran edit descriptor {fmt}"
            out[k] = v if fmt.startswith("A") else float(v)
        for key, line in zip(MICRO_KEYS, lines[len(PARAM_LAYOUT):]):
            k, _, v = line.partition(":")
            assert k == key and v in ("1M", "2M"), f"{path.name}: bad microphysics line '{line}'"
            out[k] = v
        return out

    @pytest.mark.parametrize("path", PARAM_CASES)
    def test_param_file_layout(self, path):
        """Each TmatParam file has the 26 lines in the order Tmat reads them, every value fits its Fortran
        format, min/max/step ranges are consistent, and type/band/wavelength match the file name.

        Wavelengths expected per band (mm): L 190.4, S 106.2, C 53.2, X 31.9, Ku 20.0, K 15.0, Ka 8.4, W 3.15."""
        p = self.parse(path)
        for name in ("ELEV", "Tc", "expD", "Fw"):
            lo, hi, step = p[name + "min"], p[name + "max"], p[name + "step"]
            assert hi >= lo, f"{name}max < {name}min"
            assert step > 0
            n = (hi - lo) / step
            assert abs(n - round(n)) < 1e-6, f"{name} range is not a whole number of steps"
        m = re.match(r"TmatParam_(L|S|C|X|Ku|Ka|K|W)(\w\w)(_|$)", path.name)
        assert m, "unexpected file name"
        assert p["band"] == m.group(1)
        assert p["type"] == m.group(2)
        assert abs(p["LAM"] - LAM_MM[p["band"]]) < 0.06, f"LAM={p['LAM']} inconsistent with band {p['band']}"
        assert p["canting"] in ("nocant", "analyt", "orient")
        assert p["DIEL"] in ("Liebe91", "RY19dry", "LBwetgr", "MGwMA08", "RY11ws")
        assert p["ARfunc"] in ("BR02", "CNST", "AUds", "RYdg", "RYwg", "RYws")

    # Options of the predefined configurations (canting, sigbeta, ARfunc, ARcnst), from Table 4.3 of C. David's
    # PhD thesis (2026): REF = David et al. (2025, AMT), NEW = thesis. Hail is included in graupel in the thesis
    # (same options as graupel); wet hail as wet graupel; cloud droplets are spheres. ARcnst is only used by
    # CNST, and by AUds/RYdg/RYwg as the axis ratio of large particles (0.75 for AUds, 0.8 for RYdg).
    EXPECTED_OPTIONS = {
        "David2025AMT": {"rr": ("nocant", 0, "BR02", None), "cl": ("nocant", 0, "CNST", 1.0),
                         "cs": ("nocant", 0, "CNST", 1.0), "ii": ("nocant", 0, "CNST", 1.0),
                         "ss": ("nocant", 0, "AUds", 0.75), "gg": ("nocant", 0, "RYdg", 0.8),
                         "hh": ("nocant", 0, "RYdg", 0.8), "wg": ("nocant", 0, "RYwg", 0.8),
                         "wh": ("nocant", 0, "RYwg", 0.8)},
        "David2026PhD": {"rr": ("orient", 10, "BR02", None), "cl": ("nocant", 0, "CNST", 1.0),
                         "cs": ("nocant", 0, "CNST", 1.0), "ii": ("orient", 10, "CNST", 0.2),
                         "ss": ("orient", 40, "CNST", 0.6), "gg": ("orient", 40, "RYdg", 0.8),
                         "hh": ("orient", 40, "RYdg", 0.8), "wg": ("orient", 40, "RYwg", 0.8),
                         "wh": ("orient", 40, "RYwg", 0.8)},
    }

    @pytest.mark.parametrize("config", ["David2025AMT", "David2026PhD"])
    @pytest.mark.parametrize("typeh", ["rr", "cl", "cs", "ii", "ss", "gg", "hh", "wg", "wh"])
    def test_predefined_config_options(self, config, typeh):
        """The predefined configurations use the options of the publications at every band: David2025AMT
        (David et al. 2025, AMT: no canting, spherical pristine ice) and David2026PhD (C. David's PhD thesis,
        Table 4.3: canting of rain and ice, oblate pristine ice and snow). Only the diameter, temperature and
        elevation ranges may differ between bands. The canting of David2026PhD uses the orientation
        averaging (canting=orient), valid at all the elevations of the tables."""
        files = sorted(PARAM.glob(f"TmatParam_*{typeh}_{config}"))
        assert files, f"no {typeh} file for {config}"
        # David2025AMT is kept at C band only; David2026PhD (the default) exists at the 8 bands
        assert len(files) == (1 if config == "David2025AMT" else 8), [f.name for f in files]
        keys = ("canting", "sigbeta", "DIEL", "ARfunc", "ARcnst", "DSTYfunc", "Frim")
        opts = {f.name: tuple(self.parse(f)[k] for k in keys) for f in files}
        assert len(set(opts.values())) == 1, opts
        p = self.parse(files[0])
        cant, sig, arf, arc = self.EXPECTED_OPTIONS[config][typeh]
        assert (p["canting"], p["sigbeta"], p["ARfunc"]) == (cant, sig, arf)
        if arc is not None:
            assert p["ARcnst"] == pytest.approx(arc)

    @pytest.mark.parametrize("typeh", ["rr", "cl", "cs", "ii", "ss", "gg", "hh", "wg", "wh"])
    def test_base_files_are_david2026phd(self, typeh):
        """The base files TmatParam_<band><type> copied by --newConf are the David2026PhD configuration at the
        8 bands (same microphysical options, temperature and elevation ranges as the default configuration)."""
        keys = ("canting", "sigbeta", "DIEL", "ARfunc", "ARcnst", "DSTYfunc", "Frim",
                "ELEVmin", "ELEVmax", "ELEVstep", "Tcmin", "Tcmax")
        ref = self.parse(PARAM / f"TmatParam_C{typeh}_David2026PhD")
        for band in ["L", "S", "C", "X", "Ku", "K", "Ka", "W"]:
            base = PARAM / f"TmatParam_{band}{typeh}"
            assert base.exists(), base.name
            p = self.parse(base)
            assert all(p[k] == ref[k] for k in keys), (base.name, {k: (p[k], ref[k]) for k in keys if p[k] != ref[k]})
            phd = PARAM / f"TmatParam_{band}{typeh}_David2026PhD"
            assert phd.read_text() == base.read_text(), f"{base.name} differs from {phd.name}"

    @pytest.mark.parametrize("path", [p for p in PREDEFINED_FILES if re.match(r"TmatParam_[A-Za-z]+(gg|hh|wg|wh)_", p.name)],
                             ids=lambda p: p.name)
    def test_graupel_hail_temperature_ranges(self, path):
        """Dry graupel and hail cover -40 to 0 C (solid ice is computed at min(T, 0 C): rows above 0 C would be
        identical); wet graupel and wet hail -40 to 30 C (the water permittivity depends on the temperature)."""
        p = self.parse(path)
        wet = re.match(r"TmatParam_[A-Za-z]+w[gh]_", path.name) is not None
        assert (p["Tcmin"], p["Tcmax"]) == ((-40.0, 30.0) if wet else (-40.0, 0.0))

    @pytest.mark.parametrize("path", [p for p in PARAM_FILES if re.match(r"TmatParam_[A-Za-z]+wh", p.name)],
                             ids=lambda p: p.name)
    def test_wet_hail_covers_hail_sizes(self, path):
        """Wet hail covers the same diameters as hail (up to 100 mm): in the mixed phase all the hail content
        is moved to wet hail, so a smaller table would cut the large hailstones."""
        hail = PARAM / path.name.replace("wh", "hh", 1)
        assert self.parse(path)["expDmax"] >= self.parse(hail)["expDmax"] == 2.0

    @pytest.mark.parametrize("path", PREDEFINED_FILES, ids=lambda p: p.name)
    def test_predefined_configs_cover_0_to_90deg(self, path):
        """The predefined configurations cover all elevations, from 0 to 90 degrees (ground radars at any
        elevation, vertically pointing and spaceborne radars), so no separate 'vertical' configuration is needed."""
        p = self.parse(path)
        assert p["ELEVmin"] == 0.0 and p["ELEVmax"] == 90.0

    @pytest.mark.parametrize("path", [p for p in PARAM_FILES if re.match(r"TmatParam_[A-Za-z]+ss", p.name)],
                             ids=lambda p: p.name)
    def test_snow_tables_start_at_10_microns(self, path):
        """Snow parameter files start at D = 0.01 mm (expDmin = -2): the ICE3 snow distribution at low content
        is made of very small particles, which a 0.1 mm lower limit misses (Zh of -290 dBZ at 1 mg/m3)."""
        assert self.parse(path)["expDmin"] <= -2.0

    @pytest.mark.parametrize("path", [p for p in PARAM_FILES if re.match(r"TmatParam_[A-Za-z]+ss", p.name)],
                             ids=lambda p: p.name)
    def test_snow_tables_reach_100_mm(self, path):
        """Snow tables go up to 158 mm below W band, and to 91 mm at W band, where the T-matrix does not
        converge beyond ~91 mm (expDmax 2.0 failed in Nov. 2026): with 50 mm, only 87 % of the ICE3 snow mass
        was inside the table at 3 g/m3."""
        p = self.parse(path)
        assert p["expDmax"] >= (1.96 if "Wss" in path.name else 2.2)

    def test_mass_diameter_constants_consistent_between_schemes(self, report):
        """The mass-diameter coefficients a, b of each species are identical in all *_constants.txt files.

        Tmat (scattering per diameter) always reads a, b from ICE3_constants.txt whereas tmat_integration.py
        integrates with the constants of the chosen scheme, so a per-diameter table is only valid for every scheme
        if a and b are the same."""
        def ab(f):
            rows = [l.split() for l in (PARAM / f).read_text().splitlines()[1:] if l.strip()]
            return {r[0]: (float(r[1]), float(r[2])) for r in rows}
        files = ["ICE3_constants.txt", "LIMA_constants.txt", "ICJW_constants.txt", "LIMC_constants.txt"]
        tabs = {f: ab(f) for f in files}
        species = list(tabs["ICE3_constants.txt"])
        report.table("a [kg m^-b], b per species and scheme", ["species"] + [f.split("_")[0] for f in files],
                     [[sp] + ["%g, %g" % tabs[f][sp] if sp in tabs[f] else "-" for f in files] for sp in species])
        ref = tabs["ICE3_constants.txt"]
        for f in files[1:]:
            for sp, val in tabs[f].items():
                if sp in ref:
                    assert val == ref[sp], f"{f}: a,b of '{sp}' differ from ICE3 ({val} vs {ref[sp]})"


# =============================================================================================
@needs_fortran
class TestTmat:
    """2. Tmat: scattering coefficients for one particle (TmatCoefDiff tables)

    Tmat is run on small configurations in a temporary folder. Its results are compared with
    physical limits that are known exactly: Rayleigh scattering for small particles, spheres,
    vertical incidence, zero canting.
    """

    def test_tmat_header_roundtrip(self, sandbox):
        """The TmatCoefDiff file has the expected header and rows ordered Tc > ELEV > Fw > D,
        which is the order of the NetCDF conversion (dimensions Tc, ELEV, Fw, D)."""
        path = sandbox.run_tmat(default_param(Tcmin=-5.0, Tcmax=5.0, Tcstep=5.0, ELEVmax=10.0, ELEVstep=10.0))
        h = read_coefdiff_header(path)
        assert float(h["Tcmin"]) == -5.0 and float(h["Tcmax"]) == 5.0 and float(h["ELEVmax"]) == 10.0
        rows = read_coefdiff(path)
        assert len(rows) == 3 * 2 * 20  # nTc * nELEV * nD (nFw = 1)
        assert [r["Tc"] for r in rows[::40]] == [-5.0, 0.0, 5.0]
        assert [r["ELEV"] for r in rows[:40:20]] == [0.0, 10.0]

    @pytest.mark.parametrize("band", ["S", "C", "X"])
    def test_tmatrix_matches_rayleigh_for_small_drops(self, sandbox, report, band):
        """For raindrops much smaller than the wavelength (D < 0.5 mm), T-matrix and Rayleigh give the same
        Zh (within 0.05 dB) and Zdr (within 0.01 dB). For bigger drops they diverge (Mie effects), mostly at X band."""
        rows = tmat_rows(sandbox, band=band, expDmin=-1.0, expDmax=0.9, expDstep=0.05)
        d = col(rows, "D")
        with report.figure(f"Rain, {band} band, 10 C, elevation 0: T-matrix vs Rayleigh (tested for D < 0.5 mm)",
                           ncols=2) as ax:
            ax[0].semilogx(d, col(rows, "zhh"), label="T-matrix")
            ax[0].semilogx(d, col(rows, "zhhR"), "--", label="Rayleigh")
            ax[0].set(xlabel="D (mm)", ylabel="Zh of one drop per m3 (dBZ)")
            ax[1].semilogx(d, col(rows, "zdr"), label="T-matrix")
            ax[1].semilogx(d, col(rows, "zdrR"), "--", label="Rayleigh")
            for a in ax:
                a.axvspan(min(d), 0.5, color="green", alpha=0.08, label="tested range")
            ax[1].set(xlabel="D (mm)", ylabel="Zdr (dB)")
        for r in rows:
            if r["D"] < 0.5:
                assert abs(r["zhh"] - r["zhhR"]) < 0.05, r
                assert abs(r["zdr"] - r["zdrR"]) < 0.01, r

    def test_spheres_have_no_polarimetric_signature(self, sandbox, report):
        """Spherical drops (axis ratio 1) give Zdr = 0, rhohv = 1 and Kdp = 0 at all sizes."""
        rows = tmat_rows(sandbox, band="C", ARfunc="CNST", ARcnst=1.0, expDmin=-1.0, expDmax=0.8)
        with report.figure("Spheres at C band", ncols=2) as ax:
            ax[0].semilogx(col(rows, "D"), col(rows, "zdr"), "o-")
            ax[0].set(xlabel="D (mm)", ylabel="Zdr (dB)", ylim=(-0.1, 0.1))
            ax[1].semilogx(col(rows, "D"), col(rows, "rhohv"), "o-")
            ax[1].set(xlabel="D (mm)", ylabel="rhohv", ylim=(0.99, 1.01))
        for r in rows:
            assert abs(r["zdr"]) < 1e-3 and abs(r["rhohv"] - 1) < 1e-6 and abs(r["kdp"]) < 1e-8, r

    def test_rain_signature_low_and_vertical_elevation(self, sandbox, report):
        """S band: oblate raindrops seen horizontally give Zdr > 0 increasing with D, Kdp > 0 and Ah >= Av.
        Seen from below (elevation 90 deg) they look circular: Zdr = 0 and Kdp = 0."""
        low = tmat_rows(sandbox, band="S", expDmin=-0.5, expDmax=0.85, expDstep=0.05)
        vert = tmat_rows(sandbox, band="S", ELEVmin=90.0, ELEVmax=90.0, expDmin=-0.5, expDmax=0.85, expDstep=0.05)
        with report.figure("Rain at S band, elevation 0 vs 90 deg", ncols=2) as ax:
            for rows, lab in ((low, "elev 0"), (vert, "elev 90")):
                ax[0].plot(col(rows, "D"), col(rows, "zdr"), label=lab)
                ax[1].plot(col(rows, "D"), col(rows, "kdp"), label=lab)
            ax[0].set(xlabel="D (mm)", ylabel="Zdr (dB)")
            ax[1].set(xlabel="D (mm)", ylabel="Kdp of one drop per m3 (deg/km)")
        big = [r for r in low if r["D"] >= 1]
        zdr = col(big, "zdr")
        assert all(z > 0 for z in zdr) and zdr == sorted(zdr), zdr
        assert all(r["kdp"] > 0 and r["Ah"] >= r["Av"] for r in big)
        for r in vert:
            assert abs(r["zdr"]) < 1e-3 and abs(r["kdp"]) < 1e-6, r

    def test_canting(self, sandbox, report):
        """Canting option 'analyt': with a zero canting width it equals 'nocant' exactly, and a wider
        canting distribution (20 deg) reduces Zdr and Kdp."""
        common = dict(band="C", expDmin=0.0, expDmax=0.8, expDstep=0.05)
        nocant = tmat_rows(sandbox, canting="nocant", **common)
        zero = tmat_rows(sandbox, canting="analyt", sigbeta=0.0, **common)
        wide = tmat_rows(sandbox, canting="analyt", sigbeta=20.0, **common)
        with report.figure("Rain at C band: effect of the canting angle distribution width", ncols=2) as ax:
            for rows, lab, st in ((nocant, "nocant", "-"), (zero, "analyt, 0 deg", "--"), (wide, "analyt, 20 deg", "-")):
                ax[0].plot(col(rows, "D"), col(rows, "zdr"), st, label=lab)
                ax[1].plot(col(rows, "D"), col(rows, "kdp"), st, label=lab)
            ax[0].set(xlabel="D (mm)", ylabel="Zdr (dB)")
            ax[1].set(xlabel="D (mm)", ylabel="Kdp (deg/km)")
        for ra, rb in zip(zero, nocant):
            for k in ("sighh", "sigvv", "kdp", "Ah", "Av", "REdeltaco"):
                assert ra[k] == pytest.approx(rb[k], rel=1e-4, abs=1e-30), k
        for rw, rb in zip(wide, nocant):
            assert 0 < rw["zdr"] < rb["zdr"] and 0 < rw["kdp"] < rb["kdp"]

    ELEV_0_90 = dict(ELEVmin=0.0, ELEVmax=90.0, ELEVstep=30.0)

    def test_rayleigh_columns_follow_the_elevation(self, sandbox, report):
        """The Rayleigh columns depend on the elevation like the T-matrix ones: for small drops they agree
        at every elevation, and Zdr = 0 at 90 deg (the old code computed Rayleigh at 0 deg for every
        elevation: Zdr of 2.25 dB at vertical incidence for L-band rain)."""
        for cant, sig in (("nocant", 0.0), ("orient", 10.0)):
            rows = tmat_rows(sandbox, band="C", canting=cant, sigbeta=sig, expDmin=-0.5, expDmax=0.0,
                             expDstep=0.1, **self.ELEV_0_90)
            for r in rows:
                assert r["zdrR"] == pytest.approx(r["zdr"], abs=0.003), (cant, r["ELEV"], r["D"])
                assert r["kdpR"] == pytest.approx(r["kdp"], rel=0.02, abs=1e-12), (cant, r["ELEV"], r["D"])
                if r["ELEV"] == 90.0:
                    assert abs(r["zdrR"]) < 1e-6
        e0 = [r["zdrR"] for r in rows if r["ELEV"] == 0.0]
        e60 = [r["zdrR"] for r in rows if r["ELEV"] == 60.0]
        assert all(b <= a for a, b in zip(e0, e60)) and e60[-1] < e0[-1]  # drops < 0.5 mm are spheres

    def test_orient_without_canting_equals_nocant(self, sandbox):
        """canting=orient with a zero width is exactly the computation without canting, at every elevation
        (T-matrix and Rayleigh columns)."""
        common = dict(band="C", expDmin=0.0, expDmax=0.8, expDstep=0.1, **self.ELEV_0_90)
        nocant = tmat_rows(sandbox, canting="nocant", **common)
        orient = tmat_rows(sandbox, canting="orient", sigbeta=0.0, **common)
        for ro, rn in zip(orient, nocant):
            for k in ("sighh", "sigvv", "REdeltaco", "kdp", "Ah", "Av", "sighhR", "sigvvR", "kdpR"):
                assert ro[k] == pytest.approx(rn[k], rel=1e-4, abs=1e-30), (k, ro["ELEV"], ro["D"])

    @pytest.mark.parametrize("sigbeta", [10.0, 40.0])
    def test_orient_matches_analytic_canting_at_low_elevation(self, sandbox, sigbeta, report):
        """At 0 deg elevation, for particles in the Rayleigh regime, the orientation averaging (canting=orient)
        gives the analytical angular moments of Ryzhkov et al. (2011, eq. 20) used by canting=analyt:
        Zdr within 0.005 dB, Kdp within 2 %, rhohv within 1e-4."""
        common = dict(type="gg", band="S", DIEL="RY19dry", ARfunc="CNST", ARcnst=0.6, Tcmin=-10.0, Tcmax=-10.0,
                      expDmin=0.0, expDmax=0.7, expDstep=0.1, sigbeta=sigbeta)
        ana = tmat_rows(sandbox, canting="analyt", **common)
        ori = tmat_rows(sandbox, canting="orient", **common)
        report.table(f"Graupel AR 0.6, S band, 0 deg, canting {sigbeta:g} deg: analyt vs orient",
                     ["D (mm)", "Zdr analyt", "Zdr orient", "Kdp analyt", "Kdp orient"],
                     [[f"{a['D']:.2f}", f"{a['zdr']:.4f}", f"{o['zdr']:.4f}", f"{a['kdp']:.3e}", f"{o['kdp']:.3e}"]
                      for a, o in zip(ana, ori)])
        for a, o in zip(ana, ori):
            assert o["zdr"] == pytest.approx(a["zdr"], abs=0.005)
            assert o["kdp"] == pytest.approx(a["kdp"], rel=0.02)
            assert o["rhohv"] == pytest.approx(a["rhohv"], abs=1e-4)
            assert o["zhh"] == pytest.approx(a["zhh"], abs=0.02)

    def test_orient_vertical_incidence(self, sandbox, report):
        """With canting=orient, at vertical incidence the orientations have no preferred horizontal direction:
        Zdr = 0 and Kdp = 0, while rhohv < 1 for large canted drops; Zdr decreases with the elevation."""
        rows = tmat_rows(sandbox, band="C", canting="orient", sigbeta=10.0, expDmin=0.5, expDmax=0.8,
                         expDstep=0.1, **self.ELEV_0_90)
        with report.figure("Rain, C band, canting 10 deg (orient): Zdr vs elevation") as ax:
            for D in sorted({r["D"] for r in rows}):
                sel = [r for r in rows if r["D"] == D]
                ax.plot([r["ELEV"] for r in sel], [r["zdr"] for r in sel], "o-", label=f"D={D:.1f} mm")
            ax.set(xlabel="elevation (deg)", ylabel="Zdr (dB)")
        top = [r for r in rows if r["ELEV"] == 90.0]
        assert all(abs(r["zdr"]) < 1e-6 and abs(r["kdp"]) < 1e-10 for r in top)
        assert top[-1]["rhohv"] < 0.9995
        for D in {r["D"] for r in rows}:
            z = [r["zdr"] for r in sorted((r for r in rows if r["D"] == D), key=lambda r: r["ELEV"])]
            assert all(b < a for a, b in zip(z, z[1:]))

    def test_analyt_canting_warns_at_high_elevation(self, sandbox):
        """canting=analyt is only valid at low elevation: Tmat prints a warning when the table goes above 10 deg."""
        sandbox.run_tmat(default_param(canting="analyt", sigbeta=10.0, **self.ELEV_0_90))
        assert "WARNING: canting=analyt" in sandbox.last_stderr
        sandbox.run_tmat(default_param(canting="analyt", sigbeta=10.0, ELEVmax=10.0, ELEVstep=10.0))
        assert "WARNING" not in sandbox.last_stderr

    def test_rayleigh_sphere_reflectivity_is_d6(self, sandbox, report):
        """For a small water sphere, Z = |K_w|^2 / K2 D^6 at every band: |K_w|^2 of water at the temperature
        (complex refractive index, Liebe et al. 1991) in the cross section, K2 = conventional |K|^2 of the band
        in the radar constant (0.93 L/S/C/X ... 0.75 W, operadar/radar/dielectric_factor.py)."""
        res = {}
        for band in ("S", "C", "X", "Ka", "W"):
            rows = tmat_rows(sandbox, band=band, Tcmin=0.0, Tcmax=0.0, ARfunc="CNST", ARcnst=1.0,
                             expDmin=-2.0, expDmax=-1.5, expDstep=0.1)
            lam = LAM_MM[band]
            expected = 10 * math.log10(water_K2(273.15, 299792458.0 / (lam * 1e-3)) / band_K2(lam))
            res[band] = [r["zhhR"] - 60 * math.log10(r["D"]) - expected for r in rows]
        with report.figure("Water sphere D = 0.01 mm at 0 C: Zh - 10 log10(|Kw|^2/K2 D^6) per band (should be 0)") as ax:
            ax.bar(list(res), [v[0] for v in res.values()])
            ax.axhline(0, color="k", lw=0.8)
            ax.set(ylabel="error (dB)", ylim=(-0.5, 0.5))
        for band, errs in res.items():
            assert max(abs(x) for x in errs) < 0.02, band

    def test_wet_graupel_canting_does_not_depend_on_loop_history(self, sandbox, report):
        """Wet graupel with analytic canting: computing a diameter alone or inside a whole table gives
        the same result (the old code overwrote the canting width at each diameter)."""
        common = dict(type="wg", band="C", canting="analyt", sigbeta=40.0, DIEL="LBwetgr", ARfunc="RYwg",
                      ARcnst=0.8, Tcmin=0.0, Tcmax=0.0, Fwmin=0.5, Fwmax=0.5, Fwstep=0.05, expDstep=0.1)
        table = tmat_rows(sandbox, expDmin=0.0, expDmax=0.5, **common)
        alone = [tmat_rows(sandbox, expDmin=e, expDmax=e, **common)[0] for e in (0.0, 0.1, 0.2, 0.3, 0.4, 0.5)]
        with report.figure("Wet graupel, Fw = 0.5, canting 40 deg, C band") as ax:
            ax.plot(col(table, "D"), col(table, "zdr"), "o-", label="whole table in one run")
            ax.plot(col(alone, "D"), col(alone, "zdr"), "x", ms=10, label="each diameter run alone")
            ax.set(xlabel="D (mm)", ylabel="Zdr (dB)")
        for a, b in zip(alone, table):
            assert a["D"] == b["D"]
            assert a["zdr"] == pytest.approx(b["zdr"], rel=1e-4)

    def test_wet_graupel_without_water_equals_dry_graupel(self, sandbox, report):
        """Wet graupel with liquid fraction Fw = 0 gives the same scattering as dry graupel."""
        common = dict(band="C", ARcnst=0.8, Tcmin=0.0, Tcmax=0.0, expDmin=-1.0, expDmax=1.0, expDstep=0.1)
        wet = tmat_rows(sandbox, type="wg", DIEL="LBwetgr", ARfunc="RYwg", **common)
        dry = tmat_rows(sandbox, type="gg", DIEL="RY19dry", ARfunc="RYdg", **common)
        with report.figure("Graupel at C band, 0 C", ncols=2) as ax:
            for rows, lab, st in ((dry, "dry graupel (gg)", "-"), (wet, "wet graupel (wg), Fw = 0", "--")):
                ax[0].semilogx(col(rows, "D"), col(rows, "zhh"), st, label=lab)
                ax[1].semilogx(col(rows, "D"), col(rows, "zdr"), st, label=lab)
            ax[0].set(xlabel="D (mm)", ylabel="Zh (dBZ)")
            ax[1].set(xlabel="D (mm)", ylabel="Zdr (dB)")
        for rw, rd in zip(wet, dry):
            assert rw["zhh"] == pytest.approx(rd["zhh"], abs=0.01)
            assert rw["zdr"] == pytest.approx(rd["zdr"], abs=0.001)

    def test_dry_ice_scattering_constant_above_0C(self, sandbox, report):
        """Solid ice stays at 0 C, so the ice permittivity is taken at min(T, 0 C): dry hail (and dry graupel)
        scatter the same at any positive temperature. Hufford's ice formula, used above 0 C before, has a pole at
        29.06 C that gave hail 11 dB too high at 29 C (and T-matrices that did not converge at Ku band)."""
        rows = tmat_rows(sandbox, type="hh", band="C", DIEL="RY19dry", ARfunc="RYdg", ARcnst=0.8, Tcmin=-1.0,
                         Tcmax=30.0, Tcstep=1.0, expDmin=0.0, expDmax=2.0, expDstep=0.25)
        by_tc = {}
        for r in rows:
            by_tc.setdefault(r["Tc"], []).append(r)
        dmax = max(col(by_tc[0.0], "D"))
        with report.figure("Dry hail at C band: Zh of the largest stone vs temperature") as ax:
            ax.plot(sorted(by_tc), [next(r["zhh"] for r in by_tc[t] if r["D"] == dmax) for t in sorted(by_tc)], "o-")
            ax.set(xlabel="Tc (C)", ylabel=f"Zh (dBZ), D = {dmax:g} mm")
        # all scattering coefficients; zhh/zhhR (dBZ) also depend on Tc through |K|2 of water, used to convert them
        keys = [k for k in rows[0] if k not in ("Tc", "zhh", "zhhR")]
        for tc in (1.0, 10.0, 28.0, 29.0, 30.0):
            for r, r0 in zip(by_tc[tc], by_tc[0.0]):
                assert {k: r[k] for k in keys} == {k: r0[k] for k in keys}, (tc, r["D"])
        assert by_tc[-1.0] != by_tc[0.0]  # below 0 C the ice permittivity still depends on temperature

    def test_mgwma08_dielectric_option(self, sandbox, report):
        """Wet graupel with the MGwMA08 dielectric option: with Fw = 0 it equals dry graupel, and a fully melted
        particle (Fw = 1) is brighter than the dry one (the water volume fraction used to be left undefined).

        Zh is not monotonic in Fw for small particles (the particle shrinks while melting), so only the two ends
        are tested."""
        common = dict(band="C", ARcnst=0.8, Tcmin=0.0, Tcmax=0.0, expDmin=0.0, expDmax=1.0, expDstep=0.1)
        wet = tmat_rows(sandbox, type="wg", DIEL="MGwMA08", ARfunc="RYwg", Fwmin=0.0, Fwmax=1.0, Fwstep=0.25,
                        **common)
        dry = tmat_rows(sandbox, type="gg", DIEL="RY19dry", ARfunc="RYdg", **common)
        by_fw = {}
        for r in wet:
            by_fw.setdefault(r["Fw"], []).append(r)
        with report.figure("Wet graupel with MGwMA08, C band, 0 C") as ax:
            ax.plot(col(dry, "D"), col(dry, "zhh"), "k--", label="dry graupel")
            for fw, rows in by_fw.items():
                ax.plot(col(rows, "D"), col(rows, "zhh"), label=f"Fw = {fw}")
            ax.set(xlabel="D (mm)", ylabel="Zh (dBZ)")
        for rw, rd in zip(by_fw[0.0], dry):
            assert rw["zhh"] == pytest.approx(rd["zhh"], abs=0.01)
        for r0, r1 in zip(by_fw[0.0], by_fw[1.0]):
            assert r1["zhh"] > r0["zhh"], r0["D"]

    def test_ry11ws_melting_snow(self, sandbox, report):
        """Melting snow of Ryzhkov et al. (2011) (DIEL RY11ws, ARfunc RYws): with Fw = 0 it is the dry snow of the
        same axis ratio and density; the melted water does not soak the snowflake (eq 10) and the permittivity
        (eq 6-9) is that of a snow matrix with water inclusions at low water fractions, so that it is much less
        bright than with the wet graupel model of Le Bastard (LBwetgr), whose shell is 90 % water at once."""
        common = dict(band="C", ARcnst=0.6, canting="orient", sigbeta=40.0, Tcmin=0.0, Tcmax=0.0, expDmin=0.0,
                      expDmax=1.0, expDstep=0.1)
        ry = tmat_rows(sandbox, type="ws", DIEL="RY11ws", ARfunc="RYws", Fwmin=0.0, Fwmax=1.0, Fwstep=0.25,
                       **common)
        lb = tmat_rows(sandbox, type="ws", DIEL="LBwetgr", ARfunc="RYws", Fwmin=0.0, Fwmax=1.0, Fwstep=0.25,
                       **common)
        dry = tmat_rows(sandbox, type="ss", DIEL="RY19dry", ARfunc="CNST", **common)
        by_fw = lambda rows: {fw: [r for r in rows if r["Fw"] == fw] for fw in sorted({r["Fw"] for r in rows})}  # noqa: E731
        ry_fw, lb_fw = by_fw(ry), by_fw(lb)
        with report.figure("Melting snow, C band, 0 C: Ryzhkov et al. 2011 (lines), Le Bastard (dashed)") as ax:
            ax.plot(col(dry, "D"), col(dry, "zhh"), "k:", label="dry snow")
            for fw in ry_fw:
                line, = ax.plot(col(ry_fw[fw], "D"), col(ry_fw[fw], "zhh"), label=f"Fw = {fw}")
                ax.plot(col(lb_fw[fw], "D"), col(lb_fw[fw], "zhh"), "--", color=line.get_color())
            ax.set(xlabel="D (mm)", ylabel="Zh (dBZ)")
            ax.legend()
        for rw, rd in zip(ry_fw[0.0], dry):
            assert rw["zhh"] == pytest.approx(rd["zhh"], abs=0.01)
        for fw in (0.25, 0.5):
            for r_ry, r_lb in zip(ry_fw[fw], lb_fw[fw]):
                assert r_ry["zhh"] < r_lb["zhh"] - 3, (fw, r_ry["D"])
        for r_ry, r_lb in zip(ry_fw[1.0], lb_fw[1.0]):       # fully melted: the same raindrop in both models
            assert r_ry["zhh"] == pytest.approx(r_lb["zhh"], abs=0.05)

    @pytest.mark.parametrize("typeh,arfunc,arcnst,dmin", [("ss", "AUds", 0.75, -1.0), ("ii", "CNST", 0.2, -2.0)],
                             ids=["snow", "pristine ice"])
    def test_particle_density_not_above_solid_ice(self, sandbox, report, typeh, arfunc, arcnst, dmin):
        """The particle density derived from the mass-diameter law never exceeds solid ice (916 kg/m3).
        Without a cap, the ICE3 laws give up to 1900 kg/m3 for the smallest crystals."""
        sandbox.run_tmat(default_param(type=typeh, ARfunc=arfunc, ARcnst=arcnst, DIEL="RY19dry", Tcmin=-10.0,
                                       Tcmax=-10.0, expDmin=dmin, expDmax=1.0, expDstep=0.1))
        rows = resu_rows(sandbox, typeh, "S")
        with report.figure(f"Density of {typeh} ({arfunc}, axis ratio {arcnst})") as ax:
            ax.loglog(col(rows, "D"), col(rows, "RHOP"), "o-", label="particle density")
            ax.axhline(RHOI, color="r", ls="--", label="solid ice")
            ax.set(xlabel="equivalent diameter D (mm)", ylabel="density (kg/m3)")
        for r in rows:
            assert r["RHOP"] <= RHOI, r

    def test_tmat_exit_status_when_tmatrix_does_not_converge(self, sandbox):
        """When the T-matrix does not converge (here fully melted 100 mm hail at W band, beyond the method's
        limits), Tmat stops with a non-zero exit status, so that a truncated table cannot go unnoticed."""
        p = default_param(type="wh", band="W", DIEL="LBwetgr", ARfunc="RYwg", ARcnst=0.8, Tcmin=0.0, Tcmax=0.0,
                          Fwmin=1.0, Fwmax=1.0, expDmin=2.0, expDmax=2.0)
        (sandbox.root / "param" / "tmp_config").write_text(format_param(p))
        (sandbox.root / "tables" / "wh").mkdir()
        r = subprocess.run(["./Tmat"], cwd=sandbox.root / "src", capture_output=True, text=True, timeout=600)
        assert r.returncode != 0 and "CONVERGENCE IS NOT OBTAINED" in r.stderr

    def test_large_hail_at_w_band_converges(self, sandbox):
        """Dry hail of 100 mm at W band (the upper limit of TmatParam_Whh_David2025AMT) is computed: it needs larger
        T-matrix arrays (NPN1 = 160 in ampld.par.f; with 100 the table stopped near 70 mm)."""
        rows = tmat_rows(sandbox, type="hh", band="W", DIEL="RY19dry", ARfunc="RYdg", ARcnst=0.8, Tcmin=0.0,
                         Tcmax=0.0, expDmin=2.0, expDmax=2.0)
        assert len(rows) == 1 and rows[0]["D"] == 100.0 and -50 < rows[0]["zhh"] < 100

    def test_tmat_fails_without_type_subfolder(self, tmp_path, binaries):
        """Tmat writes into tables/<type>/ and stops if that folder is missing, which is why
        generate_tables.sh must create it (see section 5)."""
        sb = Sandbox(tmp_path / "gen", binaries)
        (sb.root / "param" / "tmp_config").write_text(format_param(default_param()))
        r = subprocess.run(["./Tmat"], cwd=sb.root / "src", capture_output=True, text=True, timeout=60)
        assert not (sb.root / "tables" / "rr").exists()
        assert "Cannot open file" in r.stderr or r.returncode != 0


# =============================================================================================
ICE3_RAIN = dict(a=524.0, b=3.0, C=8e6, X=-1.0, c=842.0, d=0.8)


def ice3_rain_moments(M):
    """Analytic Z (dBZ) and rain rate (mm/h) for the ICE3 exponential rain PSD and content M (kg/m3)."""
    p = ICE3_RAIN
    lam = (M / (p["a"] * p["C"] * math.gamma(4))) ** (1 / (p["X"] - p["b"]))
    ntot = p["C"] * lam ** p["X"]
    z = ntot * lam * math.gamma(7) / lam ** 7 * 1e18
    rr = 3600 * p["a"] * p["c"] * ntot * lam * math.gamma(4 + p["d"]) / lam ** (4 + p["d"])
    return 10 * math.log10(z), rr


@pytest.fixture(scope="module")
def sphere_rain_table(tmp_path_factory, binaries):
    sb = Sandbox(tmp_path_factory.mktemp("int") / "gen", binaries)
    diff = sb.run_tmat(default_param(band="S", ARfunc="CNST", ARcnst=1.0, expDmin=-2.0, expDmax=0.9,
                                     expDstep=0.02))
    return read_coefint(sb.integrate(diff, "t", "rr", "S"))


@pytest.fixture(scope="module")
def graupel_tables(tmp_path_factory, binaries):
    sb = Sandbox(tmp_path_factory.mktemp("gr") / "gen", binaries)
    common = dict(band="C", ARcnst=0.8, Tcmin=0.0, Tcmax=0.0, expDmin=-1.0, expDmax=1.4, expDstep=0.02)
    wg = sb.run_tmat(default_param(type="wg", DIEL="LBwetgr", ARfunc="RYwg", Fwmin=0.0, Fwmax=0.5,
                                   Fwstep=0.5, **common))
    gg = sb.run_tmat(default_param(type="gg", DIEL="RY19dry", ARfunc="RYdg", **common))
    _, rwg = read_coefint(sb.integrate(wg, "t", "wg", "C"))
    _, rgg = read_coefint(sb.integrate(gg, "t", "gg", "C"))
    return rwg, rgg


@needs_fortran
class TestIntegration:
    """3. tmat_integration.py: integration over the particle size distribution (TmatCoefInt tables)

    tmat_integration.py sums the per-diameter coefficients over the ICE3/LIMA size distribution for each
    content M (2-moment tables: for each mean mass M/N, coefficients of one particle). For Rayleigh spheres with an exponential distribution, Z and the rain rate have
    exact formulas, which gives a direct check of the integration.
    """

    def test_coefint_header(self, sphere_rain_table):
        """The TmatCoefInt file has the expected header and one row per content M
        (10^-7 to 10^-1.5 kg/m3, step 0.02 in log10)."""
        header, rows = sphere_rain_table
        assert header["micro"] == "ICE3" and float(header["LAM"]) == 106.2
        assert len(rows) == round((-1.5 + 7.0) / 0.02) + 1
        assert rows[0]["M"] == pytest.approx(1e-7, rel=1e-3)
        assert rows[-1]["M"] == pytest.approx(10 ** -1.5, rel=1e-3)

    def test_integrated_reflectivity_and_rain_rate_match_analytic(self, sphere_rain_table, report):
        """For spherical drops at S band (Rayleigh) and the ICE3 Marshall-Palmer distribution, the table gives
        the exact Z within 0.05 dB (M <= 1 g/m3) and the exact rain rate within 3 % (1 mg/m3 <= M <= 1 g/m3).

        Above 1 g/m3 the 8 mm upper limit of the diameter range cuts the largest drops, so Z is underestimated:
        this is visible on the figure but not tested."""
        _, rows = sphere_rain_table
        m = col(rows, "M")
        za, ra = zip(*(ice3_rain_moments(x) for x in m))
        with report.figure("Rain spheres, S band, ICE3: table vs exact formula", ncols=2) as ax:
            g = [x * 1e3 for x in m]
            ax[0].semilogx(g, col(rows, "zhhR"), label="table (Rayleigh)")
            ax[0].semilogx(g, za, "--", label="exact")
            ax[0].set(xlabel="rain content (g/m3)", ylabel="Zh (dBZ)")
            ax[1].semilogx(g, [a - b for a, b in zip(col(rows, "zhhR"), za)], label="Zh error (dB)")
            ax[1].semilogx(g, [10 * math.log10(max(a, 1e-12) / b) for a, b in zip(col(rows, "RR"), ra)],
                           label="rain rate error (dB)")
            ax[1].axvspan(1e-4, 1, color="green", alpha=0.08, label="tested range")
            ax[1].set(xlabel="rain content (g/m3)", ylabel="table - exact (dB)", ylim=(-1, 0.3))
        for r, z, rr in zip(rows, za, ra):
            if r["M"] <= 1e-3:
                assert r["zhhR"] == pytest.approx(z, abs=0.05), r["M"]
            if 1e-6 <= r["M"] <= 1e-3:
                assert r["RR"] == pytest.approx(rr, rel=0.03), r["M"]

    def test_integrated_rain_variables_increase_with_content(self, sandbox, report):
        """Oblate rain at C band: Zh, Zdr, Kdp and Ah increase with the rain content (up to 10 g/m3)."""
        diff = sandbox.run_tmat(default_param(band="C", expDmin=-2.0, expDmax=0.9, expDstep=0.02))
        _, rows = read_coefint(sandbox.integrate(diff, "t", "rr", "C"))
        rows = [r for r in rows if r["M"] <= 1e-2]
        g = [r["M"] * 1e3 for r in rows]
        with report.figure("Rain at C band, 10 C, ICE3", nrows=2, ncols=2, height=3.0) as ax:
            for a, (k, lab) in zip(ax, (("zhh", "Zh (dBZ)"), ("zdr", "Zdr (dB)"), ("kdp", "Kdp (deg/km)"),
                                        ("Ah", "Ah (dB/km)"))):
                a.semilogx(g, col(rows, k))
                a.set(xlabel="rain content (g/m3)", ylabel=lab)
        for k in ("zhh", "zdr", "kdp", "Ah"):
            v = col(rows, k)
            assert all(b >= a for a, b in zip(v, v[1:])), k

    def test_two_moment_ice_reflectivity_trends(self, sandbox, report):
        """Two-moment pristine ice: the table holds the coefficients of one crystal as a function of the mean mass
        M/N, so Zh(M, N) = zhh(M/N) + 10 log10(N). For the same mass, fewer (hence bigger) crystals give a higher
        Zh: with 100 times fewer crystals (mean mass x 100), zhh of one crystal increases by more than 20 dB, so
        Zh(M, N/100) > Zh(M, N) (Rayleigh, Z ~ M^2 / N: zhh + 40 dB, Zh + 20 dB)."""
        diff = sandbox.run_tmat(default_param(type="ii", band="C", DIEL="RY19dry", ARfunc="CNST", ARcnst=1.0,
                                              Tcmin=-20.0, Tcmax=-20.0, expDmin=-2.0, expDmax=0.5, expDstep=0.05))
        attrs, rows = read_coefint(sandbox.integrate(diff, "t", "ii", "C"))
        assert attrs["layout"] == "per_particle" and attrs["moments"] == 2
        rows = [r for r in rows if r["zhhR"] > -900]
        m, z = col(rows, "M"), col(rows, "zhhR")
        M = 1e-5  # kg m-3
        with report.figure("Pristine ice at C band, -20 C (Rayleigh column), 0.01 g m-3") as ax:
            n = [M / x for x in m]
            ax.semilogx(n, [a + 10 * math.log10(b) for a, b in zip(z, n)])
            ax.set(xlabel="N (m-3)", ylabel="Zh (dBZ)")
        step = round(2 / attrs["expMmeanstep"])  # 2 decades of mean mass
        dz = [b - a for a, b in zip(z, z[step:]) if a > -200]
        assert len(dz) > 50 and all(d > 20 for d in dz)

    def test_two_moment_table_with_several_liquid_fractions(self, sandbox, report):
        """A 2-moment dry species (LIMA rain) integrated from a T-matrix table that also contains other liquid
        fractions gives the same result as from a table with Fw = 0 only (the coefficients of Fw = 0 are used)."""
        common = dict(band="C", Tcmin=0.0, Tcmax=10.0, Tcstep=10.0, expDmin=-2.0, expDmax=0.9, expDstep=0.05)
        one = sandbox.run_tmat(default_param(**common))
        _, r1 = read_coefint(sandbox.integrate(one, "a", "rr", "C", scheme="LIMA", moment="2M"))
        two = sandbox.run_tmat(default_param(Fwmin=0.0, Fwmax=0.5, Fwstep=0.5, **common))
        _, r2 = read_coefint(sandbox.integrate(two, "b", "rr", "C", scheme="LIMA", moment="2M"))
        with report.figure("LIMA rain (2 moments, one drop per m3), C band, 10 C") as ax:
            for rows, lab, st in ((r1, "T-matrix table with Fw = 0 only", "-"), (r2, "table with Fw = 0 and 0.5", "--")):
                rows = [r for r in rows if r["Tc"] == 10.0 and r["zhh"] > -900]
                ax.semilogx([r["M"] for r in rows], col(rows, "zhh"), st, label=lab)
            ax.set(xlabel="mean mass M/N (kg)", ylabel="Zh of one drop per m3 (dBZ)")
        assert len(r1) == len(r2)
        for a, b in zip(r1, r2):
            assert a["zhh"] == b["zhh"] and a["kdp"] == b["kdp"], (a["M"], a["Tc"])

    def test_snow_lower_diameter_limit(self, sandbox, report):
        """ICE3 snow at C band, -10 C: with the diameter range starting at 0.01 mm, Zh increases with the content
        from 0.01 to 2 g/m3, and is unchanged above 0.3 g/m3 compared with a 0.1 mm start.

        The ICE3 snow distribution has a mean diameter of 0.02 mm at 0.01 g/m3 and 1.4 micron at 0.001 g/m3,
        so below about 0.01 g/m3 even a 0.01 mm start misses most of it (Zh too low). Above about 2.4 g/m3 the
        largest snowflakes exceed the 50 mm upper limit and Zh stops increasing. Both limits are visible on the
        figure but not tested."""
        common = dict(type="ss", band="C", DIEL="RY19dry", ARfunc="AUds", ARcnst=0.75, Tcmin=-10.0, Tcmax=-10.0,
                      expDmax=1.7, expDstep=0.02)
        res = {}
        for dmin in (-1.0, -2.0):
            diff = sandbox.run_tmat(default_param(expDmin=dmin, **common))
            res[dmin] = read_coefint(sandbox.integrate(diff, f"d{int(-dmin)}", "ss", "C"))[1]
        with report.figure("ICE3 snow, C band, -10 C: effect of the smallest diameter of the table") as ax:
            for dmin, rows in res.items():
                rows = [r for r in rows if r["zhh"] > -60]
                ax.semilogx([r["M"] * 1e3 for r in rows], col(rows, "zhh"), label=f"Dmin = {10 ** dmin:g} mm")
            ax.axvspan(1e-2, 2, color="green", alpha=0.08, label="tested range")
            ax.set(xlabel="snow content (g/m3)", ylabel="Zh (dBZ)")
        rows = [r for r in res[-2.0] if 1e-5 <= r["M"] <= 2e-3]
        z = col(rows, "zhh")
        assert all(b > a for a, b in zip(z, z[1:]))
        old = {r["M"]: r["zhh"] for r in res[-1.0]}
        assert all(abs(r["zhh"] - old[r["M"]]) < 0.1 for r in res[-2.0] if 3e-4 <= r["M"] <= 3e-3)

    def test_unknown_type_gives_clear_error(self, tmp_path):
        """tmat_integration.py stops with a clear message when the type is not in the constants file."""
        r = subprocess.run([sys.executable, str(SRC / "tmat_integration.py"), str(tmp_path), "zz", "C", "ICE3", "1M"],
                           capture_output=True, text=True, timeout=60)
        assert r.returncode != 0 and "not found" in r.stderr

    def test_wet_graupel_integration_without_water_equals_dry_graupel(self, graupel_tables, report):
        """Integrated wet graupel with Fw = 0 equals dry graupel (within 0.02 dB for M >= 0.1 g/m3),
        and melting graupel (Fw = 0.5) is brighter than dry graupel."""
        rwg, rgg = graupel_tables
        dry_part = [r for r in rwg if r["Fw"] == 0.0]
        wet_part = [r for r in rwg if r["Fw"] == 0.5]
        with report.figure("Graupel at C band, 0 C, ICE3") as ax:
            for rows, lab, st in ((rgg, "dry graupel (gg)", "-"), (dry_part, "wet graupel, Fw = 0", "--"),
                                  (wet_part, "wet graupel, Fw = 0.5", "-")):
                rows = [r for r in rows if r["zhh"] > -100]
                ax.semilogx([r["M"] * 1e3 for r in rows], col(rows, "zhh"), st, label=lab)
            ax.set(xlabel="graupel content (g/m3)", ylabel="Zh (dBZ)")
        assert len(dry_part) == len(rgg) == len(wet_part)
        for a, b in zip(dry_part, rgg):
            if a["M"] >= 1e-4:
                assert a["zhh"] == pytest.approx(b["zhh"], abs=0.02), a["M"]
        for a, b in zip(wet_part, rgg):
            if 1e-5 <= a["M"] <= 1e-3:
                assert a["zhh"] > b["zhh"]

    def test_wet_graupel_and_graupel_same_normalisation_at_low_content(self, graupel_tables, report):
        """Same comparison as above, but at all contents: wet graupel with Fw = 0 and dry graupel agree
        within 0.02 dB down to 10^-7 kg/m3 (wet species used to be rescaled to the full content M,
        dry ones not: all species now keep the mass inside the diameter range of the table)."""
        rwg, rgg = graupel_tables
        dry_part = [r for r in rwg if r["Fw"] == 0.0]
        with report.figure("Zh(wet graupel, Fw = 0) - Zh(dry graupel)") as ax:
            pts = [(a["M"] * 1e3, a["zhh"] - b["zhh"]) for a, b in zip(dry_part, rgg) if a["zhh"] > -100]
            ax.semilogx(*zip(*pts))
            ax.set(xlabel="graupel content (g/m3)", ylabel="difference (dB)")
        for a, b in zip(dry_part, rgg):
            assert a["zhh"] == pytest.approx(b["zhh"], abs=0.02), a["M"]


# =============================================================================================
class TestPSD:
    """4. PSD of tmat_integration.py

    The PSD of the integration is compared with the analytic Marshall-Palmer distribution used by ICE3 for rain.
    """

    def test_psd_ice3_rain_marshall_palmer(self, report):
        """For ICE3 rain at 1 g/m3, the PSD is N(D) = 8e6 exp(-lambda D) (m-4)."""
        pytest.importorskip("scipy")
        sys.path.insert(0, str(SRC))
        import tmat_integration as ti
        k = ti.read_constants("ICE3", "rr")
        d = np.array([1e-4 * 10 ** (i * 0.05) for i in range(41)])
        n = ti.psd(1e-3, d, 273.15, "ICE3", None, 1.0, "rr", k, 1)
        p = ICE3_RAIN
        lam_ref = (1e-3 / (p["a"] * p["C"] * 6)) ** (1 / (p["X"] - p["b"]))
        n_ref = p["C"] * np.exp(-lam_ref * d)
        with report.figure("ICE3 rain size distribution at 1 g/m3") as ax:
            ax.semilogy(d * 1e3, n, label="tmat_integration.psd")
            ax.semilogy(d * 1e3, n_ref, "--", label="Marshall-Palmer (exact)")
            ax.set(xlabel="D (mm)", ylabel="N(D) (m-4)")
        np.testing.assert_allclose(n, n_ref, rtol=1e-9)


# =============================================================================================
FAKE_TMAT = """#!/bin/bash
# mimics Tmat <param> <out coef> <out resu> <first Tc index> <last Tc index>:
# 3 header lines (line 2 holds Tcmin Tcstep Tcmax in fields 12-14), then one line per temperature index
echo "$@" >> ../calls_tmat
t=$(sed -n 's/^type://p' "$1"); [ -n "$t" ] || { echo "cannot read $1" >&2; exit 2; }
tmin=$(sed -n 's/^Tcmin://p' "$1"); tmax=$(sed -n 's/^Tcmax://p' "$1"); tstep=$(sed -n 's/^Tcstep://p' "$1")
{ echo h1; echo "a b c d e f g h i j k $tmin $tstep $tmax"; echo h3
  for ((i=$4; i<=$5; i++)); do echo "row $i"; done; } > "$2"
{ echo r1; for ((i=$4; i<=$5; i++)); do echo "resu $i"; done; } > "$3"
"""
FAKE_PYTHON = """#!/bin/bash
# mimics the Python of generate_tables.sh (variable PYTHON):
#   -c "import ...": the check of the modules, always OK
#   .../table_io.py to-netcdf <table> [--keep-text]: <table>.nc = copy of the text table
#   .../tmat_integration.py <folder> <type> <band> <scheme> <moment> [...] --jobs N --out <file>: a small file
[ "$1" = "-c" ] && exit 0
gen=$(cd "$(dirname "$0")/.." && pwd)
case "$1" in
  *table_io.py)
    cp "$3" "$3.nc" || exit 2
    [ "$4" = "--keep-text" ] || rm -f "$3" ;;
  *tmat_integration.py)
    echo "${@:2}" >> "$gen/calls_int"
    [ -f "$2/TmatCoefDiff_$4$3.nc" ] || { echo "missing CoefDiff" >&2; exit 2; }
    out=""; prev=""
    for a in "$@"; do [ "$prev" = "--out" ] && out="$a"; prev="$a"; done
    echo "int $3 $5 $6" > "$out" ;;
esac
"""
HYDRO_LIST = ["cs", "cl", "rr", "ii", "ss", "gg", "hh", "wg", "wh"]


@pytest.fixture
def script_root(tmp_path):
    root = tmp_path / "repo"
    gen = root / "tables_generator"
    (gen / "src").mkdir(parents=True)
    (gen / "tables").mkdir()
    shutil.copytree(PARAM, gen / "param")
    shutil.copy(REPO / "generate_tables.sh", root)
    for name, body in (("Tmat", FAKE_TMAT), ("python", FAKE_PYTHON)):
        f = gen / "src" / name
        f.write_text(body)
        f.chmod(f.stat().st_mode | stat.S_IEXEC)
    return root


def run_script(root, *args, env=None, fake_python=True):
    """Run generate_tables.sh; with fake_python=True (default) the NetCDF conversion and the integration are done
    by a fake Python (FAKE_PYTHON), since the fake Tmat writes placeholder tables."""
    if fake_python:
        env = dict(os.environ if env is None else env, PYTHON=str(root / "tables_generator" / "src" / "python"))
    return subprocess.run(["bash", "generate_tables.sh", *args], cwd=root, capture_output=True, text=True,
                          timeout=120, env=env)


class TestGenerateTablesScript:
    """5. generate_tables.sh

    The script is run in a temporary copy of the repository where Tmat and the Python (NetCDF conversion,
    tmat_integration.py) are replaced by small fake programs that only create the expected files (and fail like
    the real ones when an input is missing). This checks the options and the file handling of the script in a second,
    without computing any table.
    """

    def test_parallel_blocks_are_concatenated_in_order(self, script_root, report):
        """With -j 4, Tmat is run as 4 processes on consecutive blocks of temperatures and their outputs are
        joined in temperature order, with the header written once; the table is converted to NetCDF and
        integrated once per scheme with 4 processes (tmat_integration.py --jobs 4)."""
        run_script(script_root, "--David2025AMT", "--band", "C", "-j", "4")
        gen = script_root / "tables_generator"
        calls = (gen / "calls_tmat").read_text().splitlines()
        lines = (gen / "tables" / "David2025AMT" / "TmatCoefDiff_Crr.nc").read_text().splitlines()
        prm = dict(l.split(":", 1) for l in (PARAM / "TmatParam_Crr_David2025AMT").read_text().splitlines() if ":" in l)
        tc = [prm["Tcmin"], prm["Tcstep"], prm["Tcmax"]]
        ntc = round((float(tc[2]) - float(tc[0])) / float(tc[1])) + 1
        report.table("Tmat processes started for rain (arguments: param, outputs, first and last Tc index)",
                     ["call"], [[c.split("/")[-1] if False else " ".join(a.split("/")[-1] for a in c.split())]
                                for c in calls if "Crr" in c])
        assert sum("Crr" in c for c in calls) == 4
        assert lines[0] == "h1" and lines[2] == "h3" and lines[1].split()[11:] == tc
        assert lines[3:] == [f"row {i}" for i in range(ntc)]
        assert not (gen / "tables" / "David2025AMT" / "TmatCoefDiff_Crr").exists()  # text file deleted
        int_rr = [c.split() for c in (gen / "calls_int").read_text().splitlines() if c.split()[1] == "rr"]
        assert sorted(c[3] for c in int_rr) == ["ICE3", "LIMA"]
        assert all(c[c.index("--jobs") + 1] == "4" for c in int_rr)

    def test_hail_skipped_at_high_bands(self, script_root, report):
        """Hail and wet hail are not computed at Ku, K, Ka and W (SKIP_TYPES in the script), but are at C."""
        gen = script_root / "tables_generator"
        rows = []
        for band, hail_expected in (("W", False), ("Ku", False), ("C", True)):
            (gen / "calls_tmat").unlink(missing_ok=True)
            r = run_script(script_root, "--David2026PhD", "--band", band)
            calls = (gen / "calls_tmat").read_text()
            rows.append([band, f"{band}hh" in calls, f"{band}wh" in calls, f"{band}rr" in calls])
            assert (f"{band}hh" in calls) == hail_expected
            assert (f"{band}wh" in calls) == hail_expected
            assert f"{band}rr" in calls
            if not hail_expected:
                assert "SKIPPING hh" in r.stdout
        report.table("Tmat run for hail / wet hail / rain", ["band", "hail", "wet hail", "rain"], rows)

    def test_script_rejects_unknown_band(self, script_root):
        """An unknown band (--band Q) is rejected with an error message."""
        r = run_script(script_root, "--David2025AMT", "--band", "Q")
        assert r.returncode != 0 and "invalid band" in r.stdout

    def test_default_is_alias_for_david2026phd(self, script_root):
        """--default is an alias for --David2026PhD: it uses the TmatParam_*_David2026PhD files and writes the
        tables in tables/David2026PhD/."""
        r = run_script(script_root, "--default", "--band", "C")
        assert r.returncode == 0, r.stdout + r.stderr
        assert "alias for --David2026PhD" in r.stdout
        tables = script_root / "tables_generator" / "tables"
        assert (tables / "David2026PhD" / "TmatCoefInt_ICE3_1M_Crr.nc").exists()
        assert not (tables / "default").exists()

    def test_default_on_band_without_files_gives_available_bands(self, script_root):
        """David2025AMT only exists at C band: '--David2025AMT --band W' stops at once and lists the bands of
        the configuration (and the other configurations) instead of failing on every type."""
        r = run_script(script_root, "--David2025AMT", "--band", "W")
        assert r.returncode != 0
        assert "no parameter files for W band" in r.stdout and "available for David2025AMT: C" in r.stdout
        assert "David2026PhD" in r.stdout
        assert "PROCESSING" not in r.stdout

    def test_script_stops_if_programs_not_compiled(self, script_root):
        """Tmat is not in git: without it the script stops at once and says how to compile it."""
        (script_root / "tables_generator" / "src" / "Tmat").unlink()
        r = run_script(script_root, "--David2025AMT", "--band", "C")
        assert r.returncode != 0 and "Tmat not found" in r.stdout and "make -f makefile_createTable" in r.stdout
        assert not list((script_root / "tables_generator" / "tables").rglob("TmatCoef*"))

    def test_predefined_mode_generates_all_tables(self, script_root, report):
        """On a fresh clone, 'generate_tables.sh --David2025AMT --band C' produces a TmatCoefInt table for all
        9 hydrometeor types in tables/David2025AMT/."""
        r = run_script(script_root, "--David2025AMT", "--band", "C")
        out = script_root / "tables_generator" / "tables" / "David2025AMT"
        report.table("Tables produced", ["type", "TmatCoefDiff", "TmatCoefInt"],
                     [[h, "yes" if (out / f"TmatCoefDiff_C{h}.nc").exists() else "no",
                       "yes" if (out / f"TmatCoefInt_ICE3_1M_C{h}.nc").exists() else "no"] for h in HYDRO_LIST])
        missing = [h for h in HYDRO_LIST if not (out / f"TmatCoefInt_ICE3_1M_C{h}.nc").exists()]
        assert not missing, f"no table produced for {missing}"

    def test_predefined_mode_works_when_type_folders_exist(self, script_root):
        """If the tables/<type>/ folders already exist, --David2025AMT produces both tables for all 9 types."""
        for h in HYDRO_LIST:
            (script_root / "tables_generator" / "tables" / h).mkdir()
        run_script(script_root, "--David2025AMT", "--band", "C")
        out = script_root / "tables_generator" / "tables" / "David2025AMT"
        for h in HYDRO_LIST:
            assert (out / f"TmatCoefDiff_C{h}.nc").exists() and (out / f"TmatCoefInt_ICE3_1M_C{h}.nc").exists(), h

    def test_predefined_mode_reuses_existing_tables(self, script_root):
        """Tables already present in tables/David2025AMT/ are reused: Tmat and the integration are not run
        again."""
        out = script_root / "tables_generator" / "tables" / "David2025AMT"
        out.mkdir()
        for h in HYDRO_LIST:
            (out / f"TmatCoefDiff_C{h}.nc").write_text("x")
            prm = (PARAM / f"TmatParam_C{h}_David2025AMT").read_text().splitlines()
            for scheme in ("ICE3", "LIMA"):
                moment = next(l.split(":")[1] for l in prm if l.startswith(scheme + ":"))
                (out / f"TmatCoefInt_{scheme}_{moment}_C{h}.nc").write_text("x")
        r = run_script(script_root, "--David2025AMT", "--band", "C")
        assert not (script_root / "tables_generator" / "calls_tmat").exists()
        assert not (script_root / "tables_generator" / "calls_int").exists(), r.stdout

    def test_newconf_mode_runs_generator(self, script_root, report):
        """'--newConf myconf --band C' copies each base file TmatParam_C<type> to TmatParam_C<type>_myconf and
        produces both tables for the 9 types in tables/myconf/."""
        r = run_script(script_root, "--newConf", "myconf", "--band", "C")
        gen = script_root / "tables_generator"
        out = gen / "tables" / "myconf"
        report.table("Files produced", ["type", "param copy", "TmatCoefDiff", "TmatCoefInt"],
                     [[h] + ["yes" if f.exists() else "no" for f in (gen / "param" / f"TmatParam_C{h}_myconf",
                      out / f"TmatCoefDiff_C{h}.nc", out / f"TmatCoefInt_ICE3_1M_C{h}.nc")] for h in HYDRO_LIST])
        assert r.returncode == 0, r.stdout
        for h in HYDRO_LIST:
            assert (gen / "param" / f"TmatParam_C{h}_myconf").exists(), h
            assert (out / f"TmatCoefInt_ICE3_1M_C{h}.nc").exists(), h

    def test_script_can_be_launched_from_another_directory(self, script_root, tmp_path):
        """The script finds its folders from its own location, so it also works when launched from elsewhere."""
        env = dict(os.environ, PYTHON=str(script_root / "tables_generator" / "src" / "python"))
        r = subprocess.run(["bash", str(script_root / "generate_tables.sh"), "--David2025AMT", "--band", "C"],
                           cwd=tmp_path, capture_output=True, text=True, timeout=60, env=env)
        assert r.returncode == 0, r.stdout
        assert (script_root / "tables_generator" / "tables" / "David2025AMT" / "TmatCoefInt_ICE3_1M_Crr.nc").exists()

    def test_script_exit_status_reports_failures(self, script_root):
        """If one step fails (here a missing parameter file), the other types are still processed but the
        script ends with an error status and a message, so a failed generation does not go unnoticed."""
        (script_root / "tables_generator" / "param" / "TmatParam_Cgg_David2025AMT").unlink()
        r = run_script(script_root, "--David2025AMT", "--band", "C")
        assert r.returncode != 0
        assert "step(s) failed" in r.stdout
        assert (script_root / "tables_generator" / "tables" / "David2025AMT" / "TmatCoefInt_ICE3_1M_Crr.nc").exists()

    @pytest.mark.parametrize("args", [["--hydro", "rr", "--band", "C"], ["--David2025AMT", "--band", "C", "--arf", "CNST"]],
                             ids=["--hydro", "--arf"])
    def test_removed_edit_mode_options_are_rejected(self, script_root, args):
        """The unfinished edit mode (--hydro, --arf, ...) was removed: its options are refused with a message."""
        r = run_script(script_root, *args)
        assert r.returncode != 0 and "Unknown option" in r.stdout

    @pytest.mark.parametrize("option", ["--text", "--fortran-int"])
    def test_fortran_integration_options_are_rejected(self, script_root, option):
        """The Fortran TmatInt was removed (12/2026): --fortran-int and --text are refused with a message."""
        r = run_script(script_root, "--David2025AMT", "--band", "C", option)
        assert r.returncode != 0 and "removed" in r.stdout and "tmat_integration.py" in r.stdout
        assert not (script_root / "tables_generator" / "calls_tmat").exists()

    def test_text_tables_of_an_earlier_version_are_converted(self, script_root):
        """Text tables left by an earlier version (TmatCoefDiff and TmatCoefInt without .nc) are converted to
        NetCDF and reused: Tmat and the integration are not run again for them."""
        out = script_root / "tables_generator" / "tables" / "David2025AMT"
        out.mkdir()
        (out / "TmatCoefDiff_Crr").write_text("x")
        (out / "TmatCoefInt_ICE3_1M_Crr").write_text("y")
        run_script(script_root, "--David2025AMT", "--band", "C")
        assert (out / "TmatCoefDiff_Crr.nc").read_text() == "x" and not (out / "TmatCoefDiff_Crr").exists()
        assert (out / "TmatCoefInt_ICE3_1M_Crr.nc").read_text() == "y"
        assert "Crr" not in (script_root / "tables_generator" / "calls_tmat").read_text()
        int_rr = [c.split() for c in (script_root / "tables_generator" / "calls_int").read_text().splitlines()
                  if c.split()[1] == "rr"]
        assert [c[3] for c in int_rr] == ["LIMA"]  # only the missing table


@needs_fortran
class TestGenerateTablesEndToEnd:
    """6. generate_tables.sh with the real Tmat and tmat_integration.py

    The script is run on a copy of the repository where the David2025AMT C-band parameter files of three types
    are replaced by small versions, so the whole chain (parameter file, Tmat, NetCDF conversion, integration)
    runs in seconds.
    """

    TYPES = {"rr": dict(), "gg": dict(type="gg", DIEL="RY19dry", ARfunc="RYdg", ARcnst=0.8),
             "wg": dict(type="wg", DIEL="LBwetgr", ARfunc="RYwg", ARcnst=0.8, canting="analyt", sigbeta=40.0,
                        Fwmax=1.0, Fwstep=0.5)}

    @pytest.fixture
    def small_repo(self, tmp_path, binaries):
        pytest.importorskip("scipy")
        pytest.importorskip("xarray")
        root = tmp_path / "repo"
        gen = root / "tables_generator"
        (gen / "src").mkdir(parents=True)
        (gen / "tables").mkdir()
        (gen / "param").mkdir()
        for f in PARAM.glob("*_constants.txt"):
            shutil.copy(f, gen / "param")
        for h, over in self.TYPES.items():
            p = default_param(band="C", Tcmin=-4.0, Tcmax=4.0, Tcstep=2.0, ELEVmax=90.0, ELEVstep=90.0,
                              expDmin=-1.0, expDmax=0.9, expDstep=0.1, **{**dict(type=h), **over})
            (gen / "param" / f"TmatParam_C{h}_David2025AMT").write_text(format_param(p))
        shutil.copy(REPO / "generate_tables.sh", root)
        shutil.copy(binaries, gen / "src" / "Tmat")
        shutil.copy(SRC / "tmat_integration.py", gen / "src")
        (root / "operadar" / "read").mkdir(parents=True)
        shutil.copy(REPO / "operadar" / "read" / "table_io.py", root / "operadar" / "read")
        return root

    @staticmethod
    def run(root, *args):
        return run_script(root, "--David2025AMT", "--band", "C", *args, env=dict(os.environ, PYTHON=sys.executable),
                          fake_python=False)

    def test_parallel_run_gives_identical_tables(self, small_repo, report):
        """The tables produced with -j 3 (Tmat and the integration each split over 3 processes) are identical to
        those of a sequential run (-j 1), for rain, graupel and wet graupel (2 elevations, 5 temperatures)."""
        import xarray as xr
        tables = small_repo / "tables_generator" / "tables" / "David2025AMT"
        results = {}
        for jobs in ("1", "3"):
            shutil.rmtree(tables, ignore_errors=True)
            r = self.run(small_repo, "-j", jobs)
            results[jobs] = {f.name: xr.load_dataset(f) for f in tables.glob("TmatCoef*")}
            assert r.returncode == 1  # the other 6 types have no parameter file in this small copy
            assert "6 step(s) failed" in r.stdout, r.stdout + r.stderr
        same = {n: results["1"][n].identical(results["3"].get(n)) for n in results["1"]}
        report.table("Files compared", ["file", "identical"], [[n, same[n]] for n in sorted(same)])
        ndiff = sum(n.startswith("TmatCoefDiff_") for n in results["1"])
        nint = sum(n.startswith("TmatCoefInt_") for n in results["1"])
        assert ndiff == 3 and nint >= 3 and nint % 3 == 0  # 3 types, one TmatCoefInt per type and scheme
        assert sorted(results["1"]) == sorted(results["3"]) and all(same.values())

    def test_netcdf_tables(self, small_repo, report):
        """Only NetCDF tables are left (the text TmatCoefDiff is deleted after its conversion), on the grid
        (Tc, ELEV, Fw, D) or (Tc, ELEV, Fw, M) with the header parameters as attributes, and the single-particle
        NetCDF table holds the values of the text table written by Tmat. A second run reuses all the tables."""
        import xarray as xr
        sys.path.insert(0, str(REPO / "operadar" / "read"))
        import table_io
        tables = small_repo / "tables_generator" / "tables" / "David2025AMT"
        r = self.run(small_repo, "-j", "2")
        assert "6 step(s) failed" in r.stdout, r.stdout + r.stderr
        files = sorted(f.name for f in tables.glob("TmatCoef*"))
        assert files and all(f.endswith(".nc") for f in files), files
        with xr.open_dataset(tables / "TmatCoefInt_ICE3_1M_Cwg.nc") as ds:
            assert list(ds.zhh.dims) == ["Tc", "ELEV", "Fw", "M"] and ds.attrs["Tcmin"] == -4.0
            assert ds.attrs["integration"].startswith("tmat_integration.py")
        # text table of Tmat (same parameters) vs NetCDF table
        sb = Sandbox(small_repo.parent / "sb", small_repo / "tables_generator" / "src" / "Tmat")
        p = dict(l.split(":", 1) for l in (small_repo / "tables_generator" / "param" / "TmatParam_Crr_David2025AMT")
                 .read_text().splitlines())
        text = sb.run_tmat({k: (float(v) if k not in ("type", "band", "canting", "DIEL", "ARfunc", "DSTYfunc")
                                else v) for k, v in p.items() if k in dict(default_param())})
        ref = table_io.read_table_columns(str(text), inf_to_nan=False)
        nc = table_io.read_table_columns(str(tables / "TmatCoefDiff_Crr.nc"), list(ref), inf_to_nan=False)
        worst = max(float(np.nanmax(np.abs(nc[c] - ref[c]) / np.maximum(np.abs(ref[c]), 1e-30))) for c in ref)
        report.table("TmatCoefDiff_Crr: NetCDF vs text", ["max relative difference"], [["%.1e" % worst]])
        assert worst < 1e-6
        r = self.run(small_repo)
        assert "Successfully generated" not in r.stdout and "Using existing table" in r.stdout

    def test_snow_psd_option_without_snow(self, small_repo):
        """--snow-psd adds the snow tables of the snow PSD options (none here: no snow in this small copy, so
        nothing more); an unknown option is refused."""
        tables = small_repo / "tables_generator" / "tables" / "David2025AMT"
        self.run(small_repo, "-j", "2")
        before = sorted(f.name for f in tables.glob("TmatCoefInt_*.nc"))
        r = self.run(small_repo, "--snow-psd", "F07ML")
        assert sorted(f.name for f in tables.glob("TmatCoefInt_*.nc")) == before
        assert "6 step(s) failed" in r.stdout
        r = self.run(small_repo, "--snow-psd", "F07")
        assert r.returncode == 1 and "--snow-psd expects" in r.stdout
