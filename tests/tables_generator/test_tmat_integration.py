# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""Python integration over the PSD (tables_generator/src/tmat_integration.py) vs the Fortran TmatInt.

Small TmatCoefDiff tables are computed by Tmat in a sandbox, integrated by TmatInt and by tmat_integration.py,
and the two TmatCoefInt tables are compared: same grid, radar variables within the rounding of the TmatInt text
output (4 significant digits: 0.01 dB on Zh, 1e-3 relative on the linear variables).

Needs gfortran + LAPACK (as the other Fortran tests) and numpy, scipy, xarray, netCDF4.
"""
from __future__ import annotations

import shutil
import sys

import pytest

np = pytest.importorskip("numpy")
xr = pytest.importorskip("xarray")
pytest.importorskip("scipy")
pytest.importorskip("netCDF4")

from harness import REPO, SRC, Sandbox, build, default_param, lapack_dir  # noqa: E402

sys.path.insert(0, str(REPO))
sys.path.insert(0, str(SRC))
import tmat_integration as ti  # noqa: E402
from operadar.read import table_io  # noqa: E402

needs_fortran = pytest.mark.skipif(shutil.which("gfortran") is None or lapack_dir() is None,
                                   reason="gfortran or LAPACK (LAPACK_DIR) not available")

LINEAR = ("sighh", "sigvv", "REdeltaco", "IMdeltaco", "kdp", "Ah", "Av", "sighhR", "sigvvR", "kdpR", "AhR", "AvR",
          "RR", "Mfrac")
DB = ("zhh", "zdr", "zhhR", "zdrR")


@pytest.fixture(scope="module")
def binaries(tmp_path_factory):
    if shutil.which("gfortran") is None or lapack_dir() is None:
        pytest.skip("gfortran or LAPACK (LAPACK_DIR) not available")
    return build(tmp_path_factory.mktemp("build_int"))


@pytest.fixture(scope="module")
def tables(tmp_path_factory, binaries):
    """TmatCoefDiff tables (text and NetCDF) of a few species, computed once."""
    sb = Sandbox(tmp_path_factory.mktemp("int_py") / "gen", *binaries)
    cases = {
        "rr": default_param(type="rr", band="C", Tcmin=0.0, Tcmax=10.0, Tcstep=10.0, ELEVmax=40.0, ELEVstep=40.0,
                            expDmin=-1.0, expDmax=0.9, expDstep=0.05, Fwmin=0.0, Fwmax=0.5, Fwstep=0.5),
        "ss": default_param(type="ss", band="C", DIEL="RY19dry", ARfunc="AUds", ARcnst=0.75, canting="orient",
                            sigbeta=40.0, Tcmin=-30.0, Tcmax=0.0, Tcstep=10.0, expDmin=-1.0, expDmax=1.4,
                            expDstep=0.05),
        "ii": default_param(type="ii", band="C", DIEL="RY19dry", ARfunc="CNST", ARcnst=1.0, Tcmin=-20.0,
                            Tcmax=-20.0, expDmin=-2.0, expDmax=0.5, expDstep=0.1),
        "wg": default_param(type="wg", band="C", DIEL="LBwetgr", ARfunc="RYwg", ARcnst=0.8, Tcmin=0.0, Tcmax=4.0,
                            Tcstep=4.0, expDmin=-1.0, expDmax=1.2, expDstep=0.05, Fwmin=0.0, Fwmax=0.6, Fwstep=0.3),
        "ws": default_param(type="ws", band="C", DIEL="RY11ws", ARfunc="RYws", ARcnst=0.6, canting="orient",
                            sigbeta=40.0, Tcmin=0.0, Tcmax=4.0, Tcstep=4.0, expDmin=-1.0, expDmax=1.2, expDstep=0.05,
                            Fwmin=0.0, Fwmax=0.6, Fwstep=0.3),
    }
    out = {}
    for h, p in cases.items():
        txt = sb.run_tmat(p)
        nc = table_io.text_to_netcdf(str(txt), str(txt) + ".nc")
        out[h] = (txt, nc)
    return sb, out


def fortran_int(sb, txt, h, micro, moment):
    out = sb.run_tmatint(txt, f"r_{h}", h, "C", micro=micro, moment=moment)
    return xr.open_dataset(table_io.text_to_netcdf(str(out), str(out) + ".nc"))


def python_int(nc, h, micro, moment, tmp_path, snow_psd=None):
    out = tmp_path / f"py_{micro}_{snow_psd}_{moment}_{h}.nc"
    ti.integrate(nc, h, micro, moment, out, snow_psd=snow_psd, jobs=1, verbose=False)
    return xr.open_dataset(out)


def per_particle_to_concentration_axis(py, ft):
    """2-moment table of layout per_particle (Tc, ELEV, Fw, Mmean) on the (Tc, ELEV, N, M) grid of a TmatInt table:
    log10(M / N) is a node of the mean mass grid (steps 0.02 of M and Mmean, 0.1 of N), so no interpolation."""
    assert py.attrs["layout"] == "per_particle" and py.sizes["Fw"] == 1
    lo, step = py.attrs["expMmeanmin"], py.attrs["expMmeanstep"]
    # exact grid values (the coordinates are rounded to 3 or 4 significant digits)
    expN = ft.attrs["expCCmin"] + np.arange(ft.sizes["N"]) * ft.attrs["expCCstep"]
    expM = ft.attrs["expMmin"] + np.arange(ft.sizes["M"]) * ft.attrs["expMstep"]
    idx = np.rint((expM[None, :] - expN[:, None] - lo) / step).astype(int)       # (nN, nM)
    inside = (idx >= 0) & (idx < py.sizes["Mmean"])
    N = 10.0 ** expN[:, None]
    out = {}
    for v in py.data_vars:
        a = py[v].isel(Fw=0).values[:, :, np.clip(idx, 0, py.sizes["Mmean"] - 1)].astype(float)  # (Tc, ELEV, nN, nM)
        if v in ("sighh", "sigvv", "REdeltaco", "IMdeltaco", "kdp", "Ah", "Av", "sighhR", "sigvvR", "REdeltacoR",
                 "IMdeltacoR", "kdpR", "AhR", "AvR", "RR"):
            a = a * N
        elif v in ("zhh", "zhhR"):
            a = np.where(a > -900, a + 10 * np.log10(N), a)
        out[v] = (("Tc", "ELEV", "N", "M"), np.where(inside, a, np.nan))
    return xr.Dataset(out, coords={"Tc": py.Tc.values, "ELEV": py.ELEV.values, "N": ft.N.values, "M": ft.M.values})


def assert_same(py, ft):
    if py.attrs.get("layout") == "per_particle":
        py = per_particle_to_concentration_axis(py, ft)
    assert dict(py.sizes) == dict(ft.sizes)
    for d in py.dims:
        np.testing.assert_allclose(py[d].values, ft[d].values, rtol=2e-3, atol=1e-6, err_msg=d)
    # cells with a signal: below about -60 dBZ TmatInt (single precision) loses digits or underflows
    ok = (ft.zhh.values > -60) & (py.zhh.values > -60)
    assert ok.sum() > 0.1 * ok.size
    for v in DB:
        a, b = py[v].values, ft[v].values
        m = ok & (a > -900) & (b > -900)
        assert np.max(np.abs(a - b)[m]) <= 0.0102, v
    for v in LINEAR:
        a, b = py[v].values.astype(float), ft[v].values.astype(float)
        m = ok & np.isfinite(a) & np.isfinite(b)
        if np.max(np.abs(b[m])) == 0:  # e.g. Kdp of spheres
            assert np.max(np.abs(a[m])) == 0, v
            continue
        scale = np.maximum(np.abs(b[m]), np.max(np.abs(b[m])) * 1e-5)
        assert np.max(np.abs(a[m] - b[m]) / scale) <= 2e-3, v
    for v in ("rhohv", "rhohvR"):
        a, b = py[v].values, ft[v].values
        m = ok & np.isfinite(b) & (b > -900)
        assert np.max(np.abs(a[m] - b[m])) <= 2e-4, v


@needs_fortran
@pytest.mark.parametrize("h, micro, moment", [
    ("rr", "ICE3", "1M"), ("rr", "LIMA", "1M"), ("rr", "LIMA", "2M"),
    ("ss", "ICE3", "1M"), ("ss", "LIMA", "1M"), ("ss", "ICJW", "1M"), ("ss", "LIMC", "1M"),
    ("ss", "F7ML", "1M"), ("ss", "F7TR", "1M"),
    ("ii", "ICE3", "2M"), ("ii", "LIMA", "2M"),
    ("wg", "ICE3", "1M"), ("wg", "LIMA", "1M"),
])
def test_python_integration_equals_tmatint(tables, tmp_path, h, micro, moment):
    """tmat_integration.py gives the TmatInt tables (ICJW, LIMC, F7ML, F7TR: TmatInt names of ICE3 / LIMA with the
    snow PSD options W23, F07ML, F07TR)."""
    sb, t = tables
    txt, nc = t[h]
    assert_same(python_int(nc, h, micro, moment, tmp_path), fortran_int(sb, txt, h, micro, moment))


@needs_fortran
@pytest.mark.parametrize("scheme, snow_psd, legacy", [("ICE3", "F07ML", "F7ML"), ("ICE3", "W23", "ICJW"),
                                                      ("LIMA", "W23", "LIMC")])
def test_snow_psd_option_equals_legacy_scheme_name(tables, tmp_path, scheme, snow_psd, legacy):
    """The snow PSD option of a scheme gives the table of the corresponding TmatInt scheme name."""
    _, t = tables
    a = python_int(t["ss"][1], "ss", scheme, "1M", tmp_path, snow_psd)
    b = python_int(t["ss"][1], "ss", legacy, "1M", tmp_path)
    for v in DB + LINEAR:
        np.testing.assert_array_equal(a[v].values, b[v].values, err_msg=v)
    assert a.attrs["micro"] == f"{scheme}-{snow_psd}" and a.attrs["snow_psd"] == snow_psd


@needs_fortran
def test_snow_psd_option_does_not_change_other_species(tables, tmp_path):
    """The snow PSD option only changes snow: rain integrated with snow_psd = F07ML is the rain of the scheme."""
    _, t = tables
    a = python_int(t["rr"][1], "rr", "ICE3", "1M", tmp_path, "F07ML")
    b = python_int(t["rr"][1], "rr", "ICE3", "1M", tmp_path)
    for v in DB + LINEAR:
        np.testing.assert_array_equal(a[v].values, b[v].values, err_msg=v)
    assert a.attrs["micro"] == "ICE3"


@pytest.mark.parametrize("h", ["wg", "ws"])
def test_two_moment_melting_species(tables, tmp_path, h):
    """2-moment melting species (LIMA, NMOM_G or NMOM_S = 2): coefficients of one particle on (Tc, ELEV, Fw, Mmean)
    with the Fw grid of the single-particle table; at the same mean mass, melting increases Zh (Fw = 0.3)."""
    _, t = tables
    py = python_int(t[h][1], h, "LIMA", "2M", tmp_path)
    assert py.attrs["layout"] == "per_particle" and list(py.zhh.dims) == ["Tc", "ELEV", "Fw", "Mmean"]
    np.testing.assert_allclose(py.Fw.values, [0.0, 0.3, 0.6])
    z = py.zhh.isel(Tc=0, ELEV=0)
    mid = py.sizes["Mmean"] // 2
    assert np.all(np.isfinite(py.sighh.values)) and float(z.isel(Fw=1, Mmean=mid)) > float(z.isel(Fw=0, Mmean=mid))


def test_table_names():
    assert ti.table_micro_name("ICE3", "F07ML", "ss") == "ICE3-F07ML"
    assert ti.table_micro_name("ICE3", "F07ML", "gg") == "ICE3"
    assert ti.table_micro_name("LIMC", None, "ss") == "LIMA-W23"
    assert ti.resolve_scheme("F7TR") == ("ICE3", "F07TR")
    with pytest.raises(ValueError):
        ti.resolve_scheme("ICJW", "F07ML")
    with pytest.raises(ValueError):
        ti.resolve_scheme("ICE3", "F07")
