# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""Integration over the PSD (tables_generator/src/tmat_integration.py): options and consistency.

Small TmatCoefDiff tables are computed by Tmat in a sandbox and integrated by tmat_integration.py. (Until 12/2026
these tests compared tmat_integration.py with the Fortran TmatInt, which it replaced: same tables within the
rounding of the TmatInt text output.)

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
from scipy.special import gamma  # noqa: E402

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
    sb = Sandbox(tmp_path_factory.mktemp("int_py") / "gen", binaries)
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


def python_int(nc, h, micro, moment, tmp_path, snow_psd=None):
    out = tmp_path / f"py_{micro}_{snow_psd}_{moment}_{h}.nc"
    ti.integrate(nc, h, micro, moment, out, snow_psd=snow_psd, jobs=1, verbose=False)
    return xr.open_dataset(out)


@needs_fortran
@pytest.mark.parametrize("var", ["zhh", "zhhR", "kdp", "Ah", "RR"])
def test_two_moment_table_equals_one_moment_table_with_the_same_psd(tables, tmp_path, var):
    """The 2-moment table (coefficients of one particle as a function of the mean mass M/N) gives the 1-moment
    table when N is the concentration of the 1-moment PSD, N = C lambda^x: LIMA rain, whose 1- and 2-moment PSDs
    have the same shape (alpha, nu). Zh within 0.05 dB, linear variables within 2 % (interpolation on the
    mean mass grid)."""
    _, t = tables
    nc = t["rr"][1]
    one = python_int(nc, "rr", "LIMA", "1M", tmp_path)
    two = python_int(nc, "rr", "LIMA", "2M", tmp_path)
    k = ti.read_constants("LIMA", "rr")
    M = 10.0 ** (one.attrs["expMmin"] + np.arange(one.sizes["M"]) * one.attrs["expMstep"])
    lam = (M * gamma(k["nu"]) / (k["a"] * k["C"] * gamma(k["nu"] + k["b"] / k["alpha"]))) ** (1 / (k["x"] - k["b"]))
    N = k["C"] * lam ** k["x"]
    x = np.log10(M / N)
    grid = two.attrs["expMmeanmin"] + np.arange(two.sizes["Mmean"]) * two.attrs["expMmeanstep"]
    inside = (x > grid[0]) & (x < grid[-1])
    for itc in range(one.sizes["Tc"]):
        a = one[var].isel(Tc=itc, ELEV=0, Fw=0).values.astype(float)
        pp = two[var].isel(Tc=itc, ELEV=0, Fw=0).values.astype(float)
        if var.startswith("zhh"):
            b = np.interp(x, grid, pp) + 10 * np.log10(N)
            ok = inside & (a > -40)
            assert ok.sum() > 50
            np.testing.assert_allclose(b[ok], a[ok], atol=0.05, err_msg=var)
        else:
            b = np.exp(np.interp(x, grid, np.log(np.maximum(pp, 1e-300)))) * N
            ok = inside & (a > 1e-4 * a.max())
            assert ok.sum() > 50
            np.testing.assert_allclose(b[ok], a[ok], rtol=0.02, err_msg=var)


@needs_fortran
@pytest.mark.parametrize("scheme, snow_psd, legacy", [("ICE3", "F07ML", "F7ML"), ("ICE3", "W23", "ICJW"),
                                                      ("LIMA", "W23", "LIMC")])
def test_snow_psd_option_equals_legacy_scheme_name(tables, tmp_path, scheme, snow_psd, legacy):
    """The snow PSD option of a scheme gives the table of the corresponding TmatInt scheme name (still accepted)."""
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
