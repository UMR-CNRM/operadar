#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""LIMA full 2-moment (NMOM_S, NMOM_G, NMOM_H = 2): PSD constants of the 2-moment snow, graupel, hail and their
melting species (tables_generator/param/LIMA_2M_constants.txt, values of PHYEX), the 2-moment PSD and the 2-moment
tables of one particle per m3 (layout per_particle) of the table generator, their use in operadar, the check of
the numbers of moments of the configuration (operadar/read/lookup_tables.py) and the melting snow."""
import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("scipy")
from scipy.integrate import quad  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tables_generator" / "src"))
import tmat_integration as ti  # noqa: E402


# ------------------------------------------------------------------------------------------------------------
# Constants: alpha, nu of PHYEX for 2 moments (mode_ini_lima_cold_mixed.F90), the rest as for 1 moment
# ------------------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("typeh, nu_1m, nu_2m", [("ss", 1., 2.), ("gg", 1., 2.), ("hh", 8., 5.),
                                                 ("ws", 1., 2.), ("wg", 1., 2.), ("wh", 8., 5.)])
def test_two_moment_shape_parameters(typeh, nu_1m, nu_2m):
    k1, k2 = ti.read_constants("LIMA", typeh, 1), ti.read_constants("LIMA", typeh, 2)
    assert (k1["alpha"], k1["nu"]) == (1., nu_1m)
    assert (k2["alpha"], k2["nu"]) == (1., nu_2m)
    assert (k2["a"], k2["b"]) == (k1["a"], k1["b"])          # same mass-size relation


def test_species_without_two_moment_constants_keep_their_constants():
    for typeh in ("rr", "ii", "cs"):
        assert ti.read_constants("LIMA", typeh, 2) == ti.read_constants("LIMA", typeh, 1)


@pytest.mark.parametrize("scheme, snow_psd, typeh, message", [
    ("ICE3", None, "wg", "ICE3 has no 2-moment wg"), ("ICE3", None, "ws", "ICE3 has no 2-moment ws"),
    ("ICE3", None, "ss", "ICE3 has no 2-moment ss"), ("ICE3", None, "gg", "ICE3 has no 2-moment gg"),
    ("LIMA", "F07ML", "ss", "1-moment only"), ("LIMA", "F07TR", "ws", "1-moment only")])
def test_two_moment_tables_that_do_not_exist(scheme, snow_psd, typeh, message):
    with pytest.raises(ValueError, match=message):
        ti.check_moment(scheme, snow_psd, typeh, 2)


# ------------------------------------------------------------------------------------------------------------
# 2-moment PSD: its integrals are the concentration N and the content M
# ------------------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("typeh, snow_psd", [("ss", None), ("ss", "W23"), ("gg", None), ("hh", None),
                                             ("rr", None), ("ii", None)])
@pytest.mark.parametrize("M, N", [(1e-4, 1e4), (1e-3, 3e2), (1e-5, 1e6)])
def test_two_moment_psd_has_the_concentration_and_content(typeh, snow_psd, M, N):
    k = ti.read_constants("LIMA", typeh, 2)
    a, b = k["a"], k["b"]
    n = lambda D: ti.psd(M, D, 263.15, "LIMA", snow_psd, N, typeh, k, 2)  # noqa: E731
    lamb = ti._gamma_n0_lambda_2m(M, N, dict(k, nu=ti.W23_NU) if snow_psd else k)[1]
    upper = 60. / lamb
    assert quad(n, 0, upper, limit=200)[0] == pytest.approx(N, rel=1e-3)
    assert quad(lambda D: a * D ** b * n(D), 0, upper, limit=200)[0] == pytest.approx(M, rel=1e-3)


def test_two_moment_psd_at_the_one_moment_concentration_is_the_one_moment_psd():
    """Same alpha, nu: the 2-moment PSD at N = C lambda^x of the 1-moment PSD is the 1-moment PSD."""
    k = ti.read_constants("LIMA", "gg", 1)
    D = np.geomspace(1e-5, 2e-2, 50)
    for M in (1e-5, 1e-4, 1e-3):
        n0, lamb = ti._gamma_n0_lambda_1m(M, k)
        n1 = ti.psd(M, D, 263.15, "LIMA", None, 0., "gg", k, 1)
        n2 = ti.psd(M, D, 263.15, "LIMA", None, n0, "gg", k, 2)
        np.testing.assert_allclose(n2, n1, rtol=1e-10)
        assert n0 == pytest.approx(k["C"] * lamb ** k["x"])


# ------------------------------------------------------------------------------------------------------------
# Numbers of moments of the configuration (operadar)
# ------------------------------------------------------------------------------------------------------------
lookup_tables = pytest.importorskip("operadar.read.lookup_tables")

FULL_2M = {'cc': 2, 'rr': 2, 'ii': 2, 'ss': 2, 'gg': 2, 'hh': 2, 'wg': 2, 'wh': 2, 'ws': 2}


def test_lima_full_two_moment_configuration_is_accepted(capsys):
    lookup_tables.check_moments(FULL_2M, 'LIMA')
    lookup_tables.check_moments(FULL_2M, 'LIMC')                     # LSNOW_T with NMOM_S = 2
    assert capsys.readouterr().out == ""
    lookup_tables.check_moments(dict(FULL_2M, wg=1, wh=1), 'LIMA')
    out = capsys.readouterr().out
    assert "gg is 2-moment but wg is 1-moment" in out and "hh is 2-moment but wh is 1-moment" in out


@pytest.mark.parametrize("moments, scheme, snow_psd, message", [
    ({'ss': 2}, 'ICE3', None, "ss: 2 moments only with LIMA"),
    ({'gg': 2}, 'ICJW', None, "gg: 2 moments only with LIMA"),
    ({'ss': 2}, 'LIMA', 'F07ML', "snow_psd = 'F07ML'"),
    ({'ws': 2, 'ss': 2}, 'LIMA', 'F07ML', "ws: 2 moments not possible"),
    ({'gg': 1, 'wg': 2}, 'LIMA', None, "wg: 2 moments need gg with 2 moments"),
    ({'wg': 2}, 'ICE3', None, "wg: 2 moments only with LIMA")])
def test_configurations_without_tables_stop(moments, scheme, snow_psd, message):
    with pytest.raises(SystemExit, match=message):
        lookup_tables.check_moments(moments, scheme, snow_psd)


def test_two_moment_tables_are_found_by_name(tmp_path):
    for name in ("TmatCoefInt_LIMA_2M_Wss.nc", "TmatCoefInt_LIMA-W23_2M_Wss.nc", "TmatCoefInt_LIMA_2M_Wgg.nc"):
        (tmp_path / name).touch()
    path = f"{tmp_path}/"
    assert lookup_tables.find_integrated_table(path, 'LIMA', 'ss', 'ss', 2, 'W').endswith("LIMA_2M_Wss.nc")
    assert lookup_tables.find_integrated_table(path, 'LIMC', 'ss', 'ss', 2, 'W').endswith("LIMA-W23_2M_Wss.nc")
    assert lookup_tables.find_integrated_table(path, 'LIMC', 'gg', 'gg', 2, 'W').endswith("LIMA_2M_Wgg.nc")


# ------------------------------------------------------------------------------------------------------------
# 2-moment tables of one particle per m3 (layout per_particle)
# ------------------------------------------------------------------------------------------------------------
xr = pytest.importorskip("xarray")
pytest.importorskip("netCDF4")


def synthetic_diff_table(path, typeh, fw=(0.0,), lam=3.15):
    """Small TmatCoefDiff table: Rayleigh-like coefficients, larger when wet (enough to integrate)."""
    tc, elev = np.array([0.0]), np.array([0.0, 90.0])
    d = 10 ** np.arange(-1.0, 1.0 + 1e-9, 0.05)          # mm
    fw = np.asarray(fw, dtype=float)
    shape = (1, 2, len(fw), len(d))
    D = np.broadcast_to(d, shape)
    F = np.broadcast_to(fw[None, None, :, None], shape)
    data = {"Dm": D * 1.1, "Deqm": D * 1.05 * (1 - 0.3 * F), "Deqr": D * 0.6, "Deqrm": D * 0.62,
            "sighh": D ** 6 * 1e-6 * (1 + 9 * F), "sigvv": D ** 6 * 0.8e-6 * (1 + 9 * F),
            "kdp": D ** 3 * 1e-5, "Ah": D ** 3 * 1e-6, "Av": D ** 3 * 0.9e-6,
            "REdeltaco": D ** 6 * 0.89e-6, "IMdeltaco": D ** 6 * 1e-8}
    for v in ("sighh", "sigvv", "kdp", "Ah", "Av", "REdeltaco", "IMdeltaco"):
        data[v + "R"] = data[v]
    attrs = dict(table_kind="TmatCoefDiff", canting="orient", SIGBETA=40.0, DIEL="LBwetgr", ARfunc="RYwg",
                 ARcnst=0.8, DSTYfunc="RHOX", LAM=lam, Frim=1.0, ELEVmin=0.0, ELEVstep=90.0, ELEVmax=90.0,
                 Tcmin=0.0, Tcstep=1.0, Tcmax=0.0, expDmin=-1.0, expDstep=0.05, expDmax=1.0,
                 Fwmin=float(fw[0]), Fwstep=float(fw[1] - fw[0]) if len(fw) > 1 else 0.1, Fwmax=float(fw[-1]))
    ds = xr.Dataset({k: (("Tc", "ELEV", "Fw", "D"), np.array(v)) for k, v in data.items()},
                    coords={"Tc": tc, "ELEV": elev, "Fw": fw, "D": d}, attrs=attrs)
    ds.to_netcdf(path)
    return path


@pytest.mark.parametrize("typeh, fw", [("gg", (0.0,)), ("ss", (0.0,)), ("wg", (0.0, 0.3, 0.6)),
                                       ("wh", (0.0, 0.5, 1.0))])
def test_coefficients_of_m_and_n_are_n_times_those_of_one_particle(tmp_path, typeh, fw):
    """For a PSD of fixed shape, the coefficients of (M, N) are N times those of one particle of mass M / N:
    the per_particle table times N gives the direct integration at (M, N), for dry and melting species."""
    it = ti.Integrator(synthetic_diff_table(tmp_path / "diff.nc", typeh, fw), typeh, "LIMA", "2M")
    one = it.integrate_block([0])
    j = len(it.M) // 2
    for N in (0.05, 3e2, 1e7):
        direct = ti.Integrator(str(tmp_path / "diff.nc"), typeh, "LIMA", "2M")
        direct.M = it.M[j:j + 1] * N
        direct.conc = np.full(direct.nFw, N)
        res = direct.integrate_block([0])
        for v in ("sighh", "sigvv", "kdp", "Ah", "REdeltaco", "RR"):
            np.testing.assert_allclose(res[v][..., 0], N * one[v][..., j], rtol=1e-10, err_msg=v)
        np.testing.assert_allclose(res["zdr"][..., 0], one["zdr"][..., j], atol=1e-10)
        np.testing.assert_allclose(res["Mfrac"][..., 0], one["Mfrac"][..., j], rtol=1e-10)


def test_per_particle_table_layout(tmp_path):
    diff = synthetic_diff_table(tmp_path / "diff.nc", "wg", (0.0, 0.5, 1.0))
    t = xr.open_dataset(ti.integrate(diff, "wg", "LIMA", "2M", tmp_path / "int.nc", verbose=False))
    assert t.attrs["layout"] == "per_particle" and list(t.sighh.dims) == ["Tc", "ELEV", "Fw", "Mmean"]
    np.testing.assert_allclose(t.Fw.values, [0.0, 0.5, 1.0])
    lo = t.attrs["expMmeanmin"]
    assert lo == pytest.approx(np.floor((np.log10(19.6 * 1e-4 ** 2.8) - 1) / 0.02) * 0.02)
    assert t.sizes["Mmean"] == round((t.attrs["expMmeanmax"] - lo) / t.attrs["expMmeanstep"]) + 1
    dry = xr.open_dataset(ti.integrate(synthetic_diff_table(tmp_path / "d2.nc", "gg", (0.0, 0.5)), "gg", "LIMA",
                                       "2M", tmp_path / "int2.nc", verbose=False))
    assert dry.sizes["Fw"] == 1                               # dry species: no Fw axis (one value)
    one_moment = xr.open_dataset(ti.integrate(tmp_path / "diff.nc", "wg", "LIMA", "1M", tmp_path / "int1.nc",
                                              verbose=False))
    assert one_moment.attrs["layout"] == "content" and list(one_moment.sighh.dims) == ["Tc", "ELEV", "Fw", "M"]


def test_operadar_multiplies_the_coefficients_of_one_particle_by_n():
    dualpol = pytest.importorskip("operadar.radar.dualpol_variables")
    lm = np.arange(-10.0, -2.0 + 1e-9, 0.02)
    n_fw = 3
    grid = np.broadcast_to(lm, (2, 2, n_fw, lm.size))
    fwax = np.broadcast_to(np.array([0.0, 0.5, 1.0])[:, None], (2, 2, n_fw, lm.size))
    table = {'Tcmin': {'wg': 0.}, 'Tcmax': {'wg': 1.}, 'Tcstep': {'wg': 1.},
             'ELEVmin': {'wg': 0.}, 'ELEVmax': {'wg': 90.}, 'ELEVstep': {'wg': 90.},
             'Fwmin': {'wg': 0.}, 'Fwmax': {'wg': 1.}, 'Fwstep': {'wg': 0.5},
             'expMmeanmin': {'wg': -10.}, 'expMmeanmax': {'wg': -2.}, 'expMmeanstep': {'wg': 0.02},
             'sighh': {'wg': (grid + 20. + fwax).ravel()}}             # linear in log10(M/N) and Fw
    M = np.array([1e-4, 1e-3, 1e-3, 1e-3])
    N = np.array([10., 1e3, 1e5, 0.])
    Fw = np.array([0.25, 0.0, 1.0, 0.5])
    out = dualpol.per_particle_interpolation(table, 'wg', np.full(4, 0.), np.full(4, 0.5), Fw, M, N, ['sighh'])
    expected = N * (np.log10(np.where(N > 0, M / np.where(N > 0, N, 1), 1)) + 20. + Fw)
    np.testing.assert_allclose(out['sighh'], np.where(N > 0, expected, 0.), rtol=1e-10)


# ------------------------------------------------------------------------------------------------------------
# Mixed phase with the melting snow (ws)
# ------------------------------------------------------------------------------------------------------------
mixed_phase = pytest.importorskip("operadar.microphysics.mixed_phase")
masking = pytest.importorskip("operadar.utils.masking")


def test_bright_band_includes_snow_only_with_melting_snow():
    c = {"rr": np.array([1e-3, 1e-3, 0.]), "gg": np.array([0., 1e-3, 1e-3]), "ss": np.array([1e-3, 0., 1e-3]),
         "hh": np.zeros(3)}
    moments = {'rr': 2, 'gg': 2, 'ss': 2, 'wg': 2}
    np.testing.assert_array_equal(masking.mask_bright_band(c, moments, -7.), [False, True, False])
    np.testing.assert_array_equal(masking.mask_bright_band(c, dict(moments, ws=2), -7.), [True, True, False])


def test_bright_band_without_graupel():
    """A configuration without graupel (e.g. rain and snow only) has no mixed phase, unless ws is in it."""
    c = {"rr": np.array([1e-3, 1e-3]), "ss": np.array([1e-3, 0.])}
    np.testing.assert_array_equal(masking.mask_bright_band(c, {'rr': 1, 'ss': 1}, -7.), [False, False])
    np.testing.assert_array_equal(masking.mask_bright_band(c, {'rr': 1, 'ss': 1, 'ws': 1}, -7.), [True, False])


@pytest.mark.parametrize("parametrization", ["Fw_pos", "Fw_posg"])
def test_melting_snow_gets_the_liquid_fraction_and_conserves_the_content(parametrization):
    c = {"rr": np.array([1e-3, 2e-3]), "gg": np.array([1e-3, 0.]), "ss": np.array([2e-3, 1e-3]), "hh": np.zeros(2)}
    bb = np.array([True, True])
    wet = ["wg", "ws"]
    Fw = mixed_phase.compute_liquid_water_fraction(c, bb, wet)
    np.testing.assert_allclose(Fw, [1e-3 / 4e-3, 2e-3 / 3e-3])
    before = c["rr"] + c["gg"] + c["ss"]
    for w in wet:
        c[w] = np.copy(c[w[1] * 2])
    c = mixed_phase.apply_mixed_phase_parametrization(c, Fw, bb, wet, parametrization)
    np.testing.assert_allclose(c["rr"] + c["gg"] + c["ss"] + c["wg"] + c["ws"], before)
    assert np.all(c["ss"] == 0.) and np.all(c["gg"] == 0.)
    if parametrization == "Fw_pos":
        # the rain is shared in proportion to the dry contents: same liquid fraction for wg and ws
        np.testing.assert_allclose(c["ws"], [2e-3 + 1e-3 * 2 / 3, 1e-3 + 2e-3])
