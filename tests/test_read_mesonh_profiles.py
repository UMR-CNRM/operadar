#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""Vertical profiles of a MesoNH time series file (operadar/read/mesonh_profiles.py): detection of the file
type, reading of the profilers, and a complete run of operadar on a small synthetic file (if the lookup tables
are available)."""
import types
from pathlib import Path

import numpy as np
import pytest

netCDF4 = pytest.importorskip("netCDF4")
profiles_module = pytest.importorskip("operadar.read.mesonh_profiles")

NT, NZ = 5, 6                         # times, levels
PROFILERS = {"Lannion": (48.75, -3.47), "prof0": (48.50, -4.77)}
MOMENTS = {'cc': 1, 'rr': 1, 'ss': 1, 'gg': 1, 'ii': 1, 'wg': 1}
ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "tables_generator" / "tables" / "David2026PhD"


def profile_fields(k):
    """Fields (time, level) of profiler k: rain below 2 km, snow above."""
    alt_w = 50. + k * 20. + np.array([-10., 0., 500., 1500., 3000., 6000.])
    alt = profiles_module.mass_level_altitude(alt_w)
    T = 285. - 6.5e-3 * alt                                 # K
    shape = (NT, NZ)
    f = dict(T=np.broadcast_to(T, shape), P=np.broadcast_to(1e5 * np.exp(-alt / 8000.), shape),
             Rhod=np.broadcast_to(1.2 * np.exp(-alt / 9000.), shape), Rv=np.full(shape, 5e-3),
             Rc=np.zeros(shape), Ri=np.zeros(shape), Rg=np.zeros(shape),
             Rr=np.where(alt < 2000., 3e-4, 0.) * np.ones(shape), Rs=np.where(alt >= 2000., 2e-4, 0.) * np.ones(shape),
             CIT=np.zeros(shape), RARE=np.full(shape, 999.), RAREatt=np.full(shape, 999.))
    f['RARE'][:, 1] = 20. + k
    return alt_w, f


@pytest.fixture(scope="module")
def profiles_file(tmp_path_factory):
    path = tmp_path_factory.mktemp("mnh") / "FAKE.1.SEG01.000.nc"
    with netCDF4.Dataset(path, "w") as d:
        d.createDimension("time_profiler", NT)
        d.createDimension("level", NZ)
        d.createDimension("level_w", NZ)
        t = d.createVariable("time_profiler", "f8", ("time_profiler",))
        t.units = "seconds since 2026-01-08 00:00:00 +0:00"
        t[:] = 43200. + 60. * np.arange(NT)
        d.createVariable("ZHAT", "f8", ("level_w",))[:] = np.arange(NZ) * 100.
        stations = d.createGroup("Stations").createGroup("st1")        # time series without profile: ignored
        stations.createDimension("x", 1)
        profilers = d.createGroup("Profilers")
        for k, (name, (lat, lon)) in enumerate(PROFILERS.items()):
            g = profilers.createGroup(name)
            vp, pt = g.createGroup("Vertical_profile"), g.createGroup("Point")
            alt_w, fields = profile_fields(k)
            vp.createVariable("ALT", "f8", ("level_w",))[:] = alt_w
            for var, values in fields.items():
                v = vp.createVariable(var, "f8", ("time_profiler", "level"))
                v[:] = values
                v.units = "m-3" if var == "CIT" else ""
            pt.createVariable("LAT", "f8")[...] = lat
            pt.createVariable("LON", "f8")[...] = lon
    return path


def test_profiles_file_is_recognized(profiles_file, tmp_path):
    assert profiles_module.is_profiles_file(profiles_file)
    other = tmp_path / "fake.MXX.nc"       # 3D file: THT at the root
    with netCDF4.Dataset(other, "w") as d:
        d.createDimension("level", 2)
        d.createVariable("THT", "f8", ("level",))
        d.createGroup("Profilers")
    assert not profiles_module.is_profiles_file(other)


def test_mass_levels_are_between_the_flux_levels():
    alt = profiles_module.mass_level_altitude([0., 100., 300.])
    assert np.allclose(alt, [50., 200., 400.])


def test_profile_two_moment_concentrations_and_ice_habits(tmp_path, profiles_file):
    """LIMA 2-moment snow (CSNOW, kg-1) and multi-habit ice (CICE + CICE2) along the profiles."""
    import shutil
    path = tmp_path / "LIMA.1.SEG01.000.nc"
    shutil.copy(profiles_file, path)
    with netCDF4.Dataset(path, "a") as d:
        for name in PROFILERS:
            vp = d["Profilers"][name]["Vertical_profile"]
            for var, value in (("CSNOW", 4e4), ("CICE", 1e3), ("CICE2", 2e5)):
                v = vp.createVariable(var, "f8", ("time_profiler", "level"))
                v[:] = np.full((NT, NZ), value)
                v.units = "kg-1"
    p = profiles_module.read_mesonh_profiles(path, dict(MOMENTS, ss=2, ii=2))
    for k in range(len(PROFILERS)):
        rho = profile_fields(k)[1]['Rhod'][0]
        assert np.allclose(p.Nc['ss'][:, k, 0], 4e4 * rho)
        assert np.allclose(p.Nc['ii'][:, k, 0], (1e3 + 2e5) * rho)


def test_profiles_are_read_for_every_profiler_and_time(profiles_file):
    p = profiles_module.read_mesonh_profiles(profiles_file, MOMENTS)
    assert p.names == list(PROFILERS)
    assert p.Tc.shape == (NZ, len(PROFILERS), NT)
    assert np.allclose(p.lat, [v[0] for v in PROFILERS.values()])
    assert str(p.times[0]) == "2026-01-08 12:00:00" and str(p.times[-1]) == "2026-01-08 12:04:00"
    for k in range(len(PROFILERS)):
        alt_w, f = profile_fields(k)
        assert np.allclose(p.Alt[:, k, 0], profiles_module.mass_level_altitude(alt_w))
        assert np.allclose(p.Tc[:, k, 2], f['T'][2] - 273.15)
        # contents: mixing ratio times the dry air density of the profile
        assert np.allclose(p.M['rr'][:, k, 1], f['Rr'][1] * f['Rhod'][1])
        assert np.allclose(p.M['ss'][:, k, 1], f['Rs'][1] * f['Rhod'][1])
        assert np.allclose(p.qv[:, k, 0], 5e-3)
    # reflectivity of MesoNH: 999 (no hydrometeor) -> NaN
    zm = p.extra['Zh_MesoNH']
    assert np.allclose(zm[1, :, 0], [20., 21.]) and np.isnan(zm[0]).all()


def test_missing_variable_is_reported(profiles_file):
    with pytest.raises(SystemExit, match=r"Rh .*hail.*Lannion, prof0"):      # hail asked, not in the file
        profiles_module.read_mesonh_profiles(profiles_file, {**MOMENTS, 'hh': 1})


@pytest.mark.skipif(not (TABLES / "TmatCoefInt_ICE3_1M_Wrr.nc").exists(), reason="lookup tables not available")
def test_operadar_simulates_the_profiles(profiles_file, tmp_path):
    xr = pytest.importorskip("xarray")
    from operadar.forward_operator import operadar
    config = types.SimpleNamespace(
        input_filePath=str(profiles_file.parent), output_filePath=str(tmp_path), path_tables=str(TABLES) + "/",
        model='MesoNH', real_case=True, microphysics_scheme='ICE3', hydrometeors_moments=MOMENTS,
        cloud_water_over='land', subDomain=None, mixed_phase_parametrization='Fw_posg',
        save_netcdf_single_hydrometeor=False, dpol2add=['Zh', 'Ah'], scattering_method='Tmatrix',
        radar_band='W', distmax_rad=1e6, radarloc=None, cnst_angle=90, compute_attenuation=True,
        radar_altitude=0., sensitivity_threshold=False)
    operadar(filename=profiles_file.name, configuration=config)
    out = tmp_path / "dpolvar_MesoNH_ICE3_Wband_profiles_20260108_1200-20260108_1204.nc"
    ds = xr.open_dataset(out)
    assert ds['Zh'].dims == ("profiler", "time", "level")
    assert ds['Zh'].shape == (len(PROFILERS), NT, NZ)
    assert list(ds['profiler'].values) == list(PROFILERS)
    for var in ('Zh_att', 'Zh_MesoNH', 'T', 'Contents'):
        assert var in ds
    zh = ds['Zh'].values
    assert np.isfinite(zh[:, :, 1]).all()                      # rain
    assert (ds['Zh_att'].values <= zh + 1e-3)[np.isfinite(zh)].all()
    ds.close()


def test_compression_filter_error_is_explained():
    from operadar.read.with_netCDF4 import explain_compression_errors
    with pytest.raises(SystemExit, match=r"(?s)FAKE\.nc is compressed with a filter.*netCDF4>=1\.7\.4"):
        with explain_compression_errors("FAKE.nc"):
            raise RuntimeError("NetCDF: Filter error: undefined filter encountered")
    with pytest.raises(RuntimeError, match="other"):         # other errors are not hidden
        with explain_compression_errors("FAKE.nc"):
            raise RuntimeError("other")


def test_zstandard_compressed_profiles_are_read(tmp_path):
    """MesoNH writes compressed files (MNH_COMPRESS: zstandard + shuffle)."""
    if not getattr(netCDF4, '__has_zstandard_support__', 0):
        pytest.skip("netCDF4 built without zstandard")
    path = tmp_path / "Z.1.SEG01.000.nc"
    with netCDF4.Dataset(path, "w") as d:
        d.createDimension("level", 3)
        d.createVariable("Rhod", "f4", ("level",), compression="zstd", complevel=4, shuffle=True)[:] = [1., 2., 3.]
    with netCDF4.Dataset(path) as d:
        assert d['Rhod'].filters()['zstd']
        assert np.allclose(d['Rhod'][:], [1., 2., 3.])
