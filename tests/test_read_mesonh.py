#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""Reading of MesoNH netCDF files (operadar/read/mesonh.py, operadar/read/with_netCDF4.py) on a small synthetic
file. Before Nov. 2026 MesoNH files could not be read at all (invalid annotation in with_netCDF4.py, functions
called without their module), the last row and column of the domain were dropped, and qv was not read."""
import numpy as np
import pytest

netCDF4 = pytest.importorskip("netCDF4")
mesonh = pytest.importorskip("operadar.read.mesonh")

NZ, NJ, NI = 4, 6, 5   # levels, rows (latitude), columns (longitude)
MOMENTS = {'cc': 1, 'rr': 1, 'ss': 1, 'gg': 1, 'ii': 1, 'wg': 1}


@pytest.fixture(scope="module")
def mnh_file(tmp_path_factory):
    path = tmp_path_factory.mktemp("mnh") / "fake.MXX.nc"
    with netCDF4.Dataset(path, "w") as d:
        d.createDimension("time", 1)
        d.createDimension("level", NZ)
        d.createDimension("nj", NJ)
        d.createDimension("ni", NI)
        d.createVariable("XHAT", "f8", ("ni",))[:] = np.arange(NI) * 2500.
        d.createVariable("YHAT", "f8", ("nj",))[:] = np.arange(NJ) * 2500.
        d.createVariable("ZHAT", "f8", ("level",))[:] = np.arange(NZ) * 1000.
        d.createVariable("ZS", "f8", ("nj", "ni"))[:] = 10.
        lon, lat = np.meshgrid(50. + np.arange(NI), -20. + np.arange(NJ))
        d.createVariable("longitude", "f8", ("nj", "ni"))[:] = lon
        d.createVariable("latitude", "f8", ("nj", "ni"))[:] = lat
        d.createVariable("RHOREFZ", "f8", ("level",))[:] = np.linspace(1.2, 0.8, NZ)
        shape = (1, NZ, NJ, NI)
        d.createVariable("PABST", "f8", ("time", "level", "nj", "ni"))[:] = np.full(shape, 90000.)
        d.createVariable("THT", "f8", ("time", "level", "nj", "ni"))[:] = np.full(shape, 300.)
        # water vapour: a distinct value at each point, to check that it is read
        d.createVariable("RVT", "f8", ("time", "level", "nj", "ni"))[:] = \
            1e-3 * (1. + np.arange(NZ * NJ * NI).reshape(shape) / 1000.)
        for name in ("RCT", "RRT", "RIT", "RST", "RGT", "RHT"):
            d.createVariable(name, "f8", ("time", "level", "nj", "ni"))[:] = np.full(shape, 1e-4)
        cit = d.createVariable("CIT", "f8", ("time", "level", "nj", "ni"))
        cit[:] = np.full(shape, 1e5)
        cit.units = "m-3"
        # LIMA prognostic concentrations (kg-1)
        for name, value in (("CRAIN", 2e4), ("CICE", 3e5), ("CCLOUD", 1e8)):
            var = d.createVariable(name, "f8", ("time", "level", "nj", "ni"))
            var[:] = np.full(shape, value)
            var.units = "kg-1"
    return path


def read(path, subDomain=None, micro="ICE3", moments=MOMENTS):
    return mesonh.read_mesonh(filePath=path, micro=micro, subDomain=subDomain, hydrometeorMoments=moments,
                              real_case=True, verbose=False)


def test_whole_domain_keeps_every_point(mnh_file):
    X, Y, Z, lon, lat, M, Nc, Tc, p, qv = read(mnh_file)
    assert Tc.shape == (NZ, NJ, NI)
    assert lon.shape == (NJ, NI) and X.shape == (NI,) and Y.shape == (NJ,)
    assert M['rr'].shape == (NZ, NJ, NI)


def test_water_vapour_is_read(mnh_file):
    *_, qv = read(mnh_file)
    with netCDF4.Dataset(mnh_file) as d:
        expected = d.variables["RVT"][0]
    np.testing.assert_allclose(qv, expected)


def test_subdomain_keeps_its_last_row_and_column(mnh_file):
    # points strictly inside: lon 51, 52, 53 and lat -19, -18
    X, Y, Z, lon, lat, M, Nc, Tc, p, qv = read(mnh_file, subDomain=[50.5, 53.5, -19.5, -17.5])
    assert lon.shape == (2, 3)
    np.testing.assert_allclose(lon[0], [51., 52., 53.])
    np.testing.assert_allclose(lat[:, 0], [-19., -18.])
    assert Tc.shape == (NZ, 2, 3) and qv.shape == (NZ, 2, 3)


# ----------------------------------------------------------------------------------------------------------
# Number concentrations: chosen from the number of moments of each species, not from the name of the scheme
# ----------------------------------------------------------------------------------------------------------
LIMA = {'cc': 2, 'rr': 2, 'ss': 1, 'gg': 1, 'ii': 2, 'wg': 1}
LIMC = {'cc': 2, 'rr': 2, 'ss': 1, 'gg': 1, 'ii': 1, 'wg': 1}    # "LIMA chaud": 2-moment warm species only


def air_density(Nc):
    """Dry air density used by the reader, from a concentration in kg-1 (CRAIN = 2e4 kg-1)."""
    return Nc['rr'] / 2e4


@pytest.mark.parametrize("micro", ["ICE3", "ICJW"])
def test_one_moment_ice_concentration_is_cit_in_m3(mnh_file, micro):
    # CIT is in m-3: it must not be multiplied by the air density (it was before Nov. 2026)
    Nc = read(mnh_file, micro=micro)[6]
    np.testing.assert_allclose(Nc['ii'], 1e5)
    assert np.all(Nc['rr'] == 0.)


def test_lima_reads_the_prognostic_concentrations_in_kg(mnh_file):
    Nc = read(mnh_file, micro="LIMA", moments=LIMA)[6]
    rho = air_density(Nc)
    assert np.all((rho > 0.5) & (rho < 1.5))
    np.testing.assert_allclose(Nc['ii'], 3e5 * rho)
    np.testing.assert_allclose(Nc['cc'], 1e8 * rho)


def test_limc_two_moment_warm_species_one_moment_ice(mnh_file):
    Nc = read(mnh_file, micro="LIMC", moments=LIMC)[6]
    rho = air_density(Nc)
    assert np.all((rho > 0.5) & (rho < 1.5))
    np.testing.assert_allclose(Nc['cc'], 1e8 * rho)
    np.testing.assert_allclose(Nc['ii'], 1e5)          # CIT, not CICE


LIMA_FULL_2M = {'cc': 2, 'rr': 2, 'ss': 2, 'gg': 2, 'ii': 2, 'hh': 2, 'wg': 1}


def lima_full_2m_file(tmp_path, mnh_file, habits=()):
    """Copy of the synthetic file with the LIMA concentrations of snow, graupel, hail (and ice habits 2 to 4)."""
    import shutil
    path = tmp_path / "lima_2m.nc"
    shutil.copy(mnh_file, path)
    with netCDF4.Dataset(path, "a") as d:
        for name, value in (("CSNOW", 5e4), ("CGRAUPEL", 6e3), ("CHAIL", 70.)) + tuple(habits):
            var = d.createVariable(name, "f8", ("time", "level", "nj", "ni"))
            var[:] = np.full((1, NZ, NJ, NI), value)
            var.units = "kg-1"
    return path


def test_lima_full_two_moment_snow_graupel_hail(tmp_path, mnh_file):
    """LIMA with NMOM_S, NMOM_G, NMOM_H = 2: CSNOW, CGRAUPEL, CHAIL (kg-1) are read (they were not before
    12/2026: the 2-moment snow, graupel and hail could not be used)."""
    Nc = read(lima_full_2m_file(tmp_path, mnh_file), micro="LIMA", moments=LIMA_FULL_2M)[6]
    rho = air_density(Nc)
    np.testing.assert_allclose(Nc['ss'], 5e4 * rho)
    np.testing.assert_allclose(Nc['gg'], 6e3 * rho)
    np.testing.assert_allclose(Nc['hh'], 70. * rho)


def test_lima_one_moment_snow_does_not_read_csnow(tmp_path, mnh_file):
    Nc = read(lima_full_2m_file(tmp_path, mnh_file), micro="LIMA", moments=LIMA)[6]
    assert np.all(Nc['ss'] == 0.) and np.all(Nc['gg'] == 0.)


def test_multi_habit_ice_is_the_sum_of_the_habits(tmp_path, mnh_file, capsys):
    """LIMA with LCRYSTAL_SHAPE = T: one concentration per habit (CICE, CICE2, CICE3, CICE4) for the total mass
    RIT. Before 12/2026 only CICE was read (in a 4-habit run, CICE is far less than 1 % of the ice number)."""
    path = lima_full_2m_file(tmp_path, mnh_file, habits=(("CICE2", 1e6), ("CICE3", 2e4), ("CICE4", 10.)))
    Nc = read(path, micro="LIMA", moments=LIMA_FULL_2M)[6]
    np.testing.assert_allclose(Nc['ii'], (3e5 + 1e6 + 2e4 + 10.) * air_density(Nc))
    assert "CICE2, CICE3, CICE4 are added to CICE" in capsys.readouterr().out


def test_missing_two_moment_concentration_raises(tmp_path, mnh_file):
    import shutil
    path = tmp_path / "no_crain.nc"
    shutil.copy(mnh_file, path)
    with netCDF4.Dataset(path, "a") as d:
        d.renameVariable("CRAIN", "OTHER")
    with pytest.raises(SystemExit, match="CRAIN or CRAINT .*number concentration of rain"):
        read(path, micro="LIMC", moments=LIMC)


def test_one_moment_ice_without_cit_is_left_to_the_option(tmp_path, mnh_file):
    """Without CIT the reader gives NaN; the option pristine_ice_concentration sets it (528 m-3 with 'ICE3')."""
    import shutil
    path = tmp_path / "no_cit.nc"
    shutil.copy(mnh_file, path)
    with netCDF4.Dataset(path, "a") as d:
        d.renameVariable("CIT", "OTHER")
    nc = read(path, micro="LIMC", moments=LIMC)[6]
    assert np.isnan(nc['ii']).all()
    from operadar.microphysics.ice_concentration import ice3_concentration, set_pristine_ice_concentration
    tc = np.full(nc['ii'].shape, -10.)
    np.testing.assert_allclose(set_pristine_ice_concentration(nc, tc, LIMC, 'ICE3')['ii'], ice3_concentration())



# ----------------------------------------------------------------------------------------------------------
# Missing variables, altitude of the levels, files without the halo (output files of MesoNH 6)
# ----------------------------------------------------------------------------------------------------------
def test_missing_variables_are_all_listed(tmp_path, mnh_file):
    import shutil
    path = tmp_path / "diag.nc"
    shutil.copy(mnh_file, path)
    with netCDF4.Dataset(path, "a") as d:
        for name in ("RCT", "RRT", "RIT", "RST", "RGT", "RHT"):
            d.renameVariable(name, "X" + name)
    with pytest.raises(SystemExit) as error:
        read(path)
    message = str(error.value)
    for name in ("RCT", "RRT", "RIT", "RST", "RGT"):
        assert name in message
    assert "diagnostic file" in message


def test_altitude_of_the_mass_levels(tmp_path, mnh_file):
    """Z = ZS + z (1 - ZS / ZTOP) at the mass levels (variable level), as the altitude ALT written by MesoNH."""
    import shutil
    path = tmp_path / "with_level.nc"
    shutil.copy(mnh_file, path)
    with netCDF4.Dataset(path, "a") as d:
        d.createVariable("level", "f8", ("level",))[:] = np.arange(NZ) * 1000. + 500.
        d.createVariable("ZTOP", "f8")[...] = 4000.
    Z = read(path)[2]
    np.testing.assert_allclose(Z[:, 0, 0], 10. + (np.arange(NZ) * 1000. + 500.) * (1. - 10. / 4000.))


def test_file_without_halo_takes_the_orography_of_the_simulation(tmp_path, mnh_file):
    """Output file of MesoNH 6 (halo and absorbing layers removed): XHAT and ZHAT have one point more than the
    fields, no ZS, RHOREFZ nor CIT. ZS is read in another file of the same simulation on a larger grid."""
    full = tmp_path / "EXP25.1.SEG01.001.nc"
    import shutil
    shutil.copy(mnh_file, full)
    with netCDF4.Dataset(full, "a") as d:
        d["ZS"][:] = np.arange(NJ * NI).reshape(NJ, NI) * 10.
    out = tmp_path / "EXP25.1.SEG01.OUT.001.nc"
    with netCDF4.Dataset(mnh_file) as src, netCDF4.Dataset(out, "w") as d:
        nz, nj, ni = NZ - 1, NJ - 2, NI - 2
        d.createDimension("time", 1); d.createDimension("level", nz); d.createDimension("level_w", nz + 1)
        d.createDimension("nj", nj); d.createDimension("ni", ni); d.createDimension("ni_u", ni + 1)
        d.createDimension("nj_v", nj + 1)
        d.createVariable("XHAT", "f8", ("ni_u",))[:] = np.arange(ni + 1) * 2500.
        d.createVariable("YHAT", "f8", ("nj_v",))[:] = np.arange(nj + 1) * 2500.
        d.createVariable("ZHAT", "f8", ("level_w",))[:] = np.arange(nz + 1) * 1000.
        d.createVariable("latitude", "f8", ("nj", "ni"))[:] = src["latitude"][1:-1, 1:-1]
        d.createVariable("longitude", "f8", ("nj", "ni"))[:] = src["longitude"][1:-1, 1:-1]
        t = d.createVariable("time", "f8", ("time",)); t.units = "seconds since 2023-06-12 00:00:00 +0:00"
        t[:] = 46800.
        for name in ("PABST", "THT", "RVT", "RCT", "RRT", "RIT", "RST", "RGT"):
            d.createVariable(name, "f8", ("time", "level", "nj", "ni"))[:] = src[name][:, :nz, 1:-1, 1:-1]
    X, Y, Z, lon, lat, M, Nc, Tc, p, qv = read(out)
    assert X.shape == (NI - 2,) and np.allclose(X[:2], [1250., 3750.])      # middle of the XHAT points
    with netCDF4.Dataset(full) as d:
        zs = d["ZS"][1:-1, 1:-1]
    np.testing.assert_allclose(Z[0], zs + 500.)                               # orography of the other file
    assert np.isnan(Nc['ii']).all()                                         # no CIT: set by the option
    rho = p / (287.0597 * (Tc + 273.15) * (1. + qv * 461.525 / 287.0597))
    np.testing.assert_allclose(M['rr'], 1e-4 * rho)                           # density without RHOREFZ
    # on a subdomain too (points strictly inside: lon 51, 52 and lat -19, -18)
    Z_sub, lon_sub = (lambda r: (r[2], r[3]))(read(out, subDomain=[50.5, 52.5, -19.5, -17.5]))
    assert lon_sub.shape == (2, 2)
    with netCDF4.Dataset(full) as d:
        np.testing.assert_allclose(Z_sub[0], d["ZS"][1:3, 1:3] + 500.)
    from operadar.utils.formats_data import mesonh_date_time
    assert str(mesonh_date_time(out)) == "2023-06-12 13:00:00"
