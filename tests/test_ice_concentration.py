#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""Concentration of the 1-moment pristine ice (operadar/microphysics/ice_concentration.py), option
pristine_ice_concentration: 'ICE3', 'Meyers_wsat' or a constant."""
from pathlib import Path

import numpy as np
import pytest

from operadar.microphysics.ice_concentration import (MAX_CONCENTRATION, check_option, ice3_concentration,
                                                     meyers_water_saturation, saturation_vapour_pressures,
                                                     set_pristine_ice_concentration)

ROOT = Path(__file__).resolve().parents[1]
ONE_MOMENT = {'cc': 1, 'rr': 1, 'ss': 1, 'gg': 1, 'ii': 1, 'wg': 1}


def test_saturation_vapour_pressures_of_phyex():
    es_w, es_i = saturation_vapour_pressures(np.array([273.16, 253.15]))
    assert es_w[0] == pytest.approx(611.14) and es_i[0] == pytest.approx(611.14)      # triple point
    assert es_w[1] == pytest.approx(125.6, rel=0.01) and es_i[1] == pytest.approx(103.3, rel=0.01)   # -20 C


def test_ice3_concentration_after_nucleation_at_ice_saturation():
    assert ice3_concentration() == pytest.approx(1000. * np.exp(-0.639))           # 527.8 m-3
    assert ice3_concentration('COLU') == pytest.approx(25. * ice3_concentration())   # CPRISTINE_ICE factors
    assert ice3_concentration('BURO') == pytest.approx(17. * ice3_concentration())


@pytest.mark.parametrize("tc, lo, hi", [(0., 527., 529.), (-1., 527., 529.),    # no nucleation above -2 C
                                        (-3., 527., 529.),                       # 50 exp(0.6 x 3) = 302 < 528
                                        (-5., 990., 1020.), (-10., 1800., 2200.), (-20., 8000., 10000.),
                                        (-30., 40000., 50000.), (-40., 50000., 50000.)])
def test_meyers_at_water_saturation(tc, lo, hi):
    assert lo <= float(meyers_water_saturation(tc)) <= hi


def test_meyers_is_continuous_at_minus_5_and_decreases_with_temperature():
    tc = np.linspace(-60., 5., 651)
    n = meyers_water_saturation(tc)
    assert np.all(np.diff(n) <= 1e-9)                         # colder -> more ice
    assert n.max() == MAX_CONCENTRATION and n.min() == pytest.approx(ice3_concentration())
    left, right = meyers_water_saturation([-5.0001, -5.])     # Meyers (T < -5 C) and the -5/-2 C branch
    assert left == pytest.approx(right, rel=0.02)
    assert np.isnan(meyers_water_saturation(np.nan))


def concentrations_with_cit(cit):
    return {'ii': np.array(cit, dtype=float), 'rr': np.zeros(len(cit))}


def test_option_ice3_keeps_cit_and_fills_the_missing_values():
    tc = np.array([-20., -20., -20.])
    nc = set_pristine_ice_concentration(concentrations_with_cit([300., np.nan, 0.]), tc, ONE_MOMENT, 'ICE3')
    assert np.allclose(nc['ii'], [300., ice3_concentration(), 0.])


def test_option_ice3_without_cit_in_the_file():
    """AROME files have no pristine ice concentration: 528 m-3 everywhere (operadar used 800 m-3 before)."""
    tc = np.full((2, 3, 4), -15.)
    nc = set_pristine_ice_concentration({'ii': np.full(tc.shape, np.nan)}, tc, ONE_MOMENT, 'ICE3')
    assert nc['ii'].shape == tc.shape and np.allclose(nc['ii'], ice3_concentration())


def test_option_meyers_replaces_cit():
    tc = np.array([-30., -10., 2.])
    nc = set_pristine_ice_concentration(concentrations_with_cit([528., 528., 528.]), tc, ONE_MOMENT, 'Meyers_wsat')
    assert np.allclose(nc['ii'], meyers_water_saturation(tc))
    assert nc['ii'][0] > 40000. and nc['ii'][2] == pytest.approx(ice3_concentration())


def test_constant_concentration():
    tc = np.array([-30., -10.])
    nc = set_pristine_ice_concentration(concentrations_with_cit([528., np.nan]), tc, ONE_MOMENT, 800)
    assert np.allclose(nc['ii'], 800.)


def test_two_moment_pristine_ice_is_not_changed():
    tc = np.array([-30., -10.])
    nc = set_pristine_ice_concentration(concentrations_with_cit([1e5, 2e5]), tc, {**ONE_MOMENT, 'ii': 2},
                                        'Meyers_wsat')
    assert np.allclose(nc['ii'], [1e5, 2e5])


@pytest.mark.parametrize("option", ['Meyers', 'meyers_wsat', None, True, 0., -5.])
def test_invalid_options_are_refused(option):
    with pytest.raises(ValueError, match="pristine_ice_concentration"):
        check_option(option)


def test_cit_of_a_mesonh_ice3_simulation_stays_at_the_ice3_value():
    """MesoNH ICE3 (ARP2KM, profilers): CIT is the ICE3 value where there is pristine ice."""
    netCDF4 = pytest.importorskip("netCDF4")
    path = ROOT / "modelFiles" / "MesoNH" / "ARP2KM_6H.1.SEG02.000.nc"
    if not path.exists():
        pytest.skip("MesoNH time series file not available")
    try:
        with netCDF4.Dataset(path) as d:
            vp = d['Profilers/Lannion/Vertical_profile']
            cit, ri = np.array(vp['CIT'][:], float), np.array(vp['Ri'][:], float)
    except RuntimeError as err:                                      # netCDF4 without zstandard
        pytest.skip(str(err))
    n = cit[(ri > 1e-8) & (cit > 0)]
    assert np.median(n) == pytest.approx(ice3_concentration(), rel=0.01)
    assert np.mean(np.abs(n / ice3_concentration() - 1) < 0.05) > 0.8
