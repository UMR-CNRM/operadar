#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""Number concentration of the 1-moment pristine ice (ICE3), option pristine_ice_concentration.

In ICE3 (PHYEX, ice4_nucleation) the pristine ice concentration CIT is not a prognostic moment: it only grows by
heterogeneous nucleation towards
    T < -5 C         : N = F XNU20 exp(XALPHA2 Si - XBETA2)                       (Meyers et al. 1992)
    -5 C <= T <= -2 C: N = max(F XNU20 exp(-XBETA2), F XNU10 exp(-XBETA1 (T - XTT)) (Si / Sw)^XALPHA1)
(Si: supersaturation over ice, limited to water saturation; F: factor of the crystal habit, CPRISTINE_ICE),
at most 50 L-1, and is reset to 0 where there is no pristine ice. It is not changed by aggregation,
autoconversion, sedimentation or sublimation. Deposition brings the air back to ice saturation, so CIT stays
at F XNU20 exp(-XBETA2) = 528 F m-3 (88 % of the points with pristine ice in a MesoNH ICE3 simulation).

Options:
* 'ICE3' (default): CIT of the model file where there is one (MesoNH), else F XNU20 exp(-XBETA2) = 528 m-3 for
  plates (AROME files have no CIT). operadar used 800 m-3 before.
* 'Meyers_wsat': the nucleation of ICE3 at water saturation (Si = Sw, the upper limit of ICE3), i.e. the largest
  concentration ICE3 can reach at the temperature: about 1000 m-3 at -5 C, 2000 at -10 C, 9000 at -20 C,
  48000 at -30 C, 50 L-1 below. Above -2 C (no nucleation in ICE3): the 'ICE3' value. It replaces CIT.
* a number: constant concentration (m-3), e.g. 800 for the results of operadar before this option. It replaces
  CIT.

Crystal habit: only plates ('PLAT', F = 1, the default of ICE3) for now; ICE3 multiplies the nucleation by 25 for
columns ('COLU') and 17 for bullet rosettes ('BURO'), which also need their own lookup tables (mass-size
relation, shape)."""
from __future__ import annotations

import numpy as np

# PHYEX constants (mode_ini_rain_ice: nucleation; mode_ini_cst: saturation vapour pressures)
XNU10, XALPHA1, XBETA1 = 50., 4.5, 0.6
XNU20, XALPHA2, XBETA2 = 1000., 12.96, 0.639
MAX_CONCENTRATION = 50.e3                       # m-3, "limitation provisoire a 50 l^-1" of ICE3
NUCLEATION_FACTOR = {'PLAT': 1., 'COLU': 25., 'BURO': 17.}   # ZFACT_NUCL of ICE3 (CPRISTINE_ICE)

_XRV = 6.0221367e23 * 1.380658e-23 / 18.0153e-3
_XCPV, _XCL, _XCI = 4. * _XRV, 4.218e3, 2.106e3
_XTT, _XLVTT, _XLSTT, _XESTT = 273.16, 2.5008e6, 2.8345e6, 611.14
_XGAMW = (_XCL - _XCPV) / _XRV
_XBETAW = _XLVTT / _XRV + _XGAMW * _XTT
_XALPW = np.log(_XESTT) + _XBETAW / _XTT + _XGAMW * np.log(_XTT)
_XGAMI = (_XCI - _XCPV) / _XRV
_XBETAI = _XLSTT / _XRV + _XGAMI * _XTT
_XALPI = np.log(_XESTT) + _XBETAI / _XTT + _XGAMI * np.log(_XTT)

OPTIONS = ('ICE3', 'Meyers_wsat')


def saturation_vapour_pressures(temperatureK):
    """Saturation vapour pressures over liquid water and over ice (Pa), as in PHYEX."""
    T = np.asarray(temperatureK, dtype=float)
    es_w = np.exp(_XALPW - _XBETAW / T - _XGAMW * np.log(T))
    es_i = np.exp(_XALPI - _XBETAI / T - _XGAMI * np.log(T))
    return es_w, es_i


def ice3_concentration(habit: str = 'PLAT') -> float:
    """Concentration (m-3) of the ICE3 pristine ice after nucleation at ice saturation: F XNU20 exp(-XBETA2)."""
    return NUCLEATION_FACTOR[habit] * XNU20 * np.exp(-XBETA2)


def meyers_water_saturation(temperatureC, habit: str = 'PLAT') -> np.ndarray:
    """Concentration (m-3) given by the ICE3 nucleation at water saturation (largest value of ICE3 at T).
    The supersaturation over ice at water saturation is es_w / es_i - 1 (the pressure factor of ICE3,
    (p - es_i) / (p - es_w), differs from 1 by less than 1e-3)."""
    Tc = np.asarray(temperatureC, dtype=float)
    factor = NUCLEATION_FACTOR[habit]
    es_w, es_i = saturation_vapour_pressures(Tc + 273.15)
    si_w = es_w / es_i - 1.
    floor = ice3_concentration(habit)
    with np.errstate(over='ignore', invalid='ignore'):
        cold = factor * XNU20 * np.exp(XALPHA2 * si_w - XBETA2)
        between = np.maximum(floor, factor * XNU10 * np.exp(-XBETA1 * (Tc + 273.15 - _XTT)))
    n = np.where(Tc < -5., cold, np.where(Tc <= -2., between, floor))
    return np.where(np.isfinite(Tc), np.minimum(n, MAX_CONCENTRATION), np.nan)


def check_option(option) -> None:
    if isinstance(option, bool) or not (option in OPTIONS or isinstance(option, (int, float))):
        raise ValueError(f"pristine_ice_concentration = {option!r}: must be one of {OPTIONS} or a number (m-3)")
    if isinstance(option, (int, float)) and not option > 0:
        raise ValueError(f"pristine_ice_concentration = {option!r}: a constant concentration must be > 0 (m-3)")


def set_pristine_ice_concentration(concentrations: dict, temperatureC: np.ndarray, hydrometeorMoments: dict,
                                   option='ICE3', habit: str = 'PLAT') -> dict:
    """Concentration of the 1-moment pristine ice according to the option pristine_ice_concentration.
    The readers give CIT where the model file has it, and NaN where it has no concentration (AROME, or MesoNH
    without CIT). 2-moment pristine ice (LIMA) keeps its prognostic concentration."""
    check_option(option)
    if 'ii' not in concentrations or hydrometeorMoments.get('ii', 1) != 1:
        return concentrations
    shape = np.shape(temperatureC)
    if option == 'ICE3':
        n = np.asarray(concentrations['ii'], dtype=float)
        missing = ~np.isfinite(n)
        if missing.any():
            n = np.where(missing, ice3_concentration(habit), n)
            where = 'everywhere' if missing.all() else f'where CIT is missing ({missing.mean():.0%} of the points)'
            print(f"\tPristine ice concentration: {ice3_concentration(habit):.0f} m-3 (ICE3) {where}")
        else:
            print("\tPristine ice concentration: CIT of the model file")
    elif option == 'Meyers_wsat':
        n = meyers_water_saturation(temperatureC, habit)
        print("\tPristine ice concentration: ICE3 nucleation at water saturation (Meyers_wsat), "
              f"{np.nanmin(n):.0f} to {np.nanmax(n):.0f} m-3")
    else:
        n = np.full(shape, float(option))
        print(f"\tPristine ice concentration: constant, {float(option):g} m-3")
    concentrations['ii'] = np.broadcast_to(n, shape).astype(float)
    return concentrations
