#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""Port of the reflectivity of the MesoNH profilers (plot_tools/mesonh_rare.py): Mie and mixing rules."""
import sys
from math import gamma
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "plot_tools"))
import mesonh_rare as mr  # noqa: E402


def test_mie_tends_to_rayleigh_for_small_spheres():
    m = np.sqrt(mr.qepsw(np.array([280.])))
    x = np.array([1e-3, 1e-2])
    _, qback = mr.bhmie(x, m)
    K = (m**2 - 1) / (m**2 + 2)
    assert np.allclose(qback, 4 * x**4 * np.abs(K)**2, rtol=1e-3)
    assert mr.bhmie(np.array([1e-8]), m)[1][0] == 0.      # below 1e-7, as in MesoNH


def test_maxwell_garnett_limits():
    eps = mr.qepsi(np.array([260.]))
    assert np.allclose(mr.mg(eps, 1. + 0j, 1.), eps)
    assert np.allclose(mr.mg(eps, 1. + 0j, 0.), 1.)


def test_small_rain_is_rayleigh_with_k2_093():
    """Small rain contents: Z of the exponential ICE3 rain PSD in the Rayleigh regime, times |K|^2 / 0.93."""
    content, T = np.array([1e-6]), np.array([283.])
    z, _ = mr.species_reflectivity('rr', content, T, n_points=40)
    a, b, cc, cx = 524., 3., 8e6, -1.
    lam = (content / (a * cc * gamma(b + 1)))**(1 / (cx - b))
    z_rayleigh = 1e18 * cc * lam**cx * gamma(7) / lam**6
    m2 = mr.qepsw(T)
    k2 = np.abs((m2 - 1) / (m2 + 2))**2
    assert np.allclose(z, z_rayleigh * k2 / mr.K2_MESONH, rtol=0.02)
