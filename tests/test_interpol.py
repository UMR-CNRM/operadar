# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""The hypercube interpolation of operadar must match an independent multilinear interpolation of the lookup
table (scipy RegularGridInterpolator on the axes Tc, ELEV, Fw, log10 M or log10 Mmean), and give the table values
exactly on the grid nodes. The fourth axis is the content M (1-moment tables) or the mean mass Mmean = M/N
(2-moment tables and pristine ice, layout per_particle).

The former reference implementation (CALC_KTMAT + INTERPOL, kept in this file until November 2026) read the
row of the next content (index + 1): it is replaced by this independent check. The tests on a synthetic linear
table were in operadar/read/interpolate_tables.py (run by hand) until December 2026.
"""
from pathlib import Path

import numpy as np
import pytest
from scipy.interpolate import RegularGridInterpolator

from operadar.read.interpolate_tables import hypercube_interpolation
from operadar.read.lookup_tables import read_and_extract_tables_content

TABLES = Path(__file__).resolve().parents[1] / 'tables_generator' / 'tables' / 'David2026PhD'
BAND = 'C'
DPOL = ['Zh', 'Zdr', 'Kdp']
# (hydrometeor, scheme, moment)
CASES = [('ii', 'ICE3', 1), ('wg', 'ICE3', 1), ('rr', 'LIMA', 2)]


def load(h, scheme, moment):
    name = f'TmatCoefInt_{scheme}_{moment}M_{BAND}{h}'
    if not any((TABLES / f'{name}{ext}').exists() for ext in ('', '.nc')):
        pytest.skip(f'{name} not available in {TABLES}')
    tables, _, columns = read_and_extract_tables_content(band=BAND, hydrometeors=[h], moments={h: moment},
                                                         scheme=scheme, dpol2add=DPOL, path_table=f'{TABLES}/',
                                                         verbose=False, test_interpolation=True)
    # scattering coefficients only (the grid columns Tc, ELEV, M, Fw are not interpolated)
    columns = sorted(c for c in columns if c not in ('Tc', 'ELEV', 'M', 'Fw') and h in tables.get(c, {}))
    assert columns, 'no scattering coefficient read from the table'
    content_axis = 'expMmean' if tables['layout'][h] == 'per_particle' else 'expM'
    return tables, columns, content_axis


def axes(t, h, content_axis):
    def ax(lo, hi, step):
        return lo + step * np.arange(int(round((hi - lo) / step)) + 1)
    return (ax(t['Tcmin'][h], t['Tcmax'][h], t['Tcstep'][h]), ax(t['ELEVmin'][h], t['ELEVmax'][h], t['ELEVstep'][h]),
            ax(t['Fwmin'][h], t['Fwmax'][h], t['Fwstep'][h]),
            ax(t[f'{content_axis}min'][h], t[f'{content_axis}max'][h], t[f'{content_axis}step'][h]))


def random_points(grid, n, rng):
    return [rng.uniform(g[0], g[-1], n) if len(g) > 1 else np.full(n, g[0]) for g in grid]


@pytest.mark.parametrize('h,scheme,moment', CASES)
def test_hypercube_matches_independent_interpolation(h, scheme, moment):
    t, columns, content_axis = load(h, scheme, moment)
    grid = axes(t, h, content_axis)
    shape = tuple(len(g) for g in grid)
    rng = np.random.default_rng(0)
    T, E, Fw, lM = random_points(grid, 500, rng)
    new = hypercube_interpolation(t, h, E.copy(), T.copy(), Fw.copy(), 10 ** lM, columns, content_axis=content_axis)
    pts = np.column_stack([T, E, Fw, lM])
    keep = [k for k, g in enumerate(grid) if len(g) > 1]  # Fw has a single value for dry species
    for col in columns:
        values = np.asarray(t[col][h], dtype=float)
        assert values.size == np.prod(shape), f'{col}: table size {values.size} != grid {shape}'
        cube = values.reshape(shape)
        ref = RegularGridInterpolator([grid[k] for k in keep], cube.reshape([shape[k] for k in keep]))(pts[:, keep])
        np.testing.assert_allclose(new[col], ref, rtol=1e-6, atol=1e-30, err_msg=f'{h} {col}')


@pytest.mark.parametrize('h,scheme,moment', CASES)
def test_hypercube_returns_table_values_on_nodes(h, scheme, moment):
    t, columns, content_axis = load(h, scheme, moment)
    grid = axes(t, h, content_axis)
    shape = tuple(len(g) for g in grid)
    rng = np.random.default_rng(1)
    idx = [rng.integers(0, n, 200) for n in shape]
    T, E, Fw, lM = (g[i] for g, i in zip(grid, idx))
    new = hypercube_interpolation(t, h, E.copy(), T.copy(), Fw.copy(), 10 ** lM, columns, content_axis=content_axis)
    flat = np.ravel_multi_index(idx, shape)
    for col in columns:
        np.testing.assert_allclose(new[col], np.asarray(t[col][h], dtype=float)[flat], rtol=1e-6, atol=1e-30,
                                   err_msg=f'{h} {col}')


# --- synthetic table: f = Tc + 2 ELEV + 3 Fw + 4 log10(M), exactly reproduced by a multilinear interpolation
def linear_table():
    T, E, Fw, lM = (np.arange(-20., 21., 10.), np.arange(0., 91., 30.), np.arange(0., 1.01, 0.25),
                    np.arange(-3., 1.01, 1.))
    TT, EE, FF, MM = np.meshgrid(T, E, Fw, lM, indexing='ij')
    return {'Tcmin': {'r': -20.}, 'Tcmax': {'r': 20.}, 'Tcstep': {'r': 10.},
            'ELEVmin': {'r': 0.}, 'ELEVmax': {'r': 90.}, 'ELEVstep': {'r': 30.},
            'Fwmin': {'r': 0.}, 'Fwmax': {'r': 1.}, 'Fwstep': {'r': 0.25},
            'expMmin': {'r': -3.}, 'expMmax': {'r': 1.}, 'expMstep': {'r': 1.},
            'f': {'r': (TT + 2 * EE + 3 * FF + 4 * MM).ravel()}}


def test_linear_function_is_reproduced_exactly():
    rng = np.random.default_rng(123)
    T, E = rng.uniform(-20, 20, 1000), rng.uniform(0, 90, 1000)
    Fw, lM = rng.uniform(0, 1, 1000), rng.uniform(-3, 1, 1000)
    got = hypercube_interpolation(linear_table(), 'r', E, T, Fw, 10 ** lM, ['f'])['f']
    np.testing.assert_allclose(got, T + 2 * E + 3 * Fw + 4 * lM, rtol=1e-10, atol=1e-12)


def test_values_outside_the_grid_are_clamped():
    got = hypercube_interpolation(linear_table(), 'r', np.array([100.]), np.array([-30.]), np.array([0.5]),
                                  np.array([0.1]), ['f'])['f']
    np.testing.assert_allclose(got, -20. + 2 * 90. + 3 * 0.5 + 4 * -1.)   # Tc = -20, ELEV = 90


def test_zero_content_gives_the_first_content_of_the_table():
    got = hypercube_interpolation(linear_table(), 'r', np.zeros(2), np.zeros(2), np.full(2, 0.5),
                                  np.array([0., 1e-12]), ['f'])['f']
    np.testing.assert_allclose(got, 3 * 0.5 + 4 * -3.)


def test_mismatched_shapes_are_rejected():
    with pytest.raises(ValueError):
        hypercube_interpolation(linear_table(), 'r', np.zeros(2), np.zeros(3), np.zeros(3), np.ones(3), ['f'])
