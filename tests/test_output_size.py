#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""Size of the output files (operadar/save/save_dpolvar.py): rounding to OUTPUT_PRECISION by default
(full_precision_output = False), full float32 values on request, and the save_contents option."""
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from operadar.save.save_dpolvar import OUTPUT_PRECISION, save_netcdf

NZ, NY, NX = 20, 30, 40
HYDRO = ['cc', 'rr', 'ss', 'gg', 'ii', 'wg']
VARS = ['Zh', 'Zdr', 'Kdp', 'Rhohv', 'Ah', 'Zh_att']


def make_config(**options):
    conf = dict(dpol2add=VARS, real_case=True, model='Arome', microphysics_scheme='ICE3', radar_band='W',
                mixed_phase_parametrization='Fw_posg', radarloc=None, scattering_method='Tmatrix',
                path_tables='./tables_generator/tables/David2026PhD/', hydrometeors_moments={h: 1 for h in HYDRO},
                sensitivity_threshold=True)
    conf.update(options)
    return SimpleNamespace(**conf)


@pytest.fixture(scope='module')
def fields():
    rng = np.random.default_rng(0)
    shape = (NZ, NY, NX)
    dpol = {'Zh': rng.uniform(-35., 30., shape), 'Zdr': rng.uniform(-1., 5., shape),
            'Kdp': rng.uniform(0., 3., shape), 'Rhohv': rng.uniform(0.9, 1., shape),
            'Ah': rng.uniform(0., 10., shape), 'Zh_att': rng.uniform(-35., 30., shape)}
    contents = {h: 10. ** rng.uniform(-9., -2., shape) for h in HYDRO}  # kg/m3
    concentrations = {h: np.where(h == 'ii', 10. ** rng.uniform(3., 6., shape), 0.) for h in HYDRO}
    return dict(X=np.arange(NX) * 1300, Y=np.arange(NY) * 1300, Z=np.cumsum(np.full(shape, 200.), axis=0),
                lat=np.zeros((NY, NX)) + 47., lon=np.zeros((NY, NX)) + 2.,
                datetime=pd.Timestamp('2025-08-31 18:00'), dpolDict=dpol, var2add=VARS,
                contentsDict=contents, concentrationsDict=concentrations,
                temperature=rng.uniform(-60., 30., shape))


def write(tmp_path, fields, name, **options):
    out = tmp_path / name
    save_netcdf(outfile=out, config=make_config(**options), **fields)
    path = out.with_suffix('.nc')
    return xr.load_dataset(path), path.stat().st_size


def test_rounding_by_default_keeps_the_useful_precision(tmp_path, fields):
    ds, _ = write(tmp_path, fields, 'rounded')
    for var in VARS + ['T']:
        ref = fields['temperature'] if var == 'T' else fields['dpolDict'][var]
        kind, n = OUTPUT_PRECISION[var]
        assert kind == 'decimals'
        err = np.max(np.abs(ds[var].values - ref.astype('f4')))
        assert err <= 10. ** -n, f'{var}: error {err} above 1e-{n}'
    contents = np.array([fields['contentsDict'][h] * 1000 for h in HYDRO])
    rel = np.abs(ds.Contents.values - contents.astype('f4')) / contents.astype('f4')
    assert rel.max() < 5e-3  # 3 significant digits
    assert 'rounded' in ds.attrs['output_precision'] and ds.attrs['contents_saved'] == 'True'
    assert np.array_equal(ds.Alt.values, fields['Z'].astype('i4'))  # integer altitude never rounded


def test_full_precision_option_keeps_float32_values(tmp_path, fields):
    ds, _ = write(tmp_path, fields, 'full', full_precision_output=True)
    for var in VARS:
        assert np.array_equal(ds[var].values, fields['dpolDict'][var].astype('f4'))
    assert ds.attrs['output_precision'].startswith('full')


def test_rounded_files_are_smaller(tmp_path, fields):
    _, full = write(tmp_path, fields, 'full', full_precision_output=True)
    _, rounded = write(tmp_path, fields, 'rounded')
    assert rounded < 0.75 * full


def test_save_contents_false_drops_contents_and_concentrations(tmp_path, fields):
    ds, size = write(tmp_path, fields, 'nocontents', save_contents=False)
    assert 'Contents' not in ds and 'Concentrations' not in ds
    assert {'T', 'Alt', *VARS} <= set(ds.data_vars) and ds.attrs['contents_saved'] == 'False'
    _, with_contents = write(tmp_path, fields, 'contents')
    assert size < with_contents


def test_older_configurations_without_the_options(tmp_path, fields):
    conf = make_config()  # no full_precision_output / save_contents attributes: defaults
    out = tmp_path / 'old'
    save_netcdf(outfile=out, config=conf, **fields)
    ds = xr.load_dataset(out.with_suffix('.nc'))
    assert 'Contents' in ds and 'rounded' in ds.attrs['output_precision']
