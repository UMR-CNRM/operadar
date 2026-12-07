#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""
Time-height plots of the vertical profiles simulated by operadar from a MesoNH time series file
(output dpolvar_<model>_<scheme>_<band>band_profiles_<start>-<end>.nc, variables (profiler, time, level)).

One figure per profiler, one panel per variable. By default: the radar variables of the file, then the
reflectivities simulated by MesoNH (Zh_MesoNH, Zh_att_MesoNH) when they are in the file, and the differences
Zh - Zh_MesoNH (and Zh_att - Zh_att_MesoNH).

Examples (from plot_tools/):
  python plot_profiles.py ../operadarFiles/MesoNH/dpolvar_MesoNH_ICE3_Wband_profiles_20260108_1200-20260108_1800.nc
  python plot_profiles.py <file> --profilers Lannion Brest --vars Zh Zh_MesoNH --zmax 8 --out IMG/profiles
"""
import argparse
from pathlib import Path

import numpy as np
import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter, MultipleLocator  # noqa: E402

RANGES = {  # variable: (min, max, colormap, label)
    'Zh': (-40, 30, 'turbo', 'Zh (dBZ)'), 'Zh_att': (-40, 30, 'turbo', 'Zh_att (dBZ)'),
    'Zh_MesoNH': (-40, 30, 'turbo', 'Zh MesoNH (dBZ)'), 'Zh_att_MesoNH': (-40, 30, 'turbo', 'Zh_att MesoNH (dBZ)'),
    'Zdr': (-1, 4, 'turbo', 'Zdr (dB)'), 'Kdp': (-0.5, 3, 'turbo', 'Kdp (°/km)'),
    'Rhohv': (0.9, 1, 'turbo', 'ρhv'), 'Ah': (0, 2, 'viridis', 'Ah (dB/km)'), 'T': (-60, 20, 'coolwarm', 'T (°C)'),
}
DIFFERENCES = {'Zh': 'Zh_MesoNH', 'Zh_att': 'Zh_att_MesoNH'}


def default_variables(ds):
    radar = [v for v in ('Zh', 'Zh_att', 'Zdr', 'Kdp', 'Rhohv', 'Ah') if v in ds]
    mesonh = [v for v in ('Zh_MesoNH', 'Zh_att_MesoNH') if v in ds]
    diffs = [f'{a}-{b}' for a, b in DIFFERENCES.items() if a in ds and b in ds]
    return radar + mesonh + diffs


def field(ds, name):
    if '-' in name:
        a, b = name.split('-')
        return ds[a] - ds[b], (-10, 10, 'RdBu_r', f'{a} − {b} (dB)')
    return ds[name], RANGES.get(name, (None, None, 'viridis', name))


def plot_profiler(ds, profiler, variables, zmax, out):
    p = ds.sel(profiler=profiler)
    alt = p['Alt'].values / 1000.
    times = p['time'].values
    # time axis in hours since 00 UTC of the first day (the date conversions of some matplotlib versions shift
    # the labels by one hour)
    day = times[0].astype('datetime64[D]')
    hours = (times - day) / np.timedelta64(1, 'h')
    n = len(variables)
    ncol = 2 if n > 3 else 1
    nrow = int(np.ceil(n / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(6.5 * ncol, 2.3 * nrow + 0.6), sharex=True, sharey=True,
                            squeeze=False)
    for ax, name in zip(axs.flat, variables):
        values, (vmin, vmax, cmap, label) = field(p, name)
        mesh = ax.pcolormesh(hours, alt, values.transpose('level', 'time').values, vmin=vmin, vmax=vmax,
                             cmap=cmap, shading='nearest')
        fig.colorbar(mesh, ax=ax, label=label, pad=0.01)
        ax.set_ylim(0, zmax)
        ax.set_ylabel('Altitude (km)')
        ax.grid(alpha=0.3)
    for ax in axs.flat[n:]:
        ax.set_visible(False)
    for ax in axs[-1]:
        step = 1. if hours[-1] - hours[0] <= 12 else 3.
        ax.xaxis.set_major_locator(MultipleLocator(step))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda h, _: f"{int(h // 24)}d{int(h % 24):02d}:{int(round(h % 1 * 60)) % 60:02d}"
                                                   if h >= 24 else f"{int(h):02d}:{int(round(h % 1 * 60)) % 60:02d}"))
        ax.set_xlabel(f"Time (UTC), {str(day)}")
    lat, lon = float(p['lat']), float(p['lon'])
    fig.suptitle(f"{profiler} ({lat:.2f}°N, {lon:.2f}°E): {ds.attrs.get('model', '')} "
                 f"{ds.attrs.get('microphysics', '')}, {ds.attrs.get('radar_band', '')} band")
    fig.tight_layout()
    path = Path(out) / f"profiles_{profiler}.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print('Saved', path)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('file', help='operadar output of a MesoNH time series file (*_profiles_*.nc)')
    parser.add_argument('--profilers', nargs='+', help='profilers to plot (default: all)')
    parser.add_argument('--vars', nargs='+', help="variables (default: radar variables, MesoNH reflectivities "
                                                 "and differences; a difference is written 'Zh-Zh_MesoNH')")
    parser.add_argument('--zmax', type=float, default=12., help='top of the plots (km, default 12)')
    parser.add_argument('--out', default='IMG/profiles', help='output folder (default IMG/profiles)')
    args = parser.parse_args()

    ds = xr.open_dataset(args.file)
    Path(args.out).mkdir(parents=True, exist_ok=True)
    variables = args.vars or default_variables(ds)
    for profiler in args.profilers or [str(p) for p in ds['profiler'].values]:
        plot_profiler(ds, profiler, variables, args.zmax, args.out)


if __name__ == '__main__':
    main()
