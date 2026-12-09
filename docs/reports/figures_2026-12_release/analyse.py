"""Differences v1.1.0 - v1.0.1 per case, and their attribution to each change (same lookup tables).
usage: python analyse.py OUTROOT stats.json"""
import sys, json, glob, os
import numpy as np, xarray as xr
root, out = sys.argv[1:3]
STEPS = [('rest', 'v101', 'new_old', 'other code changes (mixed phase, interpolation...)'),
         ('threshold', 'new_old', 'new_K2_ice_gas', 'sensitivity threshold and rounding of the output'),
         ('gas', 'new_K2_ice_gas', 'new_K2_ice', 'gas attenuation'),
         ('ice', 'new_K2_ice', 'new_K2', 'pristine ice concentration 528 instead of 800 m-3'),
         ('K2', 'new_K2', 'new', '|K|2 of the band')]
RANGES = {'rain (T >= 4 C)': (4, 99), 'melting layer (0-4 C)': (0, 4), 'ice (T < 0 C)': (-99, 0)}


def main_file(case, run):
    f = [p for p in glob.glob(f'{root}/{case}/{run}/dpolvar_*.nc') if not any(p.endswith(f'_{h}.nc') for h in
         ['cc', 'rr', 'ss', 'gg', 'ii', 'wg'])]
    return f[0] if f else None


stats = {}
for case in sorted(os.listdir(root)):
    if not os.path.isdir(f'{root}/{case}'):
        continue
    runs = {r: main_file(case, r) for r in ['v101', 'new', 'new_K2', 'new_K2_ice', 'new_K2_ice_gas', 'new_old']}
    runs = {r: xr.open_dataset(p) for r, p in runs.items() if p}
    # same horizontal points (the subdomain of MesoNH files gained one row/column in v1.1.0): cut to v1.0.1
    ref = runs['v101']
    for r, ds in runs.items():
        if ds.sizes['y'] != ref.sizes['y'] or ds.sizes['x'] != ref.sizes['x']:
            d2 = (ds.lat.values - float(ref.lat[0, 0]))**2 + (ds.lon.values - float(ref.lon[0, 0]))**2
            iy, ix = np.unravel_index(np.argmin(d2), d2.shape)
            runs[r] = ds.isel(y=slice(iy, iy + ref.sizes['y']), x=slice(ix, ix + ref.sizes['x']))
            assert np.allclose(runs[r].lat.values, ref.lat.values, atol=1e-3), (case, r)
    if 'new_K2_ice_gas' not in runs and 'new_K2_ice' in runs:
        runs['new_K2_ice_gas'] = runs['new_K2_ice']                 # no attenuation: no gas step
    T = runs['v101']['T'].values
    variables = [v for v in ['Zh', 'Zh_att', 'Zdr', 'Kdp'] if v in runs['new'] and v in runs['v101']]
    st = {'variables': {}, 'size_MB': {r: round(os.path.getsize(main_file(case, r)) / 1e6, 1) for r in ['v101', 'new']},
          'attrs_new': {k: str(v) for k, v in runs['new'].attrs.items()}}
    zold, znew = runs['v101']['Zh'].values, runs['new']['Zh'].values
    st['points_v101'] = int(np.isfinite(zold).sum()); st['points_new'] = int(np.isfinite(znew).sum())
    st['points_removed_by_threshold'] = int((np.isfinite(runs['new_old']['Zh'].values) & ~np.isfinite(znew)).sum())
    for v in variables:
        a, b = runs['v101'][v].values, runs['new'][v].values
        both = np.isfinite(a) & np.isfinite(b)
        d = b - a
        sv = {'all': dict(n=int(both.sum()), median=float(np.median(d[both])), p5=float(np.percentile(d[both], 5)),
                          p95=float(np.percentile(d[both], 95)), mean=float(np.mean(d[both])))}
        for name, (lo, hi) in RANGES.items():
            m = both & (T >= lo) & (T < hi)
            if m.sum() > 50:
                sv[name] = dict(n=int(m.sum()), median=float(np.median(d[m])), p5=float(np.percentile(d[m], 5)),
                                p95=float(np.percentile(d[m], 95)))
        # attribution: median of each step on the points valid in all runs
        common = both.copy()
        for r in runs.values():
            if v in r:
                common &= np.isfinite(r[v].values)
        attr = {}
        for key, r0, r1, label in STEPS:
            if r0 in runs and r1 in runs:
                dd = runs[r1][v].values - runs[r0][v].values
                attr[key] = {name: float(np.median(dd[common & (T >= lo) & (T < hi)])) if (common & (T >= lo) & (T < hi)).sum() > 50 else None
                             for name, (lo, hi) in RANGES.items()}
        sv['attribution'] = attr
        st['variables'][v] = sv
    stats[case] = st
json.dump(stats, open(out, 'w'), indent=1)
for case, st in stats.items():
    print(f"\n=== {case}: points v101 {st['points_v101']}, new {st['points_new']}, removed by threshold "
          f"{st['points_removed_by_threshold']}, size {st['size_MB']}")
    for v, sv in st['variables'].items():
        print(f"  {v}: " + ' | '.join(f"{k}: med {x['median']:+.3f} [{x['p5']:+.3f}, {x['p95']:+.3f}]"
                                       for k, x in sv.items() if k != 'attribution'))
        for key, a in sv['attribution'].items():
            print(f"      {key:9s} " + '  '.join(f"{k.split(' ')[0]} {x:+.3f}" if x is not None else f"{k.split(' ')[0]}  --" for k, x in a.items()))
