"""Figures of docs/reports/2026-12_release_v1.1.0.md.
usage: python figures.py RUNS_DIR FEATURES_DIR stats.json OUTDIR
RUNS_DIR/<case>/<run>/ from run_case.py, FEATURES_DIR/<option>/ from run_feature.py, stats.json from analyse.py."""
import sys, glob, json
import numpy as np, xarray as xr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker

runs_dir, feat_dir, stats_file, out = sys.argv[1:5]
stats = json.load(open(stats_file))
plt.rcParams.update({'font.size': 8, 'axes.titlesize': 8.5, 'axes.labelsize': 8, 'legend.fontsize': 7,
                     'xtick.labelsize': 7, 'ytick.labelsize': 7, 'axes.spines.top': False,
                     'axes.spines.right': False, 'axes.grid': True, 'grid.color': '#e6e6e6', 'grid.linewidth': 0.5,
                     'savefig.bbox': 'tight', 'figure.dpi': 100})
W = 7.2
STEP_LABELS = {'K2': '|K|² of the band', 'gas': 'gas attenuation', 'ice': 'pristine ice 528 m⁻³ (was 800)',
               'threshold': 'sensitivity threshold, rounding', 'rest': 'other code changes'}
STEP_COLORS = {'K2': '#0072B2', 'gas': '#D55E00', 'ice': '#CC79A7', 'threshold': '#999999', 'rest': '#009E73'}
CASES = {'arome_C': 'AROME, C band (France)', 'indien_C': 'AROME, C band (Indian Ocean)',
         'mesonh_C': 'MesoNH, C band (cyclone)', 'arome_W_basta': 'AROME, W band, vertical (BASTA)'}
CASE_COLORS = {'arome_C': '#0072B2', 'indien_C': '#009E73', 'mesonh_C': '#E69F00', 'arome_W_basta': '#D55E00'}
RANGE_NAMES = ['rain (T >= 4 C)', 'melting layer (0-4 C)', 'ice (T < 0 C)']
RANGE_SHORT = ['rain', 'melt.', 'ice']


def letters(axs):
    for i, ax in enumerate(np.ravel(axs)):
        ax.text(0.02, 0.97, f'({chr(97 + i)})', transform=ax.transAxes, va='top', fontweight='bold')


def main_file(case, run, root=runs_dir):
    return sorted(glob.glob(f'{root}/{case}/{run}/dpolvar_*00.nc'))[0]


# ------------------------------------------------------------- figure 1: what changes Zh, case by case
panels = [('arome_C', 'Zh'), ('indien_C', 'Zh'), ('mesonh_C', 'Zh'), ('arome_W_basta', 'Zh'), ('arome_W_basta', 'Zh_att')]
fig, axs = plt.subplots(1, 5, figsize=(W, 2.6), sharey=True)
for ax, (case, var) in zip(axs, panels):
    sv = stats[case]['variables'][var]
    x = np.arange(3)
    pos = np.zeros(3); neg = np.zeros(3)
    for step in ['K2', 'gas', 'ice', 'threshold', 'rest']:
        vals = np.array([sv['attribution'].get(step, {}).get(r) or 0. for r in RANGE_NAMES])
        base = np.where(vals >= 0, pos, neg)
        ax.bar(x, vals, 0.6, bottom=base, color=STEP_COLORS[step], edgecolor='white', linewidth=0.8,
               label=STEP_LABELS[step])
        pos += np.where(vals >= 0, vals, 0); neg += np.where(vals < 0, vals, 0)
    tot = [sv.get(r, {}).get('median', np.nan) for r in RANGE_NAMES]
    ax.plot(x, tot, 'o', color='k', ms=4, label='total (median v1.1.0 - v1.0.1)')
    ax.axhline(0, color='k', lw=0.6)
    ax.set_xticks(x); ax.set_xticklabels(RANGE_SHORT)
    ax.set_title(CASES[case].replace(', ', '\n', 1) + ('' if var == 'Zh' else '\nattenuated Zh'), fontsize=7.5)
    ax.grid(axis='x', visible=False)
axs[0].set_ylabel('median Zh difference (dB)')
h, l = axs[3].get_legend_handles_labels()
fig.legend(h, l, loc='upper center', bbox_to_anchor=(0.5, -0.02), ncol=3, frameon=False)
letters(axs)
fig.savefig(f'{out}/fig1_zh_changes_by_cause.png', dpi=200)
plt.close(fig)

# ------------------------------------------------------------- figure 2: difference vs temperature
bins = np.arange(-60, 31, 2.)
c = 0.5 * (bins[1:] + bins[:-1])
fig, axs = plt.subplots(1, 3, figsize=(W, 2.8), sharey=True)
for case in CASES:
    a = xr.open_dataset(main_file(case, 'v101')); b = xr.open_dataset(main_file(case, 'new'))
    if a.sizes['y'] != b.sizes['y'] or a.sizes['x'] != b.sizes['x']:
        d2 = (b.lat.values - float(a.lat[0, 0]))**2 + (b.lon.values - float(a.lon[0, 0]))**2
        iy, ix = np.unravel_index(np.argmin(d2), d2.shape)
        b = b.isel(y=slice(iy, iy + a.sizes['y']), x=slice(ix, ix + a.sizes['x']))
    T = a['T'].values
    for ax, var in zip(axs, ['Zh', 'Zdr', 'Kdp']):
        if var not in a or var not in b:
            continue
        d = b[var].values - a[var].values
        ok = np.isfinite(d)
        med = [np.median(d[ok & (T >= lo) & (T < hi)]) if (ok & (T >= lo) & (T < hi)).sum() > 100 else np.nan
               for lo, hi in zip(bins[:-1], bins[1:])]
        ax.plot(med, c, color=CASE_COLORS[case], lw=1.5, label=CASES[case])
for ax, var, unit in zip(axs, ['Zh', 'Zdr', 'Kdp'], ['dB', 'dB', '° km⁻¹']):
    ax.axvline(0, color='k', lw=0.6); ax.axhline(0, color='k', lw=0.4, ls=':')
    ax.set_xlabel(f'{var}: v1.1.0 - v1.0.1 ({unit}), median')
axs[0].set_ylabel('temperature (°C)'); axs[0].invert_yaxis()
axs[2].xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4))
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc='upper center', bbox_to_anchor=(0.5, -0.01), ncol=2, frameon=False)
letters(axs)
fig.savefig(f'{out}/fig2_differences_vs_temperature.png', dpi=200)
plt.close(fig)

# ------------------------------------------------------------- figure 3: maps, AROME C band
a = xr.open_dataset(main_file('arome_C', 'v101')); b = xr.open_dataset(main_file('arome_C', 'new'))
za = a['Zh'].max('level'); zb = b['Zh'].max('level')
fig, axs = plt.subplots(1, 3, figsize=(W, 2.6), sharey=True, gridspec_kw=dict(wspace=0.12))
for ax, f, t in [(axs[0], za, 'v1.0.1'), (axs[1], zb, 'v1.1.0')]:
    pc = ax.pcolormesh(a.lon, a.lat, f, cmap='viridis', vmin=0, vmax=60, shading='nearest')
    ax.set_title(t)
fig.colorbar(pc, ax=axs[:2], label='Zh, column maximum (dBZ)', pad=0.02, shrink=0.9)
pc = axs[2].pcolormesh(a.lon, a.lat, zb - za, cmap='RdBu_r', vmin=-2, vmax=2, shading='nearest')
axs[2].set_title('difference v1.1.0 - v1.0.1')
fig.colorbar(pc, ax=axs[2], label='dB', pad=0.02, shrink=0.9)
for ax in axs:
    ax.set_xlabel('longitude (°)'); ax.grid(False)
axs[0].set_ylabel('latitude (°)')
letters(axs)
fig.savefig(f'{out}/fig3_maps_arome_C.png', dpi=200)
plt.close(fig)

# ------------------------------------------------------------- figure 4: W band attenuated reflectivity
case = 'arome_W_basta'
R = {r: xr.open_dataset(main_file(case, r)) for r in ['v101', 'new_old', 'new_K2_ice_gas', 'new_K2_ice', 'new_K2', 'new']}
alt = R['v101']['Alt'].values / 1000.
edges = np.arange(0, 14.01, 0.5); zc = 0.5 * (edges[1:] + edges[:-1])
fig, axs = plt.subplots(1, 2, figsize=(W * 0.75, 3.0), sharey=True)
for ax, var in zip(axs, ['Zh', 'Zh_att']):
    common = np.ones(alt.shape, bool)
    for r in R.values():
        common &= np.isfinite(r[var].values)
    for (r0, r1), lab, col in [(('new_K2', 'new'), STEP_LABELS['K2'], STEP_COLORS['K2']),
                               (('new_K2_ice', 'new_K2'), STEP_LABELS['ice'], STEP_COLORS['ice']),
                               (('new_K2_ice_gas', 'new_K2_ice'), STEP_LABELS['gas'], STEP_COLORS['gas']),
                               (('v101', 'new'), 'total', 'k')]:
        d = R[r1][var].values - R[r0][var].values
        med = [np.median(d[common & (alt >= lo) & (alt < hi)]) if (common & (alt >= lo) & (alt < hi)).sum() > 50
               else np.nan for lo, hi in zip(edges[:-1], edges[1:])]
        ax.plot(med, zc, color=col, lw=2 if col == 'k' else 1.4, label=lab)
    ax.axvline(0, color='k', lw=0.6)
    ax.set_xlabel(f'{var}: v1.1.0 - v1.0.1 (dB), median')
    ax.set_title('reflectivity' if var == 'Zh' else 'attenuated reflectivity (radar at the ground)')
axs[0].set_ylabel('altitude (km)'); axs[0].set_ylim(0, 13)
h, l = axs[1].get_legend_handles_labels()
fig.legend(h, l, loc='upper center', bbox_to_anchor=(0.5, -0.01), ncol=2, frameon=False)
letters(axs)
fig.savefig(f'{out}/fig4_wband_attenuation.png', dpi=200)
plt.close(fig)

# ------------------------------------------------------------- figure 5: new options, AROME C band
base = xr.open_dataset(main_file('arome_C', 'new'))
opts = {'default (v1.1.0)': base}
for key, lab in [('snowW23', "snow_psd = 'W23'"), ('snowF07ML', "snow_psd = 'F07ML'"),
                 ('meyers', "pristine_ice_concentration = 'Meyers_wsat'")]:
    opts[lab] = xr.open_dataset(sorted(glob.glob(f'{feat_dir}/{key}/dpolvar_*00.nc'))[0])
colors = ['k', '#0072B2', '#009E73', '#CC79A7']
T = base['T'].values
tb = np.arange(-50, 1, 2.); tc = 0.5 * (tb[1:] + tb[:-1])
fig, axs = plt.subplots(1, 3, figsize=(W, 2.9), sharey=True)
for (lab, ds), col in zip(opts.items(), colors):
    for ax, var in zip(axs, ['Zh', 'Zdr', 'Kdp']):
        v = ds[var].values
        med = [np.nanmedian(v[(T >= lo) & (T < hi)]) if np.isfinite(v[(T >= lo) & (T < hi)]).sum() > 100 else np.nan
               for lo, hi in zip(tb[:-1], tb[1:])]
        ax.plot(med, tc, color=col, lw=1.8 if col == 'k' else 1.3, label=lab)
for ax, var, unit in zip(axs, ['Zh', 'Zdr', 'Kdp'], ['dBZ', 'dB', '° km⁻¹']):
    ax.set_xlabel(f'{var} ({unit}), median')
axs[0].set_ylabel('temperature (°C)'); axs[0].invert_yaxis()
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc='upper center', bbox_to_anchor=(0.5, -0.01), ncol=2, frameon=False)
letters(axs)
fig.savefig(f'{out}/fig5_new_options_arome_C.png', dpi=200)
plt.close(fig)

# ------------------------------------------------------------- figure 6: output file size
fig, ax = plt.subplots(figsize=(W * 0.55, 2.2))
y = np.arange(len(CASES))
old = [stats[c]['size_MB']['v101'] for c in CASES]; new = [stats[c]['size_MB']['new'] for c in CASES]
ax.barh(y + 0.18, old, 0.34, color='#bbbbbb', label='v1.0.1')
ax.barh(y - 0.18, new, 0.34, color='#0072B2', label='v1.1.0 (default options)')
for yi, o, n in zip(y, old, new):
    ax.text(n + 1, yi - 0.18, f'{n:.0f} MB ({o / n:.1f}x smaller)', va='center', fontsize=7)
ax.set_yticks(y); ax.set_yticklabels([CASES[c] for c in CASES]); ax.invert_yaxis()
ax.set_xlabel('size of the output file (MB)'); ax.legend(loc='lower right'); ax.grid(axis='y', visible=False)
fig.savefig(f'{out}/fig6_output_size.png', dpi=200)
plt.close(fig)
print('figures written in', out)
