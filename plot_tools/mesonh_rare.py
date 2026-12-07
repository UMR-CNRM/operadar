#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""
Reflectivity of the MesoNH profilers (variable RARE of the time series files) recomputed species by species, and
compared with operadar.

Python port of SENSOR_RARE_COMPUTE (MesoNH 6.0.1, src/MNH/sensors/mode_sensor.f90), ICE3 scheme: Mie scattering
(BHMIE) by spheres whose diameter is the maximum dimension D of the mass-size relation m = a D^b, of density
6 a D^(b-3) / pi (at most 0.92 rho_w; Maxwell Garnett ice in air), at the wavelength of the RASTA cloud radar
(3.154 mm, fixed), |K|^2 = 0.93, integration over the PSD by a 7-point Gauss-Laguerre quadrature. Melting
graupel: liquid fraction rr / (rr + rg) between -10 and +10 °C (weighted Maxwell Garnett rule of Matrosov 2008).

What it gives:
  * the check of the port: recomputed RARE - RARE of the file (a few thousandths of dB when the options of the
    simulation are right: --lsnow-t if the simulation used LSNOW_T = T, --cloud land or sea);
  * with an operadar output of the same file (*_profiles_*.nc, W band): operadar - MesoNH where one species
    gives more than 90 % of the MesoNH reflectivity, with the |K|^2 of operadar brought to 0.93.

Examples (from plot_tools/):
  python mesonh_rare.py ../modelFiles/MesoNH/ARP2KM_6H.1.SEG02.000.nc
  python mesonh_rare.py ../modelFiles/MesoNH/ARP2KM_6H.1.SEG02.000.nc \\
         ../operadarFiles/MesoNH/dpolvar_MesoNH_ICE3_Wband_profiles_20260108_1200-20260108_1800.nc --sample 20000
"""
import argparse
from math import gamma

import numpy as np
from numpy.polynomial.laguerre import laggauss

LAM_CRAD = 3.154e-3          # m, RASTA cloud radar (95.04 GHz), XLAM_CRAD of modd_cst.f90
FREQ = 299792458. / LAM_CRAD
RHOLW = 1000.
XTT = 273.16
K2_MESONH = 0.93
N_GAULAG = 7
# minimum mixing ratios (kg/kg) of the species (XRTMIN of ICE3; 1e-10 for snow in SENSOR_RARE_COMPUTE)
RTMIN = {'cl': 1e-20, 'cs': 1e-20, 'rr': 1e-20, 'ii': 1e-20, 'ss': 1e-10, 'gg': 1e-15}
# MesoNH profile variables of the species
PROFILE_NAME = {'cl': 'Rc', 'cs': 'Rc', 'rr': 'Rr', 'ii': 'Ri', 'ss': 'Rs', 'gg': 'Rg'}


# --------------------------------------------------------------------------------------------------------------
# Functions of mode_fscatter.f90
# --------------------------------------------------------------------------------------------------------------
def qepsw(T, f=FREQ):
    """Water dielectric function (Liebe et al. 1991), T in K."""
    th = 1 - 300. / T
    ez = 77.66 - 103.3 * th
    einf = 0.066 * ez
    fr = (20.27 + 146.5 * th + 314. * th**2) * 1e9
    return einf + (ez - einf) / (1. - 1j * f / fr)


def qepsi(T, f=FREQ):
    """Ice dielectric function (Hufford 1991), T in K."""
    th = 1 - 300. / T
    return 3.15 + 1j * ((50.4 - 62 * th) * 1e5 * np.exp(22.1 * th) / f
                        + ((0.502 + 0.131 * th) * 1e-13 / (1. - th) + 0.542e-15 * ((1 - th) / (.0073 - th))**2) * f)


def mg(eps_inclusions, eps_matrix, f):
    """Maxwell Garnett: inclusions of volume fraction f in a matrix."""
    q = (eps_inclusions - eps_matrix) / (eps_inclusions + 2. * eps_matrix)
    return (1. + 2. * f * q) / (1. - f * q) * eps_matrix


def momg(alpha, nu, p):
    return gamma(nu + p / alpha) / gamma(nu)


def bhmie(x, m):
    """Extinction and backscattering efficiencies of spheres (BHMIE of MesoNH, vectorized; 0 for x <= 1e-7)."""
    x0 = np.asarray(x, float)
    tiny = x0 <= 1e-7
    x = np.where(tiny, 1e-3, x0)
    m = np.broadcast_to(np.asarray(m, complex), x.shape)
    with np.errstate(all='ignore'):
        y = m * x
        nstop = (x + 4. * x**0.3333 + 2.0).astype(int)
        dx = np.cos(x) / np.sin(x)
        dy = np.cos(y) / np.sin(y)
        chi0, chi1 = -np.sin(x), np.cos(x)
        qext = np.zeros(x.shape)
        xback = np.zeros(x.shape, complex)
        for n in range(1, int(nstop.max()) + 1):
            on = n <= nstop
            dx = 1.0 / (n / x - dx) - n / x
            dy = 1.0 / (n / y - dy) - n / y
            chix = (2.0 * n - 1.) * chi1 / x - chi0
            chi0, chi1 = chi1, chix
            chip = chi0 - n * chi1 / x
            an = 1. / (1. - 1j * (chi1 * dx - chip) * (chi1 * dy - m * chip) / (dy - m * dx))
            bn = 1. / (1. - 1j * (chi1 * dx - chip) * (m * chi1 * dy - chip) / (m * dy - dx))
            qext = qext + np.where(on, (2. * n + 1.) * (an + bn).real, 0.)
            xback = xback + np.where(on, (2. * n + 1.) * (-1.)**n * (an - bn), 0.)
    return np.where(tiny, 0., 2. / x**2 * qext), np.where(tiny, 0., np.abs(xback)**2 / x**2)


# --------------------------------------------------------------------------------------------------------------
# ICE3 (mode_ini_rain_ice.f90, plates)
# --------------------------------------------------------------------------------------------------------------
def ice3_constants(lsnow_t=False):
    k = {'rr': dict(a=524., b=3., cc=8e6, cx=-1., alpha=1., nu=1.),
         'ii': dict(a=0.82, b=2.5, cx=0., alpha=3., nu=3.),
         'gg': dict(a=19.6, b=2.8, cc=5e5, cx=-0.5, alpha=1., nu=1.),
         'cl': dict(a=524., b=3., cc=3e8, cx=0., alpha=1., nu=3.),     # cloud water over land
         'cs': dict(a=524., b=3., cc=1e8, cx=0., alpha=3., nu=1.)}     # cloud water over sea
    if lsnow_t:
        nus = 1.3
        k['ss'] = dict(a=0.02, b=1.9, alpha=1., nu=nus,
                       trans=np.sqrt(gamma(nus + 2) * gamma(nus + 4) / (8. * gamma(nus + 1) * gamma(nus + 3))))
    else:
        k['ss'] = dict(a=0.02, b=1.9, cc=5., cx=1., alpha=1., nu=1.)
    return k


def species_reflectivity(h, content, T, cit=None, fw=None, lsnow_t=False, n_points=N_GAULAG):
    """Reflectivity (mm6 m-3, with |K|^2 = 0.93) and extinction coefficient (m-1) of species h as in RARE.
    content: rho_dref * r (kg m-3); T (K); cit: pristine ice concentration (m-3); fw: liquid fraction of graupel."""
    p = ice3_constants(lsnow_t)[h]
    a, b, alpha, nu = p['a'], p['b'], p['alpha'], p['nu']
    if h == 'ii':
        lam = (a * momg(alpha, nu, b) * cit / content)**(1. / b)
        N = cit
    elif h == 'ss' and lsnow_t:
        lam = np.minimum(np.where(T > XTT - 10., 10.**(14.554 - 0.0423 * T), 10.**(6.226 - 0.0106 * T)), 1e6) * p['trans']
        N = content * lam**b / (a * momg(alpha, nu, b))
    else:
        lbex = 1. / (p['cx'] - b)
        lam = (a * p['cc'] * momg(alpha, nu, b))**(-lbex) * content**lbex
        N = p['cc'] * lam**p['cx']
    fw = np.zeros_like(content) if fw is None else fw
    qmw, qmi = np.sqrt(qepsw(T)), np.sqrt(qepsi(T))
    zref = np.zeros_like(content)
    ext = np.zeros_like(content)
    for x, w in zip(*laggauss(n_points)):
        D = x**(1. / alpha) / lam
        if h in ('rr', 'cl', 'cs'):
            qm = qmw
        else:
            rho = np.minimum(6. * a * D**(b - 3.) / np.pi, .92 * RHOLW)
            qm = np.sqrt(mg(qmi**2, 1. + 0j, rho / .92 / RHOLW))
            fpw = np.clip((fw - 0.37) / (0.63 - 0.37), 0., 1.)
            qm = np.sqrt(mg(qmw**2, qm**2, fw) * (1. - fpw) + mg(qm**2, qmw**2, 1. - fw) * fpw)
        qext, qback = bhmie(np.pi / LAM_CRAD * D, qm)
        zref += qback * x**(nu - 1.) * D**2 * w
        ext += qext * x**(nu - 1.) * D**2 * w
    zref *= 1e18 * (LAM_CRAD / np.pi)**4 * N / (4. * gamma(nu) * K2_MESONH)
    ext *= np.pi * N / (4. * gamma(nu))
    return zref, ext


def rare_by_species(r, rhod, T, cit, lsnow_t=False, cloud='land'):
    """Reflectivity of each species (mm6 m-3) from the mixing ratios r[species] (kg/kg) of the profiles."""
    zs = {}
    rain = r['rr'] > RTMIN['rr']
    fw_g = np.where((T > XTT - 10.) & (T < XTT + 10.) & rain, r['rr'] / (r['rr'] + r['gg'] + 1e-30), 0.)
    for h in ('rr', 'ii', 'ss', 'gg', 'cl' if cloud == 'land' else 'cs'):
        key = 'cl' if h in ('cl', 'cs') else h
        on = r[key] > RTMIN[h]
        if h == 'ii':
            on &= cit > 0
        z = np.zeros(T.shape)
        if on.any():
            z[on], _ = species_reflectivity(h, rhod[on] * r[key][on], T[on], cit=cit[on],
                                            fw=fw_g[on] if h == 'gg' else None, lsnow_t=lsnow_t)
        zs[key] = z
    return zs


# --------------------------------------------------------------------------------------------------------------
def read_profiles(path):
    """Variables of all the profilers of a MesoNH time series file, flattened (profiler, time, level)."""
    import netCDF4
    out = {k: [] for k in ('T', 'RARE', 'rhod', 'cit', 'rr', 'ii', 'ss', 'gg', 'cl', 'profiler', 'time', 'level')}
    with netCDF4.Dataset(path) as d:
        for ip, g in enumerate(d['Profilers'].groups.values()):
            if 'Vertical_profile' not in g.groups:
                continue
            vp = g['Vertical_profile']
            get = lambda v: np.array(vp[v][:], float)
            out['T'].append(get('T')); out['RARE'].append(get('RARE')); out['rhod'].append(get('Rhod'))
            out['cit'].append(get('CIT'))
            for h in ('rr', 'ii', 'ss', 'gg', 'cl'):
                out[h].append(get(PROFILE_NAME[h]))
            nt, nz = vp['T'].shape
            t, z = np.meshgrid(np.arange(nt), np.arange(nz), indexing='ij')
            out['profiler'].append(np.full((nt, nz), ip)); out['time'].append(t); out['level'].append(z)
    return {k: np.concatenate([a.ravel() for a in v]) for k, v in out.items()}


def stats(d):
    d = d[np.isfinite(d)]
    return f"median {np.median(d):6.2f}  p5 {np.percentile(d, 5):7.2f}  p95 {np.percentile(d, 95):6.2f} dB (n={d.size})"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('model_file', help='MesoNH time series file (.000.nc) with the group Profilers')
    parser.add_argument('operadar_file', nargs='?', help='operadar output of the same file (*_profiles_*.nc, W band)')
    parser.add_argument('--lsnow-t', action='store_true', help='the simulation used LSNOW_T = T (snow PSD W23)')
    parser.add_argument('--cloud', choices=['land', 'sea'], default='land', help='cloud water PSD (default land)')
    parser.add_argument('--sample', type=int, default=0, help='random sample of N points (default: all the points)')
    args = parser.parse_args()

    p = read_profiles(args.model_file)
    ok = p['RARE'] < 900.                                   # 999: no hydrometeor
    idx = np.where(ok)[0]
    if args.sample and args.sample < idx.size:
        idx = np.sort(np.random.default_rng(0).choice(idx, args.sample, replace=False))
    s = {k: v[idx] for k, v in p.items()}
    zs = rare_by_species(s, s['rhod'], s['T'], s['cit'], lsnow_t=args.lsnow_t, cloud=args.cloud)
    total = sum(zs.values())
    with np.errstate(divide='ignore'):
        print("Recomputed RARE - RARE of the file:", stats(10 * np.log10(total) - s['RARE']))
    if not args.operadar_file:
        return

    import xarray as xr
    ds = xr.open_dataset(args.operadar_file)
    band = ds.attrs.get('radar_band')
    if band != 'W':
        print(f"Warning: the operadar file is at {band} band, RARE at W band ({LAM_CRAD * 1e3} mm)")
    k2 = ds.attrs.get('radar_K2')
    k2 = float(k2) if isinstance(k2, (int, float, np.floating)) else K2_MESONH
    zh = ds['Zh'].transpose('profiler', 'time', 'level').values[s['profiler'], s['time'], s['level']]
    zh = zh + 10 * np.log10(k2 / K2_MESONH)                  # operadar with |K|^2 = 0.93
    print(f"operadar Zh (|K|^2 {k2:g} -> {K2_MESONH}) - RARE:  ", stats(zh - s['RARE']))
    print("Where one species gives more than 90 % of the MesoNH reflectivity (operadar - MesoNH):")
    for h, z in zs.items():
        dom = z > 0.9 * total
        if dom.any():
            print(f"  {h}: ", stats(zh[dom] - 10 * np.log10(total[dom])))
    print("Points where operadar has no Zh (contents below its tables) but RARE > -50 dBZ:",
          int((~np.isfinite(zh) & (s['RARE'] > -50)).sum()), "(sensitivity_threshold = False to see them all)")


if __name__ == '__main__':
    main()
