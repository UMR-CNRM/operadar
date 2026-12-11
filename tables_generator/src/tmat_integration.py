#!/usr/bin/env python3
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""Integration of the single-particle scattering tables over the particle size distribution (PSD).

It reads a single-particle table TmatCoefDiff_<band><type>.nc (Tmat) and writes the integrated table
TmatCoefInt_<name>_<n>M_<band><type>.nc (melting species: rain constants only, no rain table). It replaced the
Fortran TmatInt (TmatrixIntegration.f90, removed in 12/2026), with the same algorithm and the same results within
the 4 significant digits of the TmatInt text output; the TmatInt scheme names are still accepted.

The snow PSD is an option of the microphysics scheme (``snow_psd``), not a scheme of its own:

    scheme ICE3 or LIMA (constants param/<scheme>_constants.txt)
    snow_psd None    gamma PSD of the scheme (N0 = C lambda^x for 1-moment species)
             'W23'   Wurtz et al. (2023): slope parameter function of the temperature, nu_s = 1.3
                     (TmatInt names: ICJW = ICE3 + W23, LIMC = LIMA + W23)
             'F07ML' Field et al. (2007), mid-latitude
             'F07TR' Field et al. (2007), tropical

The snow PSD option applies to snow (ss) and to the solid part of melting snow (ws); the other species do not
depend on it. Tables with a snow PSD option are named TmatCoefInt_<scheme>-<snow_psd>_<n>M_<band><type>.nc
(e.g. TmatCoefInt_ICE3-F07ML_1M_Wss.nc), the mass-size relation of snow being the one of the scheme.

Algorithm, for each temperature, elevation, liquid water fraction Fw and content M (2-moment tables: mean mass
M / N with N = 1, see below), see integrate_elevation:
  step 0: Riemann sums over the diameters of the table of the mass of the solid and liquid parts
          (M_ss, M_rr with the volume of the melted particle, M_ss2, M_rr2 with the mass-size relations);
          Mfrac = (M_ss2 + M_rr2) / M is the fraction of M inside the diameter range of the table
  step 1: PSDs corrected by (1 - Fw) M / M_ss and Fw M / M_rr, combined for the melting species
          (Szyrmer and Zawadzki 1999), content Mint (Mint2) of the combined PSD
  step 2: PSD (uncorrected) times M / Mint (M / Mint2), integrals of the scattering coefficients with the
          equivalent diameter steps, radar variables from the integrated coefficients.
Sums in double precision (TmatInt summed in single precision: rhohv of extremely small signals was Infinity);
the radar variables are rounded to 4 significant digits (as the text output of TmatInt) unless --full-precision.

usage:
    python tmat_integration.py TABLE_FOLDER TYPE BAND SCHEME MOMENT [--snow-psd F07ML] [--jobs 8]
                               [--tc FIRST LAST] [--out FILE.nc]
TABLE_FOLDER is a folder of tables_generator/tables/ (or a path), SCHEME is ICE3, LIMA, or the TmatInt names
ICJW, LIMC, F7ML, F7TR (= ICE3 / LIMA with snow_psd W23, F07ML, F07TR), MOMENT is 1M or 2M (pristine ice is always 2-moment).

2-moment tables: rain, cloud water and pristine ice, and for LIMA snow, graupel and hail and their melting
species (LIMA with NMOM_S, NMOM_G, NMOM_H = 2). The PSD shape parameters of PHYEX change with the number of moments
(alpha, nu of param/LIMA_2M_constants.txt instead of param/LIMA_constants.txt for ss, gg, hh, ws, wg, wh); with the
W23 snow PSD (LSNOW_T) the 2-moment snow PSD keeps nu = 1.3 and its slope parameter comes from the concentration.

Layout of the tables:
  1 moment : dims (Tc, ELEV, Fw, M), coefficients of the content M (kg m-3); Fw has one value (0) for the dry
             species.
  2 moments: dims (Tc, ELEV, Fw, Mmean), coefficients of ONE particle per m3 (attribute layout = per_particle),
             as a function of the mean mass of the particles Mmean = M / N (kg). For a PSD of fixed shape (alpha,
             nu), the PSD only depends on M / N up to the factor N, so the coefficients of (M, N) are N times
             those of one particle of mean mass M / N: operadar interpolates at M / N and multiplies by N. The
             tables are as small and as fast to make as the 1-moment tables, with a true Fw axis for the melting
             species. (Before 12/2026 the 2-moment tables had a concentration axis of 91 values instead of the Fw
             axis: 91 times larger for the same information, and no 2-moment melting species.)
"""
from __future__ import annotations

import argparse
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.special import gamma

HERE = Path(__file__).resolve().parent
PARAM = HERE.parent / "param"
TABLES = HERE.parent / "tables"

# content M (kg m-3) grid of the 1-moment tables, also the content threshold of operadar
EXPM = (-7.0, 0.02, -1.5)
# 2-moment tables: grid of log10 of the mean mass M / N (kg), step EXPMMEAN_STEP, from the mass of a particle of
# the smallest diameter of the table divided by 10 to the mass of a particle of the largest diameter
EXPMMEAN_STEP = 0.02
MUMAX = 15.0

SCHEMES = ("ICE3", "LIMA")
SNOW_PSDS = ("W23", "F07ML", "F07TR")
LEGACY_SCHEMES = {"ICJW": ("ICE3", "W23"), "LIMC": ("LIMA", "W23"),
                  "F7ML": ("ICE3", "F07ML"), "F7TR": ("ICE3", "F07TR")}
SNOW_TYPES = ("ss", "ws")
WET_TYPES = ("ws", "wg", "wh")
W23_NU = 1.3  # shape parameter of the Wurtz et al. (2023) snow PSD (ICJW/LIMC_constants.txt)

# coefficients of the single-particle table integrated over the PSD
COEFS = ("sighh", "sigvv", "REdeltaco", "IMdeltaco", "kdp", "Ah", "Av",
         "sighhR", "sigvvR", "REdeltacoR", "IMdeltacoR", "kdpR", "AhR", "AvR")
DIAMETERS = ("Dm", "Deqm", "Deqr", "Deqrm")   # mm in the table
# integrated variables (the grid columns Tc, ELEV, Fw, M or Mmean come first in the "columns" attribute)
# description of the tables of layout per_particle (global attribute layout_description)
LAYOUT_DESCRIPTION = ("coefficients of one particle per m3 of mean mass Mmean = M / N: multiply RR and the linear "
                      "coefficients (sighh, sigvv, REdeltaco, IMdeltaco, kdp, Ah, Av and the Rayleigh ones) by N, "
                      "add 10 log10(N) to zhh and zhhR (dBZ); zdr, rhohv and Mfrac do not depend on N")
VARIABLES = ["RR", "sighh", "sigvv", "REdeltaco", "IMdeltaco", "zhh", "zdr", "kdp", "rhohv", "Ah", "Av",
             "sighhR", "sigvvR", "REdeltacoR", "IMdeltacoR", "zhhR", "zdrR", "kdpR", "rhohvR", "AhR", "AvR", "Mfrac"]


# ----------------------------------------------------------------------------------------------------------
# Names and constants
# ----------------------------------------------------------------------------------------------------------
def resolve_scheme(scheme: str, snow_psd: str | None = None) -> tuple[str, str | None]:
    """(scheme, snow_psd) from a scheme name, possibly a TmatInt name (ICJW, LIMC, F7ML, F7TR)."""
    if scheme in LEGACY_SCHEMES:
        base, default = LEGACY_SCHEMES[scheme]
        if snow_psd not in (None, default):
            raise ValueError(f"scheme {scheme} already sets the snow PSD {default}, not {snow_psd}")
        scheme, snow_psd = base, default
    if scheme not in SCHEMES:
        raise ValueError(f"scheme {scheme!r}: must be one of {SCHEMES} (or {tuple(LEGACY_SCHEMES)})")
    if snow_psd is not None and snow_psd not in SNOW_PSDS:
        raise ValueError(f"snow_psd {snow_psd!r}: must be None or one of {SNOW_PSDS}")
    return scheme, snow_psd


def table_micro_name(scheme: str, snow_psd: str | None, typeh: str) -> str:
    """Name of the scheme in the integrated table name: <scheme> or <scheme>-<snow_psd> (snow types only)."""
    scheme, snow_psd = resolve_scheme(scheme, snow_psd)
    return f"{scheme}-{snow_psd}" if (snow_psd and typeh in SNOW_TYPES) else scheme


def _read_constants_file(path: Path, typeh: str) -> dict | None:
    names = ("a", "b", "alpha", "nu", "x", "C", "cc", "dd")
    with open(path) as f:
        next(f)
        for line in f:
            w = line.split()
            if w and w[0] == typeh:
                return dict(zip(names, map(float, w[1:9])))
    return None


def read_constants(scheme: str, typeh: str, nmoments: int = 1) -> dict:
    """PSD constants a, b, alpha, nu, x, C, c, d of one species: param/<scheme>_constants.txt, or, for a
    2-moment species listed in param/<scheme>_2M_constants.txt, the constants of that file (PHYEX changes
    alpha and nu with the number of moments, e.g. NMOM_S = 2 in LIMA)."""
    if nmoments == 2:
        path2 = PARAM / f"{scheme}_2M_constants.txt"
        if path2.exists():
            k = _read_constants_file(path2, typeh)
            if k is not None:
                return k
    path = PARAM / f"{scheme}_constants.txt"
    k = _read_constants_file(path, typeh)
    if k is None:
        raise ValueError(f"type {typeh} not found in {path}")
    return k


TWO_MOMENT_TYPES = {"ICE3": ("ii",), "LIMA": ("cl", "cs", "rr", "ii", "ss", "gg", "hh", "ws", "wg", "wh")}


def check_moment(scheme: str, snow_psd: str | None, typeh: str, nmoments: int) -> None:
    """Stop if no 2-moment PSD of this scheme exists for this type (or with this snow PSD option)."""
    if nmoments != 2 or typeh == "ii":
        return
    if typeh not in TWO_MOMENT_TYPES[scheme]:
        raise ValueError(f"{typeh}: {scheme} has no 2-moment {typeh} (2-moment types: {TWO_MOMENT_TYPES[scheme]})")
    if typeh in SNOW_TYPES and snow_psd in ("F07ML", "F07TR"):
        raise ValueError(f"snow PSD {snow_psd}: 1-moment only (Field et al. 2007 diagnose the PSD from the "
                         "content and temperature)")


# ----------------------------------------------------------------------------------------------------------
# PSD, vectorised: M, D, N broadcastable arrays, D in m, M in kg m-3, N in m-3, PSD in m-4
# ----------------------------------------------------------------------------------------------------------
def _gamma_n0_lambda_1m(M, k):
    lamb = (M * gamma(k["nu"]) / (k["a"] * k["C"] * gamma(k["nu"] + k["b"] / k["alpha"]))) ** (1.0 / (k["x"] - k["b"]))
    return k["C"] * lamb ** k["x"], lamb


def _gamma_n0_lambda_2m(M, N, k):
    lamb = (k["a"] * N * gamma(k["nu"] + k["b"] / k["alpha"]) / (M * gamma(k["nu"]))) ** (1.0 / k["b"])
    return N, lamb


def _f07_moment(n):
    """A(n), B(n), C(n) of Field et al. (2007): M_n = A exp(B Tc) M2^C."""
    a = np.exp(13.6 - 7.76 * n + 0.479 * n ** 2)
    b = -0.0361 + 0.0151 * n + 0.00149 * n ** 2
    c = 0.807 + 0.00581 * n + 0.0457 * n ** 2
    return a, b, c


def psd(M, D, Tk, scheme, snow_psd, N, typeh, k, nmoments):
    """N(D) (m-4) of the species typeh for the content M (N: concentration of a 2-moment species, m-3,
    not used with 1 moment)."""
    snow = snow_psd is not None and typeh in SNOW_TYPES
    if snow and snow_psd in ("F07ML", "F07TR"):
        # Field et al. (2007): N(D) = M2^4/M3^3 phi23(D M2/M3), M_n = A(n) exp(B(n) Tc) M2^C(n), Tc in [-60, 0]
        tc = min(max(Tk - 273.15, -60.0), 0.0)
        a, b, c = _f07_moment(k["b"])
        M2 = (M / k["a"] * np.exp(-b * tc) / a) ** (1.0 / c)
        a, b, c = _f07_moment(3.0)
        M3 = a * np.exp(b * tc) * M2 ** c
        x = D * M2 / M3
        if snow_psd == "F07ML":
            phi = 141.0 * np.exp(-16.8 * x) + 102.0 * x ** 2.07 * np.exp(-4.82 * x)
        else:
            phi = 152.0 * np.exp(-12.4 * x) + 3.28 * x ** (-0.78) * np.exp(-1.94 * x)
        return phi * M2 ** 4 / M3 ** 3
    if snow and snow_psd == "W23" and nmoments == 2:
        # LSNOW_T with NMOM_S = 2 (LIMA): generalized gamma PSD with nu = 1.3, slope parameter from N and M
        k = dict(k, nu=W23_NU)
        n0, lamb = _gamma_n0_lambda_2m(M, N, k)
    elif snow and snow_psd == "W23":
        # Wurtz et al. (2023), eqs 6 and 8, and eq III.7 of the PhD of J. Wurtz
        k = dict(k, nu=W23_NU)
        nu, al = k["nu"], k["alpha"]
        lamb_mp = 10 ** (14.554 - 0.0423 * Tk) if Tk > 263.15 else 10 ** (6.226 - 0.0106 * Tk)
        lamb = lamb_mp / (2 * np.sqrt(2.0)) * np.sqrt(gamma(nu + 2 / al) * gamma(nu + 4 / al)
                                                      / (gamma(nu + 1 / al) * gamma(nu + 3 / al)))
        n0 = M * gamma(nu) * lamb ** k["b"] / (k["a"] * gamma(nu + k["b"] / al))
    elif scheme == "ICE3":
        n0, lamb = _gamma_n0_lambda_2m(M, N, k) if typeh == "ii" else _gamma_n0_lambda_1m(M, k)
    else:  # LIMA
        n0, lamb = _gamma_n0_lambda_1m(M, k) if nmoments == 1 else _gamma_n0_lambda_2m(M, N, k)
    nu, al = k["nu"], k["alpha"]
    return n0 * (al / gamma(nu)) * lamb ** (al * nu) * D ** (al * nu - 1) * np.exp(-(lamb * D) ** al)


def _psd_or_zero(M, D, Tk, scheme, snow_psd, N, typeh, k, nmoments):
    """PSD where M > 0, 0 elsewhere."""
    M = np.asarray(M, dtype=float)
    pos = M > 0
    with np.errstate(all="ignore"):
        n = psd(np.where(pos, M, 1.0), D, Tk, scheme, snow_psd, N, typeh, k, nmoments)
    return np.where(pos, n, 0.0)


# ----------------------------------------------------------------------------------------------------------
# Radar constant and radar variables
# ----------------------------------------------------------------------------------------------------------
# |K|^2 of the radar constant: conventional value of the radar band, as the radar processing and operadar
# (same values as operadar/radar/dielectric_factor.py and Tmatrix.f):
# (shortest wavelength of the band in mm, |K|^2, bands)
K2_BANDS = ((25.0, 0.93, "L, S, C, X"), (17.5, 0.925, "Ku"), (10.0, 0.92, "K"), (5.0, 0.88, "Ka"), (0.0, 0.75, "W"))


def conventional_K2(lam_mm):
    for lam_min, k2, _ in K2_BANDS:
        if lam_mm > lam_min:
            return k2
    raise ValueError(f"wavelength {lam_mm} mm")


def radar_constant(lam_m, K2=None):
    """1e12 lambda^4 / (|K|^2 pi^5) (mm4), |K|^2 = conventional value of the band (K2 = None) or K2. Before
    12/2026 the integration used |K|^2 of water at each temperature with the real part of the refractive index only."""
    if K2 is None:
        K2 = conventional_K2(lam_m * 1e3)
    return 1e12 * lam_m ** 4 / (K2 * np.pi ** 5)


def compute_varpol(sighh, sigvv, radar_cnst, deltaco):
    """Zh (dBZ), Zdr (dB), rhohv; -999 where a cross section is not positive."""
    with np.errstate(all="ignore"):
        zhh = np.where(sighh > 0, 10 * np.log10(radar_cnst * sighh), -999.0)
        zvv = np.where(sigvv > 0, 10 * np.log10(radar_cnst * sigvv), -999.0)
        ok = (sighh > 0) & (sigvv > 0)
        zdr = np.where(ok, zhh - zvv, -999.0)
        rhohv = np.where(ok, 4 * np.pi * np.abs(deltaco) / np.sqrt(sighh * sigvv), -999.0)
    return zhh, zdr, rhohv


# ----------------------------------------------------------------------------------------------------------
# Integration
# ----------------------------------------------------------------------------------------------------------
def _bounds(x):
    """Lower and upper bounds of the diameter steps: 0 below the first diameter, symmetric above the last one.
    x: (..., nD)."""
    inf = np.concatenate([np.zeros_like(x[..., :1]), x[..., :-1]], axis=-1)
    sup = np.concatenate([x[..., 1:], 2 * x[..., -1:] - inf[..., -1:]], axis=-1)
    return inf, sup


def _half_steps(x):
    """Weights of the Riemann sums over the diameters x (..., nD): half the distance between the step bounds."""
    inf, sup = _bounds(x)
    return (sup - inf) / 2


def mean_mass_grid(k, d_mm):
    """Grid of the mean mass M / N (kg) of a 2-moment table: from a Dmin^b / 10 to a Dmax^b (D range of the
    single-particle table d_mm, in mm), log10 step EXPMMEAN_STEP."""
    lo = np.floor((np.log10(k["a"] * (d_mm.min() * 1e-3) ** k["b"]) - 1) / EXPMMEAN_STEP) * EXPMMEAN_STEP
    hi = np.ceil(np.log10(k["a"] * (d_mm.max() * 1e-3) ** k["b"]) / EXPMMEAN_STEP) * EXPMMEAN_STEP
    n = int(round((hi - lo) / EXPMMEAN_STEP)) + 1
    return (round(lo, 2), EXPMMEAN_STEP, round(lo + (n - 1) * EXPMMEAN_STEP, 2)), 10.0 ** (lo + np.arange(n) * EXPMMEAN_STEP)


class Integrator:
    """Integration of one TmatCoefDiff table: see integrate_block."""

    def __init__(self, diff_nc, typeh, scheme, moment, snow_psd=None):
        import xarray as xr

        self.scheme, self.snow_psd = resolve_scheme(scheme, snow_psd)
        self.typeh = typeh
        self.nmoments = 2 if typeh == "ii" else {"1M": 1, "2M": 2}[moment]
        check_moment(self.scheme, self.snow_psd if typeh in SNOW_TYPES else None, typeh, self.nmoments)
        self.moment = moment
        self.k = read_constants(self.scheme, typeh, self.nmoments)
        self.k_rr = read_constants(self.scheme, "rr")
        self.diff_nc = str(diff_nc)
        with xr.open_dataset(diff_nc) as ds:
            if ds.attrs.get("table_kind") != "TmatCoefDiff":
                raise ValueError(f"{diff_nc}: not a TmatCoefDiff table")
            self.attrs = dict(ds.attrs)
            self.tc = ds.Tc.values.astype(float)
            self.elev = ds.ELEV.values.astype(float)
            self.fw_table = ds.Fw.values.astype(float)
            d_mm = ds.D.values.astype(float)
        a = self.attrs
        self.lam_m = float(a["LAM"]) * 1e-3
        self.K2 = conventional_K2(float(a["LAM"]))
        self.radar_cnst = radar_constant(self.lam_m, self.K2)
        n = lambda p: int(round((a[p + "max"] - a[p + "min"]) / a[p + "step"])) + 1  # noqa: E731
        self.nTc, self.nELEV, self.nFw = n("Tc"), n("ELEV"), n("Fw")
        self.Tcs = a["Tcmin"] + np.arange(self.nTc) * a["Tcstep"]
        self.ELEVs = a["ELEVmin"] + np.arange(self.nELEV) * a["ELEVstep"]
        if self.nmoments == 2 and typeh not in WET_TYPES:
            self.nFw = 1                # dry species: the coefficients of the first Fw of the table (0)
        self.Fw = a["Fwmin"] + np.arange(self.nFw) * a["Fwstep"]
        self.idFw = np.arange(self.nFw)
        if self.nmoments == 2:
            # coefficients of one particle per m3 (N = 1) as a function of the mean mass M / N
            self.expmmean, self.M = mean_mass_grid(self.k, d_mm)
            self.m_name = "Mmean"
        else:
            self.expmmean = None
            self.M = 10.0 ** (EXPM[0] + np.arange(int(round((EXPM[2] - EXPM[0]) / EXPM[1])) + 1) * EXPM[1])
            self.m_name = "M"
        # concentration (m-3) of a 2-moment species: one particle per m3 (per-particle tables); not used with 1 moment
        self.conc = np.ones(self.nFw)

    # --- one block of temperatures ---
    def integrate_block(self, idtc_list):
        """Integrated variables for the temperature indexes idtc_list: dict of arrays (nTc_block, nELEV, nFw, nM)."""
        import xarray as xr

        shape = (len(idtc_list), self.nELEV, self.nFw, len(self.M))
        out = {c: np.zeros(shape) for c in VARIABLES}
        with xr.open_dataset(self.diff_nc) as ds:
            D = ds.D.values.astype(np.float64) * 1e-3
            for ib, itc in enumerate(idtc_list):
                Tk = self.Tcs[itc] + 273.15
                block = {c: ds[c].isel(Tc=itc).values.astype(np.float64) for c in DIAMETERS + COEFS}  # (nELEV, nFw, nD)
                for ie in range(self.nELEV):
                    g = {c: block[c][ie][self.idFw][:, None, :] for c in DIAMETERS + COEFS}  # (nFw, 1, nD)
                    res = self.integrate_elevation(g, D, Tk)
                    for v in out:
                        out[v][ib, ie] = res[v]
        return out

    def integrate_elevation(self, g, D, Tk):
        """Integration over the PSD at one temperature Tk (K) and elevation: g = single-particle diameters and
        coefficients (nFw, 1, nD), D = diameters of the table (m). Returns the VARIABLES (nFw, nM)."""
        M = self.M[None, :, None]                       # (1, nM, 1)
        Fw = self.Fw[:, None, None]                     # (nFw, 1, 1)
        conc = self.conc[:, None, None]
        k, kr = self.k, self.k_rr
        Dm, Deqm, Deqr, Deqrm = (g[c] * 1e-3 for c in DIAMETERS)
        wDm, wDeqrm, wDeqm = _half_steps(Dm), _half_steps(Deqrm), _half_steps(Deqm)
        psd_solid = lambda m: _psd_or_zero(m, Dm, Tk, self.scheme, self.snow_psd, conc, self.typeh, k,  # noqa: E731
                                           self.nmoments)
        with np.errstate(all="ignore"):
            # step 0: mass of the solid and liquid parts inside the diameter range of the table
            Mss_in, Mrr_in = (1 - Fw) * M, Fw * M
            n_ss = psd_solid(Mss_in)
            n_rr = _psd_or_zero(Mrr_in, Deqrm, Tk, self.scheme, self.snow_psd, conc, "rr", kr, self.nmoments)
            vol = 1000 * np.pi / 6 * Deqr ** 3
            M_ss = np.sum(vol * n_ss * wDm, axis=-1, keepdims=True)
            M_rr = np.sum(vol * n_rr * wDeqrm, axis=-1, keepdims=True)
            M_ss2 = np.sum(k["a"] * Dm ** k["b"] * n_ss * wDm, axis=-1, keepdims=True)
            M_rr2 = np.sum(kr["a"] * Deqrm ** kr["b"] * n_rr * wDeqrm, axis=-1, keepdims=True)
            mfrac = (M_ss2 + M_rr2) / M
            # step 1: corrected PSDs combined with the fall speeds (Szyrmer and Zawadzki 1999), content of the PSD
            phi = 0.246 * Fw + (1 - 0.246) * Fw ** 7
            vtr = kr["cc"] * Deqr ** kr["dd"]
            vts = k["cc"] * D[None, None, :] ** k["dd"]
            vtm = phi * vtr + (1 - phi) * vts
            n_ss1 = np.where(M_ss > 0, Mss_in / M_ss, 1.0) * n_ss
            n_ss2 = np.where(M_ss2 > 0, Mss_in / M_ss2, 1.0) * n_ss
            n_rr1 = np.where(M_rr > 0, Mrr_in / M_rr, 1.0) * n_rr
            n_rr2 = np.where(M_rr2 > 0, Mrr_in / M_rr2, 1.0) * n_rr
            N1 = (1 - Fw) * n_ss1 * (vts / vtm) + Fw * n_rr1 * (vtr / vtm)
            N12 = (1 - Fw) * n_ss2 * (vts / vtm) + Fw * n_rr2 * (vtr / vtm)
            Mint = np.sum(vol * N1 * wDeqrm, axis=-1, keepdims=True)
            Mint2 = np.sum(kr["a"] * Deqrm ** kr["b"] * N12 * wDeqm, axis=-1, keepdims=True)
            # step 2: PSD normalised to the content M, integrals of the coefficients
            if self.typeh in ("wg", "ws"):   # combined PSD; wh is integrated with the PSD of hail (as TmatInt)
                N = (1 - Fw) * n_ss * (vts / vtm) + Fw * n_rr * (vtr / vtm)
            else:
                vtm = vts
                N = psd_solid(np.broadcast_to(M, Mss_in.shape))
            pos = Mint > 0
            N2 = np.where(pos, M / Mint2, 1.0) * N
            N = np.where(pos, M / Mint, 1.0) * N
            RR = np.sum(vol * N * vtm * 3600 * wDeqrm, axis=-1)
            w = N2 * wDeqm
            res = {v: np.sum(g[v] * w, axis=-1) for v in COEFS}
        return radar_variables(res, RR, mfrac[..., 0], self.radar_cnst)


def radar_variables(res, RR, mfrac, radar_cnst):
    """Integrated coefficients res (0 where sighh is NaN) with the radar variables, RR and Mfrac."""
    bad = np.isnan(res["sighh"])
    res = {v: np.where(bad, 0.0, x) for v, x in res.items()}
    zhh, zdr, rhohv = compute_varpol(res["sighh"], res["sigvv"], radar_cnst, res["REdeltaco"] + 1j * res["IMdeltaco"])
    zhhR, zdrR, rhohvR = compute_varpol(res["sighhR"], res["sigvvR"], radar_cnst,
                                        res["REdeltacoR"] + 1j * res["IMdeltacoR"])
    res.update(RR=RR, zhh=zhh, zdr=zdr, rhohv=rhohv, zhhR=zhhR, zdrR=zdrR, rhohvR=rhohvR, Mfrac=mfrac)
    return res


def _run_block(args):
    integrator, idtc = args
    return idtc, integrator.integrate_block(idtc)


def round_sig(x, digits):
    """Round to a number of significant digits (Fortran formats E10.4: 4 digits, E9.3: 3 digits)."""
    x = np.asarray(x, dtype=np.float64)
    with np.errstate(all="ignore"):
        e = np.floor(np.log10(np.abs(np.where((x == 0) | ~np.isfinite(x), 1.0, x)))) + 1
        f = 10.0 ** (digits - e)
        return np.where(np.isfinite(x) & (x != 0), np.round(x * f) / f, x)


def _f(x, w, d):
    return f"{x:{w}.{d}f}"


def integrate(diff_nc, typeh, scheme, moment, out_nc, snow_psd=None, tc_range=None, jobs=1,
              full_precision=False, verbose=True):
    """Integrate TmatCoefDiff table diff_nc over the PSD, write the TmatCoefInt NetCDF table out_nc."""
    import xarray as xr

    t0 = time.time()
    it = Integrator(diff_nc, typeh, scheme, moment, snow_psd)
    idtc = list(range(it.nTc))
    if tc_range is not None:
        idtc = [i for i in idtc if tc_range[0] <= i <= tc_range[1]]
    if verbose:
        print(f"Integration of {diff_nc} over the {table_micro_name(it.scheme, it.snow_psd, typeh)} "
              f"{it.nmoments}-moment PSD ({len(idtc)} temperatures, {jobs} processes)", flush=True)
    # blocks of temperatures (one per process), put back in temperature order
    chunks = [c for c in (idtc[i::jobs] for i in range(jobs)) if c]
    res = {}
    with ProcessPoolExecutor(jobs) if jobs > 1 else nullcontext(SimpleNamespace(map=map)) as ex:
        for c, r in ex.map(_run_block, [(it, c) for c in chunks]):
            res.update({i: {v: r[v][j] for v in r} for j, i in enumerate(c)})
    values = {}
    for v in VARIABLES:
        arr = np.stack([res[i][v] for i in idtc])
        if not full_precision:
            # dB variables of one particle (2 moments) are very negative (about -120 dB for pristine ice):
            # 4 significant digits would be 0.1 dB, so they are rounded to 0.001 dB
            arr = np.round(arr, 3) if (it.nmoments == 2 and v in ("zhh", "zdr", "zhhR", "zdrR")) else round_sig(arr, 4)
        a32 = arr.astype(np.float32)
        lost = ((a32 == 0) & (arr != 0)) | (np.isinf(a32) & np.isfinite(arr))
        values[v] = arr if lost.any() else a32
    a = it.attrs
    micro = table_micro_name(it.scheme, it.snow_psd, typeh)
    coords = {"Tc": np.round(it.Tcs[idtc], 1), "ELEV": np.round(it.ELEVs, 1),
              "Fw": round_sig(it.Fw, 3), it.m_name: round_sig(it.M, 4)}
    dims = ["Tc", "ELEV", "Fw", it.m_name]
    second = ("expMmean", it.expmmean) if it.nmoments == 2 else ("expCC", (0.0, 0.1, 9.0))
    head1 = ("micro;canting;SIGBETA;DIEL;ARfunc;ARcnst;DSTYfunc;LAM;Frim;ELEVmin;ELEVstep;ELEVmax;Tcmin;Tcstep;"
             f"Tcmax;expMmin;expMstep;expMmax;{second[0]}min;{second[0]}step;{second[0]}max;Fwmin;Fwstep;Fwmax")
    head2 = ";".join([micro, a["canting"], _f(a["SIGBETA"], 4, 1), a["DIEL"], a["ARfunc"], _f(a["ARcnst"], 4, 2),
                      a["DSTYfunc"], _f(a["LAM"], 6, 2), _f(a["Frim"], 5, 1)]
                     + [_f(a[p], 6, 2) for p in ("ELEVmin", "ELEVstep", "ELEVmax", "Tcmin", "Tcstep", "Tcmax")]
                     + [_f(x, 6, 2) for x in (*EXPM, *second[1])]
                     + [_f(a[p], 6, 2) for p in ("Fwmin", "Fwstep", "Fwmax")])
    attrs = {"micro": micro}
    for p in ("canting", "SIGBETA", "DIEL", "ARfunc", "ARcnst", "DSTYfunc", "LAM", "Frim", "ELEVmin", "ELEVstep",
              "ELEVmax", "Tcmin", "Tcstep", "Tcmax"):
        attrs[p] = a[p]
    attrs.update(expMmin=EXPM[0], expMstep=EXPM[1], expMmax=EXPM[2], Fwmin=a["Fwmin"], Fwstep=a["Fwstep"],
                 Fwmax=a["Fwmax"],
                 header_line1=head1, header_line2=head2, header_line3=";".join(dims + VARIABLES),
                 table_kind="TmatCoefInt", columns=" ".join(dims + VARIABLES), scheme=it.scheme,
                 snow_psd=str(it.snow_psd) if (it.snow_psd and typeh in SNOW_TYPES) else "none",
                 moments=it.nmoments, source_diff_table=os.path.basename(str(diff_nc)),
                 integration="tmat_integration.py",
                 K2=it.K2, K2_convention="zhh, zhhR: radar constant with the conventional |K|^2 of the band")
    if it.nmoments == 2:
        attrs.update(layout="per_particle", expMmeanmin=it.expmmean[0], expMmeanstep=it.expmmean[1],
                     expMmeanmax=it.expmmean[2],
                     layout_description=LAYOUT_DESCRIPTION)
    else:
        attrs.update(layout="content", expCCmin=0.0, expCCstep=0.1, expCCmax=9.0)
    ds = xr.Dataset({v: (dims, values[v]) for v in values}, coords=coords, attrs=attrs)
    units = {"Tc": "degC", "ELEV": "degree", "Fw": "1", "M": "kg m-3", "Mmean": "kg"}
    for d in dims:
        ds[d].attrs["units"] = units[d]
    enc = {v: {"zlib": True, "complevel": 4, "shuffle": True} for v in values}
    tmp = str(out_nc) + ".part"
    ds.to_netcdf(tmp, encoding=enc, format="NETCDF4")
    os.replace(tmp, out_nc)
    if verbose:
        print(f"  -> {out_nc} ({time.time() - t0:.0f} s)", flush=True)
    return str(out_nc)


def default_output(folder: Path, typeh, band, scheme, moment, snow_psd=None):
    scheme_r, snow_r = resolve_scheme(scheme, snow_psd)
    nmom = "2M" if moment == "2M" else "1M"
    return folder / f"TmatCoefInt_{table_micro_name(scheme_r, snow_r, typeh)}_{nmom}_{band}{typeh}.nc"


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("folder", help="folder of tables_generator/tables/ (or path) with TmatCoefDiff_<band><type>.nc")
    p.add_argument("typeh")
    p.add_argument("band")
    p.add_argument("scheme", help="ICE3 or LIMA (or ICJW, LIMC, F7ML, F7TR: TmatInt names)")
    p.add_argument("moment", choices=["1M", "2M"])
    p.add_argument("--snow-psd", choices=SNOW_PSDS, default=None)
    p.add_argument("--tc", nargs=2, type=int, metavar=("FIRST", "LAST"), help="temperature indexes (0-based)")
    p.add_argument("--out", help="output NetCDF file")
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--full-precision", action="store_true", help="do not round to 4 significant digits")
    a = p.parse_args(argv)
    folder = Path(a.folder) if Path(a.folder).is_dir() else TABLES / a.folder
    diff = folder / f"TmatCoefDiff_{a.band}{a.typeh}.nc"
    out = a.out or default_output(folder, a.typeh, a.band, a.scheme, a.moment, a.snow_psd)
    integrate(diff, a.typeh, a.scheme, a.moment, out, a.snow_psd, a.tc, a.jobs, a.full_precision)


if __name__ == "__main__":
    sys.exit(main())
