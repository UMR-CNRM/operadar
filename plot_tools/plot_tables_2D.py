# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""
2D maps of the lookup tables, covering their full content (all temperatures, contents, liquid water
fractions), as a complement to the curves of plot_D_M_varpol_*.py.

Verification figures. For each hydrometeor type:
  * integrated_<micro>_<n>M_<band><type>_M-Tc.png: INTEGRATED table TmatCoefInt (values for the size distribution
    of the scheme, the coefficients interpolated by operadar) as a function of the content M (x, log) and the
    temperature (y), at a fixed Fw for the wet species;
  * integrated_..._M-Fw.png (wet species): as a function of M and Fw, at a fixed temperature;
  * integrated_..._MoverN-Tc.png (2-moment species and pristine ice): the per-particle table as stored, values of
    one particle per m3 as a function of the mean mass M/N (top axis: melted-equivalent diameter), valid for every
    concentration;
  * single_particle_<band><type>_D-Tc.png: SINGLE-PARTICLE table TmatCoefDiff (values for one particle of
    diameter D per m3, no size distribution, the same for every scheme) as a function of D (x, log) and the
    temperature, at a fixed Fw for the wet species; to check the T-matrix computation before the integration;
  * single_particle_..._D-Fw.png (wet species): as a function of D and Fw, at a fixed temperature.
The 2-moment species and pristine ice (tables per particle, as a function of the mean mass M/N) are shown for
a concentration N (option --N, default N_SLICE): content M = N M/N, Zh + 10 log10(N), Kdp and Ah times N.
The integrated maps also show Mfrac, the fraction of the content inside the diameter range of the table:
where Mfrac < 0.99 (hatched) the size distribution is cut by the table and the values are too low.
"Zh-ZhR" is the difference between the T-matrix and the Rayleigh reflectivities (Mie effects).
Each figure has a caption with the content of the table and what to check.

Examples (from the plot_tools folder):
    python plot_tables_2D.py --band C
    python plot_tables_2D.py --band C --micro LIMA --types rr cl ii
    python plot_tables_2D.py --band W --micro LIMA --full-2m --types ss gg wg --N 1000
    python plot_tables_2D.py --band C --config David2025AMT --types ss --vars Zh Zdr --Tc -20
Figures are written to IMG/tables2D/<config>/<band>/.
"""
import argparse
import os
import textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from utils.tables import read_table_params, read_table_dataframe, table_exists, is_per_particle

HERE = os.path.dirname(os.path.abspath(__file__))
TABLES = os.path.join(HERE, "..", "tables_generator", "tables")

# Number of moments of each type in each microphysics scheme (as in generate_tables.sh / operadar)
MOMENTS = {
    "ICE3": {"rr": 1, "ss": 1, "gg": 1, "wg": 1, "cl": 1, "cs": 1, "ii": 1, "hh": 1, "wh": 1},
    "ICJW": {"rr": 1, "ss": 1, "gg": 1, "wg": 1, "cl": 1, "cs": 1, "ii": 1, "hh": 1, "wh": 1},
    "LIMA": {"rr": 2, "ss": 1, "gg": 1, "wg": 1, "cl": 2, "cs": 2, "ii": 2, "hh": 1, "wh": 1},
    "LIMC": {"rr": 2, "ss": 1, "gg": 1, "wg": 1, "cl": 2, "cs": 2, "ii": 1, "hh": 1, "wh": 1},
}
TYPE_NAME = {"rr": "rain", "cl": "cloud water (land)", "cs": "cloud water (sea)", "ii": "pristine ice",
             "ss": "snow", "gg": "graupel", "hh": "hail", "wg": "wet graupel", "wh": "wet hail"}
WET = ("wg", "wh")

# Default slice values: temperature of the M-Fw and D-Fw maps, Fw of the M-Tc maps of wet species (the closest
# grid value is used), concentration N (/m3) of the maps of 2-moment species and ice
TC_SLICE = {"rr": 10, "cl": 10, "cs": 10, "ii": -30, "ss": -10, "gg": -10, "hh": -10, "wg": 0, "wh": 0}
FW_SLICE = 0.2
N_SLICE = {"rr": 1e3, "cl": 1e8, "cs": 1e8, "ii": 1e4}

# Variables: table column(s), label, unit, colour scale
VARS = {
    "Zh":     dict(col="zhh", label="Zh", unit="dBZ"),
    "Zdr":    dict(col="zdr", label="Zdr", unit="dB"),
    "Kdp":    dict(col="kdp", label="Kdp", unit="° km$^{-1}$"),
    "Rhohv":  dict(col="rhohv", label=r"$\rho_{hv}$", unit=""),
    "Ah":     dict(col="Ah", label="Ah", unit="dB km$^{-1}$"),
    "Zh-ZhR": dict(col=("zhh", "zhhR"), label="Zh - Zh Rayleigh", unit="dB"),
}
# A variable whose range is below this tolerance (in the cells covered by the table) is shown as a
# constant (e.g. Zdr = 0 and rhohv = 1 for spheres, Kdp = 0 for spheres)
CONST_TOL = {"Zh": 1e-3, "Zdr": 1e-3, "Kdp": 1e-6, "Rhohv": 1e-5, "Ah": 1e-9, "Zh-ZhR": 1e-3}
# Diameter axis of the single-particle maps: the grid diameter D of the table (equivolume diameter of the
# particle before melting; for wet species the column Deq, after melting, changes with Fw)
DLABEL = "D (mm): equivolume diameter before melting"
# text under the figures: content of the table and what to check
CAPTION_FONTSIZE = 12
CAPTION = {
    "single": ("SINGLE-PARTICLE table {table}: values for ONE particle of diameter D per m3 (Zh in dBZ, Kdp, Ah "
               "for this particle alone), without size distribution: the same table serves every microphysics scheme."
               "\nPurpose: check the T-matrix computation before the integration: Mie effects at large D "
               "(Zh - Zh Rayleigh < 0, resonances), sign and size of Zdr and Kdp (shape, orientation, canting), "
               "effect of melting (Fw)."),
    "per_particle": ("INTEGRATED table {table} of a 2-moment species, as stored: values for ONE particle per m3 "
                     "(N = 1 m-3) as a function of the mean mass M/N of the particles, for the size distribution of "
                     "{scheme}. For N particles per m3: Zh + 10 log10 N, Kdp and Ah times N; Zdr and rhohv do not "
                     "depend on N, so this map is valid for every concentration (top axis: melted-equivalent "
                     "diameter of a particle of mass M/N)."
                     "\nPurpose: check the table used by operadar for all the concentrations at once (continuity, "
                     "realistic ranges); hatched: Mfrac < 0.99, the size distribution goes beyond the diameters of "
                     "the table."),
    "integrated": ("INTEGRATED table {table}: values for the size distribution of {scheme} with the content M{n}: "
                   "the coefficients interpolated by operadar."
                   "\nPurpose: check the values given to operadar over the whole table (continuity, no jumps, "
                   "realistic ranges); hatched: Mfrac < 0.99, the size distribution goes beyond the diameters of the "
                   "table (values too low)."),
}
DEFAULT_VARS = ["Zh", "Zdr", "Kdp", "Rhohv", "Ah", "Zh-ZhR"]


def read_table(path, kind, elev):
    """Header parameters and data (rows at the elevation closest to elev) of a Diff or Int table."""
    header = pd.Series(read_table_params(path))
    df = read_table_dataframe(path)  # NetCDF table (<path>.nc) or text table
    elevs = np.unique(df["ELEV"])
    e = elevs[np.argmin(np.abs(elevs - elev))]
    return header, df[df["ELEV"] == e], e


def closest(values, target, log=False):
    grid = np.unique(values)
    d = np.abs(np.log10(np.maximum(grid, 1e-30)) - np.log10(target)) if log else np.abs(grid - target)
    return grid[np.argmin(d)]


def at_concentration(df, N):
    """Table of layout per_particle (one particle per m3 as a function of the mean mass Mmean = M/N) set to
    N particles per m3: content M = N Mmean, Zh + 10 log10(N), Kdp, Ah, Av times N (Zdr, rhohv unchanged)."""
    df = df.copy()
    df["M"] = N * df["Mmean"]
    for col in ("zhh", "zhhR"):
        if col in df:
            df[col] = df[col] + 10.0 * np.log10(N)
    for col in ("kdp", "Ah", "Av"):
        if col in df:
            df[col] = df[col] * N
    return df


def values_of(df, var):
    col = VARS[var]["col"]
    if isinstance(col, tuple):
        return df[col[0]].to_numpy(float) - df[col[1]].to_numpy(float)
    return df[col].to_numpy(float)


def grid2d(df, xcol, ycol, z):
    """(x, y, Z[y, x]) from the table rows (x and y take all the grid values)."""
    x, xi = np.unique(df[xcol].to_numpy(float), return_inverse=True)
    y, yi = np.unique(df[ycol].to_numpy(float), return_inverse=True)
    Z = np.full((len(y), len(x)), np.nan)
    Z[yi, xi] = z
    return x, y, Z


def norm_and_cmap(var, Z, single=False):
    """Colour scale of one variable (robust to outliers, centred on 0 where the sign matters). single: values of
    one particle (single-particle and per-particle maps), Zh from its 1st percentile instead of -40 dBZ."""
    finite = Z[np.isfinite(Z)]
    if finite.size == 0:
        return mcolors.Normalize(0, 1), "viridis"
    if var == "Zh":  # integrated tables: from -40 dBZ; single particles: from the 1st percentile
        lo = np.percentile(finite, 1) if single else max(np.nanmin(finite), -40)
        return mcolors.Normalize(lo, np.nanmax(finite)), "viridis"
    if var == "Rhohv":
        return mcolors.Normalize(max(np.percentile(finite, 1), 0.8), 1.0), "magma"
    if var in ("Zdr", "Zh-ZhR"):
        v = max(np.percentile(np.abs(finite), 99.5), 1e-3)
        return mcolors.TwoSlopeNorm(0, -v, v), "RdBu_r"
    if var == "Kdp":  # spans many decades and can be negative (hail, vertical incidence)
        v = max(np.nanmax(np.abs(finite)), 1e-4)
        return mcolors.SymLogNorm(linthresh=max(v * 1e-4, 1e-5), vmin=-v, vmax=v), "RdBu_r"
    if var == "Ah":
        pos = finite[finite > 0]
        vmax = pos.max() if pos.size else 1.0
        return mcolors.LogNorm(max(vmax * 1e-6, pos.min() if pos.size else 1e-9), vmax), "viridis"
    return mcolors.Normalize(np.nanmin(finite), np.nanmax(finite)), "viridis"


def melted_diameter_mm(mass_kg):
    """Diameter (mm) of a water drop of mass mass_kg."""
    return 1e3 * (6.0 * np.maximum(mass_kg, 1e-30) / (np.pi * 1000.0)) ** (1.0 / 3.0)


def mass_of_melted_diameter(d_mm):
    return np.pi * 1000.0 / 6.0 * (np.maximum(d_mm, 1e-30) * 1e-3) ** 3


def panel_axes(ax, lab, xlabel, ylabel, logx, logy, top_diameter=False):
    if logx:
        ax.set_xscale("log")
    if logy:
        ax.set_yscale("log")
    ax.set_xlabel(xlabel, fontsize=11)
    ax.set_ylabel(ylabel, fontsize=11)
    if top_diameter:  # mean mass M/N -> melted-equivalent diameter of the mean particle
        top = ax.secondary_xaxis("top", functions=(melted_diameter_mm, mass_of_melted_diameter))
        top.set_xlabel("melted-equivalent diameter (mm)", fontsize=9)
        top.tick_params(labelsize=8)
        ax.set_title(lab.split(" (")[0], fontsize=12, pad=24)
    else:
        ax.set_title(lab.split(" (")[0], fontsize=12)


def draw_maps(df, xcol, ycol, varlist, title, xlabel, ylabel, outfile, logx=True, logy=False, mfrac=True,
              caption=""):
    top_diameter = xcol == "Mmean"
    panels = list(varlist) + (["Mfrac"] if mfrac and "Mfrac" in df.columns else [])
    ncols = 3
    nrows = int(np.ceil(len(panels) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(5.2 * ncols, 4.0 * nrows), squeeze=False,
                             layout="constrained")
    cut = None
    if mfrac and "Mfrac" in df.columns:
        _, _, cut = grid2d(df, xcol, ycol, df["Mfrac"].to_numpy(float))
    for ax, var in zip(axes.flat, panels):
        if var == "Mfrac":
            x, y, Z = grid2d(df, xcol, ycol, df["Mfrac"].to_numpy(float))
            norm, cmap, lab = mcolors.Normalize(0, 1), "cividis", "Mfrac (fraction of M inside the table)"
        else:
            x, y, Z = grid2d(df, xcol, ycol, values_of(df, var))
            # colour scale from the cells covered by the table only: where the size distribution is cut
            # (Mfrac < 0.99, hatched) the values can be meaningless (e.g. Zdr of -700 dB for N > 1e7 /m3 ice)
            norm, cmap = norm_and_cmap(var, Z if cut is None else np.where(cut >= 0.99, Z, np.nan),
                                       single=xcol in ("D", "Mmean"))  # values of one particle
            u = VARS[var]["unit"]
            lab = VARS[var]["label"] + (f" ({u})" if u else "")
        covered = Z if cut is None or var == "Mfrac" else np.where(cut >= 0.99, Z, np.nan)
        finite = covered[np.isfinite(covered)]
        if finite.size and np.ptp(finite) <= CONST_TOL.get(var, 1e-6) * max(1.0, np.abs(finite).max()):
            # constant field (e.g. rhohv = 1 for a single particle without canting): no colour scale
            ax.pcolormesh(x, y, np.zeros_like(Z), cmap="Greys", vmin=0, vmax=4, shading="nearest", rasterized=True)
            where = "" if cut is None or not np.any(cut < 0.99) else "\n(outside the hatched area)"
            ax.text(0.5, 0.5, f"constant: {np.median(finite):.3g}{where}", transform=ax.transAxes,
                    ha="center", va="center", bbox=dict(fc="white", ec="none", alpha=0.8))
            if cut is not None and np.any(cut < 0.99):
                ax.contourf(x, y, cut, levels=[-1, 0.99], colors="none", hatches=["////"])
                ax.contour(x, y, cut, levels=[0.99], colors="k", linewidths=0.8)
            panel_axes(ax, lab, xlabel, ylabel, logx, logy, top_diameter)
            continue
        pm = ax.pcolormesh(x, y, Z, norm=norm, cmap=cmap, shading="nearest", rasterized=True)
        cb = fig.colorbar(pm, ax=ax, pad=0.01, extend="both" if cut is not None and np.any(cut < 0.99) else "neither")
        cb.set_label(lab, fontsize=10)
        if isinstance(norm, mcolors.SymLogNorm):  # decades only, away from the linear zone around 0
            v, lt = norm.vmax, norm.linthresh
            dec = [10.0 ** k for k in range(int(np.ceil(np.log10(lt))) + 1, int(np.floor(np.log10(v))) + 1)][-4:]
            cb.set_ticks([-d for d in dec[::-1]] + [0] + dec)
        if var == "Zh":  # a few iso-reflectivity lines help reading the values (every 10 or 20 dB)
            lo, hi = norm.vmin, norm.vmax
            step = 10 if hi - lo <= 80 else 20
            levels = [l for l in range(int(np.ceil(lo / step)) * step, int(hi) + 1, step) if lo < l < hi]
            if levels:
                cs = ax.contour(x, y, Z, levels=levels, colors="white", linewidths=0.6, alpha=0.8)
                ax.clabel(cs, fontsize=7, fmt="%d", inline_spacing=2, use_clabeltext=True)
        if cut is not None and np.any(cut < 0.99):
            ax.contourf(x, y, cut, levels=[-1, 0.99], colors="none", hatches=["////"])
            ax.contour(x, y, cut, levels=[0.99], colors="k", linewidths=0.8)
        panel_axes(ax, lab, xlabel, ylabel, logx, logy, top_diameter)
    for ax in list(axes.flat)[len(panels):]:
        ax.set_visible(False)
    fig.suptitle(title, fontsize=14, fontweight="bold")
    if caption:  # wrapped to the width of the figure (about 0.55 x font size per character)
        width = int(fig.get_figwidth() * 72 / (0.55 * CAPTION_FONTSIZE))
        text = "\n".join(textwrap.fill(p, width) for p in caption.split("\n"))
        fig.text(0.01, -0.01, text, ha="left", va="top", fontsize=CAPTION_FONTSIZE, linespacing=1.4)
    fig.savefig(outfile, dpi=130, bbox_inches="tight")
    plt.close(fig)
    print("  saved", outfile)


def plot_type(h, band, config, micro, varlist, elev, outdir, tc_user, fw_user, n_user, full_2m=False):
    folder = os.path.join(TABLES, config)
    # LIMA full 2-moment (NMOM_S, NMOM_G, NMOM_H = 2): snow, graupel, hail and the melting species with 2 moments
    nmom = 2 if (full_2m and micro.startswith("LIM") and h in ("ss", "gg", "wg", "hh", "wh")) else MOMENTS[micro][h]
    tc0 = TC_SLICE[h] if tc_user is None else tc_user
    name = TYPE_NAME[h]

    # --- Integrated table (as a function of the content M)
    path = os.path.join(folder, f"TmatCoefInt_{micro}_{nmom}M_{band}{h}")
    if table_exists(path):
        hd, df, e = read_table(path, "Int", elev)
        base = f"{band} band, {name}: integrated table, {micro} {nmom}M ({config}), elev {e:g}°"
        n_text = ""
        if is_per_particle(df):  # 2-moment species and pristine ice
            # the table as stored: one particle per m3 as a function of the mean mass M/N (valid for every N)
            wetp = h in WET
            fwp = closest(df["Fw"], fw_user if fw_user is not None else FW_SLICE) if wetp else None
            draw_maps(df[df["Fw"] == fwp] if wetp else df, "Mmean", "Tc", varlist,
                      f"{band} band, {name}: integrated table per particle, {micro} {nmom}M ({config}), elev {e:g}°"
                      + (f", Fw = {fwp:g}" if wetp else ""), "M/N: mean mass of the particles (kg)", "Tc (°C)",
                      os.path.join(outdir, f"integrated_{micro}_{nmom}M_{band}{h}_MoverN-Tc.png"),
                      caption=CAPTION["per_particle"].format(table=os.path.basename(path), scheme=f"{micro} {nmom}M"))
            # set to the concentration N: what operadar computes for this N
            N = n_user if n_user is not None else N_SLICE.get(h, 1e3)
            df = at_concentration(df, N)
            base += f", N = {N:g} m$^{{-3}}$"
            n_text = (f" and the concentration N = {N:g} m-3 (per-particle table set to N: content M = N x mean "
                      "mass, Zh + 10 log10 N, Kdp and Ah times N; option --N)")
        caption = CAPTION["integrated"].format(table=os.path.basename(path), scheme=f"{micro} {nmom}M", n=n_text)
        wet = h in WET
        sub = df[df["Fw"] == closest(df["Fw"], fw_user if fw_user is not None else FW_SLICE)] if wet else df
        sl = f", Fw = {sub['Fw'].iloc[0]:g}" if wet else ""
        draw_maps(sub, "M", "Tc", varlist, f"{base}{sl}", "M (kg m$^{-3}$)", "Tc (°C)",
                  os.path.join(outdir, f"integrated_{micro}_{nmom}M_{band}{h}_M-Tc.png"), caption=caption)
        if wet:
            t = closest(df["Tc"], tc0)
            draw_maps(df[df["Tc"] == t], "M", "Fw", varlist, f"{base}, Tc = {t:g} °C", "M (kg m$^{-3}$)", "Fw",
                      os.path.join(outdir, f"integrated_{micro}_{nmom}M_{band}{h}_M-Fw.png"), caption=caption)
    else:
        print("  missing", path)

    # --- Single-particle table (as a function of the diameter D)
    path = os.path.join(folder, f"TmatCoefDiff_{band}{h}")
    if table_exists(path):
        hd, df, e = read_table(path, "Diff", elev)
        base = f"{band} band, {name}: single particle ({config}), elev {e:g}°"
        caption = CAPTION["single"].format(table=os.path.basename(path))
        if h in WET:
            t = closest(df["Tc"], tc0)
            draw_maps(df[df["Tc"] == t], "D", "Fw", varlist, f"{base}, Tc = {t:g} °C", DLABEL, "Fw",
                      os.path.join(outdir, f"single_particle_{band}{h}_D-Fw.png"), mfrac=False, caption=caption)
            fw = closest(df["Fw"], fw_user if fw_user is not None else FW_SLICE)
            draw_maps(df[df["Fw"] == fw], "D", "Tc", varlist, f"{base}, Fw = {fw:g}", DLABEL, "Tc (°C)",
                      os.path.join(outdir, f"single_particle_{band}{h}_D-Tc.png"), mfrac=False, caption=caption)
        else:
            draw_maps(df, "D", "Tc", varlist, base, DLABEL, "Tc (°C)",
                      os.path.join(outdir, f"single_particle_{band}{h}_D-Tc.png"), mfrac=False, caption=caption)
    else:
        print("  missing", path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--band", default="C", help="radar band (L, S, C, X, Ku, K, Ka, W). Default: C")
    parser.add_argument("--config", default="David2026PhD", help="table folder: David2026PhD (default, all bands), David2025AMT (C band)...")
    parser.add_argument("--micro", default="ICE3", choices=list(MOMENTS), help="microphysics scheme. Default: ICE3")
    parser.add_argument("--full-2m", action="store_true",
                        help="LIMA full 2-moment: tables 2M of snow, graupel, hail and melting species (W band)")
    parser.add_argument("--types", nargs="*", default=["rr", "cl", "cs", "ii", "ss", "gg", "hh", "wg", "wh"],
                        help="hydrometeor types (missing tables are skipped)")
    parser.add_argument("--vars", nargs="*", default=DEFAULT_VARS, choices=list(VARS), help="variables to map")
    parser.add_argument("--elev", type=float, default=0.0, help="elevation (closest table value). Default: 0")
    parser.add_argument("--Tc", type=float, default=None, help="temperature of the M-Fw and D-Fw maps")
    parser.add_argument("--Fw", type=float, default=None, help=f"Fw of the M-Tc maps of wet species (default {FW_SLICE})")
    parser.add_argument("--N", type=float, default=None, help="concentration N (/m3) of the maps of 2-moment species and ice")
    parser.add_argument("--out", default=os.path.join(HERE, "IMG", "tables2D"), help="output folder")
    a = parser.parse_args()

    outdir = os.path.join(a.out, a.config, a.band)
    os.makedirs(outdir, exist_ok=True)
    for h in a.types:
        print(f"{a.band} {h} ({a.micro})")
        plot_type(h, a.band, a.config, a.micro, a.vars, a.elev, outdir, a.Tc, a.Fw, a.N, a.full_2m)
