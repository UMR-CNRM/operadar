#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""
Verification report of a set of lookup tables (the counterpart of plot_output_check.py for the tables), to run
after each change of the tables or of the table generator, and to read before using the tables.

It chains, for one table configuration (folder tables_generator/tables/<config>/):
  1. inventory: tables present or missing for each band, type and scheme, layout, size;
  2. automatic checks of each table (OK / WARNING):
       - integrity: layout (per particle for the 2-moment species and pristine ice), column names, NaN/inf;
       - Rayleigh limit: single-particle tables, |Zh - Zh Rayleigh| for the smallest diameters;
       - spheres: cloud droplets with Zdr = 0 and rhohv = 1;
       - coverage: Mfrac >= 0.99 (size distribution inside the diameters of the table) for realistic contents;
       - smoothness: no jump of Zh between neighbouring contents (or Fw for the wet species) of the integrated tables;
       - the tables are read by operadar for each band and scheme;
  3. figures:
       - one band (--band C): the 2D maps of plot_tables_2D.py (single particle, integrated, per particle
         M/N) of every type and scheme, and the curves of each type;
       - several bands (--bands all, or a list): for each type, one curve per band, as a function of the
         content M (integrated tables) and of the diameter D (single particle): multi-frequency behaviour;
  4. a report (report.md and report.html, the figures in fig/) in IMG/tables_check/ (not tracked by git).

Examples (from plot_tools/):
  python plot_tables_check.py --band C                                 # default tables, C band, ICE3 and LIMA
  python plot_tables_check.py --bands all                              # all bands, multi-frequency curves
  python plot_tables_check.py --band W --micro LIMA --full-2m           # LIMA full 2-moment tables at W band
  python plot_tables_check.py --config David2025AMT --band C --out IMG/tables_check/AMT
"""
import argparse
import datetime
import html
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, ".."))
sys.path.insert(0, REPO)  # operadar of this repository (not another installed copy)
sys.path.insert(0, os.path.join(REPO, "tables_generator", "tools"))

import numpy as np  # noqa: E402
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import compare_versions as cv  # noqa: E402  generic reader of the tables (any format and layout)
import plot_tables_2D as p2d  # noqa: E402

BANDS = ["L", "S", "C", "X", "Ku", "K", "Ka", "W"]
TYPES = ["rr", "cl", "cs", "ii", "ss", "gg", "wg", "hh", "wh"]
SKIP = {"Ku": ("hh", "wh"), "K": ("hh", "wh"), "Ka": ("hh", "wh"), "W": ("hh", "wh")}  # as generate_tables.sh
FULL_2M_TYPES = ("ss", "gg", "wg", "hh", "wh")
# tolerances of the automatic checks
TOL_RAYLEIGH = 0.1     # dB, |zhh - zhhR| for the smallest diameters of the single-particle tables
TOL_SPHERE_ZDR = 0.01  # dB
TOL_SPHERE_RHOHV = 1e-4
TOL_JUMP = 2.0         # dB, largest jump of zhh between neighbouring nodes (contents, Fw) where Mfrac >= 0.99
CURVE_VARS = {"zhh": "Zh (dBZ)", "zdr": "Zdr (dB)", "kdp": "Kdp (° km$^{-1}$)", "Ah": "Ah (dB km$^{-1}$)"}
DIFF_VARS = {"zhh": "Zh, one particle per m$^3$ (dBZ)", "zdr": "Zdr (dB)", "Zh-ZhR": "Zh - Zh Rayleigh (dB)"}


# ----------------------------------------------------------------------------------------------
# Tables of the configuration
# ----------------------------------------------------------------------------------------------
def schemes(micro, full_2m):
    """(label, scheme, moments of each type) to check."""
    out = []
    for m in micro:
        out.append((m, m, dict(p2d.MOMENTS[m])))
        if full_2m and m.startswith("LIM"):
            mom = dict(p2d.MOMENTS[m])
            mom.update({h: 2 for h in FULL_2M_TYPES})
            out.append((f"{m} full 2M", m, mom))
    return out


def int_name(scheme, moments, band, h):
    return f"TmatCoefInt_{scheme}_{moments[h]}M_{band}{h}"


def inventory(folder, bands, types, cases):
    """Rows of the inventory table and the list of (band, name, path) of the tables present."""
    found = cv.find_tables(folder)
    rows, present = [], []
    for band in bands:
        for h in types:
            if h in SKIP.get(band, ()):
                continue
            row = [band, h]
            for name in [f"TmatCoefDiff_{band}{h}"] + [int_name(s, mom, band, h) for _, s, mom in cases]:
                path = found.get(name)
                if path is None:
                    row.append("**missing**")
                    continue
                size = os.path.getsize(path) / 1e6
                layout = ""
                if name.startswith("TmatCoefInt"):
                    try:
                        t = cv.Table(path)
                        layout = t.layout.replace("_", " ") + ", "
                        t.close()
                    except Exception as e:  # noqa: BLE001 - reported
                        layout = f"unreadable ({type(e).__name__}), "
                row.append(f"{layout}{size:.1f} MB")
                if (band, name, path) not in present:
                    present.append((band, name, path))
            rows.append(row)
    header = ["band", "type", "single particle"] + [f"integrated {label}" for label, _, _ in cases]
    return header, rows, present


# ----------------------------------------------------------------------------------------------
# Automatic checks
# ----------------------------------------------------------------------------------------------
def check_table(name, path):
    """List of (check, status, value, comment) for one table."""
    out = []
    t = cv.Table(path)
    h = cv.band_and_type(name)[1]
    try:
        if t.kind == "Diff":
            if "zhh" in t.ds and "zhhR" in t.ds:
                d = t.ds["D"].values
                small = t.ds.sel(D=d[: max(3, len(d) // 50)])
                dz = np.abs(np.asarray(small["zhh"].values, float) - np.asarray(small["zhhR"].values, float))
                v = float(np.nanmax(dz))
                out.append(("Rayleigh limit", "OK" if v <= TOL_RAYLEIGH else "WARNING", f"{v:.3f} dB",
                            f"max |Zh - Zh Rayleigh| for D <= {small['D'].values.max():.3g} mm"))
        if h in ("cl", "cs"):
            zdr = np.asarray(t.ds["zdr"].values, float)
            rho = np.asarray(t.ds["rhohv"].values, float)
            # significant cells only: no missing value (-999: no particle), Zh above -100 dBZ, size distribution
            # inside the table (elsewhere rhohv is numerical noise of cross sections of ~1e-20 m2)
            ok = (zdr > -900) & (rho > -900) & (np.asarray(t.ds["zhh"].values, float) > -100)
            if "Mfrac" in t.ds:
                ok &= np.asarray(t.ds["Mfrac"].values, float) >= 0.99
            vz, vr = float(np.nanmax(np.abs(zdr[ok]))), float(np.nanmin(rho[ok]))
            ok = vz <= TOL_SPHERE_ZDR and vr >= 1 - TOL_SPHERE_RHOHV
            out.append(("spheres", "OK" if ok else "WARNING", f"|Zdr| {vz:.2g} dB, rhohv {vr:.6f}",
                        "cloud droplets: Zdr = 0, rhohv = 1 (cells with Zh > -100 dBZ and Mfrac >= 0.99)"))
        if t.kind == "Int":
            out += coverage_and_jumps(t, h)
    finally:
        t.close()
    return out


def coverage_and_jumps(t, h):
    out = []
    # coverage: realistic contents (and concentration of the 2-moment species), ELEV 0, all temperatures
    lo, hi = cv.M_CURVES.get(h, (-6, -2))
    M = np.logspace(lo, hi, 60)
    Tc = np.asarray(t.ds["Tc"].values, float)
    MM, TT = np.meshgrid(M, Tc)
    fw = 0.2 if h in ("wg", "wh") else 0.0
    pts = dict(Tc=TT.ravel(), ELEV=np.zeros(MM.size), M=MM.ravel(), N=np.full(MM.size, cv.N_CURVES.get(h, 1e3)),
               Fw=np.full(MM.size, fw))
    if "Fw" in t.ds.dims:
        g = t.ds["Fw"].values
        pts["Fw"][:] = g[np.argmin(np.abs(g - fw))]
    if "Mfrac" in t.ds:
        # contents covered at every temperature (Mfrac >= 0.99): a cut at large contents (size distribution beyond
        # the largest diameter) makes the values too low; a cut at small contents (particles smaller than the
        # smallest diameter, e.g. cloud droplets < 10 um) has little effect on Zh, dominated by the large particles
        mf = t.at("Mfrac", pts).reshape(MM.shape)
        covered = np.all(mf >= 0.99, axis=0)
        n_text = f", N = {cv.N_CURVES.get(h, 1e3):g} m-3" if t.two_moment else ""
        if not covered.any():
            out.append(("coverage", "WARNING", "not covered", f"Mfrac < 0.99 for all M = 1e{lo:g}-1e{hi:g} kg m-3{n_text}"))
        else:
            m_lo, m_hi = M[covered].min(), M[covered].max()
            if m_hi < M[-1] * 0.999:
                out.append(("coverage (large sizes)", "WARNING", f"M <= {m_hi:.2g} kg m-3",
                            f"size distribution beyond the largest diameter above M = {m_hi:.2g} kg m-3 (realistic up to "
                            f"1e{hi:g}{n_text}): values too low"))
            if m_lo > M[0] * 1.001:
                out.append(("coverage (small sizes)", "INFO", f"M >= {m_lo:.2g} kg m-3",
                            f"particles below the smallest diameter for M < {m_lo:.2g} kg m-3 (realistic from "
                            f"1e{lo:g}{n_text}): small effect on Zh"))
            if m_hi >= M[-1] * 0.999 and m_lo <= M[0] * 1.001:
                out.append(("coverage", "OK", "covered", f"Mfrac >= 0.99 for M = 1e{lo:g}-1e{hi:g} kg m-3{n_text}"))
    # smoothness: jumps of zhh between neighbouring nodes of the size axis (and of Fw)
    if "zhh" in t.ds:
        z = np.asarray(t.ds["zhh"].values, float)
        good = np.isfinite(z) & (z > -900)
        if "Mfrac" in t.ds:
            good &= np.asarray(t.ds["Mfrac"].values, float) >= 0.99
        jumps = []
        for axis, label in ((3, "content"), (2, "Fw")):
            if z.shape[axis] < 2 or (axis == 2 and t.layout == "N"):
                continue
            dz = np.abs(np.diff(z, axis=axis))
            ok = good.take(range(1, z.shape[axis]), axis=axis) & good.take(range(z.shape[axis] - 1), axis=axis)
            if ok.any():
                jumps.append((float(dz[ok].max()), label))
        if jumps:
            v, where = max(jumps)
            out.append(("smoothness", "OK" if v <= TOL_JUMP else "WARNING", f"{v:.2f} dB",
                        f"largest jump of Zh between neighbouring nodes ({where}) where Mfrac >= 0.99"))
    return out


def grouped_by_band(rows):
    """Rows (table, check, status, value, detail) identical except for the band, grouped in one row."""
    groups = {}
    for name, check, status, value, detail in rows:
        band, h = cv.band_and_type(name)
        pattern = name.replace(f"_{band}{h}", f"_<band>{h}") if band != "?" else name
        groups.setdefault((pattern, check, status, value, detail), []).append(band)
    return [[p, ", ".join(b), c, st, v, d] for (p, c, st, v, d), b in groups.items()]


# ----------------------------------------------------------------------------------------------
# Curves
# ----------------------------------------------------------------------------------------------
def int_curve(t, h):
    pts = cv.curve_points(t, h)
    return pts["M"], {v: t.at(v, pts) for v in CURVE_VARS}, float(pts["Tc"][0]), float(pts["Fw"][0])


def diff_curve(t, h):
    d = np.asarray(t.ds["D"].values, float)
    n = d.size
    tc = float(cv.T_CURVES.get(h, 0))
    g = t.ds["Tc"].values
    pts = dict(Tc=np.full(n, g[np.argmin(np.abs(g - tc))]), ELEV=np.zeros(n), D=d, N=np.ones(n),
               Fw=np.full(n, 0.2 if h in ("wg", "wh") else 0.0))
    gf = t.ds["Fw"].values
    pts["Fw"][:] = gf[np.argmin(np.abs(gf - pts["Fw"][0]))]
    vals = {"zhh": t.at("zhh", pts), "zdr": t.at("zdr", pts), "Zh-ZhR": t.at("zhh", pts) - t.at("zhhR", pts)}
    return d, vals, float(pts["Tc"][0]), float(pts["Fw"][0])


def figure_curves(curves, variables, xlabel, title, outfile, symlog=("kdp", "Ah")):
    """curves: list of (column title, [(label, x, values), ...]); one column per type, one row per variable."""
    if not curves:
        return False
    nv = len(variables)
    fig, axes = plt.subplots(nv, len(curves), figsize=(3.1 * len(curves) + 1.2, 2.6 * nv + 1.6), squeeze=False)
    labels_seen = {}
    for k, (col_title, lines) in enumerate(curves):
        colors = plt.cm.viridis(np.linspace(0, 0.92, max(len(lines), 2)))
        for i, (v, unit) in enumerate(variables.items()):
            ax = axes[i, k]
            for c, (label, x, vals) in zip(colors, lines):
                (ln,) = ax.plot(x, vals[v], color=c, lw=2, label=label)
                labels_seen.setdefault(label, ln)
            ax.set_xscale("log")
            vmax = max((np.nanmax(np.abs(vals[v])) for _, _, vals in lines if np.isfinite(vals[v]).any()), default=0)
            if v in symlog and vmax > 1e-6:  # (Kdp of spheres ~1e-13: numerical noise, linear scale)
                ax.set_yscale("symlog", linthresh=1e-3)
            ax.grid(alpha=0.3)
            ax.tick_params(labelsize=9)
            if k == 0:
                ax.set_ylabel(unit, fontsize=11)
            if i == 0:
                ax.set_title(col_title, fontsize=11)
            if i == nv - 1:
                ax.set_xlabel(xlabel, fontsize=10)
    if len(labels_seen) > 1:
        fig.legend(list(labels_seen.values()), list(labels_seen), loc="lower center", ncol=min(len(labels_seen), 8),
                   fontsize=11, bbox_to_anchor=(0.5, -0.01))
    fig.suptitle(title, fontsize=14, fontweight="bold")
    fig.tight_layout(rect=(0, 0.04 if len(labels_seen) > 1 else 0, 1, 1))
    fig.savefig(outfile, dpi=110, bbox_inches="tight")
    plt.close(fig)
    return True


def curves_by_type(present, bands, types, case, kind):
    """For each type, one curve per band (kind 'Int': as a function of M, 'Diff': of D)."""
    label, scheme, mom = case
    paths = {name: path for _, name, path in present}
    out = []
    for h in types:
        lines, tc, fw = [], None, None
        for band in bands:
            name = f"TmatCoefDiff_{band}{h}" if kind == "Diff" else int_name(scheme, mom, band, h)
            if name not in paths:
                continue
            t = cv.Table(paths[name])
            x, vals, tc, fw = (diff_curve if kind == "Diff" else int_curve)(t, h)
            t.close()
            lines.append((f"{band} band" if len(bands) > 1 else name.replace("TmatCoefInt_", ""), x, vals))
        if lines:
            title = f"{p2d.TYPE_NAME[h]}\nTc {tc:g}°C" + (f", Fw {fw:g}" if fw else "")
            if kind == "Int" and mom[h] == 2 or (kind == "Int" and h == "ii"):
                title += f", N = {cv.N_CURVES.get(h, 1e3):g} m$^{{-3}}$"
            out.append((title, lines))
    return out


# ----------------------------------------------------------------------------------------------
# Report
# ----------------------------------------------------------------------------------------------
def code_version():
    try:
        rev = subprocess.run(["git", "-C", REPO, "describe", "--always", "--dirty", "--tags"], capture_output=True,
                             text=True, timeout=10).stdout.strip()
        branch = subprocess.run(["git", "-C", REPO, "rev-parse", "--abbrev-ref", "HEAD"], capture_output=True,
                                text=True, timeout=10).stdout.strip()
        return f"{branch} {rev}" if rev else "unknown"
    except Exception:  # noqa: BLE001
        return "unknown"


class Report:
    """Report written in Markdown and in HTML (figures linked from fig/)."""

    def __init__(self):
        self.md, self.html = [], []

    def h(self, level, text):
        self.md += ["", "#" * level + " " + text, ""]
        self.html.append(f"<h{level}>{html.escape(text)}</h{level}>")

    def p(self, text):
        self.md += [text, ""]
        self.html.append(f"<p>{html.escape(text)}</p>")

    def table(self, header, rows):
        if not rows:
            return
        self.md += ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
        self.md += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
        self.md.append("")
        cell = lambda c: html.escape(str(c)).replace("**", "")  # noqa: E731
        style = lambda c: ' class="warn"' if ("WARNING" in str(c) or "missing" in str(c) or "Error" in str(c)) else ""  # noqa: E731
        self.html.append("<table><tr>" + "".join(f"<th>{html.escape(c)}</th>" for c in header) + "</tr>"
                         + "".join("<tr>" + "".join(f"<td{style(c)}>{cell(c)}</td>" for c in r) + "</tr>" for r in rows)
                         + "</table>")

    def figure(self, rel, caption):
        self.md += [f"![{caption}]({rel})", "", f"*{caption}*", ""]
        self.html.append(f'<figure><a href="{rel}"><img src="{rel}" loading="lazy"></a>'
                         f"<figcaption>{html.escape(caption)}</figcaption></figure>")

    def write(self, out, title):
        with open(os.path.join(out, "report.md"), "w") as f:
            f.write("\n".join(self.md).lstrip() + "\n")
        css = ("body{font-family:system-ui,sans-serif;max-width:1400px;margin:2em auto;padding:0 1em;line-height:1.5}"
               "img{max-width:100%;border:1px solid #ddd}table{border-collapse:collapse;margin:1em 0;font-size:.9em}"
               "th,td{border:1px solid #ccc;padding:.25em .5em}th{background:#f3f3f3}td.warn{background:#fde2e1}"
               "figcaption{font-style:italic;margin-bottom:2em}h2{border-bottom:1px solid #ccc;margin-top:2em}")
        with open(os.path.join(out, "report.html"), "w") as f:
            f.write(f"<!DOCTYPE html><html><head><meta charset='utf-8'><title>{html.escape(title)}</title>"
                    f"<style>{css}</style></head><body>" + "\n".join(self.html) + "</body></html>\n")


# ----------------------------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------------------------
def parse_args():
    p = argparse.ArgumentParser(description="Verification report of a set of lookup tables.",
                                formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__.split("Examples")[1])
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--band", help="one band: 2D maps of every table and curves (e.g. C)")
    g.add_argument("--bands", nargs="+", help="several bands ('all' or a list): multi-frequency curves")
    p.add_argument("--config", default="David2026PhD", help="table folder in tables_generator/tables/ (default David2026PhD)")
    p.add_argument("--micro", nargs="+", default=["ICE3", "LIMA"], choices=list(p2d.MOMENTS), help="schemes (default ICE3 LIMA)")
    p.add_argument("--full-2m", action="store_true", help="also the LIMA full 2-moment tables (snow, graupel, hail 2M)")
    p.add_argument("--types", nargs="+", default=TYPES, help="hydrometeor types (default all)")
    p.add_argument("--no-maps", action="store_true", help="one band: no 2D maps (faster)")
    p.add_argument("--out", default=None, help="output folder (default IMG/tables_check/<config>_<bands>_<date>)")
    return p.parse_args()


def main():
    a = parse_args()
    bands = [a.band] if a.band else (BANDS if a.bands == ["all"] else a.bands)
    folder = os.path.join(REPO, "tables_generator", "tables", a.config)
    stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M")
    out = a.out or os.path.join(HERE, "IMG", "tables_check", f"{a.config}_{'-'.join(bands)}_{stamp}")
    fig_dir = os.path.join(out, "fig")
    os.makedirs(fig_dir, exist_ok=True)
    cases = schemes(a.micro, a.full_2m)
    title = f"Lookup tables {a.config}: verification report ({', '.join(bands)} band{'s' if len(bands) > 1 else ''})"
    r = Report()
    r.h(1, title)
    r.p(f"Date: {datetime.datetime.now():%Y-%m-%d %H:%M}; code: {code_version()}; tables: {folder}; "
        f"schemes: {', '.join(label for label, _, _ in cases)}.")
    r.p("Report of plot_tools/plot_tables_check.py: inventory of the tables, automatic checks (OK / WARNING) and "
        "figures to look at. A WARNING is not necessarily an error, but must be understood.")

    print("inventory", flush=True)
    header, rows, present = inventory(folder, bands, a.types, cases)

    print("automatic checks", flush=True)
    check_rows = []
    for band, name, path in present:
        try:
            for check, status, value, comment in check_table(name, path):
                check_rows.append([name, check, status, value, comment])
        except Exception as e:  # noqa: BLE001 - reported
            check_rows.append([name, "reading", "WARNING", type(e).__name__, str(e)[:120]])
    present_names = {n for _, n, _ in present}
    integrity = cv.integrity({n: p for _, n, p in present if n in present_names})
    op_cases = {label: {h: mom[h] for h in ("rr", "ss", "gg", "wg", "cs", "ii")} for label, _, mom in cases}
    read = cv.read_by_operadar(folder, bands, op_cases)
    warnings = [x for x in check_rows if x[2] == "WARNING"]
    infos = [x for x in check_rows if x[2] == "INFO"]

    r.h(2, "Summary")
    n_missing = sum(c == "**missing**" for row in rows for c in row)
    n_read_err = sum("read |" not in line for line in read)
    r.table(["item", "result"], [
        ["tables found", len(present)],
        ["tables missing", f"**{n_missing}**" if n_missing else 0],
        ["automatic checks", f"{len(check_rows)} ({len(warnings)} WARNING, {len(infos)} INFO)"],
        ["integrity problems", len(integrity)],
        ["scheme/band combinations not read by operadar", n_read_err]])

    r.h(2, "1. Inventory")
    r.p("Tables of each band, type and scheme: layout (content: 1 moment, axis M; per particle: 2 moments and "
        "pristine ice, axis M/N) and size. Hail and wet hail are not computed at Ku, K, Ka and W bands.")
    r.table(header, rows)

    r.h(2, "2. Automatic checks")
    r.p(f"Rayleigh limit: |Zh - Zh Rayleigh| <= {TOL_RAYLEIGH} dB for the smallest diameters; spheres: cloud "
        f"droplets with |Zdr| <= {TOL_SPHERE_ZDR} dB and rhohv >= {1 - TOL_SPHERE_RHOHV}; coverage: Mfrac >= 0.99 "
        "for realistic contents at every temperature (WARNING if the size distribution goes beyond the largest "
        f"diameter, INFO if it starts below the smallest one); smoothness: jumps of Zh <= {TOL_JUMP} dB "
        "between neighbouring nodes of the integrated tables.")
    group_header = ["table", "bands", "check", "status", "value", "detail"]
    if warnings:
        r.h(3, "Warnings")
        r.table(group_header, grouped_by_band(warnings))
    if infos:
        r.h(3, "Information")
        r.table(group_header, grouped_by_band(infos))
    r.h(3, "Integrity of the tables")
    if integrity:
        r.table(["table", "problem"], [line.strip("| ").split(" | ") for line in integrity])
    else:
        r.p("No problem found (layouts, column names, NaN and infinite values).")
    r.h(3, "Tables read by operadar")
    r.table(["band", "scheme", "result"], [line.strip("| ").split(" | ") for line in read])
    r.h(3, "All checks")
    r.table(["table", "check", "status", "value", "detail"], check_rows)

    r.h(2, "3. Figures")
    if len(bands) > 1:
        r.p("Multi-frequency curves: for each type, one curve per band, at ELEV 0° and at the temperature of the "
            "type. To check the evolution with the frequency: Mie effects appear at smaller sizes at higher "
            "frequency (Zh below the Rayleigh value, negative Kdp of rain at W band), attenuation increases with "
            "the frequency.")
    for case in cases:
        label = case[0]
        print("curves", label, flush=True)
        curves = curves_by_type(present, bands, a.types, case, "Int")
        rel = f"fig/curves_M_{label.replace(' ', '_')}.png"
        if figure_curves(curves, CURVE_VARS, "M (kg m$^{-3}$)",
                         f"{a.config}, {label}: integrated tables as a function of the content M", os.path.join(out, rel)):
            r.h(3, f"Integrated tables, {label}")
            r.figure(rel, f"Integrated tables of {label}: Zh, Zdr, Kdp, Ah as a function of the content M for each "
                          "type (2-moment species and pristine ice at the concentration N of the column title), "
                          "values given to operadar.")
    curves = curves_by_type(present, bands, a.types, cases[0], "Diff")
    if figure_curves(curves, DIFF_VARS, "D (mm)", f"{a.config}: single-particle tables as a function of the diameter D",
                     os.path.join(out, "fig/curves_D_single_particle.png"), symlog=()):
        r.h(3, "Single-particle tables")
        r.figure("fig/curves_D_single_particle.png",
                 "Single-particle tables (T-matrix, the same for every scheme): Zh of one particle per m3, Zdr and "
                 "Zh - Zh Rayleigh as a function of the diameter D. Zh - Zh Rayleigh departs from 0 where the Mie "
                 "effects start (smaller D at higher frequency).")

    if a.band and not a.no_maps:
        maps_dir = os.path.join(fig_dir, "maps")
        os.makedirs(maps_dir, exist_ok=True)
        r.h(3, "2D maps of the tables")
        r.p("Maps of plot_tables_2D.py; the caption under each map gives the content of the table and what to check.")
        for label, scheme, mom in cases:
            full = label.endswith("full 2M")
            for h in a.types:
                if h in SKIP.get(a.band, ()) or (full and h not in FULL_2M_TYPES):
                    continue
                print("maps", label, h, flush=True)
                before = set(os.listdir(maps_dir))
                p2d.plot_type(h, a.band, a.config, scheme, p2d.DEFAULT_VARS, 0.0, maps_dir, None, None, None, full_2m=full)
                for f in sorted(set(os.listdir(maps_dir)) - before):
                    r.figure(f"fig/maps/{f}", f"{f[:-4]}")
    r.write(out, title)
    print("report:", os.path.join(out, "report.html"))
    print("        ", os.path.join(out, "report.md"))


if __name__ == "__main__":
    main()
