# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""Compare two versions of the lookup tables (and, optionally, the operadar outputs of reference cases).

To run before a release that changes the tables, e.g. between the tables of v1.0.1 and the new ones:

    python tables_generator/tools/compare_versions.py REF_FOLDER NEW_FOLDER --out docs/reports/<date>_tables_vs_<ref>
        [--bands C W] [--expected expected.txt] [--outputs REF_OUTPUT NEW_OUTPUT ...]

The tables may be in any format of any version: NetCDF or text (Fortran TmatInt, before 12/2026), integrated
tables of layout content (1 moment, axes Tc, ELEV, Fw, M), with a concentration axis (2 moments before 12/2026,
axes Tc, ELEV, N, M) or per particle (2 moments and pristine ice since 12/2026, axes Tc, ELEV, Fw, Mmean = M/N),
and single-particle tables (TmatCoefDiff, axes Tc, ELEV, Fw, D). Both versions are evaluated at the same physical
points (Tc, ELEV, Fw, content M, concentration N): the grid nodes of the reference table, the per-particle tables
being set to N particles per m3 (linear coefficients times N, zhh + 10 log10 N), so that tables of different
layouts can be compared. Points outside the grid of one of the tables are left out (no extrapolation).

Output (folder --out):
  * report.md: integrity of the new tables (layout, columns, non-finite values, tables read by operadar), tables
    missing in one of the versions, differences per table and variable (median, 99th percentile, maximum), the
    tables above the tolerances (flag), with the explanation of the expected differences (--expected), and the
    differences of the operadar outputs (--outputs);
  * differences.csv: the same table of differences;
  * fig/curves_<band>.png: Zh, Zdr, Kdp, Ah as a function of the content M for each type (reference dashed, new
    solid) at the temperature of each type, ELEV 0, Fw 0 (wet species: Fw 0.2) and N of N_CURVES;
  * fig/change_<table>.png: map (M, Tc) of the difference of Zh and Zdr for the tables above the tolerances.

Differences: zhh, zdr: new - ref in dB; rhohv: new - ref; linear coefficients (sighh, kdp, Ah, Av): 10 log10 of
new / ref in dB (points where both are non-zero with the same sign; the points of opposite sign are counted).

The file of expected differences has one line per rule, "glob pattern[:variables] | explanation", e.g.
    TmatCoefInt_LIMA_2M_*cl | cloud droplets of LIMA: PSD of cs over land and sea since 12/2026 (PHYEX check)
    *:zhh | radar constant with the conventional |K|^2 of each band since 12/2026 (zhh only, not sighh)
(see expected_differences_since_v1.0.1.txt). A flagged table without explanation must be understood before a
release.
"""
from __future__ import annotations

import argparse
import fnmatch
import os
import re
from glob import glob

import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator

# variables compared, kind of difference ('diff': new - ref; 'ratio': 10 log10(new / ref)) and tolerance on the
# 99th percentile of the absolute difference (above: the table is flagged)
VARIABLES = {"zhh": ("diff", 0.1), "zdr": ("diff", 0.05), "rhohv": ("diff", 0.002), "sighh": ("ratio", 0.1),
             "kdp": ("ratio", 0.2), "Ah": ("ratio", 0.2), "Av": ("ratio", 0.2)}
# variables of the per-particle tables proportional to N (zhh, zhhR in dBZ: + 10 log10 N; zdr, rhohv, Mfrac: none)
LINEAR = {"RR", "sighh", "sigvv", "REdeltaco", "IMdeltaco", "kdp", "Ah", "Av",
          "sighhR", "sigvvR", "REdeltacoR", "IMdeltacoR", "kdpR", "AhR", "AvR"}
DB_N = {"zhh", "zhhR"}
TYPES = ["rr", "cl", "cs", "ii", "ss", "gg", "wg", "hh", "wh"]
T_CURVES = {"rr": 10, "cl": 10, "cs": 10, "ii": -30, "ss": -10, "gg": 0, "wg": 10, "hh": 0, "wh": 10}
N_CURVES = {"rr": 1e3, "cl": 1e8, "cs": 1e8, "ii": 1e5, "ss": 1e4, "gg": 1e3, "wg": 1e3, "hh": 1e2, "wh": 1e2}
# range of content of the curves (log10 kg m-3)
M_CURVES = {"rr": (-6, -2), "cl": (-6, -2.5), "cs": (-6, -2.5), "ii": (-7, -3), "ss": (-6, -2.5), "gg": (-6, -2),
            "wg": (-6, -2), "hh": (-5, -1.7), "wh": (-5, -1.7)}  # up to 20 g m-3 for hail
MFRAC_MIN = 0.9      # points left out where Mfrac < MFRAC_MIN in one of the tables (size distribution mostly
                     # outside the diameters of the table: values not meaningful, e.g. sighh ~ 1e-40 m2)
MAX_POINTS = 300_000  # comparison points per table (random subset of the nodes of the reference table)
MISSING = -998.0       # values <= MISSING are missing values of the tables (-999)


# ----------------------------------------------------------------------------------------------
# Reading of the tables, any format and layout
# ----------------------------------------------------------------------------------------------
class Table:
    """Lookup table of any version, evaluated at physical points (Tc, ELEV, Fw, M or D, N)."""

    def __init__(self, path: str):
        import xarray as xr
        self.path = path
        self.name = os.path.basename(path)[:-3] if path.endswith(".nc") else os.path.basename(path)
        self.kind = "Diff" if self.name.startswith("TmatCoefDiff") else "Int"
        if path.endswith(".nc"):
            ds = xr.open_dataset(path)   # variables read when needed (tables up to ~1 GB)
        else:
            ds = _read_text_table(path, self.kind, self.name)
        if "Mmean" in ds.dims:
            self.layout, size = "per_particle", "Mmean"
        elif "N" in ds.dims:
            self.layout, size = "N", "M"
        elif "D" in ds.dims:
            self.layout, size = "diff", "D"
        else:
            self.layout, size = "content", "M"
        third = "N" if self.layout == "N" else "Fw"
        self.dims = ["Tc", "ELEV", third, size]
        self.ds = ds.transpose(*self.dims)
        self.attrs = dict(ds.attrs)
        # interpolation axes: log10 of the sizes and of N (as in operadar)
        self.axes = [np.asarray(ds[d].values, float) for d in self.dims]
        for k, d in enumerate(self.dims):
            if d in ("M", "Mmean", "N"):
                self.axes[k] = np.log10(self.axes[k])
        self._interp = {}

    def close(self):
        self._interp.clear()
        self.ds.close()

    @property
    def two_moment(self) -> bool:
        return self.layout in ("N", "per_particle")

    def variables(self):
        return [v for v in self.ds.data_vars if self.ds[v].dims == tuple(self.dims)]

    def nodes(self, rng, n_max=MAX_POINTS):
        """Physical points (dict of arrays Tc, ELEV, Fw, M or D, N) at the nodes of the table (random subset)."""
        shape = [self.ds.sizes[d] for d in self.dims]
        n = int(np.prod(shape))
        flat = rng.choice(n, n_max, replace=False) if n > n_max else np.arange(n)
        idx = np.unravel_index(flat, shape)
        pts = {d: np.asarray(self.ds[d].values, float)[i] for d, i in zip(self.dims, idx)}
        if self.layout == "per_particle":      # one particle per m3: N = 1, M = Mmean
            pts["N"] = np.ones_like(pts["Tc"])
            pts["M"] = pts.pop("Mmean")
        elif self.layout == "N":
            pts["Fw"] = np.zeros_like(pts["Tc"])
        return pts

    def at(self, var: str, pts: dict) -> np.ndarray:
        """Value of var at the physical points pts (NaN outside the grid or if not defined)."""
        if var not in self.ds:
            return np.full(pts["Tc"].shape, np.nan)
        if var not in self._interp:
            values = np.asarray(self.ds[var].values, float)
            values[~np.isfinite(values) | (values <= MISSING)] = np.nan
            keep = [k for k, a in enumerate(self.axes) if a.size > 1]
            self._interp[var] = (keep, RegularGridInterpolator([self.axes[k] for k in keep],
                                                               values.reshape([self.axes[k].size for k in keep]),
                                                               bounds_error=False, fill_value=np.nan))
        keep, f = self._interp[var]
        size = "D" if self.layout == "diff" else "M"
        if self.layout == "per_particle":
            N = pts["N"]
            x = [pts["Tc"], pts["ELEV"], pts["Fw"], np.log10(pts["M"] / N)]
        elif self.layout == "N":
            N = pts["N"]
            x = [pts["Tc"], pts["ELEV"], np.log10(N), np.log10(pts["M"])]
        else:
            N = None
            x = [pts["Tc"], pts["ELEV"], pts["Fw"], np.log10(pts[size])]
        out = f(np.column_stack([x[k] for k in keep]))
        for k, a in enumerate(self.axes):  # axis with a single value: only this value
            if a.size == 1:
                out[~np.isclose(x[k], a[0])] = np.nan
        if self.layout == "per_particle":
            if var in LINEAR:
                out = out * N
            elif var in DB_N:
                out = out + 10.0 * np.log10(N)
        return out


def _read_text_table(path: str, kind: str, name: str):
    """Text table of an earlier version (3 header lines: parameter names, values, column names) as a Dataset.
    The third grid column (P3 in the Fortran TmatInt) is Fw, or the concentration N of the 2-moment species
    and pristine ice (N, or log10 N, on the grid expCC of the header)."""
    with open(path) as f:
        head = [next(f) for _ in range(3)]
    sep = ";" if ";" in head[2] else None
    split = (lambda s: [x.strip() for x in s.split(sep) if x.strip()]) if sep else (lambda s: s.split())
    params = dict(zip(split(head[0]), split(head[1])))
    columns = split(head[2])
    df = pd.read_csv(path, sep=sep or r"\s+", skiprows=3, header=None, names=columns, engine="c" if sep else "python")
    grid = columns[:4]
    if kind == "Int":
        third = np.unique(df[grid[2]])
        two_moment = "_2M_" in name or name.endswith("ii")
        name3 = "Fw"
        if two_moment and "expCCmin" in params:
            step, lo = float(params["expCCstep"]), float(params["expCCmin"])
            expcc = lo + step * np.arange(len(third))
            if np.allclose(third, expcc, atol=1e-3):
                df[grid[2]] = 10.0 ** df[grid[2]]
                name3 = "N"
            elif np.allclose(np.log10(np.maximum(third, 1e-30)), expcc, atol=1e-3):
                name3 = "N"
        df = df.rename(columns={grid[2]: name3, grid[3]: "M"})
        grid = ["Tc", "ELEV", name3, "M"]
    ds = df.set_index(grid).to_xarray()
    ds.attrs.update(params)
    return ds


def find_tables(folder: str) -> dict[str, str]:
    """Tables of a folder (NetCDF, or text tables of an earlier version), by name without extension."""
    out = {}
    for p in sorted(glob(os.path.join(folder, "TmatCoef*"))):
        if p.endswith((".log", ".tmp")):
            continue
        name = os.path.basename(p)[:-3] if p.endswith(".nc") else os.path.basename(p)
        if name not in out or p.endswith(".nc"):   # NetCDF preferred to text
            out[name] = p
    return out


def band_and_type(name: str) -> tuple[str, str]:
    m = re.search(r"_([A-Za-z]+?)(rr|cl|cs|ii|ss|gg|wg|hh|wh)$", name)
    return (m.group(1), m.group(2)) if m else ("?", "?")


# ----------------------------------------------------------------------------------------------
# Comparison
# ----------------------------------------------------------------------------------------------
def difference(kind: str, ref: np.ndarray, new: np.ndarray):
    """Differences of the comparable points, and number of points of opposite sign (linear coefficients)."""
    ok = np.isfinite(ref) & np.isfinite(new)
    if kind == "diff":
        return (new - ref)[ok], 0
    nz = ok & (ref != 0) & (new != 0)
    same = nz & (np.sign(ref) == np.sign(new))
    return 10.0 * np.log10(new[same] / ref[same]), int((nz & ~same).sum())


def compare_tables(ref: Table, new: Table, rng) -> list[dict]:
    """Rows of the table of differences for one pair of tables."""
    if ref.two_moment != new.two_moment and ref.kind == "Int":
        return [dict(table=ref.name, variable="-", note=f"layouts not comparable ({ref.layout} / {new.layout})")]
    pts = ref.nodes(rng)
    if ref.layout == "per_particle" and new.layout == "N":   # set to several concentrations
        Ns = 10.0 ** np.array([0.0, 2.0, 4.0, 6.0])
        pts = {k: np.tile(v, len(Ns)) for k, v in pts.items()}
        pts["N"] = np.repeat(Ns, len(pts["Tc"]) // len(Ns))
        pts["M"] = pts["M"] * pts["N"]
    valid = np.ones(pts["Tc"].shape, bool)
    for t in (ref, new):
        if "Mfrac" in t.ds:
            mfrac = t.at("Mfrac", pts)
            valid &= ~(mfrac < MFRAC_MIN)
    cut = int((~valid).sum())
    pts = {k: v[valid] for k, v in pts.items()}
    rows = []
    for var, (kind, tol) in VARIABLES.items():
        if var not in ref.ds or var not in new.ds:
            continue
        d, opposite = difference(kind, ref.at(var, pts), new.at(var, pts))
        if d.size == 0:
            rows.append(dict(table=ref.name, variable=var, n=0, note="no common point"))
            continue
        a = np.abs(d)
        rows.append(dict(table=ref.name, variable=var, n=int(d.size), mean=float(d.mean()),
                         median_abs=float(np.median(a)), p99_abs=float(np.percentile(a, 99)), max_abs=float(a.max()),
                         opposite_sign=opposite, mfrac_cut=cut, tolerance=tol, flag=bool(np.percentile(a, 99) > tol)))
    return rows


def integrity(new: dict[str, str]) -> list[str]:
    """Checks of the new tables: layout, columns, non-finite values."""
    lines = []
    for name, path in new.items():
        try:
            t = Table(path)
        except Exception as e:  # noqa: BLE001 - reported
            lines.append(f"| {name} | cannot be read: {e} |")
            continue
        problems = []
        if t.kind == "Int":
            two = "_2M_" in name or name.endswith("ii")
            if two and t.layout != "per_particle":
                problems.append(f"2-moment table of layout {t.layout} (no longer read by operadar)")
            if not two and t.layout != "content":
                problems.append(f"1-moment table of layout {t.layout}")
        if "P3" in str(t.attrs.get("columns", "")) or "P3" in str(t.attrs.get("header_line3", "")):
            problems.append("column P3 in the attributes")
        for v in ("zhh", "sighh", "kdp"):
            if v in t.ds:
                x = np.asarray(t.ds[v].values, float)
                bad = (~np.isfinite(x)) & ~np.isnan(x)
                nan = np.isnan(x).mean()
                if bad.any():
                    problems.append(f"{v}: {bad.sum()} infinite values")
                if nan > 0.01:
                    problems.append(f"{v}: {100 * nan:.1f} % NaN")
        t.close()
        if problems:
            lines.append(f"| {name} | {'; '.join(problems)} |")
    return lines


def read_by_operadar(folder: str, bands, cases=None) -> list[str]:
    """Tables read by operadar for each band and scheme (None if operadar cannot be imported)."""
    import sys
    repo = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
    if repo not in sys.path:  # operadar of this repository, not another installed copy
        sys.path.insert(0, repo)
    try:
        from operadar.read.lookup_tables import read_and_extract_tables_content
    except ImportError:
        return ["operadar not importable: check not done"]
    cases = cases or {"ICE3": {"rr": 1, "ss": 1, "gg": 1, "wg": 1, "cs": 1, "ii": 1},
                      "LIMA": {"rr": 2, "ss": 1, "gg": 1, "wg": 1, "cs": 2, "ii": 2},
                      "LIMA full 2M": {"rr": 2, "ss": 2, "gg": 2, "wg": 2, "cs": 2, "ii": 2}}
    lines = []
    for band in bands:
        for label, moments in cases.items():
            try:
                read_and_extract_tables_content(band=band, hydrometeors=list(moments), moments=moments,
                                                scheme=label.split()[0], dpol2add=["Zh", "Zdr", "Kdp"],
                                                path_table=folder.rstrip("/") + "/", verbose=False)
                lines.append(f"| {band} | {label} | read |")
            except Exception as e:  # noqa: BLE001 - reported
                lines.append(f"| {band} | {label} | **{type(e).__name__}**: {str(e)[:150]} |")
    return lines


def compare_outputs(pairs, threshold_dbz: float) -> list[str]:
    """Differences of operadar outputs (same grid): radar variables where Zh > threshold in one of the files."""
    import xarray as xr
    lines = []
    for ref_path, new_path in pairs:
        a, b = xr.open_dataset(ref_path), xr.open_dataset(new_path)
        zh = "Zh" if "Zh" in a else None
        mask = None
        if zh and zh in b and a[zh].shape == b[zh].shape:
            mask = (a[zh].values > threshold_dbz) | (b[zh].values > threshold_dbz)
        for v in a.data_vars:
            if v not in b or a[v].shape != b[v].shape or a[v].dtype.kind != "f":
                continue
            x, y = a[v].values, b[v].values
            m = np.isfinite(x) & np.isfinite(y)
            if mask is not None and x.shape == mask.shape:
                m &= mask
            if not m.any():
                continue
            d = y[m] - x[m]
            ad = np.abs(d)
            lines.append(f"| {os.path.basename(new_path)} | {v} | {m.sum()} | {d.mean():.3f} | "
                         f"{np.percentile(ad, 99):.3f} | {ad.max():.3f} | {100 * (ad > 0.5).mean():.2f} |")
    return lines


# ----------------------------------------------------------------------------------------------
# Figures
# ----------------------------------------------------------------------------------------------
def curve_points(t: Table, h: str):
    M = np.logspace(*M_CURVES.get(h, (-6, -2)), 100)
    n = M.size
    pts = dict(Tc=np.full(n, float(T_CURVES[h])), ELEV=np.zeros(n), Fw=np.full(n, 0.2 if h in ("wg", "wh") else 0.0),
               M=M, N=np.full(n, N_CURVES[h]))
    # nearest grid temperature and Fw of the table (no interpolation between curves)
    for key, d in (("Tc", "Tc"), ("Fw", "Fw")):
        if d in t.ds.dims:
            g = t.ds[d].values
            pts[key] = np.full(n, g[np.argmin(np.abs(g - pts[key][0]))])
    return pts


def curve_data(ref: Table | None, new: Table) -> dict:
    """Curves of one table (and of its reference) for figure_curves."""
    h = band_and_type(new.name)[1]
    pts = curve_points(new, h)
    label = new.name.replace("TmatCoefInt_", "") + (f", N={N_CURVES[h]:g}" if new.two_moment else "")
    return dict(label=label, h=h, M=pts["M"], Tc=float(pts["Tc"][0]), Fw=float(pts["Fw"][0]), new={v: new.at(v, pts) for v in CURVE_VARIABLES},
                ref=None if ref is None else {v: ref.at(v, pts) for v in CURVE_VARIABLES})


CURVE_VARIABLES = {"zhh": "Zh (dBZ)", "zdr": "Zdr (dB)", "kdp": "Kdp (° km$^{-1}$)", "Ah": "Ah (dB km$^{-1}$)"}


def figure_curves(curves, band: str, outfile: str):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    # one column per table, one row per variable
    nv = len(CURVE_VARIABLES)
    fig, axes = plt.subplots(nv, len(curves), figsize=(2.9 * len(curves) + 1, 2.4 * nv + 1), squeeze=False)
    for k, c in enumerate(curves):
        for i, (v, unit) in enumerate(CURVE_VARIABLES.items()):
            ax = axes[i, k]
            ax.plot(c["M"], c["new"][v], color="tab:red", lw=2, label="new")
            if c["ref"] is not None:
                ax.plot(c["M"], c["ref"][v], color="k", lw=1.5, ls="--", label="reference")
            ax.set_xscale("log")
            if v in ("kdp", "Ah"):
                ax.set_yscale("symlog", linthresh=1e-3)
            ax.grid(alpha=0.3)
            ax.tick_params(labelsize=7)
            if k == 0:
                ax.set_ylabel(unit)
            if i == 0:
                ax.set_title(f"{c['label']}\nTc {c['Tc']:g}°C" + (f", Fw {c['Fw']:g}" if c["Fw"] else ""), fontsize=8)
            if i == nv - 1:
                ax.set_xlabel("M (kg m$^{-3}$)", fontsize=8)
    axes[0, 0].legend(fontsize=7)
    fig.suptitle(f"{band} band: new (solid red) and reference (dashed black) tables, ELEV 0°")
    fig.tight_layout()
    fig.savefig(outfile, dpi=110)
    plt.close(fig)


def figure_difference_map(ref: Table, new: Table, outfile: str):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    h = band_and_type(new.name)[1]
    M = np.logspace(-7, -1, 150)
    Tc = np.asarray(new.ds["Tc"].values, float)
    MM, TT = np.meshgrid(M, Tc)
    pts = dict(Tc=TT.ravel(), ELEV=np.zeros(MM.size), M=MM.ravel(), N=np.full(MM.size, N_CURVES.get(h, 1e3)),
               Fw=np.full(MM.size, 0.2 if h in ("wg", "wh") else 0.0))
    if "Fw" in new.ds.dims:
        g = new.ds["Fw"].values
        pts["Fw"][:] = g[np.argmin(np.abs(g - pts["Fw"][0]))]
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.5))
    for ax, v, lim in zip(axes, ("zhh", "zdr"), (1.0, 0.3)):
        d = (new.at(v, pts) - ref.at(v, pts)).reshape(MM.shape)
        im = ax.pcolormesh(M, Tc, d, cmap="RdBu_r", vmin=-lim, vmax=lim, shading="nearest")
        ax.set_xscale("log")
        ax.set_xlabel("M (kg m$^{-3}$)")
        ax.set_ylabel("Tc (°C)")
        ax.set_title(f"{v}: new - reference (dB)")
        fig.colorbar(im, ax=ax)
    n = f", N = {N_CURVES.get(h, 1e3):g} m$^{{-3}}$" if new.two_moment else ""
    fig.suptitle(f"{new.name}, ELEV 0°{n}")
    fig.tight_layout()
    fig.savefig(outfile, dpi=110)
    plt.close(fig)


# ----------------------------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------------------------
def read_expected(path: str | None) -> list[tuple[str, str]]:
    if not path:
        return []
    rules = []
    for line in open(path):
        if line.strip() and not line.lstrip().startswith("#") and "|" in line:
            pattern, text = line.split("|", 1)
            rules.append((pattern.strip(), text.strip()))
    return rules


def explanation(name: str, variable: str, rules) -> str:
    """Explanations of the rules matching the table (pattern 'glob' or 'glob:var1,var2' for some variables)."""
    out = []
    for pattern, text in rules:
        glob_part, _, variables = pattern.partition(":")
        if fnmatch.fnmatch(name, glob_part) and (not variables or variable in variables.split(",")):
            out.append(text)
    return "; ".join(out)


def fmt(x, nd=3):
    return "" if x is None or (isinstance(x, float) and np.isnan(x)) else (f"{x:.{nd}f}" if isinstance(x, float) else str(x))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("ref", help="folder of the reference tables")
    p.add_argument("new", help="folder of the new tables")
    p.add_argument("--out", required=True, help="output folder (report.md, differences.csv, fig/)")
    p.add_argument("--bands", nargs="*", default=None, help="bands to compare (default: all)")
    p.add_argument("--kinds", nargs="*", default=["Int", "Diff"], help="Int and/or Diff tables")
    p.add_argument("--expected", default=None, help="file of expected differences ('glob | explanation')")
    p.add_argument("--outputs", nargs="*", default=[], help="operadar outputs: REF1 NEW1 REF2 NEW2 ...")
    p.add_argument("--zh-threshold", type=float, default=-20.0, help="outputs compared where Zh > this (dBZ)")
    args = p.parse_args(argv)
    if len(args.outputs) % 2:
        p.error("--outputs: pairs REF NEW")
    os.makedirs(os.path.join(args.out, "fig"), exist_ok=True)
    rng = np.random.default_rng(0)
    rules = read_expected(args.expected)

    ref, new = find_tables(args.ref), find_tables(args.new)

    def selected(name):
        kind = "Diff" if name.startswith("TmatCoefDiff") else "Int"
        return kind in args.kinds and (args.bands is None or band_and_type(name)[0] in args.bands)

    ref = {k: v for k, v in ref.items() if selected(k)}
    new = {k: v for k, v in new.items() if selected(k)}
    common = sorted(set(ref) & set(new))
    bands = args.bands or sorted({band_and_type(n)[0] for n in new if band_and_type(n)[0] != "?"})

    rows, curves = [], {}
    for name in common:
        print("compare", name, flush=True)
        try:
            r, n = Table(ref[name]), Table(new[name])
        except Exception as e:  # noqa: BLE001 - reported
            rows.append(dict(table=name, variable="-", note=f"cannot be read: {e}"))
            continue
        new_rows = compare_tables(r, n, rng)
        rows += new_rows
        if n.kind == "Int":
            if r.two_moment == n.two_moment:
                curves.setdefault(band_and_type(name)[0], []).append((name, curve_data(r, n)))
            if any(x.get("flag") for x in new_rows) and r.two_moment == n.two_moment:
                figure_difference_map(r, n, os.path.join(args.out, "fig", f"change_{name}.png"))
        r.close()
        n.close()
    for name in sorted(set(new) - set(ref)):  # curves of the new tables without reference
        if not name.startswith("TmatCoefDiff"):
            try:
                n = Table(new[name])
                curves.setdefault(band_and_type(name)[0], []).append((name, curve_data(None, n)))
                n.close()
            except Exception:  # noqa: BLE001 - reported by integrity()
                pass
    for band, items in curves.items():
        items = [x for x in items if "-" not in x[0].split("_")[1]]  # main schemes (options such as ICE3-W23 apart)
        for scheme in sorted({x[0].split("_")[1] for x in items}):
            sel = sorted((x for x in items if x[0].split("_")[1] == scheme),
                         key=lambda x: TYPES.index(x[1]["h"]) if x[1]["h"] in TYPES else 99)
            figure_curves([c for _, c in sel], band, os.path.join(args.out, "fig", f"curves_{band}_{scheme}.png"))

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(args.out, "differences.csv"), index=False)

    # ---- report
    L = [f"# Lookup tables: {args.new} compared with {args.ref}", "",
         f"Bands: {', '.join(bands)}; tables {', '.join(args.kinds)}; {len(common)} tables in both versions.",
         "Differences at the nodes of the reference table (at most "
         f"{MAX_POINTS} points per table); zhh, zdr in dB (new - ref), rhohv (new - ref), linear coefficients "
         "10 log10(new/ref) in dB, at the points where Mfrac >= "
         f"{MFRAC_MIN} in both tables (column 'Mfrac cut': points left out). Flag: 99th percentile of |difference| "
         "above the tolerance.", ""]
    L += ["## Integrity of the new tables", ""]
    bad = integrity(new)
    L += (["| table | problem |", "|---|---|"] + bad) if bad else ["No problem found."]
    L += ["", "## Tables read by operadar (new folder)", "", "| band | scheme | result |", "|---|---|---|"]
    L += read_by_operadar(args.new, bands)
    L += ["", "## Tables in one version only", ""]
    L += [f"* only in the reference: {', '.join(sorted(set(ref) - set(new))) or 'none'}",
          f"* only in the new version: {', '.join(sorted(set(new) - set(ref))) or 'none'}", ""]
    L += ["## Tables above the tolerances", ""]
    if "flag" in df:
        flagged = df[df["flag"] == True]  # noqa: E712
        if len(flagged):
            L += ["| table | variable | p99 | max | expected? |", "|---|---|---|---|---|"]
            for _, x in flagged.iterrows():
                L.append(f"| {x.table} | {x.variable} | {x.p99_abs:.3f} | {x.max_abs:.3f} | "
                         f"{explanation(x.table, x.variable, rules) or '**not explained**'} |")
        else:
            L.append("None.")
    notes = df[df.get("note").notna()] if "note" in df else df.iloc[0:0]
    if len(notes):
        L += ["", "Tables not compared:", ""] + [f"* {x.table}: {x.note}" for _, x in notes.iterrows()]
    L += ["", "## All differences", "", "| table | variable | n | mean | median | p99 | max | opposite sign | Mfrac cut |",
          "|---|---|---|---|---|---|---|---|---|"]
    for _, x in df[df.get("n", pd.Series(dtype=float)).fillna(0) > 0].iterrows():
        L.append(f"| {x.table} | {x.variable} | {int(x.n)} | {fmt(x['mean'])} | {fmt(x.median_abs)} | "
                 f"{fmt(x.p99_abs)} | {fmt(x.max_abs)} | {int(x.opposite_sign)} | {int(x.mfrac_cut)} |")
    if args.outputs:
        pairs = list(zip(args.outputs[0::2], args.outputs[1::2]))
        L += ["", f"## operadar outputs (points with Zh > {args.zh_threshold:g} dBZ in one of the files)", "",
              "| file | variable | n | mean (new - ref) | p99 abs | max abs | % abs > 0.5 |", "|---|---|---|---|---|---|---|"]
        L += compare_outputs(pairs, args.zh_threshold)
    L += ["", "## Figures", "", "* `fig/curves_<band>_<scheme>.png`: curves of the new (solid) and reference (dashed) tables",
          "* `fig/change_<table>.png`: maps of the differences of the tables above the tolerances", ""]
    with open(os.path.join(args.out, "report.md"), "w") as f:
        f.write("\n".join(L))
    print("report:", os.path.join(args.out, "report.md"))


if __name__ == "__main__":
    main()
