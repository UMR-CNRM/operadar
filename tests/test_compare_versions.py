# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""tables_generator/tools/compare_versions.py: a 2-moment table written in the three formats (text of the Fortran
TmatInt with a concentration axis N, NetCDF with an axis N, NetCDF per particle) gives no difference, and a change
of the table is found, flagged and explained by the rules of the expected differences."""
import sys
from pathlib import Path

import numpy as np
import pytest
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tables_generator" / "tools"))
import compare_versions as cv  # noqa: E402

TC, ELEV = np.array([0.0, 10.0]), np.array([0.0, 90.0])
EXPN = np.arange(0.0, 3.01, 0.5)            # log10 N
EXPMMEAN = np.arange(-11.5, -3.49, 0.5)     # log10 Mmean
EXPM = np.arange(-8.0, -3.99, 0.5)          # log10 M (M/N always inside the Mmean grid)


def sigma(tc, elev, mmean):
    """Backscattering cross section of one particle (smooth, positive)."""
    return 1e-6 * mmean ** 2 * (1 + 0.01 * tc) * (1 + 0.001 * elev)


def per_particle_table(path, factor=1.0):
    T, E, F, MM = np.meshgrid(TC, ELEV, [0.0], 10 ** EXPMMEAN, indexing="ij")
    s = sigma(T, E, MM) * factor
    ds = xr.Dataset({"sighh": (("Tc", "ELEV", "Fw", "Mmean"), s), "zhh": (("Tc", "ELEV", "Fw", "Mmean"), 10 * np.log10(s)),
                     "Mfrac": (("Tc", "ELEV", "Fw", "Mmean"), np.ones_like(s))},
                    coords=dict(Tc=TC, ELEV=ELEV, Fw=[0.0], Mmean=10 ** EXPMMEAN), attrs=dict(layout="per_particle"))
    ds.to_netcdf(path)


def n_axis_values():
    T, E, N, M = np.meshgrid(TC, ELEV, 10 ** EXPN, 10 ** EXPM, indexing="ij")
    s = N * sigma(T, E, M / N)
    return T, E, N, M, s


def n_axis_table(path):
    T, E, N, M, s = n_axis_values()
    ds = xr.Dataset({"sighh": (("Tc", "ELEV", "N", "M"), s), "zhh": (("Tc", "ELEV", "N", "M"), 10 * np.log10(s))},
                    coords=dict(Tc=TC, ELEV=ELEV, N=10 ** EXPN, M=10 ** EXPM))
    ds.to_netcdf(path)


def tmatint_text_table(path):
    """Text table of the Fortran TmatInt: third column P3 = N, grid expCC in the header."""
    T, E, N, M, s = n_axis_values()
    head1 = "micro;expMmin;expMstep;expMmax;expCCmin;expCCstep;expCCmax"
    head2 = "LIMA;-8.0;0.5;-4.0;0.0;0.5;3.0"
    rows = ["%g;%g;%.6e;%.6e;%.6e;%.6f" % r for r in zip(T.ravel(), E.ravel(), N.ravel(), M.ravel(), s.ravel(),
                                                        10 * np.log10(s.ravel()))]
    path.write_text("\n".join([head1, head2, "Tc;ELEV;P3;M;sighh;zhh"] + rows) + "\n")


@pytest.fixture
def folders(tmp_path):
    ref_text, ref_nc, new = tmp_path / "ref_text", tmp_path / "ref_nc", tmp_path / "new"
    for d in (ref_text, ref_nc, new):
        d.mkdir()
    name = "TmatCoefInt_LIMA_2M_Crr"
    tmatint_text_table(ref_text / name)
    n_axis_table(ref_nc / f"{name}.nc")
    per_particle_table(new / f"{name}.nc")
    return ref_text, ref_nc, new, name


def rows_of(ref, new, name):
    r, n = cv.Table(str(cv.find_tables(str(ref))[name])), cv.Table(str(cv.find_tables(str(new))[name]))
    return {x["variable"]: x for x in cv.compare_tables(r, n, np.random.default_rng(0))}


def test_the_three_formats_give_no_difference(folders):
    ref_text, ref_nc, new, name = folders
    for ref in (ref_text, ref_nc):
        rows = rows_of(ref, new, name)
        assert set(rows) == {"zhh", "sighh"}
        for var, x in rows.items():
            assert x["n"] == TC.size * ELEV.size * EXPN.size * EXPM.size, var
            assert x["max_abs"] < 1e-4, (ref.name, var, x["max_abs"])
            assert not x["flag"]


def test_a_change_is_flagged_and_explained(folders, tmp_path):
    ref_text, _, new, name = folders
    per_particle_table(new / f"{name}.nc", factor=10 ** 0.05)     # + 0.5 dB
    rows = rows_of(ref_text, new, name)
    assert rows["sighh"]["flag"] and abs(rows["sighh"]["median_abs"] - 0.5) < 1e-3
    rules_file = tmp_path / "expected.txt"
    rules_file.write_text("# comment\nTmatCoefInt_*_2M_*:sighh | change of the 2-moment tables\n")
    rules = cv.read_expected(str(rules_file))
    assert cv.explanation(name, "sighh", rules) == "change of the 2-moment tables"
    assert cv.explanation(name, "zhh", rules) == ""
    assert cv.explanation("TmatCoefInt_ICE3_1M_Crr", "sighh", rules) == ""
