# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""|K|^2 of the radar constant: conventional value of the radar band, the same in operadar, tmat_integration.py,
Tmatrix.f and TmatrixIntegration.f90 (lookup tables and simulations use the same radar constant)."""
import re
import sys
from pathlib import Path

import numpy as np
import pytest

from operadar.radar.dielectric_factor import K2_BANDS, K2_OF_BAND, conventional_K2, radar_constant
from operadar.radar.dualpol_variables import dpol_var_from_scatcoefs
from operadar.save.save_dpolvar import used_K2

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "tables_generator" / "src"
# wavelengths (mm) of the lookup tables (tables_generator/param/TmatParam_<band>rr_*)
LAM_MM = {"L": 190.4, "S": 106.2, "C": 53.2, "X": 31.9, "Ku": 20.0, "K": 15.0, "Ka": 8.4, "W": 3.15}


def fortran_k2(path, lam_name, scale):
    """(threshold in mm, K2) of the IF ... ELSE IF ... ELSE chain of a Fortran source."""
    text = path.read_text()
    conds = re.findall(rf"IF \({lam_name}(?:\*1E3)?\s*(?:>|\.GT\.)\s*([\d.]+)D?0?\)\s*THEN\s*(?:!.*)?\n\s*K2=([\d.]+)",
                       text)
    last = re.search(r"ELSE\s*(?:!.*)?\n\s*K2=([\d.]+)", text)
    return [(float(t), float(k)) for t, k in conds] + [(0.0, float(last.group(1)))]


def test_band_values():
    assert {b: conventional_K2(lam) for b, lam in LAM_MM.items()} == K2_OF_BAND
    assert conventional_K2(53.2) == 0.93 and conventional_K2(3.15) == 0.75


def test_same_values_in_the_table_generator():
    sys.path.insert(0, str(SRC))
    import tmat_integration
    assert tmat_integration.K2_BANDS == K2_BANDS
    expected = [(lam, k2) for lam, k2, _ in K2_BANDS]
    assert fortran_k2(SRC / "TmatrixIntegration.f90", "LAM", 1e3) == expected
    assert fortran_k2(SRC / "Tmatrix.f", "LAM", 1) == expected
    lam_m = 3.15e-3
    assert tmat_integration.radar_constant(lam_m) == pytest.approx(radar_constant(3.15))


def test_param_files_wavelengths():
    """The wavelengths of the parameter files are those of LAM_MM (one band each)."""
    for f in (ROOT / "tables_generator" / "param").glob("TmatParam_*"):
        m = re.search(r"^LAM:\s*([\d.]+)", f.read_text(), flags=re.M)
        band = re.match(r"TmatParam_(L|S|C|X|Ku|K|Ka|W)(?:rr|ss|gg|ii|wg|hh|wh|cl|cs)", f.name)
        if m and band:
            assert conventional_K2(float(m.group(1))) == K2_OF_BAND[band.group(1)], f.name


def test_radar_constant_and_option():
    sig = {"sighh": np.array([1.0]), "sigvv": np.array([0.5])}
    z = dpol_var_from_scatcoefs(3.15, sig, ["Zh", "Zdr"])
    assert z["Zhhlin"][0] == pytest.approx(3.15 ** 4 / (np.pi ** 5 * 0.75))
    z2 = dpol_var_from_scatcoefs(3.15, sig, ["Zh"], K2=0.93)
    assert 10 * np.log10(z["Zhhlin"][0] / z2["Zhhlin"][0]) == pytest.approx(10 * np.log10(0.93 / 0.75))
    with pytest.raises(ValueError):
        radar_constant(53.2, K2=0.0)


def test_output_attribute():
    class Conf:
        radar_band, radar_K2 = "Ka", None
    assert used_K2(Conf()) == 0.88
    Conf.radar_K2 = 0.9255
    assert used_K2(Conf()) == 0.9255
