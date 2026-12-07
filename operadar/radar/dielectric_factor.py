# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""Dielectric factor |K|^2 of the radar constant: conventional value of the radar band.

Zh = lambda^4 / (pi^5 |K|^2) sighh. A radar computes Zh from the received power with a fixed |K|^2, the value of
liquid water at its band (0.93 at C band, 0.75 for the W band cloud radars), whatever the temperature and the
hydrometeor. operadar and the lookup tables use the same convention, so that the simulated Zh can be compared with
the observed Zh. The values are |K|^2 of liquid water at about 10 C (Liebe et al. 1991, complex refractive index)
rounded as in the usual radar conventions.

The same values are in tables_generator/src/tmat_integration.py, Tmatrix.f and TmatrixIntegration.f90
(tests/test_dielectric_factor.py checks that they are the same).
"""
from __future__ import annotations

import numpy as np

# (shortest wavelength of the band in mm, |K|^2, bands): wavelengths of the lookup tables:
# L 190.4, S 106.2, C 53.2, X 31.9, Ku 20.0, K 15.0, Ka 8.4, W 3.15 mm
K2_BANDS = (
    (25.0, 0.93, "L, S, C, X"),  # operational weather radars
    (17.5, 0.925, "Ku"),         # GPM DPR: 0.9255
    (10.0, 0.92, "K"),           # Micro Rain Radar
    (5.0, 0.88, "Ka"),           # Ka band cloud radars (ARM KAZR)
    (0.0, 0.75, "W"),            # CloudSat, EarthCARE CPR, BASTA, RASTA
)

# the same per band name (bands of generate_tables.sh)
K2_OF_BAND = {"L": 0.93, "S": 0.93, "C": 0.93, "X": 0.93, "Ku": 0.925, "K": 0.92, "Ka": 0.88, "W": 0.75}


def conventional_K2(wavelength_mm: float) -> float:
    """|K|^2 of the radar band of this wavelength (mm)."""
    for lam_min, k2, _ in K2_BANDS:
        if wavelength_mm > lam_min:
            return k2
    raise ValueError(f"wavelength {wavelength_mm} mm")


def radar_constant(wavelength_mm: float, K2: float | None = None) -> float:
    """lambda^4 / (pi^5 |K|^2) in mm^4, so that Zh (mm6 m-3) = radar_constant * sighh (mm2 m-3).
    K2 = None: conventional |K|^2 of the band."""
    if K2 is None:
        K2 = conventional_K2(wavelength_mm)
    if not K2 > 0:
        raise ValueError(f"|K|^2 must be positive, got {K2}")
    return float(wavelength_mm) ** 4 / (K2 * np.pi ** 5)
