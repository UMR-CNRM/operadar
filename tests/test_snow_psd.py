# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""Option snow_psd (snow PSD of the microphysics scheme): names of the integrated snow tables."""
import pytest

from operadar.read.lookup_tables import find_integrated_table, table_micro_names


@pytest.mark.parametrize("scheme, h, snow_psd, names", [
    ("ICE3", "ss", None, ["ICE3"]),
    ("LIMA", "ss", None, ["LIMA"]),
    ("ICE3", "ss", "F07ML", ["ICE3-F07ML", "F7ML"]),
    ("LIMA", "ss", "F07TR", ["LIMA-F07TR", "F7TR"]),
    ("ICE3", "ss", "W23", ["ICE3-W23", "ICJW"]),
    ("LIMA", "ss", "W23", ["LIMA-W23", "LIMC"]),
    # ICJW / LIMC: ICE3 / LIMA with the Wurtz et al. (2023) snow PSD by default, which snow_psd can replace
    ("ICJW", "ss", None, ["ICE3-W23", "ICJW"]),
    ("LIMC", "ss", None, ["LIMA-W23", "LIMC"]),
    ("ICJW", "ss", "F07ML", ["ICE3-F07ML", "F7ML"]),
    # other species do not depend on the snow PSD
    ("ICE3", "gg", "F07ML", ["ICE3"]),
    ("LIMA", "rr", "W23", ["LIMA"]),
    ("ICJW", "gg", None, ["ICJW", "ICE3"]),
    ("LIMC", "rr", None, ["LIMC", "LIMA"]),
])
def test_table_micro_names(scheme, h, snow_psd, names):
    assert table_micro_names(scheme, h, snow_psd) == names


@pytest.mark.parametrize("snow_psd", ["F07", "ICE3", "f07ml", "F7ML", ""])
def test_unknown_snow_psd(snow_psd):
    with pytest.raises(ValueError):
        table_micro_names("ICE3", "ss", snow_psd)


def test_find_integrated_table_new_then_legacy_name(tmp_path):
    """The new name <scheme>-<snow_psd> is preferred, the TmatInt name (F7ML, ICJW...) is the fallback."""
    legacy = tmp_path / "TmatCoefInt_F7ML_1M_Css.nc"
    legacy.write_bytes(b"")
    path = f"{tmp_path}/"
    assert find_integrated_table(path, "ICE3", "ss", "ss", 1, "C", "F07ML") == str(legacy)
    new = tmp_path / "TmatCoefInt_ICE3-F07ML_1M_Css.nc"
    new.write_bytes(b"")
    assert find_integrated_table(path, "ICE3", "ss", "ss", 1, "C", "F07ML") == str(new)
    with pytest.raises(FileNotFoundError, match="ICE3-F07TR"):
        find_integrated_table(path, "ICE3", "ss", "ss", 1, "C", "F07TR")
