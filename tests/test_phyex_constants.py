"""Constants of the microphysics schemes compared with PHYEX (tables_generator/tools/check_phyex.py).

Offline: the PHYEX values are those of the reference extraction tables_generator/param/phyex_reference.json.
The comparison with the current PHYEX (download) is done once a month by .github/workflows/phyex.yml.
"""
import importlib.util
import json
import math
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("check_phyex", ROOT / "tables_generator/tools/check_phyex.py")
check_phyex = importlib.util.module_from_spec(spec)
spec.loader.exec_module(check_phyex)

REFERENCE = json.loads(check_phyex.REFERENCE.read_text())
EXTRACTION = REFERENCE["extraction"]


def test_reference_extraction_has_every_followed_file():
    assert len(REFERENCE["commit"]) == 40
    assert set(EXTRACTION) == set(check_phyex.FILES) | {check_phyex.NUCLEATION_FILE}


def test_constants_of_operadar_are_those_of_phyex():
    """No difference with PHYEX besides KNOWN_DIFFERENCES (each one with its reason)."""
    unknown, known, missing = check_phyex.compare_operadar(EXTRACTION)
    assert unknown == [], "\n".join(map(str, unknown))
    assert missing == [], "\n".join(map(str, missing))


def test_known_differences_are_still_differences():
    """An entry of KNOWN_DIFFERENCES for a compared constant that is now equal to PHYEX must be removed."""
    _, known, _ = check_phyex.compare_operadar(EXTRACTION)
    found = {(s, sp, col) for s, sp, col, *_ in known}
    for (scheme, sp, col) in check_phyex.KNOWN_DIFFERENCES:
        if scheme == "*" or (sp, col) not in check_phyex.COMPARISONS[scheme]:
            continue
        assert (scheme, sp, col) in found, f"{(scheme, sp, col)} equals PHYEX: remove it from KNOWN_DIFFERENCES"


@pytest.mark.parametrize("scheme", ["ICE3", "ICJW", "LIMA", "LIMC", "F7ML", "F7TR"])
def test_mass_size_and_psd_shape_are_those_of_phyex(scheme):
    """a, b, alpha, nu of every species: never a known difference (they define the PSD of the tables)."""
    rows = check_phyex.read_constants_file(scheme)
    mapping = check_phyex.COMPARISONS[scheme]
    for sp in rows:
        for col in ("a", "b", "alpha", "nu"):
            file, var, branch = mapping[(sp, col)]
            ref = check_phyex.phyex_value(EXTRACTION, file, var, branch)
            assert math.isclose(rows[sp][col], ref, rel_tol=2e-3), (scheme, sp, col, rows[sp][col], ref)


def test_nucleation_constants_of_ice_concentration():
    from operadar.microphysics import ice_concentration as ic
    ri = EXTRACTION["mode_ini_rain_ice.F90"]
    factors = {case.split("CASE('")[1][:4]: v for case, v in ri["ZFACT_NUCL"]}
    assert factors == ic.NUCLEATION_FACTOR
    assert math.isclose(ic.XNU20 * math.exp(-ic.XBETA2), 527.8, rel_tol=1e-3)


def test_extraction_follows_the_branches():
    text = """
    IF (LSNOW_T) THEN
      XCS = 11.52 ! comment
    ELSE IF (NMOM_S.EQ.2) THEN
      XCS = 5.
    ELSE
      XCS = 5.0E0
    END IF
    SELECT CASE (CPRISTINE_ICE)
      CASE('PLAT')
        XAI = 0.82
    END SELECT
    IF (LICE3) XCG = 124.
    XCC = XRHOLW*XG/(18.0*1.7E-5) &
        & *1.0
    LICE3 => PARAM_LIMA%LICE3
    """
    e = check_phyex.extract(text, r"XCS|XAI|XCG|XCC|LICE3")
    assert e["XCS"] == [["IF(LSNOW_T)", 11.52], ["ELSEIF(NMOM_S.EQ.2)", 5.0],
                        ["ELSE[IF(LSNOW_T);ELSEIF(NMOM_S.EQ.2)]", 5.0]]
    assert e["XAI"] == [["SELECT(CPRISTINE_ICE):CASE('PLAT')", 0.82]]
    assert e["XCG"] == [["IF(LICE3)", 124.0]]
    assert math.isclose(e["XCC"][0][1], 1000 * 9.80665 / (18 * 1.7e-5))
    assert "LICE3" not in e


@pytest.mark.parametrize("scheme,over,table", [("ICE3", "land", "cl"), ("ICE3", "sea", "cs"),
                                                ("ICJW", "land", "cl"), ("LIMA", "land", "cs"),
                                                ("LIMA", "sea", "cs"), ("LIMC", "land", "cs")])
def test_cloud_water_table(scheme, over, table):
    """LIMA has one droplet PSD (alpha = 3, nu = 1, PHYEX XALPHAC, XNUC) over land and sea: the cs tables."""
    from operadar.read.lookup_tables import cloud_water_species
    assert cloud_water_species("cc", over, scheme) == table
    rows = check_phyex.read_constants_file(scheme)
    assert (rows[table]["alpha"], rows[table]["nu"]) == ((1.0, 3.0) if table == "cl" else (3.0, 1.0))
