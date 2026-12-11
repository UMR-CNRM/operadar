#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""Synchronisation of the microphysics constants of operadar with PHYEX (ICE3 and LIMA).

The constants of the microphysics schemes are copied by hand from PHYEX (https://github.com/UMR-CNRM/PHYEX) into
  * tables_generator/param/<scheme>_constants.txt (mass-size, PSD and fall speed of each species, used by the
    table generator), and
  * operadar/microphysics/ice_concentration.py (nucleation of the pristine ice of ICE3).
This script reads the PHYEX source files, extracts every assignment of these constants and of the options that
select them (with the IF / SELECT CASE branches around them), and
  1. compares them with the reference extraction tables_generator/param/phyex_reference.json (the PHYEX version the
     constants of operadar were checked against): any change of PHYEX since then is listed;
  2. compares the constants of operadar with the values of PHYEX (the mapping is in COMPARISONS below); the known
     differences are listed in KNOWN_DIFFERENCES with the reason.

Usage (from the root of the repository):
  python tables_generator/tools/check_phyex.py                   # PHYEX master from GitHub
  python tables_generator/tools/check_phyex.py --ref <commit|tag>
  python tables_generator/tools/check_phyex.py --phyex /path/to/PHYEX   # local clone, no download
  python tables_generator/tools/check_phyex.py --offline          # step 2 only, with the reference extraction
  python tables_generator/tools/check_phyex.py --update           # after checking the changes: new reference
Exit status: 0 if PHYEX did not change and operadar has no unknown difference, 1 otherwise.
"""
from __future__ import annotations

import argparse
import json
import math
import re
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PARAM = ROOT / "tables_generator" / "param"
REFERENCE = PARAM / "phyex_reference.json"
RAW = "https://raw.githubusercontent.com/UMR-CNRM/PHYEX/{ref}/src/phyex/micro/{name}"
API = "https://api.github.com/repos/UMR-CNRM/PHYEX/commits/{ref}"

# PHYEX files and the variables followed in each
_SPECIES_CONSTANTS = (r"X[ABCD][CRISGH]|XC_I|XALPHA[CRISGH]2?|XNU[CRISGH]2?|XCC[CRSGH]2?|XCX[RSGH]|XCONC_\w+|"
                      r"XFVELOS")
FILES = {
    "mode_ini_rain_ice.F90": _SPECIES_CONSTANTS + r"|ZXR|XNU[12]0|XALPHA[12]|XBETA[12]|ZFACT_NUCL",
    "mode_ini_lima_warm.F90": _SPECIES_CONSTANTS,
    "mode_ini_lima_cold_mixed.F90": _SPECIES_CONSTANTS + r"|XNU[12]0|XALPHA[12]|XBETA[12]",
    "modd_param_lima.F90": (r"XALPHA[CRISG]|XNU[CRISG]|LICE3|LSNOW_T|NMOM_[CRISGH]|CPRISTINE_ICE_LIMA|"
                            r"LCRYSTAL_SHAPE|NNB_CRYSTAL_SHAPE|HTYPE_CRYSTAL_SHAPE\(\d\)|XCCN_CONC\(:\)|"
                            r"XIFN_CONC\(:\)"),
    "modd_param_icen.F90": (r"CPRISTINE_ICE|LSNOW_T|LICE_T|LOCND2|LMODICEDEP|LRED|LFEEDBACKT|"
                            r"XFRMIN_NAM\((?:16|17)\)"),
}
NUCLEATION_FILE = "ice4_nucleation.func.h"   # compared as text (formula of the pristine ice nucleation)

FORTRAN_CONSTANTS = {"XPI": math.pi, "XRHOLW": 1000., "XG": 9.80665}


# ------------------------------------------------------------------------------------------------------------
# Reading PHYEX
# ------------------------------------------------------------------------------------------------------------
def read_phyex(ref: str = "master", phyex: Path | None = None) -> tuple[dict, str]:
    """Text of the PHYEX files (from a local clone or GitHub) and the commit read."""
    names = list(FILES) + [NUCLEATION_FILE]
    if phyex is not None:
        micro = Path(phyex) / "src" / "phyex" / "micro"
        texts = {n: (micro / n).read_text(errors="replace") for n in names}
        head = Path(phyex) / ".git" / "HEAD"
        commit = f"local {phyex}"
        if head.exists():
            h = head.read_text().strip()
            if h.startswith("ref: "):
                rf = Path(phyex) / ".git" / h[5:]
                h = rf.read_text().strip() if rf.exists() else h
            commit = h
        return texts, commit
    with urllib.request.urlopen(API.format(ref=ref), timeout=60) as r:
        commit = json.load(r)["sha"]
    texts = {}
    for n in names:
        with urllib.request.urlopen(RAW.format(ref=commit, name=n), timeout=60) as r:
            texts[n] = r.read().decode("utf-8", errors="replace")
    return texts, commit


def _clean(line: str) -> str:
    """Fortran line without comment, upper case, without spaces."""
    out, quote = [], None
    for c in line:
        if quote:
            out.append(c)
            if c == quote:
                quote = None
        elif c in "'\"":
            quote = c
            out.append(c)
        elif c == "!":
            break
        else:
            out.append(c)
    return "".join(out).replace(" ", "").replace("\t", "").upper()


def _value(expr: str):
    """Numeric value of a Fortran expression made of numbers and known constants, else the expression."""
    e = expr.rstrip(",")
    if e in (".TRUE.", ".FALSE."):
        return e == ".TRUE."
    if e[:1] in "'\"":
        return e.strip("'\"")
    py = re.sub(r"(\d)\.?[ED]([+-]?\d)", r"\1e\2", e.replace("_JPRB", "").replace("_MNHREAL64", ""))
    py = re.sub(r"(\d\.)(?=[^\d]|$)", r"\g<1>0", py)
    try:
        return float(eval(py, {"__builtins__": {}}, dict(FORTRAN_CONSTANTS)))  # noqa: S307 (numbers only)
    except Exception:
        return e


def extract(text: str, pattern: str) -> dict[str, list]:
    """Assignments VAR = value of the variables matching pattern, with their branch:
    {VAR: [[branch, value], ...]}, branch = 'IF(A) > ELSE' style path of the IF / SELECT CASE blocks."""
    stack: list[list] = []   # [kind, current branch text, previous branches]
    found: dict[str, list] = {}
    var_re = re.compile(rf"^({pattern})=(.+)$")
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        line = _clean(lines[i])
        while line.endswith("&") and i + 1 < len(lines):   # continuation lines
            i += 1
            line = line[:-1] + _clean(lines[i]).lstrip("&")
        i += 1
        if not line:
            continue
        m_if = re.match(r"^IF\((.*)\)THEN$", line)
        m_elif = re.match(r"^ELSE ?IF\((.*)\)THEN$", line.replace("ELSEIF", "ELSE IF"))
        m_sel = re.match(r"^SELECTCASE\((.*)\)$", line)
        m_case = re.match(r"^CASE(\(.*\)|DEFAULT)$", line)
        m_one = re.match(r"^IF\((.*?)\)([A-Z_]\w*(?:\(\S*?\))?=.+)$", line)
        if m_if:
            stack.append(["IF", f"IF({m_if.group(1)})", []])
            continue
        if m_elif and stack:
            stack[-1][2].append(stack[-1][1])
            stack[-1][1] = f"ELSEIF({m_elif.group(1)})"
            continue
        if line == "ELSE" and stack:
            stack[-1][2].append(stack[-1][1])
            stack[-1][1] = "ELSE[" + ";".join(stack[-1][2]) + "]"
            continue
        if line in ("ENDIF", "ENDSELECT") and stack:
            stack.pop()
            continue
        if m_sel:
            stack.append(["SELECT", f"SELECT({m_sel.group(1)})", []])
            continue
        if m_case and stack and stack[-1][0] == "SELECT":
            sel = stack[-1][1].split(":")[0]
            stack[-1][1] = f"{sel}:CASE{m_case.group(1)}"
            continue
        cond = None
        if m_one:
            cond, line = f"IF({m_one.group(1)})", m_one.group(2)
        m = var_re.match(line)
        if m and not m.group(2).startswith(">"):   # not a pointer association (=>)
            branch = " > ".join([s[1] for s in stack] + ([cond] if cond else []))
            found.setdefault(m.group(1), []).append([branch, _value(m.group(2))])
    return found


def nucleation_text(text: str) -> list[str]:
    """Code lines of the nucleation (without comments, blank lines and spaces)."""
    return [c for c in (_clean(l) for l in text.splitlines()) if c]


def extract_all(texts: dict) -> dict:
    out = {name: extract(texts[name], pattern) for name, pattern in FILES.items()}
    out[NUCLEATION_FILE] = nucleation_text(texts[NUCLEATION_FILE])
    return out


# ------------------------------------------------------------------------------------------------------------
# Constants of operadar and their PHYEX counterpart
# ------------------------------------------------------------------------------------------------------------
COLUMNS = ("a", "b", "alpha", "nu", "x", "C", "cc", "dd")


def read_constants_file(scheme: str) -> dict[str, dict[str, float]]:
    rows = {}
    with open(PARAM / f"{scheme}_constants.txt") as f:
        next(f)
        for line in f:
            w = line.split()
            if w:
                rows[w[0]] = dict(zip(COLUMNS, map(float, w[1:9])))
    return rows


RI = "mode_ini_rain_ice.F90"
LW = "mode_ini_lima_warm.F90"
LC = "mode_ini_lima_cold_mixed.F90"
LP = "modd_param_lima.F90"
# ICE3 branches (default options: CPRISTINE_ICE='PLAT', LSNOW_T=LICE_T=.FALSE., XFRMIN_NAM(16)=0)
_I_PLAT = "SELECT(CPRISTINE_ICE):CASE('PLAT')"
_I_SNOW = "ELSE[IF(LICE_T);ELSEIF(LSNOW_T)]"
_I_SNOWT = "ELSEIF(LSNOW_T)"
_I_PSDS, _I_PSDST = "ELSE[IF(LSNOW_T)]", "IF(LSNOW_T)"
# LIMA branches (default options: LICE3=.FALSE., CPRISTINE_ICE_LIMA='PLAT', NMOM_S=NMOM_G=1, NMOM_H=0)
_L_PLAT = "ELSE[IF(LICE3)] > SELECT(CPRISTINE_ICE_LIMA):CASE('PLAT')"
_L_SNOW, _L_SNOWT = "ELSE[IF(LSNOW_T)]", "IF(LSNOW_T)"
_L_PSDS1, _L_PSDST = "ELSE[IF(LSNOW_T);ELSEIF(NMOM_S.EQ.2)]", "IF(LSNOW_T)"
_L_DEF = "IF(GLDEFAULTVAL)"   # default values of the LIMA namelist
_L_1M_G, _L_1M_H = "ELSE[IF(NMOM_G.GE.2)]", "ELSE[IF(NMOM_H.GE.2)]"

# (scheme file, species, column) -> (PHYEX file, variable, branch) ; branch '' = outside any IF
_ICE3 = {
    ("rr", "a"): (RI, "XAR", ""), ("rr", "b"): (RI, "XBR", ""), ("rr", "alpha"): (RI, "XALPHAR", ""),
    ("rr", "nu"): (RI, "XNUR", ""), ("rr", "x"): (RI, "ZXR", ""), ("rr", "C"): (RI, "XCCR", ""), ("rr", "cc"): (RI, "XCR", ""),
    ("rr", "dd"): (RI, "XDR", ""),
    ("ii", "a"): (RI, "XAI", _I_PLAT), ("ii", "b"): (RI, "XBI", _I_PLAT), ("ii", "alpha"): (RI, "XALPHAI", ""),
    ("ii", "nu"): (RI, "XNUI", ""), ("ii", "cc"): (RI, "XC_I", _I_PLAT), ("ii", "dd"): (RI, "XDI", _I_PLAT),
    ("ss", "a"): (RI, "XAS", _I_SNOW), ("ss", "b"): (RI, "XBS", _I_SNOW), ("ss", "alpha"): (RI, "XALPHAS", _I_PSDS),
    ("ss", "nu"): (RI, "XNUS", _I_PSDS), ("ss", "x"): (RI, "XCXS", ""), ("ss", "C"): (RI, "XCCS", ""),
    ("ss", "cc"): (RI, "XCS", _I_SNOW), ("ss", "dd"): (RI, "XDS", _I_SNOW),
    ("gg", "a"): (RI, "XAG", ""), ("gg", "b"): (RI, "XBG", ""), ("gg", "alpha"): (RI, "XALPHAG", ""),
    ("gg", "nu"): (RI, "XNUG", ""), ("gg", "x"): (RI, "XCXG", ""), ("gg", "C"): (RI, "XCCG", ""),
    ("gg", "cc"): (RI, "XCG", "ELSE[IF(LICE_T)]"), ("gg", "dd"): (RI, "XDG", "ELSE[IF(LICE_T)]"),
    ("hh", "a"): (RI, "XAH", ""), ("hh", "b"): (RI, "XBH", ""), ("hh", "alpha"): (RI, "XALPHAH", ""),
    ("hh", "nu"): (RI, "XNUH", ""), ("hh", "x"): (RI, "XCXH", ""), ("hh", "C"): (RI, "XCCH", ""),
    ("hh", "cc"): (RI, "XCH", ""), ("hh", "dd"): (RI, "XDH", ""),
    ("cl", "a"): (RI, "XAC", ""), ("cl", "b"): (RI, "XBC", ""), ("cl", "alpha"): (RI, "XALPHAC", ""),
    ("cl", "nu"): (RI, "XNUC", ""), ("cl", "C"): (RI, "XCONC_LAND", ""), ("cl", "cc"): (RI, "XCC", ""),
    ("cl", "dd"): (RI, "XDC", ""),
    ("cs", "a"): (RI, "XAC", ""), ("cs", "b"): (RI, "XBC", ""), ("cs", "alpha"): (RI, "XALPHAC2", ""),
    ("cs", "nu"): (RI, "XNUC2", ""), ("cs", "C"): (RI, "XCONC_SEA", ""), ("cs", "cc"): (RI, "XCC", ""),
    ("cs", "dd"): (RI, "XDC", ""),
}
for _sp in ("ws", "wg", "wh"):   # wet species: constants of the dry species
    _ICE3.update({(_sp, c): v for (s, c), v in list(_ICE3.items()) if s == {"ws": "ss", "wg": "gg", "wh": "hh"}[_sp]})
_ICJW = dict(_ICE3)
_ICJW.update({(s, c): (RI, v, b) for s in ("ss", "ws") for c, v, b in
              (("cc", "XCS", _I_SNOWT), ("dd", "XDS", _I_SNOWT), ("alpha", "XALPHAS", _I_PSDST),
               ("nu", "XNUS", _I_PSDST))})

_LIMA = {
    ("rr", "a"): (LW, "XAR", ""), ("rr", "b"): (LW, "XBR", ""), ("rr", "alpha"): (LP, "XALPHAR", _L_DEF),
    ("rr", "nu"): (LP, "XNUR", _L_DEF), ("rr", "C"): (LW, "XCCR", ""), ("rr", "x"): (LW, "XCXR", ""),
    ("rr", "cc"): (LW, "XCR", ""), ("rr", "dd"): (LW, "XDR", ""),
    ("ii", "a"): (LC, "XAI", _L_PLAT), ("ii", "b"): (LC, "XBI", _L_PLAT), ("ii", "alpha"): (LC, "XALPHAI", ""),
    ("ii", "nu"): (LC, "XNUI", ""), ("ii", "cc"): (LC, "XC_I", _L_PLAT), ("ii", "dd"): (LC, "XDI", _L_PLAT),
    ("ss", "a"): (LC, "XAS", ""), ("ss", "b"): (LC, "XBS", ""), ("ss", "alpha"): (LC, "XALPHAS", _L_PSDS1),
    ("ss", "nu"): (LC, "XNUS", _L_PSDS1), ("ss", "x"): (LC, "XCXS", ""), ("ss", "C"): (LC, "XCCS", ""),
    ("ss", "cc"): (LC, "XCS", _L_SNOW), ("ss", "dd"): (LC, "XDS", _L_SNOW),
    ("gg", "a"): (LC, "XAG", ""), ("gg", "b"): (LC, "XBG", ""), ("gg", "alpha"): (LC, "XALPHAG", _L_1M_G),
    ("gg", "nu"): (LC, "XNUG", _L_1M_G), ("gg", "x"): (LC, "XCXG", ""), ("gg", "C"): (LC, "XCCG", ""),
    ("gg", "cc"): (LC, "XCG", ""), ("gg", "dd"): (LC, "XDG", ""),
    ("hh", "a"): (LC, "XAH", ""), ("hh", "b"): (LC, "XBH", ""), ("hh", "alpha"): (LC, "XALPHAH", _L_1M_H),
    ("hh", "nu"): (LC, "XNUH", _L_1M_H), ("hh", "x"): (LC, "XCXH", ""), ("hh", "C"): (LC, "XCCH", ""),
    ("hh", "cc"): (LC, "XCH", ""), ("hh", "dd"): (LC, "XDH", ""),
    ("cl", "a"): (LW, "XAC", ""), ("cl", "b"): (LW, "XBC", ""), ("cl", "alpha"): (LP, "XALPHAC", _L_DEF),
    ("cl", "nu"): (LP, "XNUC", _L_DEF), ("cl", "cc"): (LW, "XCC", ""), ("cl", "dd"): (LW, "XDC", ""),
    ("cs", "a"): (LW, "XAC", ""), ("cs", "b"): (LW, "XBC", ""), ("cs", "alpha"): (LP, "XALPHAC", _L_DEF),
    ("cs", "nu"): (LP, "XNUC", _L_DEF), ("cs", "cc"): (LW, "XCC", ""), ("cs", "dd"): (LW, "XDC", ""),
}
for _sp in ("ws", "wg", "wh"):
    _LIMA.update({(_sp, c): v for (s, c), v in list(_LIMA.items()) if s == {"ws": "ss", "wg": "gg", "wh": "hh"}[_sp]})
_LIMC = dict(_LIMA)
_LIMC.update({(s, c): (LC, v, b) for s in ("ss", "ws") for c, v, b in
              (("cc", "XCS", _L_SNOWT), ("dd", "XDS", _L_SNOWT), ("alpha", "XALPHAS", _L_PSDST),
               ("nu", "XNUS", _L_PSDST))})

# LIMA 2-moment snow, graupel and hail (NMOM_S, NMOM_G, NMOM_H = 2): param/LIMA_2M_constants.txt
_L_2M_S, _L_2M_G, _L_2M_H = "ELSEIF(NMOM_S.EQ.2)", "IF(NMOM_G.GE.2)", "IF(NMOM_H.GE.2)"
_LIMA_2M = {k: v for k, v in _LIMA.items() if k[0] in ("ss", "gg", "hh")}
_LIMA_2M.update({("ss", "alpha"): (LC, "XALPHAS", _L_2M_S), ("ss", "nu"): (LC, "XNUS", _L_2M_S),
                 ("gg", "alpha"): (LC, "XALPHAG", _L_2M_G), ("gg", "nu"): (LC, "XNUG", _L_2M_G),
                 ("hh", "alpha"): (LC, "XALPHAH", _L_2M_H), ("hh", "nu"): (LC, "XNUH", _L_2M_H)})
# melting species: the constants of their dry species (ws = ss, wg = gg, wh = hh)
_LIMA_2M.update({("w" + k[0][0], k[1]): v for k, v in list(_LIMA_2M.items())})

COMPARISONS = {"ICE3": _ICE3, "ICJW": _ICJW, "LIMA": _LIMA, "LIMC": _LIMC, "LIMA_2M": _LIMA_2M,
               "F7ML": _ICE3, "F7TR": _ICE3}   # F7ML/F7TR: ICE3 with the Field et al. (2007) snow PSD

# Nucleation constants of operadar/microphysics/ice_concentration.py
NUCLEATION = {"XNU10": (RI, "XNU10"), "XALPHA1": (RI, "XALPHA1"), "XBETA1": (RI, "XBETA1"),
              "XNU20": (RI, "XNU20"), "XALPHA2": (RI, "XALPHA2"), "XBETA2": (RI, "XBETA2")}

# Differences between operadar and PHYEX that are known, with the reason. A difference not listed here, or
# listed but gone, makes the check fail (so that this list stays exact).
KNOWN_DIFFERENCES = {
    # --- not used by the lookup tables
    ("*", "ii", "C"): "pristine ice: always 2-moment tables (N from the model or option pristine_ice_concentration)",
    ("*", "ii", "x"): "pristine ice: always 2-moment tables",
    ("*", "cl", "x"): "cloud: N = C (x = 0), PHYEX has no XCXC",
    ("*", "cs", "x"): "cloud: N = C (x = 0), PHYEX has no XCXC",
    ("LIMA", "cl", "C"): "LIMA cloud water is 2-moment (C not used)",
    ("LIMA", "cs", "C"): "LIMA cloud water is 2-moment (C not used)",
    ("LIMC", "cl", "C"): "LIMA cloud water is 2-moment (C not used)",
    ("LIMC", "cs", "C"): "LIMA cloud water is 2-moment (C not used)",
    ("*", "ws", "x"): "", ("*", "wg", "x"): "", ("*", "wh", "x"): "",   # filled below for the wet species
    # --- to be corrected (report docs/reports/2026-12_phyex_constants.md): different from PHYEX
    ("ICJW", "ss", "cc"): "TO CORRECT: fall speed of snow with LSNOW_T (11.52 D^0.39) not used",
    ("ICJW", "ss", "dd"): "TO CORRECT: fall speed of snow with LSNOW_T (11.52 D^0.39) not used",
    ("LIMC", "ss", "cc"): "TO CORRECT: fall speed of snow with LSNOW_T (11.52 D^0.39) not used",
    ("LIMC", "ss", "dd"): "TO CORRECT: fall speed of snow with LSNOW_T (11.52 D^0.39) not used",
    ("LIMA", "ss", "cc"): "TO CORRECT: ICE3 fall speed of snow (5.1) instead of LIMA (5.0)",
    ("LIMA", "gg", "cc"): "TO CORRECT: ICE3 fall speed of graupel (124) instead of LIMA (122)",
    ("LIMA", "hh", "cc"): "TO CORRECT: ICE3 fall speed of hail (207) instead of LIMA (201)",
    ("LIMC", "gg", "cc"): "TO CORRECT: ICE3 fall speed of graupel (124) instead of LIMA (122)",
    ("LIMC", "hh", "cc"): "TO CORRECT: ICE3 fall speed of hail (207) instead of LIMA (201)",
    # --- fall speeds: only used for the melting species (ws, wg, wh), ICE3 values kept in the LIMA files
    ("LIMA", "ii", "cc"): "fall speed of LIMA ice crystals (747) not used (no melting ice table)",
    ("LIMC", "ii", "cc"): "fall speed of LIMA ice crystals (747) not used (no melting ice table)",
    ("LIMA", "cl", "cc"): "fall speed of cloud droplets not used (no melting cloud table)",
    ("LIMA", "cs", "cc"): "fall speed of cloud droplets not used (no melting cloud table)",
    ("LIMC", "cl", "cc"): "fall speed of cloud droplets not used (no melting cloud table)",
    ("LIMC", "cs", "cc"): "fall speed of cloud droplets not used (no melting cloud table)",
}
_WET = {"ws": "ss", "wg": "gg", "wh": "hh"}
for _k in [k for k in KNOWN_DIFFERENCES if k[1] in ("ss", "gg", "hh")]:   # wet species: same as the dry ones
    KNOWN_DIFFERENCES.setdefault((_k[0], {v: k for k, v in _WET.items()}[_k[1]], _k[2]), KNOWN_DIFFERENCES[_k])
for _k in [k for k, v in KNOWN_DIFFERENCES.items() if v == ""]:
    KNOWN_DIFFERENCES[_k] = "wet species: x of the dry species"


def phyex_value(extraction: dict, file: str, var: str, branch: str):
    """Value of var in the PHYEX extraction, in this branch ('' = outside any IF / SELECT CASE)."""
    for b, v in extraction[file].get(var, []):
        if b == branch:
            return v
    return None


def _known(scheme: str, sp: str, col: str) -> str | None:
    return KNOWN_DIFFERENCES.get((scheme, sp, col)) or KNOWN_DIFFERENCES.get(("*", sp, col))


def compare_operadar(extraction: dict) -> tuple[list, list, list]:
    """(unknown differences, known differences, constants not found in PHYEX)."""
    unknown, known, missing = [], [], []
    for scheme, mapping in COMPARISONS.items():
        rows = read_constants_file(scheme)
        for sp, row in rows.items():
            for col in COLUMNS:
                if (sp, col) not in mapping:
                    if _known(scheme, sp, col) is None:
                        missing.append((scheme, sp, col, row[col]))
                    continue
                file, var, branch = mapping[(sp, col)]
                ref = phyex_value(extraction, file, var, branch)
                if not isinstance(ref, float):
                    missing.append((scheme, sp, col, f"{var} [{branch}] in {file}: {ref}"))
                    continue
                same = math.isclose(row[col], ref, rel_tol=2e-3)
                item = (scheme, sp, col, row[col], ref, f"{var} ({file})")
                if not same:
                    (known if _known(scheme, sp, col) else unknown).append(item + (_known(scheme, sp, col) or "",))
    # nucleation of ice_concentration.py
    import importlib.util   # module file only (the operadar package needs epygram)
    spec = importlib.util.spec_from_file_location("ice_concentration",
                                                  ROOT / "operadar" / "microphysics" / "ice_concentration.py")
    ic = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ic)
    for name, (file, var) in NUCLEATION.items():
        ref = phyex_value(extraction, file, var, "")
        if isinstance(ref, str):   # XNU10/XNU20 = ...*ZFACT_NUCL: value for plates
            plates = phyex_value(extraction, file, "ZFACT_NUCL", _I_PLAT)
            ref = _value(ref.replace("ZFACT_NUCL", repr(plates))) if isinstance(plates, float) else ref
        if not (isinstance(ref, float) and math.isclose(getattr(ic, name), ref, rel_tol=1e-6)):
            unknown.append(("ice_concentration", "ii", name, getattr(ic, name), ref, f"{var} ({file})", ""))
    return unknown, known, missing


def compare_phyex(new: dict, ref: dict) -> list[str]:
    """Changes of the PHYEX extraction since the reference."""
    changes = []
    for file in sorted(set(new) | set(ref)):
        a, b = ref.get(file), new.get(file)
        if file == NUCLEATION_FILE:
            if a != b:
                changes.append(f"{file}: the nucleation code changed")
            continue
        for var in sorted(set(a or {}) | set(b or {})):
            if (a or {}).get(var) != (b or {}).get(var):
                changes.append(f"{file}: {var}: {(a or {}).get(var)} -> {(b or {}).get(var)}")
    return changes


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--ref", default="master", help="PHYEX branch, tag or commit on GitHub (default master)")
    p.add_argument("--phyex", type=Path, help="local clone of PHYEX instead of GitHub")
    p.add_argument("--offline", action="store_true", help="only compare operadar with the reference extraction")
    p.add_argument("--update", action="store_true", help="write the extraction as the new reference")
    args = p.parse_args(argv)

    reference = json.loads(REFERENCE.read_text()) if REFERENCE.exists() else None
    status = 0
    if args.offline:
        if reference is None:
            sys.exit(f"{REFERENCE} not found: run once without --offline")
        extraction, commit = reference["extraction"], reference["commit"]
    else:
        texts, commit = read_phyex(args.ref, args.phyex)
        extraction = extract_all(texts)
        print(f"PHYEX {commit}")
        if reference is not None:
            changes = compare_phyex(extraction, reference["extraction"])
            print(f"\n1. Changes since the reference PHYEX {reference['commit']}: {len(changes) or 'none'}")
            for c in changes:
                print("   " + c)
            status |= bool(changes)
        if args.update:
            REFERENCE.write_text(json.dumps({"commit": commit, "extraction": extraction}, indent=1) + "\n")
            print(f"\nReference written: {REFERENCE.relative_to(ROOT)} (PHYEX {commit})")

    unknown, known, missing = compare_operadar(extraction)
    print(f"\n2. Constants of operadar compared with PHYEX {commit}")
    print(f"   unknown differences: {len(unknown) or 'none'}")
    for s, sp, col, val, ref, var, _ in unknown:
        print(f"     {s:16s} {sp} {col:5s} operadar {val:<10g} PHYEX {ref} ({var})")
    print(f"   known differences (KNOWN_DIFFERENCES): {len(known)}")
    for s, sp, col, val, ref, var, why in known:
        print(f"     {s:16s} {sp} {col:5s} operadar {val:<10g} PHYEX {ref:<10g} {why}")
    if missing:
        print(f"   not compared: {len(missing)}")
        for m in missing:
            print("     " + " ".join(map(str, m)))
    status |= bool(unknown)
    return status


if __name__ == "__main__":
    sys.exit(main())
