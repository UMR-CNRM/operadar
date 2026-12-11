#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""Consistency between the parts of the code that must agree: the table generator (generate_tables.sh, the
parameter files, Tmatrix.f, tmat_integration.py) and operadar (names and layouts of the tables it reads, options
of the configuration). Each test names the two places that must be changed together."""
import itertools
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("scipy")
xr = pytest.importorskip("xarray")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tables_generator" / "src"))
sys.path.insert(0, str(ROOT / "tests"))
import tmat_integration as ti  # noqa: E402
from operadar.read import lookup_tables as lt  # noqa: E402

SCRIPT = (ROOT / "generate_tables.sh").read_text()
PARAM = ROOT / "tables_generator" / "param"
ALL_TYPES = ("cl", "cs", "rr", "ii", "ss", "gg", "hh", "ws", "wg", "wh")


def script_list(name):
    """Words of a shell variable of generate_tables.sh: NAME=" a b " or NAME=("a" "b")."""
    m = re.search(rf'^{name}=\(?"?([^")\n]*)', SCRIPT, flags=re.M)
    assert m, f"{name} not found in generate_tables.sh"
    return m.group(1).replace('"', " ").split()


def script_choices(option):
    """Values accepted by an option of generate_tables.sh (the [[ " A B " == *" $x "* ]] test of the option)."""
    m = re.search(rf'--{option}\)\n(?:.*\n){{1,6}}?.*\[\[ "([^"]+)" == ', SCRIPT)
    assert m, f"option --{option} not found in generate_tables.sh"
    return m.group(1).split()


# ------------------------------------------------------------------------------------------------------------
# Options shared by tmat_integration.py, operadar and generate_tables.sh
# ------------------------------------------------------------------------------------------------------------
def test_option_values_are_the_same():
    assert tuple(lt.SNOW_PSDS) == ti.SNOW_PSDS == tuple(script_choices("snow-psd"))
    assert set(lt.WET_SPECIES) == set(ti.WET_TYPES)
    assert tuple(lt.SNOW_SPECIES) == ti.SNOW_TYPES


def test_two_moment_types_are_the_same():
    """LIMA 2-moment tables made by generate_tables.sh --lima-2m = types tmat_integration.py accepts in 2 moments
    = 2-moment types operadar accepts for LIMA (besides cl, cs, rr, ii, always 2-moment in LIMA)."""
    made = set(script_list("LIMA_2M_TYPES"))
    assert made == set(ti.TWO_MOMENT_TYPES["LIMA"]) - {"cl", "cs", "rr", "ii"}
    for h in ALL_TYPES:
        moments = {h: 2, **({lt.WET_SPECIES[h]: 2} if h in lt.WET_SPECIES else {})}
        generator_ok = h in ti.TWO_MOMENT_TYPES["LIMA"]
        try:
            lt.check_moments(moments, "LIMA")
            operadar_ok = True
        except SystemExit:
            operadar_ok = False
        assert operadar_ok == generator_ok or h in ("cl", "cs", "rr", "ii"), h


def test_two_moment_constants_are_for_two_moment_types():
    k2 = [line.split()[0] for line in (PARAM / "LIMA_2M_constants.txt").read_text().splitlines()[1:] if line.strip()]
    assert set(k2) <= set(ti.TWO_MOMENT_TYPES["LIMA"])
    assert {"ss", "gg", "hh", "ws", "wg", "wh"} <= set(k2)


# ------------------------------------------------------------------------------------------------------------
# Table names: generate_tables.sh writes, tmat_integration.py names, operadar looks for
# ------------------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("scheme", ["ICE3", "LIMA", "ICJW", "LIMC"])
def test_operadar_looks_for_the_names_of_the_generator(scheme):
    for h, psd in itertools.product(ALL_TYPES, (None, *ti.SNOW_PSDS)):
        try:
            ti.resolve_scheme(scheme, psd)
        except ValueError:
            continue
        assert ti.table_micro_name(scheme, psd, h) in lt.table_micro_names(scheme, h, psd), (scheme, h, psd)


def int_targets(h, lima_2m=True, snow_psds=("W23",)):
    """Targets of the int_targets function of generate_tables.sh (run with bash)."""
    func = re.search(r"^int_targets\(\) \{\n.*?^\}", SCRIPT, flags=re.M | re.S).group(0)
    code = (f"MICRO_LIST=(ICE3 LIMA); LIMA_2M={'true' if lima_2m else 'false'}; "
            f"LIMA_2M_TYPES='{' '.join([''] + script_list('LIMA_2M_TYPES') + [''])}'; "
            f"SNOW_PSD_LIST=({' '.join(snow_psds)}); "
            f"{func}\nint_targets {h}")
    out = subprocess.run(["bash", "-c", code], capture_output=True, text=True, check=True).stdout
    return [line.split(":") for line in out.split()]


@pytest.mark.skipif(subprocess.run(["bash", "-c", "true"]).returncode != 0, reason="no bash")
@pytest.mark.parametrize("h", ALL_TYPES)
def test_script_names_the_tables_as_the_integration(h):
    """The file name checked by generate_tables.sh is the one tmat_integration.py writes, and its options are
    accepted by the integration."""
    for name, micro, psd, mom in int_targets(h):
        ti.check_moment(micro, psd or None, h, 2 if mom == "2M" else 1)
        assert name == ti.table_micro_name(micro, psd or None, h), (h, name, micro, psd)


# ------------------------------------------------------------------------------------------------------------
# Parameter files of the generator and options of Tmatrix.f
# ------------------------------------------------------------------------------------------------------------
TMAT = (ROOT / "tables_generator" / "src" / "Tmatrix.f").read_text()


def tmat_options(name):
    return set(re.findall(rf'{name}\s*\.(?:EQ|NE)\.\s*"(\w+)"', TMAT))


def param_files():
    return sorted(p for p in PARAM.glob("TmatParam_*") if p.suffix != ".ref")


@pytest.mark.parametrize("key", ["ARfunc", "DIEL", "canting", "DSTYfunc"])
def test_parameter_files_use_options_of_tmat(key):
    known = tmat_options(key) | ({"RHOX"} if key == "DSTYfunc" else set())  # RHOX: m-D relation (default)
    for p in param_files():
        values = [line.split(":", 1)[1].strip() for line in p.read_text().splitlines() if line.startswith(key + ":")]
        assert values and values[0] in known, f"{p.name}: {key} = {values} not an option of Tmatrix.f {known}"


def test_parameter_files_have_psd_constants():
    """Every type of a parameter file has its PSD constants for each scheme (the integration reads them)."""
    for p in param_files():
        typeh = re.search(r"^type:(\w+)", p.read_text(), flags=re.M).group(1)
        for scheme in ti.SCHEMES:
            assert ti.read_constants(scheme, typeh), (p.name, scheme)


def test_melting_snow_files_use_the_ryzhkov_2011_model():
    for p in param_files():
        text = p.read_text()
        if re.search(r"^type:ws$", text, flags=re.M):
            assert "DIEL:RY11ws" in text and "ARfunc:RYws" in text, p.name
            assert re.search(r"^Fwmin:0\.0$", text, flags=re.M) and re.search(r"^Fwmax:1\.0$", text, flags=re.M)


# ------------------------------------------------------------------------------------------------------------
# Tables written by tmat_integration.py and read by operadar
# ------------------------------------------------------------------------------------------------------------
def test_operadar_reads_the_layout_of_the_generated_tables(tmp_path):
    from operadar.read.table_io import read_table_params
    from test_lima_2m import synthetic_diff_table
    diff = synthetic_diff_table(tmp_path / "diff.nc", "wg", tuple(np.round(np.arange(0, 1.0001, 0.25), 2)))
    for moment in ("1M", "2M"):
        out = ti.default_output(tmp_path, "wg", "X", "LIMA", moment)
        ti.integrate(diff, "wg", "LIMA", moment, out, verbose=False)
        params = read_table_params(str(out))
        layout = params.get("layout", "content")
        assert layout == {"1M": "content", "2M": "per_particle"}[moment]
        axis = "expMmean" if layout == "per_particle" else "expM"
        with xr.open_dataset(out) as t:
            n = t.sizes["Mmean" if layout == "per_particle" else "M"]
            assert n == round((params[axis + "max"] - params[axis + "min"]) / params[axis + "step"]) + 1
            assert t.sizes["Fw"] == round((params["Fwmax"] - params["Fwmin"]) / params["Fwstep"]) + 1
        name = f"TmatCoefInt_{ti.table_micro_name('LIMA', None, 'wg')}_{moment[0]}M_Xwg"
        found = lt.find_integrated_table(str(tmp_path) + "/", "LIMA", "wg", "wg", int(moment[0]), "X")
        assert Path(found).name.startswith(name)


def test_content_grid_of_the_tables_is_the_threshold_of_operadar():
    """operadar masks the contents below expMmin of the 1-moment tables (tmat_integration.EXPM)."""
    assert ti.EXPM[0] == -7.0
    text = (ROOT / "operadar" / "read" / "lookup_tables.py").read_text()
    assert "expMmin" in text
