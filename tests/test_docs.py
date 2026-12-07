#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""The documentation (docs/wiki/, published as the GitHub wiki, and the README files) must stay consistent with
the code: configuration options, operadar() arguments, example configurations, files and scripts named in the
pages, links between wiki pages and supported Python versions. When one of these tests fails after a code
change, update the page named in the message."""
import ast
import inspect
import re
import tomllib
from pathlib import Path

import pytest

from operadar.forward_operator import Config, operadar

ROOT = Path(__file__).resolve().parents[1]
WIKI = ROOT / "docs" / "wiki"
PAGES = sorted(WIKI.glob("*.md"))
DOCS = PAGES + [ROOT / "README.md", ROOT / "plot_tools" / "README.md"]
WIKI_URL = "https://github.com/UMR-CNRM/operadar/wiki"
BLOB_URL = "https://github.com/UMR-CNRM/operadar/blob/master/"


def read(path):
    return path.read_text(encoding="utf-8")


def first_column_names(page, header):
    """Names in backquotes of the first column of the markdown table that follows the line `header`."""
    lines = read(WIKI / page).splitlines()
    start = next(i for i, line in enumerate(lines) if line.strip() == header)
    names, in_table = [], False
    for line in lines[start + 1:]:
        if line.startswith("|"):
            in_table = True
            m = re.match(r"\|\s*`([^`]+)`\s*\|", line)
            if m:
                names.append(m.group(1))
        elif in_table:
            break
    return names


def config_fields():
    return {f.name for f in Config.__dataclass_fields__.values()}


# ----------------------------------------------------------------------------------------------------------
# Configuration options: Config dataclass <-> template.py <-> Simulation-configuration page
# ----------------------------------------------------------------------------------------------------------
def test_template_has_every_configuration_option():
    keys = set(re.findall(r"^(\w+)\s*=", read(ROOT / "configFiles" / "template.py"), flags=re.M))
    assert config_fields() - keys == set(), "options of Config missing in configFiles/template.py"
    assert keys - config_fields() == set(), "options of configFiles/template.py unknown to Config"


@pytest.mark.parametrize("example", sorted(p.name for p in (ROOT / "configFiles").glob("test_*.py")))
def test_example_configurations_follow_the_template(example):
    """Each example is a copy of template.py with other values: same options in the same order, same comments
    (after the header docstring). Comments at the end of a value line may differ."""
    def options(text):
        return re.findall(r"^(\w+)\s*=", text, flags=re.M)

    def comments(text):
        body = text.split('"""', 2)[-1]  # after the header docstring
        return [line.strip() for line in body.splitlines() if line.lstrip().startswith("#")]

    template = read(ROOT / "configFiles" / "template.py")
    text = read(ROOT / "configFiles" / example)
    assert options(text) == options(template), f"{example}: options differ from configFiles/template.py"
    assert comments(text) == comments(template), f"{example}: comment lines differ from configFiles/template.py"


def test_configuration_page_documents_every_option():
    documented = set(first_column_names("Simulation-configuration.md", "The options of the configuration file are:"))
    assert config_fields() - documented == set(), "add these options to docs/wiki/Simulation-configuration.md"
    assert documented - config_fields() == set(), "options of docs/wiki/Simulation-configuration.md unknown to Config"


# ----------------------------------------------------------------------------------------------------------
# operadar() arguments <-> Execution page
# ----------------------------------------------------------------------------------------------------------
def test_execution_page_documents_every_argument_of_operadar():
    arguments = set(inspect.signature(operadar).parameters)
    documented = set(first_column_names("Execution-of-operadar.md", "# `operadar()` arguments"))
    assert arguments - documented == set(), "add these arguments to docs/wiki/Execution-of-operadar.md"
    assert documented - arguments == set(), "arguments of docs/wiki/Execution-of-operadar.md unknown to operadar()"


def test_examples_of_the_execution_page_use_existing_arguments():
    arguments = set(inspect.signature(operadar).parameters)
    code = "\n".join(re.findall(r"```python\n(.*?)```", read(WIKI / "Execution-of-operadar.md"), flags=re.S))
    for call in re.findall(r"\boperadar\(([^()]*)\)", code):
        used = set(re.findall(r"(\w+)\s*=(?!=)", call))
        assert used - arguments == set(), f"unknown arguments in an example of Execution-of-operadar.md: {call}"


def test_command_line_options_exist():
    cli = read(ROOT / "operadar" / "cli.py")
    for option in set(re.findall(r"(--\w+)", read(WIKI / "Execution-of-operadar.md"))) - {"--help"}:
        assert f'"{option}"' in cli or f"'{option}'" in cli, f"{option} is not an option of operadar/cli.py"


def test_example_configurations_are_listed():
    examples = {p.name for p in (ROOT / "configFiles").glob("test_*.py")}
    listed = set(re.findall(r"`(test_\w+\.py)`", read(WIKI / "Execution-of-operadar.md")))
    assert examples == listed, "update the table of example configurations in docs/wiki/Execution-of-operadar.md"


# ----------------------------------------------------------------------------------------------------------
# Files, scripts and links named in the documentation
# ----------------------------------------------------------------------------------------------------------
REPO_PATH = re.compile(r"(?<![\w/])(?:\./)?((?:configFiles|plot_tools|tables_generator|operadar|tests|docs)"
                       r"/[\w./-]*[\w/])(?![\w<-])")
# folders created by the user or at run time (not in the repository)
USER_FOLDERS = {"modelFiles", "operadarFiles", "operadar_env", "log", "libFortran"}
GENERATED = ("plot_tools/IMG",)   # output folders created by the scripts (in .gitignore, absent from a fresh clone)
DOT_FOLDER = re.compile(r"(?<![\w.])\./([A-Za-z_][\w-]*)/")
SCRIPTS = re.compile(r"(?<![\w/.-])([\w-]+\.sh|operadar_multi\w*\.py)\b")


@pytest.mark.parametrize("page", DOCS, ids=lambda p: str(p.relative_to(ROOT)))
def test_files_named_in_the_documentation_exist(page):
    text = read(page)
    base = page.parent if page.parent != WIKI else ROOT
    missing = []
    for path in set(REPO_PATH.findall(text)) | set(SCRIPTS.findall(text)):
        if any(c in path for c in "<>*{}") or path.startswith("tables_generator/tables/") and path.count("/") > 3 \
                or path.startswith(GENERATED):
            continue                                         # placeholders and generated tables
        if not ((ROOT / path).exists() or (base / path).exists()
                or (path.startswith("tables_generator/tables/") and (ROOT / "tables_generator/tables").exists())):
            missing.append(path)
    for folder in set(DOT_FOLDER.findall(text)) - USER_FOLDERS:
        if not (ROOT / folder).is_dir() and not (base / folder).is_dir():
            missing.append(f"./{folder}/")
    for path in re.findall(re.escape(BLOB_URL) + r"([\w./-]+)", text):
        if not (ROOT / path).exists():
            missing.append(path)
    assert missing == [], f"{page.relative_to(ROOT)} names files that do not exist"


@pytest.mark.parametrize("page", DOCS, ids=lambda p: str(p.relative_to(ROOT)))
def test_links_to_wiki_pages_point_to_existing_pages(page):
    targets = re.findall(re.escape(WIKI_URL) + r"/([\w-]+)", read(page))
    missing = sorted({t for t in targets if not (WIKI / f"{t}.md").exists()})
    assert missing == [], f"{page.relative_to(ROOT)} links to wiki pages that are not in docs/wiki/"


def test_every_wiki_page_is_linked_from_another_page():
    text = "\n".join(read(p) for p in DOCS)
    orphans = [p.stem for p in PAGES if p.stem != "Home" and f"{WIKI_URL}/{p.stem}" not in text
               and p.stem not in ("FAQ", "ToDo-List")]
    assert orphans == [], "link these pages from another page (e.g. Home.md)"


# ----------------------------------------------------------------------------------------------------------
# Installation page <-> pyproject.toml
# ----------------------------------------------------------------------------------------------------------
def supported_pythons():
    spec = tomllib.loads(read(ROOT / "pyproject.toml"))["project"]["requires-python"]
    low = re.search(r">=\s*3\.(\d+)", spec)
    high = re.search(r"<\s*3\.(\d+)", spec)
    assert low and high, f"requires-python should have a lower and an upper bound: {spec}"
    return [f"3.{m}" for m in range(int(low.group(1)), int(high.group(1)))], f"3.{high.group(1)}"


def test_installation_page_gives_the_supported_python_versions():
    versions, first_unsupported = supported_pythons()
    text = read(WIKI / "Installation-tutorial.md")
    assert f"Python {' or '.join(versions)}" in text, f"Installation-tutorial.md should say Python {' or '.join(versions)}"
    assert f"Python {first_unsupported} is not supported" in text


# ----------------------------------------------------------------------------------------------------------
# LaTeX documentation (docs/latex/, PDF published with the wiki) <-> code <-> wiki
# ----------------------------------------------------------------------------------------------------------
LATEX = ROOT / "docs" / "latex"
LATEX_FILES = sorted(LATEX.rglob("*.tex"))
LATEX_TEXT = re.sub(r"(?<!\\)%.*", "", "\n".join(read(p) for p in LATEX_FILES))   # without the comments
# table folders named in the documentation: the predefined configurations
TABLE_FOLDERS = {"David2026PhD", "David2025AMT"}
SCHEMES = {"ICE3", "ICJW", "LIMA", "LIMC"}
BANDS = ("L", "S", "C", "X", "Ku", "K", "Ka", "W")


def latex_macro(name, nargs, text=LATEX_TEXT):
    """Arguments of each call of the LaTeX macro \\name (balanced braces), skipping its \\newcommand."""
    calls = []
    for m in re.finditer(r"\\" + name + r"(?![A-Za-z])", text):
        if text[m.end()] != "{" or text[:m.start()].endswith("\\newcommand{"):
            continue
        i, args = m.end(), []
        for _ in range(nargs):
            depth, j = 0, i
            while True:
                depth += {"{": 1, "}": -1}.get(text[j], 0)
                if depth == 0:
                    break
                j += 1
            args.append(text[i + 1:j])
            i = j + 1
        calls.append(args)
    return calls


def bands_of(text):
    return [b.strip() for b in text.split(",")]


def split_options(options):
    """'a=1; b=[1,2]' -> [('a', '1'), ('b', '[1,2]')]"""
    return [tuple(s.strip() for s in item.split("=", 1)) for item in options.split(";")]


def test_latex_documents_every_configuration_option_with_its_default():
    from dataclasses import MISSING
    documented = {name: default for name, default, _ in latex_macro("option", 3)}
    assert set(documented) == config_fields(), "docs/latex/sections/configuration.tex: \\option rows differ from Config"
    for f in Config.__dataclass_fields__.values():
        if f.default is MISSING:
            assert documented[f.name] == "required", f"{f.name} has no default in Config: 'required' in configuration.tex"
        else:
            assert documented[f.name] != "required" and ast.literal_eval(documented[f.name]) == f.default \
                and type(ast.literal_eval(documented[f.name])) in (type(f.default), int), \
                f"default of {f.name} in docs/latex/sections/configuration.tex differs from Config"


def test_latex_radar_constant_and_sensitivity_tables():
    from operadar.radar.dielectric_factor import K2_OF_BAND
    from operadar.radar.sensitivity import DEFAULT_ZMIN_1KM
    k2 = {b: float(v) for bands, v in latex_macro("kband", 2) for b in bands_of(bands)}
    zmin = {b: float(v) for bands, v in latex_macro("zminband", 2) for b in bands_of(bands)}
    assert k2 == K2_OF_BAND, "docs/latex/sections/radar_constant.tex: |K|^2 table differs from the code"
    assert zmin == DEFAULT_ZMIN_1KM, "docs/latex/sections/outputs.tex: Zmin table differs from the code"


def test_recommended_options_are_valid():
    from operadar.read.lookup_tables import SNOW_PSDS
    usecases = latex_macro("usecase", 3)
    assert usecases, "no \\usecase in docs/latex/sections/recommendations.tex"
    for title, options, _ in usecases:
        for key, value in split_options(options):
            assert key in config_fields(), f"{title}: {key} is not a configuration option"
            if key == "path_tables":
                assert value in TABLE_FOLDERS, f"{title}: unknown table folder {value}"
                continue
            value = ast.literal_eval(value)
            checks = {"snow_psd": lambda v: v is None or v in SNOW_PSDS,
                      "radar_band": lambda v: v in BANDS,
                      "microphysics_scheme": lambda v: v[:4] in SCHEMES,
                      "mixed_phase_parametrization": lambda v: v in ("Fw_pos", "Fw_posg"),
                      "dpol2add": lambda v: set(v) <= {"Zh", "Zdr", "Kdp", "Rhohv", "Ah", "Av"}}
            assert checks.get(key, lambda v: True)(value), f"{title}: invalid {key}={value!r}"
        keys = dict(split_options(options))
        if keys.get("compute_attenuation") == "True":
            assert "'Ah'" in keys.get("dpol2add", ""), f"{title}: compute_attenuation needs 'Ah' in dpol2add"


def test_recommended_options_are_the_same_in_the_latex_documentation_and_the_wiki():
    latex = [(title, split_options(options)) for title, options, _ in latex_macro("usecase", 3)]
    wiki = []
    for line in read(WIKI / "Recommended-options.md").splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) == 3 and cells[1].startswith("`"):
            wiki.append((cells[0], split_options(cells[1].replace("`", ""))))
    assert wiki == latex, "docs/wiki/Recommended-options.md and docs/latex/sections/recommendations.tex differ"


def test_band_wavelengths_of_the_documentation_are_those_of_the_tables():
    lam = {}
    for f in (ROOT / "tables_generator" / "param").glob("TmatParam_*"):
        band = re.match(r"TmatParam_(Ku|Ka|[LSCXKW])", f.name)
        m = re.search(r"^LAM:\s*([\d.]+)", read(f), flags=re.M)
        if band and m:
            lam[band.group(1)] = float(m.group(1))
    home = {b: float(v) for b, v in re.findall(r"^\|`(\w+)`\|\s*([\d.]+) mm", read(WIKI / "Home.md"), flags=re.M)}
    row = re.search(r"Band &(.*?)\\\\\s*\\midrule\s*Wavelength \(mm\) &(.*?)\\\\", LATEX_TEXT, flags=re.S)
    latex = dict(zip(bands_of(row.group(1).replace("&", ",")), map(float, row.group(2).split("&"))))
    assert home == lam, "docs/wiki/Home.md: band wavelengths differ from tables_generator/param"
    assert latex == lam, "docs/latex/sections/overview.tex: band wavelengths differ from tables_generator/param"


def test_latex_documentation_names_existing_files_and_wiki_pages():
    pages = {p.stem for p in PAGES}
    assert {name for (name,) in latex_macro("wiki", 1)} <= pages, "\\wiki{} links to pages not in docs/wiki/"
    missing = []
    for (path,) in latex_macro("code", 1):
        path = path.split()[0] if path.strip() else path
        if REPO_PATH.fullmatch(path) and not any(c in path for c in "<>*{}") and not (ROOT / path).exists():
            missing.append(path)
    for (path,) in latex_macro("input", 1):
        if not (LATEX / f"{path}.tex").exists():
            missing.append(path)
    assert missing == [], "files named in docs/latex/ that do not exist"
    assert "docs/latex" in read(WIKI / "Home.md"), "Home.md should point to the LaTeX documentation"
