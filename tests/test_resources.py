#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""Memory and disk space checks (operadar/utils/resources.py): estimate against the measurements of
1 December 2026, clear stop when the domain does not fit, warning close to the limit, disk messages."""
from pathlib import Path

import pytest

from operadar.utils import resources as res

GB = 1e9


@pytest.fixture(autouse=True)
def no_skip(monkeypatch):
    monkeypatch.delenv('OPERADAR_SKIP_MEMORY_CHECK', raising=False)


@pytest.mark.parametrize('nx, ny, measured_gb', [(119, 130, 2.5), (246, 345, 6.4)])
def test_estimate_matches_measurements(nx, ny, measured_gb):
    # AROME franmg, ICE3, 6 hydrometeors, 90 levels: peak memory measured on 1 December 2026
    assert res.estimate_memory(nx * ny, 90) / GB == pytest.approx(measured_gb, rel=0.1)


def test_whole_franmg_domain_does_not_fit_in_30_gb():
    assert res.estimate_memory(1440 * 1536, 90) / GB > 100.
    with pytest.raises(SystemExit) as stop:
        res.check_memory(1440, 1536, 90, horizontal_resolution=1300., available=20 * GB)
    message = str(stop.value)
    assert 'Not enough memory' in message and 'subDomain' in message
    assert 'OPERADAR_SKIP_MEMORY_CHECK' in message and 'km x' in message


def test_subdomain_that_fits_passes_quietly(capsys):
    res.check_memory(246, 345, 90, available=20 * GB)
    assert capsys.readouterr().out == ''


def test_warning_close_to_the_limit(capsys):
    need = res.estimate_memory(246 * 345, 90)
    res.check_memory(246, 345, 90, available=need / 0.9)  # needs 90 % of the available memory
    assert 'Memory' in capsys.readouterr().out


def test_suggested_subdomain_fits():
    ncol = res.max_columns(20 * GB, 90)
    assert res.estimate_memory(ncol, 90) <= res.WARNING_FRACTION * 20 * GB
    res.check_memory(int(ncol ** 0.5), int(ncol ** 0.5), 90, available=20 * GB)  # no stop


def test_more_hydrometeors_need_more_memory():
    assert res.estimate_memory(10000, 90, n_hydrometeors=8) > res.estimate_memory(10000, 90, n_hydrometeors=6)


def test_skip_with_environment_variable(monkeypatch):
    monkeypatch.setenv('OPERADAR_SKIP_MEMORY_CHECK', '1')
    res.check_memory(1440, 1536, 90, available=1 * GB)  # no stop


def test_unknown_available_memory_does_not_stop(monkeypatch):
    monkeypatch.setattr(res, 'available_memory', lambda: None)
    res.check_memory(1440, 1536, 90)


def test_available_memory_is_positive_on_linux():
    available = res.available_memory()
    assert available is None or available > 0


def test_disk_space_warning(tmp_path, capsys, monkeypatch):
    res.check_disk_space(tmp_path, 1000)
    assert capsys.readouterr().out == ''
    monkeypatch.setattr(res.shutil, 'disk_usage', lambda p: type('U', (), {'free': 1000})())
    res.check_disk_space(tmp_path, 10 ** 6)
    assert 'Disk space' in capsys.readouterr().out


def test_disk_full_message():
    message = res.disk_full_message(OSError(28, 'No space left on device'), Path('/tmp/out/file.nc'))
    assert 'No space left' in message and 'df -h /tmp/out' in message and 'output_filePath' in message
