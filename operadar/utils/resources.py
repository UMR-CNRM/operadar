#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""
Memory and disk space checks, so that operadar stops with a clear message instead of being killed by the
system (no message, no output file) when the (sub)domain is too large for the machine.

Memory: about MEMORY_BASE + MEMORY_PER_POINT per model grid point (one column x one level). Measured on
1 December 2026 (AROME franmg 1.3 km, ICE3, 6 hydrometeors, 90 levels, C and W bands, with or without
attenuation, the same within 2 %): 2.5 GB for 130 x 119 columns, 6.4 GB for 246 x 345 columns, i.e. about
56 kB per column of 90 levels. The whole franmg domain (1440 x 1536 columns) needs about 125 GB.

Set the environment variable OPERADAR_SKIP_MEMORY_CHECK=1 to run anyway (e.g. if the estimate is wrong for
your configuration).
"""
import os
import shutil
from pathlib import Path

MEMORY_BASE = 1.6e9          # bytes: Python, epygram, lookup tables
MEMORY_PER_POINT = 625.      # bytes per grid point (column x level), 6 hydrometeors
WARNING_FRACTION = 0.8       # warn above this fraction of the available memory
OUTPUT_BYTES_PER_POINT = 25. # bytes per grid point of the output file (measured: 8 rounded, 20 full precision)

GB = 1e9


def estimate_memory(n_columns: int, n_levels: int, n_hydrometeors: int = 6) -> float:
    """Approximate peak memory (bytes) of operadar for a (sub)domain of n_columns x n_levels points."""
    per_point = MEMORY_PER_POINT * max(n_hydrometeors, 1) / 6.
    return MEMORY_BASE + per_point * n_columns * n_levels


def available_memory() -> float | None:
    """Memory available to this process (bytes): MemAvailable of /proc/meminfo, limited by the memory limit
    of the job (cgroup, e.g. SLURM) when there is one. None if it cannot be known (not Linux)."""
    values = []
    try:
        with open('/proc/meminfo') as f:
            for line in f:
                if line.startswith('MemAvailable:'):
                    values.append(float(line.split()[1]) * 1024.)
                    break
    except OSError:
        pass
    for path in ('/sys/fs/cgroup/memory.max', '/sys/fs/cgroup/memory/memory.limit_in_bytes'):
        try:
            text = Path(path).read_text().strip()
        except OSError:
            continue
        if text.isdigit() and int(text) < 2 ** 60:  # 'max' or a huge number: no limit
            values.append(float(text))
    return min(values) if values else None


def max_columns(available: float, n_levels: int, n_hydrometeors: int = 6) -> int:
    """Largest number of columns that fits in WARNING_FRACTION of the available memory."""
    per_column = MEMORY_PER_POINT * max(n_hydrometeors, 1) / 6. * n_levels
    return max(int((WARNING_FRACTION * available - MEMORY_BASE) / per_column), 0)


def check_memory(nx: int, ny: int, n_levels: int, n_hydrometeors: int = 6,
                 horizontal_resolution: float | None = None, available: float | None = None) -> None:
    """Stop with an explanation if the domain does not fit in memory, warn if it is close to the limit.

    horizontal_resolution (m) is only used to give the size of a subdomain that fits, in km.
    available: memory available (bytes); read from the system if None.
    """
    if os.environ.get('OPERADAR_SKIP_MEMORY_CHECK', '') not in ('', '0'):
        return
    if available is None:
        available = available_memory()
    if available is None:
        return
    need = estimate_memory(nx * ny, n_levels, n_hydrometeors)
    size = f"{nx} x {ny} columns x {n_levels} levels"
    if need <= WARNING_FRACTION * available:
        return
    ncol = max_columns(available, n_levels, n_hydrometeors)
    side = int(ncol ** 0.5)
    fits = f"about {ncol} columns (e.g. {side} x {side} points"
    if horizontal_resolution:
        fits += f", {side * horizontal_resolution / 1000.:.0f} km x {side * horizontal_resolution / 1000.:.0f} km"
    fits += ")"
    if need <= available:
        print(f"\t/!\\ Memory: the domain ({size}) needs about {need / GB:.0f} GB, close to the "
              f"{available / GB:.0f} GB available: operadar may be killed by the system. "
              f"A subdomain of {fits} is safer.")
        return
    raise SystemExit(
        f"\nNot enough memory: the domain ({size}) needs about {need / GB:.0f} GB, "
        f"only {available / GB:.0f} GB are available.\n"
        f"Without this check, operadar would be killed by the system (no message, no output file).\n"
        f"What to do:\n"
        f"  - set subDomain in the configuration file to a smaller area: {fits} fits in this memory;\n"
        f"  - or run on a machine (or HPC node) with more memory;\n"
        f"  - to run anyway (if you think this estimate is wrong): export OPERADAR_SKIP_MEMORY_CHECK=1\n"
        f"See the wiki page 'Execution of operadar', section 'Memory and disk space'.")


def check_disk_space(output_dir: Path, n_points: int) -> None:
    """Warn if the output folder has less free space than the expected size of the output file."""
    try:
        free = shutil.disk_usage(output_dir).free
    except OSError:
        return
    need = OUTPUT_BYTES_PER_POINT * n_points
    if free < need:
        print(f"\t/!\\ Disk space: the output file will take about {need / GB:.2f} GB, only "
              f"{free / GB:.2f} GB are free in {output_dir}. Free some space or change output_filePath.")


def disk_full_message(error: OSError, outfile: Path) -> str:
    """Explanation when writing the output file failed (disk full, quota, no write permission)."""
    return (f"\nCould not write {outfile}: {error}\n"
            f"Check the free space (df -h {outfile.parent}) and your disk quota, or change output_filePath "
            f"in the configuration file.\n"
            f"See the wiki page 'Execution of operadar', section 'Memory and disk space'.")
