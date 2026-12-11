#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""Reading of the vertical profiles of a MesoNH time series file (the .000.nc file of a segment).

MesoNH writes the time series of its virtual profilers in the group Profilers of the .000.nc file: one subgroup
per profiler (Profilers/<name>/Vertical_profile and Profilers/<name>/Point), with the variables of each time step
of the profiler output (dimension time_profiler) on the model levels (dimension level). Such a file has no 3D
field: operadar then simulates the radar variables along these profiles, for the whole period of the file.

The fields are returned as 3D arrays of shape (level, profiler, time), so that the rest of operadar (tables,
mixed phase, radar variables, attenuation, sensitivity) works as for a 3D model field."""

import numpy as np
import pandas as pd
from pathlib import Path
from netCDF4 import Dataset, num2date
from dataclasses import dataclass, field

from operadar.utils.make_links import link_keys_with_available_hydrometeors, link_varname_with_mesonh_name
from operadar.read.with_netCDF4 import ICE_HABIT_CONCENTRATIONS, MESONH_CONCENTRATIONS, ice_habit_warning

PROFILERS_GROUP = 'Profilers'
PROFILE_SUBGROUP = 'Vertical_profile'
POINT_SUBGROUP = 'Point'
MISSING = 999.   # missing value of MesoNH (e.g. RARE where there is no hydrometeor)
# reflectivities simulated by MesoNH along the profiles (radar of the MesoNH configuration), kept for comparison:
# name in the file -> name in the operadar output
MESONH_REFLECTIVITIES = {'RARE': 'Zh_MesoNH', 'RAREatt': 'Zh_att_MesoNH'}


@dataclass
class Profiles:
    """Vertical profiles of a MesoNH time series file. 3D fields: (level, profiler, time)."""
    names: list[str]               # profiler names
    lat: np.ndarray                # (profiler,)
    lon: np.ndarray                # (profiler,)
    times: pd.DatetimeIndex        # (time,)
    Alt: np.ndarray                # altitude of the mass levels (m), (level, profiler, time)
    M: dict[str, np.ndarray]       # contents (kg m-3)
    Nc: dict[str, np.ndarray]      # number concentrations (m-3)
    Tc: np.ndarray                 # temperature (°C)
    p: np.ndarray                  # pressure (Pa)
    qv: np.ndarray                 # water vapour mixing ratio (kg/kg)
    extra: dict[str, np.ndarray] = field(default_factory=dict)  # reflectivities of MesoNH (RARE, RAREatt)


def is_profiles_file(filePath: Path) -> bool:
    """True for a MesoNH time series file: vertical profiles in the group Profilers and no 3D field (THT)."""
    with Dataset(filePath, 'r') as d:
        return (PROFILERS_GROUP in d.groups and 'THT' not in d.variables
                and any(PROFILE_SUBGROUP in g.groups for g in d[PROFILERS_GROUP].groups.values()))


def profile_variable_name(mesonh_name: str) -> str:
    """Name of a variable in the profiles from its name in the 3D files: RRT -> Rr, RVT -> Rv."""
    return mesonh_name[0] + mesonh_name[1].lower()


def mass_level_altitude(alt_w: np.ndarray) -> np.ndarray:
    """Altitude of the mass levels from the altitude of the flux levels (ALT, on level_w): level k is between
    the flux levels k and k+1 (the first level is below the ground, as in the 3D fields)."""
    alt_w = np.asarray(alt_w, dtype=float)
    top = alt_w[-1] + 0.5 * (alt_w[-1] - alt_w[-2])
    return np.append(0.5 * (alt_w[:-1] + alt_w[1:]), top)


def _read(group, name: str) -> np.ndarray:
    """Variable (time, level) of a profile as a float array (level, time), missing values as NaN."""
    var = group.variables[name]
    var.set_auto_mask(False)
    field = np.array(var[:], dtype=float)
    fill = getattr(var, '_FillValue', None)
    if fill is not None:
        field[field == fill] = np.nan
    return field.T


def read_mesonh_profiles(filePath: Path, hydrometeorMoments: dict[str, int], verbose: bool = False) -> Profiles:
    """Read the vertical profiles of all the profilers of a MesoNH time series file.

    Contents: mixing ratios (kg/kg) times the dry air density of the profile (Rhod, kg m-3).
    Concentrations: as in the 3D files (CIT in m-3 for the 1-moment pristine ice, NaN if not in the file: then
    set by the option pristine_ice_concentration;
    prognostic concentrations in kg-1 times Rhod for the 2-moment species)."""
    print("\tMesoNH time series file (vertical profiles):", filePath)
    hydrometeors = link_keys_with_available_hydrometeors(hydrometeorMoments=hydrometeorMoments, datatype='model')
    mesonh_names = link_varname_with_mesonh_name()

    with Dataset(filePath, 'r') as d:
        profilers = {name: g for name, g in d[PROFILERS_GROUP].groups.items() if PROFILE_SUBGROUP in g.groups}
        time_var = d.variables['time_profiler']
        times = pd.DatetimeIndex([pd.Timestamp(str(t)) for t in
                                  num2date(time_var[:], time_var.units, getattr(time_var, 'calendar', 'standard'))])

        check_profile_variables(profilers, hydrometeors, hydrometeorMoments, mesonh_names, filePath)
        names, lat, lon = [], [], []
        fields = {key: [] for key in ['Alt', 'Tc', 'p', 'qv', 'rho'] + list(MESONH_REFLECTIVITIES) + hydrometeors}
        conc = {h: [] for h in hydrometeors}
        for name, g in profilers.items():
            vp = g[PROFILE_SUBGROUP]
            names.append(name)
            point = g[POINT_SUBGROUP] if POINT_SUBGROUP in g.groups else None
            lat.append(float(point['LAT'][...]) if point is not None and 'LAT' in point.variables else np.nan)
            lon.append(float(point['LON'][...]) if point is not None and 'LON' in point.variables else np.nan)

            rho = _read(vp, 'Rhod')
            fields['rho'].append(rho)
            fields['Tc'].append(_read(vp, 'T') - 273.15)
            fields['p'].append(_read(vp, 'P'))
            fields['qv'].append(_read(vp, 'Rv'))
            alt = mass_level_altitude(vp.variables['ALT'][:])
            fields['Alt'].append(np.repeat(alt[:, None], rho.shape[1], axis=1))
            for var in MESONH_REFLECTIVITIES:
                fields[var].append(_read(vp, var) if var in vp.variables else np.full(rho.shape, np.nan))
            for h in hydrometeors:
                fields[h].append(_read(vp, profile_variable_name(mesonh_names[h])) * rho)
                conc[h].append(_profile_concentration(vp, h, hydrometeorMoments, rho, name))

    stack = lambda arrays: np.stack(arrays, axis=1)   # (level, time) per profiler -> (level, profiler, time)
    M = {h: stack(fields[h]) for h in hydrometeors}
    Nc = {h: stack(conc[h]) for h in hydrometeors}
    extra = {}
    for var, out_name in MESONH_REFLECTIVITIES.items():
        field = stack(fields[var])
        field[(field >= MISSING) | (field < -MISSING)] = np.nan
        extra[out_name] = field
    profiles = Profiles(names=names, lat=np.array(lat), lon=np.array(lon), times=times,
                        Alt=stack(fields['Alt']), M=M, Nc=Nc, Tc=stack(fields['Tc']), p=stack(fields['p']),
                        qv=stack(fields['qv']), extra=extra)
    print(f"\t{len(names)} profilers ({', '.join(names)}), {len(times)} times from {times[0]} to {times[-1]}, "
          f"{profiles.Tc.shape[0]} levels")
    return profiles


PROFILE_VARIABLES = {'T': 'temperature', 'P': 'pressure', 'Rhod': 'dry air density', 'ALT': 'altitude of the levels',
                     'Rv': 'water vapour mixing ratio'}


def check_profile_variables(profilers: dict, hydrometeors: list, hydrometeorMoments: dict, mesonh_names: dict,
                            filePath) -> None:
    """Stop with the list of the variables missing in the profiles (for each profiler), if any."""
    from operadar.read.with_netCDF4 import HYDROMETEOR_NAMES
    needed = dict(PROFILE_VARIABLES)
    for h in hydrometeors:
        needed[profile_variable_name(mesonh_names[h])] = f"mixing ratio of {HYDROMETEOR_NAMES.get(h, h)}"
        if hydrometeorMoments.get(h, 1) == 2 and h in MESONH_CONCENTRATIONS:
            needed[' or '.join(MESONH_CONCENTRATIONS[h])] = f"number concentration of {HYDROMETEOR_NAMES.get(h, h)}"
    missing = {}
    for name, g in profilers.items():
        variables = g[PROFILE_SUBGROUP].variables
        for var, what in needed.items():
            if not any(v in variables for v in var.split(' or ')):
                missing.setdefault((var, what), []).append(name)
    if not missing:
        return
    lines = [f"\n/!\\ ERROR /!\\ The vertical profiles of {filePath} cannot be used: variables missing for the "
             f"configuration (hydrometeors_moments = {hydrometeorMoments}):"]
    lines += [f"    {var:<25s} {what}  (profilers: {', '.join(names)})" for (var, what), names in missing.items()]
    raise SystemExit("\n".join(lines))


def _profile_concentration(vp, h: str, hydrometeorMoments: dict[str, int], rho: np.ndarray,
                           profiler: str) -> np.ndarray:
    """Number concentration (m-3) of hydrometeor h along a profile (see get_concentrations of with_netCDF4)."""
    if hydrometeorMoments.get(h, 1) == 2:
        def conc(name):
            units = getattr(vp.variables[name], 'units', 'kg-1').replace(' ', '')
            return _read(vp, name) * (1. if units in ('m-3', 'm^-3', '/m3') else rho)
        for name in MESONH_CONCENTRATIONS.get(h, ()):
            if name in vp.variables:
                field = conc(name)
                habits = [n for n in ICE_HABIT_CONCENTRATIONS if n in vp.variables] if h == 'ii' else []
                for n in habits:
                    field = field + conc(n)
                if habits:
                    print(ice_habit_warning(habits))
                return field
        raise SystemExit(f"profiler {profiler}: {h} is 2-moment but its concentration "
                         f"({MESONH_CONCENTRATIONS.get(h)}) is not in the file")
    if h == 'ii':
        if 'CIT' in vp.variables:
            return _read(vp, 'CIT')
        print(f"\tCIT not in the profile {profiler}: pristine ice concentration set by the option "
              "pristine_ice_concentration")
        return np.full(rho.shape, np.nan)
    return np.zeros(rho.shape)
