#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""
@author: davidcl
"""

import sys
import numpy as np
from contextlib import contextmanager
from netCDF4 import Dataset
from typing import Sequence
from operadar.utils.formats_data import get_lat_lon_from_subdomain



@contextmanager
def explain_compression_errors(filePath):
    """Stop with a clear message when the variables of a netCDF file are compressed with a filter that the
    netCDF4 library cannot decode (e.g. zstandard: MesoNH files written with MNH_COMPRESS), instead of the
    'NetCDF: Filter error: undefined filter encountered' of the netCDF-C library."""
    try:
        yield
    except RuntimeError as err:
        if 'filter' not in str(err).lower():
            raise
        import netCDF4
        missing = [name for name in ('zstandard', 'blosc', 'bzip2', 'szip')
                   if not getattr(netCDF4, f'__has_{name}_support__', 0)]
        raise SystemExit(
            f"\n/!\\ ERROR /!\\ {filePath} is compressed with a filter that this netCDF4 library cannot read "
            f"({err}).\n    netCDF4 {netCDF4.__version__} (netCDF-C {netCDF4.__netcdf4libversion__}) is built "
            f"without: {', '.join(missing) if missing else '-'}. MesoNH compresses its files with zstandard "
            "(MNH_COMPRESS).\n"
            "    Install a netCDF4 that includes it: pip install -U \"netCDF4>=1.7.4\" (pip then warns that epygram "
            "requires netCDF4==1.7.2: operadar works with both),\n"
            "    or decompress the file with a netCDF-C built with zstandard: nccopy -d0 <file> <new file>.")


def _first_present(variables, names):
    return next((n for n in names if n in variables), None)


def missing_mesonh_variables(mnhFile:Dataset, hydrometeorMoments:dict[str,int], real_case:bool) -> dict[str,str]:
    """Variables needed by operadar that are not in a MesoNH 3D file: {name(s): what it is}. A name 'A or B'
    means that one of them is enough."""
    from operadar.utils.make_links import link_keys_with_available_hydrometeors, link_varname_with_mesonh_name
    variables = mnhFile.variables
    needed = {('ni', 'XHAT'): 'x coordinate', ('nj', 'YHAT'): 'y coordinate',
              ('level', 'ZHAT'): 'height of the model levels',
              ('PABST',): 'pressure', ('THT',): 'potential temperature', ('RVT',): 'water vapour mixing ratio'}
    names = link_varname_with_mesonh_name()
    for h in link_keys_with_available_hydrometeors(hydrometeorMoments=hydrometeorMoments, datatype='model'):
        needed[(names[h],)] = f'mixing ratio of {HYDROMETEOR_NAMES.get(h, h)}'
        if hydrometeorMoments.get(h, 1) == 2 and h in MESONH_CONCENTRATIONS:
            needed[MESONH_CONCENTRATIONS[h]] = f'number concentration of {HYDROMETEOR_NAMES.get(h, h)} (2 moments)'
    if real_case:
        needed[('latitude',)] = 'latitude'
        needed[('longitude',)] = 'longitude'
    return {' or '.join(alternatives): what for alternatives, what in needed.items()
            if _first_present(variables, alternatives) is None}


HYDROMETEOR_NAMES = {'vv': 'water vapour', 'cc': 'cloud water', 'rr': 'rain', 'ii': 'pristine ice', 'ss': 'snow',
                     'gg': 'graupel', 'hh': 'hail'}


def check_mesonh_variables(mnhFile:Dataset, hydrometeorMoments:dict[str,int], real_case:bool, filePath=None):
    """Stop with the list of the missing variables if the MesoNH file cannot be used by operadar."""
    missing = missing_mesonh_variables(mnhFile, hydrometeorMoments, real_case)
    if not missing:
        return
    lines = [f"\n/!\\ ERROR /!\\ The MesoNH file {filePath or ''} cannot be used: variables missing for the "
             f"configuration (hydrometeors_moments = {hydrometeorMoments}):"]
    lines += [f"    {name:<25s} {what}" for name, what in missing.items()]
    variables = mnhFile.variables
    hydro_names = set(link_mixing_ratio_names())
    if 'Zh' in variables or 'dpol' in str(filePath or ''):
        lines.append("  This looks like an operadar output, not a MesoNH file.")
    elif not hydro_names & set(variables):
        lines.append("  The file has no hydrometeor mixing ratio (RCT, RRT, RIT, RST, RGT...): it is probably a "
                     "diagnostic file written without them. Use a file of the simulation with the 3D mixing ratios "
                     "(backup or output file), or add them to the diagnostic file.")
    if 'Profilers' in mnhFile.groups:
        lines.append("  The file has vertical profiles (group Profilers): see the time series files (.000.nc).")
    raise SystemExit("\n".join(lines))


def link_mixing_ratio_names() -> list[str]:
    from operadar.utils.make_links import link_varname_with_mesonh_name
    return [name for key, name in link_varname_with_mesonh_name().items() if key != 'vv']


def check_variable_is_in_dataset(mnhFile:Dataset, hydrometeorMoments:dict[str,int]|None=None, real_case:bool=True):
    """Former name of check_mesonh_variables (kept for the scripts that use it)."""
    check_mesonh_variables(mnhFile, hydrometeorMoments or {}, real_case)



def mass_point_coordinate(mnhFile:Dataset, mass_name:str, hat_name:str, n:int) -> np.ndarray:
    """Coordinate of the mass points: variable ni (nj) of the file, or XHAT (YHAT) when it has the size of the
    fields, or the middle of the XHAT (YHAT) points when it has one point more (files without the halo)."""
    variables = mnhFile.variables
    if mass_name in variables and variables[mass_name].ndim == 1 and variables[mass_name].shape[0] == n:
        return np.array(variables[mass_name][:], dtype=float)
    hat = np.array(variables[hat_name][:], dtype=float)
    if hat.shape[0] == n:
        return hat
    if hat.shape[0] == n + 1:
        return 0.5 * (hat[:-1] + hat[1:])
    raise SystemExit(f"/!\\ ERROR /!\\ {hat_name} has {hat.shape[0]} points and the fields {n}")


def level_heights(mnhFile:Dataset, n_levels:int) -> np.ndarray:
    """Height of the mass levels in the transformed (terrain-following) space: variable level of the file, or the
    middle of the ZHAT levels (flux levels; the last level above the top one)."""
    variables = mnhFile.variables
    if 'level' in variables and variables['level'].shape == (n_levels,):
        return np.array(variables['level'][:], dtype=float)
    zhat = np.array(variables['ZHAT'][:], dtype=float)
    if zhat.shape[0] == n_levels + 1:
        return 0.5 * (zhat[:-1] + zhat[1:])
    if zhat.shape[0] == n_levels:
        return np.append(0.5 * (zhat[:-1] + zhat[1:]), zhat[-1] + 0.5 * (zhat[-1] - zhat[-2]))
    raise SystemExit(f"/!\\ ERROR /!\\ ZHAT has {zhat.shape[0]} levels and the fields {n_levels}")


def find_orography(filePath, LAT:np.ndarray, LON:np.ndarray) -> tuple[np.ndarray|None, float|None, str|None]:
    """Orography (ZS) and model top (ZTOP) of a file of the same simulation in the same folder (same name up to
    the second dot, e.g. HUM25.2.*), whose grid contains the grid of the file (files written without the halo).
    Returns (ZS on the grid of the file, ZTOP, name of the file) or (None, None, None)."""
    from pathlib import Path
    path = Path(filePath)
    prefix = '.'.join(path.name.split('.')[:2]) + '.'
    for other in sorted(path.parent.glob(prefix + '*.nc')):
        if other == path:
            continue
        try:
            with Dataset(other) as d:
                if not {'ZS', 'latitude', 'longitude'} <= set(d.variables):
                    continue
                lat, lon = np.array(d['latitude'][:]), np.array(d['longitude'][:])
                ny, nx = LAT.shape
                # point of the other grid at the first point of the (sub)domain, then the whole (sub)domain
                j0, i0 = np.unravel_index(np.argmin((lat - LAT[0, 0])**2 + (lon - LON[0, 0])**2), lat.shape)
                if j0 + ny > lat.shape[0] or i0 + nx > lat.shape[1]:
                    continue
                if (np.allclose(lat[j0:j0 + ny, i0:i0 + nx], LAT, atol=1e-6)
                        and np.allclose(lon[j0:j0 + ny, i0:i0 + nx], LON, atol=1e-6)):
                    zs = np.array(d['ZS'][j0:j0 + ny, i0:i0 + nx], dtype=float)
                    ztop = float(d['ZTOP'][...]) if 'ZTOP' in d.variables else None
                    return zs, ztop, other.name
        except OSError:
            continue
    return None, None, None


def get_geometry(mnhFile:Dataset,
                 real_case:bool,
                 i_min:int, i_max:int,
                 j_min:int, j_max:int,
                 filePath=None,
                 ):
    """Coordinates of the mass points: X, Y (1D), altitude Z (3D, m) and latitude, longitude (2D).
    Altitude of the terrain-following levels (Gal-Chen and Somerville): Z = ZS + z (1 - ZS / ZTOP), z being the
    height of the level in the transformed space (variable level). Before Dec. 2026 the altitude was ZS + ZHAT:
    the flux levels instead of the mass levels (half a level lower), and without the factor 1 - ZS / ZTOP."""
    variables = mnhFile.variables
    ny_all, nx_all = variables['PABST'].shape[-2:]
    n_levels = variables['PABST'].shape[-3]
    X = mass_point_coordinate(mnhFile, 'ni', 'XHAT', nx_all)[j_min:j_max]
    Y = mass_point_coordinate(mnhFile, 'nj', 'YHAT', ny_all)[i_min:i_max]
    z_level = level_heights(mnhFile, n_levels)
    ztop = float(variables['ZTOP'][...]) if 'ZTOP' in variables else None
    if real_case :
        LAT = np.array(variables['latitude'][:][i_min:i_max,j_min:j_max])
        LON = np.array(variables['longitude'][:][i_min:i_max,j_min:j_max])
        if 'ZS' in variables:
            ZS = np.array(variables['ZS'][:][i_min:i_max,j_min:j_max], dtype=float) # altitude (m) of the ground
        else:
            ZS, ztop_other, source = find_orography(filePath, LAT, LON) if filePath is not None else (None, None, None)
            if ZS is not None:
                print(f"\tZS is not in the file: orography read in {source} (same simulation, same grid)")
                ztop = ztop if ztop is not None else ztop_other
            else:
                print("\t/!\\ WARNING /!\\ ZS (orography) is not in the file and no file of the same simulation with "
                      "ZS was found in the folder: the altitudes are the heights above the ground")
                ZS = np.zeros(LAT.shape)
    else :
        ZS = np.zeros((Y.shape[0],X.shape[0])) # is null for idealized cases
        LAT =float('nan')
        LON = float('nan')
    if 'SLEVE' in variables and bool(np.array(variables['SLEVE'][...]).any()):
        print("\t/!\\ WARNING /!\\ SLEVE vertical coordinate: altitudes computed with the Gal-Chen formula (approximate)")
    stretch = (1. - ZS / ztop) if ztop else np.ones(ZS.shape)
    Z_3D = ZS[None, :, :] + z_level[:, None, None] * stretch[None, :, :]
    return X, Y, Z_3D, LAT, LON



def get_subdomain_indices(mnhFile:Dataset,
                          subDomain:Sequence[float]|Sequence[int],
                          real_case:bool,
                          ) -> tuple[int,int,int,int]:
    if real_case:
        LAT = mnhFile.variables['latitude'][:]
        LON = mnhFile.variables['longitude'][:]
        lon_min, lon_max, lat_min, lat_max = get_lat_lon_from_subdomain(subDomain)
        mask_zoom = ((LON>lon_min) &(LON<lon_max) & (LAT>lat_min) & (LAT<lat_max) )
        [ilon,jlat]=np.where(mask_zoom)
        # +1: the indices are used as slice ends (exclusive), the last row/column inside the box is kept
        i_min, i_max = np.nanmin(ilon), np.nanmax(ilon) + 1
        j_min, j_max = np.nanmin(jlat), np.nanmax(jlat) + 1
    else :
        i_min, i_max = subDomain[0], subDomain[1]
        j_min, j_max = subDomain[2], subDomain[3]
    return i_min, i_max, j_min, j_max



def get_pressure_temperature_density(mnhFile:Dataset,
                                i_min:int, i_max:int,
                                j_min:int, j_max:int,
                                ):
    # Pressure
    p=mnhFile.variables['PABST'][0,:,:,:][:,i_min:i_max,j_min:j_max]
    p[np.where(p==999.)] = float('nan')
    # Temperature
    Th=mnhFile.variables['THT'][0,:,:,:][:,i_min:i_max,j_min:j_max]
    Th[np.where(Th==999.)] = float('nan')
    temperature_celsius = Th*((p/100000)**(0.4/1.4))-273.15
    # Dry air density: reference profile of the anelastic system (RHOREFZ), or, when it is not in the file
    # (output files), from the pressure, temperature and water vapour: rho_d = p / (Rd T (1 + rv Rv/Rd))
    if 'RHOREFZ' in mnhFile.variables and mnhFile.variables['RHOREFZ'].shape[0] == temperature_celsius.shape[0]:
        rhodref = np.array(mnhFile.variables['RHOREFZ'][:], dtype=float)
        density_3D = np.broadcast_to(rhodref[:, None, None], temperature_celsius.shape).copy()
    else:
        print("\tRHOREFZ is not in the file: dry air density computed from the pressure, temperature and water vapour")
        rv = np.array(mnhFile.variables['RVT'][0,:,:,:][:,i_min:i_max,j_min:j_max], dtype=float)
        RD, RV = 287.0597, 461.5250
        density_3D = p / (RD * (temperature_celsius + 273.15) * (1. + rv * RV / RD))
    return p, temperature_celsius, density_3D



def get_contents(mnhFile:Dataset,
                 hydrometeors:list,
                 name_var_hydro:dict,
                 temperature:np.ndarray,
                 rho3D:np.ndarray,
                 i_min:int, i_max:int,
                 j_min:int, j_max:int,
                 )->tuple[dict[str,np.ndarray],np.ndarray]:
    contents = {}
    for key in hydrometeors:
        contents[key] = np.empty(temperature.shape)
        contents[key] = mnhFile.variables[name_var_hydro[key]][0,:,:,:][:,i_min:i_max,j_min:j_max]*rho3D[:,:,:] # kg/kg of dry air
        contents[key][contents[key]==999.] = float('nan')
    # water vapour mixing ratio (kg/kg), used for the gas attenuation (it was read but not kept: qv was undefined)
    qv = np.array(mnhFile.variables[name_var_hydro['vv']][0,:,:,:][:,i_min:i_max,j_min:j_max], dtype=float)
    qv[qv==999.] = float('nan')
    return contents,qv



# Number concentration variables of the 2-moment species (current name, former name): LIMA CLIMA_WARM_NAMES and
# CLIMA_COLD_NAMES (snow, graupel and hail are 2-moment with NMOM_S, NMOM_G, NMOM_H = 2)
MESONH_CONCENTRATIONS = {'rr': ('CRAIN', 'CRAINT'), 'ii': ('CICE', 'CICET'), 'cc': ('CCLOUD', 'CCLOUDT'),
                         'ss': ('CSNOW', 'CSNOWT'), 'gg': ('CGRAUPEL', 'CGRAUPELT'), 'hh': ('CHAIL', 'CHAILT')}
# LIMA with several ice crystal habits (LCRYSTAL_SHAPE = T): one total mass RIT and one concentration per habit,
# CICE (habit 1) and these ones (CLIMA_SHAPE_NAMES); the mass of habit k is RIT * N_k / sum(N)
ICE_HABIT_CONCENTRATIONS = ('CICE2', 'CICE3', 'CICE4')


def ice_habit_warning(names: list[str]) -> str:
    return (f"\tMulti-habit LIMA run: the concentrations {', '.join(names)} are added to CICE (total number of "
            "ice crystals). /!\\ All the habits are computed with the pristine ice table of the scheme (plates): "
            "their own mass-size relation and shape are not taken into account")


def read_concentration(mnhFile:Dataset, names:tuple, rho3D:np.ndarray,
                       i_min:int, i_max:int, j_min:int, j_max:int) -> np.ndarray|None:
    """Number concentration (m-3) of the first variable of `names` found in the file, None if none is found.
    The variables in kg-1 (LIMA prognostic concentrations) are multiplied by the dry air density; the
    variables in m-3 (CIT of the 1-moment schemes) are kept."""
    for name in names:
        if name in mnhFile.variables:
            var = mnhFile.variables[name]
            field = np.array(var[0,:,:,:][:,i_min:i_max,j_min:j_max], dtype=float)
            field[field==999.] = float('nan')
            units = getattr(var, 'units', '').replace(' ', '')
            if 'kg-1' in units or 'kg^-1' in units or '/kg' in units:
                field *= rho3D
            elif units not in ('m-3', 'm^-3', '/m3'):
                print(f"\tWarning: unknown units '{units}' for {name}: taken as m-3")
            return field
    return None


def get_concentrations(mnhFile:Dataset,
                       hydrometeorMoments:dict[str,int],
                       hydrometeors:list,
                       temperature:np.ndarray,
                       rho3D:np.ndarray,
                       i_min:int, i_max:int,
                       j_min:int, j_max:int,):
    """Number concentrations (m-3), depending on the number of moments of each species (and not on the name
    of the scheme: LIMC is 2-moment for cloud water and rain only, its ice is 1-moment as in ICE3/ICJW):
    * 2-moment species: prognostic concentration (CCLOUD, CRAIN, CICE, CSNOW, CGRAUPEL, CHAIL), in kg-1 -> times
      the dry air density; pristine ice of a multi-habit LIMA run: sum of CICE, CICE2, CICE3, CICE4
    * 1-moment pristine ice: diagnosed concentration CIT (m-3), NaN if not in the file (then set by the option
      pristine_ice_concentration, see operadar/microphysics/ice_concentration.py)
    * other 1-moment species: not used (0)."""
    concentrations = {key: np.zeros(temperature.shape) for key in hydrometeors}
    for h in hydrometeors:
        if hydrometeorMoments.get(h, 1) == 2:
            names = MESONH_CONCENTRATIONS.get(h)
            field = None if names is None else read_concentration(mnhFile, names, rho3D, i_min, i_max, j_min, j_max)
            if field is None:
                raise KeyError(f"{h} is 2-moment but its concentration ({names}) is not in the file")
            if h == 'ii':
                habits = [name for name in ICE_HABIT_CONCENTRATIONS if name in mnhFile.variables]
                for name in habits:
                    field = field + read_concentration(mnhFile, (name,), rho3D, i_min, i_max, j_min, j_max)
                if habits:
                    print(ice_habit_warning(habits))
            concentrations[h] = field
        elif h == 'ii':
            field = read_concentration(mnhFile, ('CIT',), rho3D, i_min, i_max, j_min, j_max)
            if field is None:
                print("\tCIT not in the file: pristine ice concentration set by the option pristine_ice_concentration")
                field = np.full(temperature.shape, np.nan)
            concentrations[h] = field
    return concentrations
