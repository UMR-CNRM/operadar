#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.

import sys
import numpy as np
import xarray as xr
import pandas as pd
from pathlib import Path

from operadar.utils.resources import check_disk_space, disk_full_message
from operadar.radar.dielectric_factor import K2_OF_BAND



# Precision kept in the output files (unless full_precision_output = True): the values are rounded before the
# compression (netCDF4 quantization), which divides the size of the files by about 2.4. Errors are far below the
# uncertainty of the simulation (measured on the EarthCARE example: contents 0.5 %, T and Zh 0.004).
#   ('digits', n): n significant digits;  ('decimals', n): n digits after the decimal point
OUTPUT_PRECISION = {
    'Contents': ('digits', 3), 'Concentrations': ('digits', 3),
    'T': ('decimals', 2),
    'Zh': ('decimals', 2), 'Zh_att': ('decimals', 2),
    'Zdr': ('decimals', 3), 'Kdp': ('decimals', 3), 'Rhohv': ('decimals', 5),
    'Ah': ('decimals', 4), 'Av': ('decimals', 4),
}


def output_encoding(ds:xr.Dataset, full_precision:bool=False) -> dict:
    """NetCDF encoding of the output variables: zlib compression, and rounding to OUTPUT_PRECISION unless
    full_precision (integer variables, e.g. Alt, are never rounded)."""
    encoding = {}
    for var in ds.data_vars:
        enc = {"zlib": True, "complevel": 4, "shuffle": True}  # complevel 1-9: 4-5 is a good compromise
        if not full_precision and var in OUTPUT_PRECISION and ds[var].dtype.kind == 'f':
            kind, n = OUTPUT_PRECISION[var]
            if kind == 'digits':
                enc.update(significant_digits=n, quantize_mode='GranularBitRound')
            else:
                enc.update(least_significant_digit=n)
        encoding[var] = enc
    return encoding


def used_K2(config):
    """|K|^2 of the radar constant used for Zh (the radar_K2 option, or the conventional value of the band)."""
    K2 = getattr(config, 'radar_K2', None)
    if K2 is not None:
        return float(K2)
    return K2_OF_BAND.get(str(config.radar_band), 'conventional value of the band')



def global_attributes(config, horizontal_resolution) -> dict:
    """Global attributes of the output files: options of the simulation."""
    save_contents = getattr(config, 'save_contents', True)
    full_precision = getattr(config, 'full_precision_output', False)
    attributes = dict(horizontal_resolution = horizontal_resolution,
                      model = config.model,
                      microphysics = config.microphysics_scheme,
                      radar_band = config.radar_band,
                      # |K|^2 of the radar constant (radar_K2 = None: conventional value of the band)
                      radar_K2 = used_K2(config),
                      mixed_phase_type = config.mixed_phase_parametrization,
                      pristine_ice_concentration = str(getattr(config, 'pristine_ice_concentration', 'ICE3')),
                      radar_location = str(config.radarloc),
                      scattering_method = config.scattering_method,
                      # lookup tables: configuration = name of the table folder (David2026PhD, David2025AMT...)
                      tables_configuration = Path(str(config.path_tables)).name,
                      tables_path = str(config.path_tables),
                      sensitivity_threshold = str(getattr(config, 'sensitivity_threshold', True)),
                      output_precision = 'full (float32)' if full_precision else
                          'rounded: ' + ', '.join(f'{v} {n} {k}' for v, (k, n) in OUTPUT_PRECISION.items()),
                      contents_saved = str(save_contents),
                      # geometry of a vertically pointing radar (attenuation and sensitivity)
                      cnst_angle = float(config.cnst_angle) if getattr(config, 'cnst_angle', None) is not None else 'None',
                      radar_altitude = float(getattr(config, 'radar_altitude', 0.) or 0.),
                      compute_attenuation = str(getattr(config, 'compute_attenuation', False)),
                      Zmin_1km = str(getattr(config, 'Zmin_1km', None)),
                      )
    attributes.update({f'{key}_moment':value for key,value in config.hydrometeors_moments.items()})
    return attributes



def save_netcdf(X:np.ndarray,
                 Y:np.ndarray,
                 Z:np.ndarray,
                 lat:np.ndarray,
                 lon:np.ndarray,
                 datetime:pd.Timestamp|int,
                 dpolDict:dict[str,np.ndarray],
                 var2add:list,
                 contentsDict:dict[str,np.ndarray],
                 concentrationsDict:dict[str,np.ndarray],
                 temperature:np.ndarray,
                 outfile:Path,
                 config,
                 ) :
    """Save synthetic dual-polarization variables and other model fields (Arome or MesoNH) in a netcdf file.

    Args:
        X (np.ndarray): 1D grid horizontal coordinates
        Y (np.ndarray): 1D grid horizontal coordinates
        Z (np.ndarray): 3D altitude coordinates
        lat (np.ndarray): 2D latitude coordinates
        lon (np.ndarray): 2D longitude coordinates
        datetime (pd.Timestamp): date and time coordinate
        dpolDict (dict[np.ndarray]): dictionary containing the synthetic 3D radar fields
        var2add (list): list of the variables to add in the netcdf output file
        contentsDict (dict[np.ndarray]): dictionary containing the 3D model's content fields
        concentrationsDict (dict[np.ndarray]): dictionary containing the 3D model's concentration fields
        temperature (np.ndarray): 3D model's temperature field
        outfile (Path): output path
    """

    # Contents and concentrations dict formatting for dataset backup
    hydromet_list = list(contentsDict.keys())
    save_contents = getattr(config, 'save_contents', True)
    full_precision = getattr(config, 'full_precision_output', False)
    dataset_variables = dict(T = (["level","y","x"],temperature.astype('f4'), {"units": "°C"}),
                             Alt = (["level","y","x"],Z.astype('i4'), {"units": "m"}),
                             )
    if save_contents :
        contents = np.array([contentsDict[hydromet]*1000 for hydromet in hydromet_list]).astype('f4') # from kg/m3 to g/m3
        concentrations = np.array([concentrationsDict[hydromet] for hydromet in hydromet_list]).astype('f4')
        dataset_variables = dict(Contents = (["hydrometeor","level","y","x"],contents, {"units": "g/m3"}),
                                 Concentrations = (["hydrometeor","level","y","x"],concentrations, {"units": "m-3"}),
                                 **dataset_variables)
    dataset_variables = add_dualPol_variables(ds_variables=dataset_variables,
                                              dpolDict=dpolDict,
                                              dpolvar2add=config.dpol2add,
                                              ) 
    dataset_coordinates = dict(y = (["y"], Y.astype('i4')),
                               x = (["x"], X.astype('i4')),
                               level =(["level"], np.arange(Z.shape[0]).astype('i4')),
                               hydrometeor = (["hydrometeor"],hydromet_list),
                               time = (datetime),
                               )
    dataset_coordinates = add_lat_lon_coordinates(ds_coordinates=dataset_coordinates,
                                                  lat=lat,
                                                  lon=lon,
                                                  real_case=config.real_case,
                                                  )
    dataset_attributes = global_attributes(config, horizontal_resolution=int(Y[1]-Y[0]))
    ds=xr.Dataset(data_vars = dataset_variables,
                  coords = dataset_coordinates,
                  attrs=dataset_attributes,
                  )
    encoding = output_encoding(ds, full_precision=full_precision)

    check_disk_space(output_dir=outfile.parent, n_points=int(np.prod(temperature.shape)))
    try:
        ds.to_netcdf(
            outfile.with_suffix(".nc"),
            engine="netcdf4",
            format="NETCDF4",
            encoding=encoding,
        )
    except OSError as error:  # disk full, quota exceeded, no write permission
        outfile.with_suffix(".nc").unlink(missing_ok=True)  # an incomplete file would be skipped by the next run
        raise SystemExit(disk_full_message(error, outfile.with_suffix(".nc")))
    ds.close() ; del ds
    print("Model and dpol variables saved at :",outfile.with_suffix('.nc'))



def save_profiles_netcdf(profiles, dpolDict:dict[str,np.ndarray], outfile:Path, config):
    """Save the radar variables simulated along the vertical profiles of a MesoNH time series file
    (operadar/read/mesonh_profiles.py) in a netcdf file: variables (profiler, time, level), plus the contents,
    concentrations and temperature of the profiles, and the reflectivities simulated by MesoNH (Zh_MesoNH and
    Zh_att_MesoNH: variables RARE and RAREatt of the file) when they are in the file."""
    to_out = lambda field: np.transpose(field, (1, 2, 0)).astype('f4')   # (level, profiler, time) -> (profiler, time, level)
    dims = ["profiler", "time", "level"]
    hydromet_list = list(profiles.M.keys())
    save_contents = getattr(config, 'save_contents', True)
    full_precision = getattr(config, 'full_precision_output', False)
    variables = dict(T = (dims, to_out(profiles.Tc), {"units": "°C"}))
    if save_contents :
        variables['Contents'] = (["hydrometeor"]+dims, np.array([to_out(profiles.M[h]*1000) for h in hydromet_list]),
                                 {"units": "g/m3"})
        variables['Concentrations'] = (["hydrometeor"]+dims, np.array([to_out(profiles.Nc[h]) for h in hydromet_list]),
                                       {"units": "m-3"})
    units = {'Zh': 'dBZ', 'Zdr': 'dB', 'Kdp': '°/km', 'Rhohv': '1', 'Ah': 'dB/km', 'Av': 'dB/km', 'Zh_att': 'dBZ'}
    for var in config.dpol2add :
        variables[var] = (dims, to_out(dpolDict[var]), {"units": units[var]})
    for var, field in profiles.extra.items():
        if np.isfinite(field).any():
            variables[var] = (dims, to_out(field), {"units": "dBZ", "comment":
                              "reflectivity simulated by MesoNH along the profiles (variables RARE, RAREatt), "
                              "with the radar of the MesoNH configuration"})
    coordinates = dict(profiler = (["profiler"], profiles.names),
                       time = (["time"], profiles.times.values),
                       level = (["level"], np.arange(profiles.Tc.shape[0]).astype('i4')),
                       hydrometeor = (["hydrometeor"], hydromet_list),
                       lat = (["profiler"], profiles.lat.astype('f4')),
                       lon = (["profiler"], profiles.lon.astype('f4')),
                       # the altitude of the levels does not depend on time
                       Alt = (["profiler","level"], profiles.Alt[:, :, 0].T.astype('f4'), {"units": "m"}),
                       )
    attributes = global_attributes(config, horizontal_resolution='None (vertical profiles)')
    attributes['content'] = 'vertical profiles of a MesoNH time series file (group Profilers)'
    ds = xr.Dataset(data_vars=variables, coords=coordinates, attrs=attributes)
    check_disk_space(output_dir=outfile.parent, n_points=int(np.prod(profiles.Tc.shape)))
    try:
        ds.to_netcdf(outfile.with_suffix(".nc"), engine="netcdf4", format="NETCDF4",
                     encoding=output_encoding(ds, full_precision=full_precision))
    except OSError as error:
        outfile.with_suffix(".nc").unlink(missing_ok=True)
        raise SystemExit(disk_full_message(error, outfile.with_suffix(".nc")))
    ds.close()
    print("Profiles of the dpol variables saved at :", outfile.with_suffix('.nc'))



def create_tree_structure_outFiles(output_dir:Path):
    """Generate (if not existing yet) the tree structure to host output files."""
    if not output_dir.exists():
        try:
            output_dir.mkdir(exist_ok=True, parents=True)
            print ('Creating output tree structure :',output_dir)
        except:    
            print ('Error in creation of',output_dir) ; sys.exit()
    else:
        print ('Tree structure exists :',output_dir)



def add_dualPol_variables(ds_variables:dict,dpolDict:dict,dpolvar2add:list):
    units = {'Zh'    : {"units": "dBZ"  },
             'Zdr'   : {"units": "dB"   },
             'Kdp'   : {"units": "°/km" },
             'Rhohv' : {"units": "1"    },
             'Ah'    : {"units": "dB/km"},
             'Av'    : {"units": "dB/km"},
             'Zh_att': {"units": "dBZ"},
             }
    for var in dpolvar2add :
        ds_variables[var] = (["level","y","x"],dpolDict[var].astype('f4'), units[var])
    
    return ds_variables



def add_lat_lon_coordinates(ds_coordinates:dict,lat:np.ndarray,lon:np.ndarray,real_case:bool):
    if real_case :
        ds_coordinates['lon'] = (["y","x"], lon.astype('f4'))
        ds_coordinates['lat'] = (["y","x"], lat.astype('f4'))
    return ds_coordinates
