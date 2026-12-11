#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.

import os
import epygram
import pandas as pd
from pathlib import Path
from typing import Sequence
from netCDF4 import Dataset
from pandas import Timestamp



def format_temporal_variable(filePath:Path,
                             model_type:str,
                             real_case:bool,
                             )-> Timestamp | int:
    """Extract the temporal variable from an Arome or MesoNH file and format it if necessary."""

    if model_type=='Arome':
        epygram.init_env()
        epygram_file = epygram.formats.resource(filename=filePath, openmode = 'r', fmt = 'FA')
        date_time_file = epygram_file.validity.get()
        epygram_file.close()
        return Timestamp(date_time_file)
    elif model_type=='MesoNH' and real_case :
        return mesonh_date_time(filePath)
    elif model_type=='MesoNH' and not real_case :
        mnh_file = Dataset(filePath,'r')
        date_time_file = mnh_file.variables['time'][:]
        return date_time_file[0]



def mesonh_date_time(filePath:Path) -> Timestamp:
    """Date and time of a MesoNH file: variable time (with its units, 'seconds since ...'), or the validity of
    the field ZWS read with epygram for files without this variable."""
    from netCDF4 import num2date
    with Dataset(filePath, 'r') as mnh_file:
        if 'time' in mnh_file.variables and hasattr(mnh_file.variables['time'], 'units'):
            time = mnh_file.variables['time']
            value = num2date(time[:], time.units, getattr(time, 'calendar', 'standard'))[0]
            return Timestamp(str(value))
    epygram.init_env()
    epygram_file = epygram.formats.resource(filename=filePath, openmode = 'r',fmt='netCDFMNH')
    field = epygram_file.readfield('ZWS')
    date_time_file = field.validity.get()
    epygram_file.close()
    return Timestamp(date_time_file)



def get_lat_lon_from_subdomain(domain:Sequence[float])-> tuple[float,float,float,float]:
    """Get latitude/longitude minimum and maximun from a list of
    float [lonmin, lonmax, latmin, latmax]"""
    lon_min = domain[0] ; lon_max = domain[1]
    lat_min = domain[2] ; lat_max = domain[3]
    
    return lon_min, lon_max, lat_min, lat_max



def define_output_path(out_dir_path:str,
                       model:str,
                       scheme:str,
                       radar_band:str,
                       temporal_variable:Timestamp|int):
    """Define output path depending on the temporal variable type."""

    if type(temporal_variable) is pd.Timestamp :
        outName = f"dpolvar_{model}_{scheme}_{radar_band}band_{temporal_variable.strftime('%Y%m%d_%H%M')}"
    else :
        outName = f"dpolvar_{model}_{scheme}_{radar_band}band_{int(temporal_variable)}"
    return Path(os.path.join(out_dir_path,outName))



def define_profiles_output_path(out_dir_path:str, model:str, scheme:str, radar_band:str, times) -> Path:
    """Output path of the vertical profiles of a time series file: first and last times of the file."""
    period = f"{times[0].strftime('%Y%m%d_%H%M')}-{times[-1].strftime('%Y%m%d_%H%M')}"
    return Path(os.path.join(out_dir_path, f"dpolvar_{model}_{scheme}_{radar_band}band_profiles_{period}"))
