#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""
Created on Tue Apr 11 09:55:15 2023

@author: augros & davidcl
"""

import time as tm
import numpy as np
from pathlib import Path
from netCDF4 import Dataset
from typing import Sequence

import operadar.read.with_netCDF4 as readnc
from operadar.utils.make_links import link_keys_with_available_hydrometeors, link_varname_with_mesonh_name
from operadar.utils.resources import check_memory



def read_mesonh(filePath:Path,
                micro:str,
                subDomain:Sequence[int]|Sequence[float]|None,
                hydrometeorMoments: dict[str,int],real_case: bool,verbose:bool,
               )-> tuple[np.ndarray,
                         np.ndarray,
                         np.ndarray,
                         np.ndarray,
                         np.ndarray,
                         dict[str,np.ndarray],
                         dict[str,np.ndarray],
                         np.ndarray,
                         np.ndarray,
                         np.ndarray,
                         ]:
    """Read and extract data from an MesoNH.nc file

    Args:
        filePath (str): input file path.
        micro (str): microphysics scheme.
        subDomain (list[float] | None): either a list of 4 float or None.
        hydrometeorMoments (dict[int]): dictionary of form {'hydrometeor key':number of moments}.
        real_case (bool): if False, consider it is an idealized case.
        verbose (bool): show more messages to the user.

    Returns:
        X (ndarray): 1D horizontal coordinates in m
        Y (ndarray): 1D horizontal coordinates in m
        Z (ndarray): 3D array of altitude values for each model level
        LON (ndarray): 2D array of longitude coordinates
        LAT (ndarray): 2D array of latitude coordinates
        M (dict[ndarray]): dictionary of 3D contents for each hydrometeor 
        Nc (dict[ndarray]): dictionary of 3D number concentrations for each hydrometeor
        Tc (ndarray) : 3D temperature in Celsius
        p (ndarray): 3D pressure (Pa)
        qv (ndarray): 3D specific humidity (kg/kg)
    """

    print("\tMesoNH .nc file:",filePath)
    if verbose : deb=tm.time()
    mnh_file = Dataset(filePath,'r')
    if verbose : print('\t\tLoaded file in',round(tm.time()-deb,3),'seconds'); deb=tm.time()
    
    readnc.check_mesonh_variables(mnh_file, hydrometeorMoments=hydrometeorMoments, real_case=real_case,
                                  filePath=filePath)
    
    if subDomain != None :
        i_min, i_max, j_min, j_max = readnc.get_subdomain_indices(mnhFile=mnh_file,
                                                           subDomain=subDomain,
                                                           real_case=real_case,
                                                           )
        if verbose : print('\t\tSubdomain indices extracted.'); deb=tm.time()
    else:
        i_min, i_max, j_min, j_max = 0, None, 0, None  # None: up to the last point ([0:-1] dropped it)
        if verbose : print('\t\tNo subdomain provided, will use all the points.'); deb=tm.time()

    X, Y, Z, LAT, LON = readnc.get_geometry(mnhFile=mnh_file,
                                     real_case=real_case,
                                     i_min=i_min, i_max=i_max,
                                     j_min=j_min, j_max=j_max,
                                     filePath=filePath,
                                     )    
    if verbose : print('\t\tGot geometry in',round(tm.time()-deb,6),'seconds');deb=tm.time()

    # Stop with a clear message before reading the 3D fields if the (sub)domain does not fit in memory
    check_memory(nx=Z.shape[2], ny=Z.shape[1], n_levels=Z.shape[0],
                 n_hydrometeors=len(link_keys_with_available_hydrometeors(hydrometeorMoments=hydrometeorMoments,
                                                                          datatype='model')),
                 horizontal_resolution=float(X[1]-X[0]) if len(X) > 1 else None)
    
    p, Tc, rho3D = readnc.get_pressure_temperature_density(mnhFile=mnh_file,
                                            i_min=i_min, i_max=i_max,
                                            j_min=j_min, j_max=j_max,
                                            )
    if verbose : print('\t\tGot pressure, temperature and dry air density in',round(tm.time()-deb,6),'seconds');deb=tm.time()
    
    hydromet_list = link_keys_with_available_hydrometeors(hydrometeorMoments=hydrometeorMoments, datatype='model')
    name_hydro = link_varname_with_mesonh_name()
    
    M, qv = readnc.get_contents(mnhFile=mnh_file, hydrometeors=hydromet_list,
                     name_var_hydro=name_hydro, temperature=Tc, rho3D=rho3D,
                     i_min=i_min, i_max=i_max,
                     j_min=j_min, j_max=j_max,
                     )
    if verbose : print('\t\tGot 3D contents in',round(tm.time()-deb,6),'seconds');deb=tm.time()
    
    Nc = readnc.get_concentrations(mnhFile=mnh_file, hydrometeorMoments=hydrometeorMoments,
                            hydrometeors=hydromet_list, temperature=Tc, rho3D=rho3D,
                            i_min=i_min, i_max=i_max,
                            j_min=j_min, j_max=j_max,
                            )
    if verbose : print('\t\tGot 3D number concentrations in',round(tm.time()-deb,6),'seconds');deb=tm.time()

    return X, Y, Z, LON, LAT, M, Nc, Tc, p, qv
