#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""
Created on Thu Apr 26 13:17:47 2018
@author: augrosc & davidcl
"""

# External modules
import os
import time as tm
import numpy as np
from sys import exit
from pathlib import Path
from dataclasses import dataclass
from typing import List, Union, Optional, Dict

# 0PERADAR modules
from operadar.read.model import read_model_file
from operadar.utils.masking import mask_precipitations
from operadar.radar.geometry import compute_radar_geometry
from operadar.radar.sensitivity import apply_sensitivity_threshold, vertical_range
from operadar.save.append_dpolvar import append_in_input_file
from operadar.microphysics.mixed_phase import compute_mixed_phase
from operadar.microphysics.ice_concentration import check_option, set_pristine_ice_concentration
from operadar.radar.dualpol_variables import compute_dualpol_variables
from operadar.radar.attenuation import compute_extinction, table_wavelength_m
from operadar.radar.attenuation import compute_attenuated_zh_3D
from operadar.read.lookup_tables import check_moments, read_and_extract_tables_content
from operadar.utils.make_links import link_keys_with_available_hydrometeors
from operadar.save.save_dpolvar import create_tree_structure_outFiles, save_netcdf, save_profiles_netcdf
from operadar.read.mesonh_profiles import is_profiles_file, read_mesonh_profiles
from operadar.utils.formats_data import format_temporal_variable, define_output_path, define_profiles_output_path



@dataclass
class Config:
    input_filePath: str
    output_filePath: str
    path_tables: str
    model: str
    real_case: bool
    microphysics_scheme: str
    hydrometeors_moments: Dict[str, int]
    cloud_water_over: str
    subDomain: Optional[List[Union[float,int]]]
    mixed_phase_parametrization: str
    save_netcdf_single_hydrometeor: bool
    dpol2add: List[str]
    scattering_method: str
    radar_band: str
    distmax_rad: float
    radarloc: Optional[str]
    cnst_angle: float
    # Optional (older configuration files do not have them)
    compute_attenuation: bool = False
    radar_altitude: float = 0.
    sensitivity_threshold: bool = True
    Zmin_1km: Optional[float] = None
    full_precision_output: bool = False
    save_contents: bool = True
    snow_psd: Optional[str] = None
    radar_K2: Optional[float] = None
    pristine_ice_concentration: Union[str, float] = 'ICE3'



def load_config_instance(config_file) -> Config:
    print('user file config',config_file)
    return Config(**{key: val for key,val in vars(config_file).items() if not key.startswith("__") and not callable(val)})



def update_config_with_overrides(config, **overrides):
    for key, value in overrides.items():
        if value is not None and hasattr(config, key):
            setattr(config, key, value)



def operadar(filename: str,
             configuration:str,
             read_tables: bool=True,
             in_dir_path=None,
             out_dir_path=None,
             tables_path=None,
             modelname=None,
             real_case=None,
             microphysics_scheme=None,
             hydrometeorMoments=None,
             cloud_water_over=None,
             subDomain=None,
             mixed_phase_parametrization=None,
             save_netcdf_single_hydrometeor=None,
             dpol2add=None,
             scattering_method=None,
             compute_attenuation=None,
             radar_altitude=None,
             radar_band=None,
             distmax_rad=None,
             radarloc=None,
             cnst_angle=None,
             tables_content:dict={},
             get_more_details=False,
             append_in_file=False,
             ) -> tuple[bool,dict]:
    """Radar forward operator main function. 

    Args:
        filename (str): Only the name of the file.
        modelname (str): Defaults to cf.model.
        read_tables (bool, optional): Option to save computing time within a loop.
                Needs to be set to True at least for the first iteration.
                Defaults to True.
        in_dir_path (str, optional): Path where the input files are stored.
                Defaults to cf.input_filePath.
        out_dir_path (str, optional): Path to store the output files.
                Defaults to cf.outPath.
        tables_path (str, optional) : Path where the lookup tables are stored.
        microphysics_scheme (str, optional): name of the microphysics scheme.
                Defaults to cf.micro_scheme.
        hydrometeorMoments (dict of form {str : int}), optional): dict containing the number of moments
                for each hydrometeor of the microphysics scheme.
                Defaults to cf.hydrometeors_moments
        compute_attenuation (bool, optional) : Defaults to cf.compute_attenuation
        radar_altitude (float, optional): Defaults to cf.radar_altitude
        radar_band (str, optional): Defaults to cf.radar_band
        radarloc (str | list | None) : location of the radar for simulation.
                Either 'center' (i.e. center of the grid) or a [lat_radar,lon_radar]
                coordinate or None. Defaults to cf.radarloc.
        distmax_rad (float): Maximum radius of the radar data to compute pseudo-observations.
                DEfaults to cf.distmax_rad.
        tables_content (dict, optional): dictionary containing the tables parameters and required columns.
                Defaults to {}.
        mixed_phase_parametrization (str, optional): Defaults to cf.MixedPhase.
        subDomain (list[float] | None, optional): Defaults to cf.subDomain.
        get_more_details (bool): Defaults to False.
        append_in_file (bool): Defaults to False.

    Returns:
        read_tables (bool): to update the boolean during a loop
        tables_content (dict) : to keep in memory the tables parameters and values throughout multiple iterations over the same radar band
        
    """
    begin_program_timer = tm.time()
    
    #Load the configuration based on the config file or the given arguments
    conf = load_config_instance(config_file=configuration)
    update_config_with_overrides(conf,
                                 input_filePath=in_dir_path, output_filePath=out_dir_path, path_tables=tables_path,
                                 model=modelname, real_case=real_case, microphysics_scheme=microphysics_scheme,
                                 hydrometeors_moments=hydrometeorMoments, cloud_water_over=cloud_water_over,
                                 subDomain=subDomain, mixed_phase_parametrization=mixed_phase_parametrization,
                                 save_netcdf_single_hydrometeor=save_netcdf_single_hydrometeor, 
                                 dpol2add=dpol2add, scattering_method=scattering_method,
                                 compute_attenuation=compute_attenuation,
                                 radar_altitude=radar_altitude, radar_band=radar_band,
                                 distmax_rad=distmax_rad, radarloc=radarloc,
                                 cnst_angle=cnst_angle)
    check_option(conf.pristine_ice_concentration)
    check_moments(conf.hydrometeors_moments, conf.microphysics_scheme, conf.snow_psd)
    
    if append_in_file and subDomain != None :
        print('Cannot reinject a subdomain into the original input file. Please, set subDomaine = None to continue.')
        exit()
    
    # Create or check tree structure of the output directory path
    create_tree_structure_outFiles(output_dir=Path(conf.output_filePath))
    input_file_path = Path(os.path.join(conf.input_filePath,filename))
    # MesoNH time series file (.000.nc): radar variables along the vertical profiles, for the whole period
    if conf.model == 'MesoNH' and is_profiles_file(input_file_path):
        return operadar_profiles(conf=conf, input_file_path=input_file_path, read_tables=read_tables,
                                 tables_content=tables_content, verbose=get_more_details,
                                 append_in_file=append_in_file, begin_timer=begin_program_timer)
    # MesoNH 3D file: stop at once with the list of the missing variables, if any
    if conf.model == 'MesoNH':
        from netCDF4 import Dataset
        from operadar.read.with_netCDF4 import check_mesonh_variables
        with Dataset(input_file_path) as mnh_file:
            check_mesonh_variables(mnh_file, hydrometeorMoments=conf.hydrometeors_moments, real_case=conf.real_case,
                                   filePath=input_file_path)
    # Format temporal variable and output file name
    temporal_variable = format_temporal_variable(filePath=input_file_path,
                                                 model_type=conf.model,
						                         real_case=conf.real_case,
                                                 )
    outFilePath = define_output_path(out_dir_path=conf.output_filePath,
                                     model=conf.model,
                                     scheme=conf.microphysics_scheme,
                                     radar_band=conf.radar_band,
                                     temporal_variable=temporal_variable,
                                     ) 
    if not outFilePath.with_suffix('.nc').exists() or append_in_file :
        
        # Read lookup tables
        if read_tables :
            hydromet_list = link_keys_with_available_hydrometeors(hydrometeorMoments=conf.hydrometeors_moments,
                                                                  datatype='tables',
                                                                  )
            tables_content, parameters_to_retrieve, columns_to_retrieve = read_and_extract_tables_content(band=conf.radar_band,
                                                             scheme=conf.microphysics_scheme,
                                                             moments=conf.hydrometeors_moments,
                                                             path_table=conf.path_tables,
                                                             dpol2add=conf.dpol2add,
                                                             hydrometeors=hydromet_list,
                                                             cloud_water_over=conf.cloud_water_over,
                                                             verbose=get_more_details,
                                                             snow_psd=conf.snow_psd,
                                                            )
        # Read model variables
        [X, Y, Alt, lon, lat, M, Nc, Tc, p, qv] = read_model_file(filePath=input_file_path,
                                                           modelname=conf.model,
                                                           micro_scheme=conf.microphysics_scheme,
                                                           real_case=conf.real_case,
                                                           domain=conf.subDomain,
                                                           hydrometeorMoments=conf.hydrometeors_moments,
                                                           verbose=get_more_details,
                                                           )
        Nc = set_pristine_ice_concentration(Nc, Tc, conf.hydrometeors_moments, conf.pristine_ice_concentration)
        # Compute radar geometry
        mask_dist_max, elevations, slant_range = compute_radar_geometry(X=X, Y=Y, Z=Alt, Tc=Tc,
                                                           elev_max=tables_content['ELEVmax']["rr"],
                                                           model=conf.model,
                                                           cnst_angle=conf.cnst_angle,
                                                           distmax_rad=conf.distmax_rad,
                                                           radarloc=conf.radarloc,
                                                           )
        # Mask precipitations
        mask_precip = mask_precipitations(contents=M,
                                          expMmin=tables_content['expMmin']["rr"],
                                          hydrometeors_moments=conf.hydrometeors_moments,
                                          )
        # Combine masks
        partial_mask = (mask_precip & mask_dist_max)
        
        # Compute mixed phase parametrization
        [M, Nc,Fw] = compute_mixed_phase(contents=M,
                                         concentrations=Nc,
                                         hydrometeorMoments=conf.hydrometeors_moments,
                                         expMmin=tables_content['expMmin']["rr"],
                                         parametrization=conf.mixed_phase_parametrization,
                                         temperature=Tc,
                                         ) 
        # Compute dual-pol radar variables
        dpolDict = compute_dualpol_variables(temperature=Tc,
                                             mask_precip_dist=partial_mask,
                                             elev=elevations,
                                             Fw=Fw,
                                             contents=M,
                                             concentrations=Nc,
                                             tables_dict=tables_content,
                                             columns_to_retrieve=columns_to_retrieve,
                                             X=X, Y=Y, Z=Alt,
                                             lat=lat, lon=lon,
                                             date_time=temporal_variable,
                                             output_file_path=outFilePath,
                                             append_in_fa=append_in_file,
                                             config=conf,
                                             )
        
        # Attenuation for vertical pointing radar (ground radar or aircraft radar)
        if (conf.compute_attenuation==True):
            kext=compute_extinction(temperatureC=Tc,
                                    pressure=p,
                                    qv=qv,
                                    radar_lam=table_wavelength_m(tables_content),
                                    ah=dpolDict['Ah'])
            
            zh_att=compute_attenuated_zh_3D(kext=kext,
                                            model_altitude=Alt,
                                            zh=dpolDict['Zh'],                                            
                                            radar_altitude=conf.radar_altitude)
            dpolDict['Zh_att']=zh_att
            
        # Radar sensitivity: no variable where Zh is below the minimum detectable reflectivity
        if getattr(conf, 'sensitivity_threshold', True):
            if slant_range is None and conf.cnst_angle == 90:
                slant_range = vertical_range(Alt, getattr(conf, 'radar_altitude', 0.), Tc.shape)
            dpolDict = apply_sensitivity_threshold(dpolDict, band=conf.radar_band,
                                                   zmin_1km=getattr(conf, 'Zmin_1km', None),
                                                   slant_range=slant_range)
        del slant_range

        # Saving file or reinjecting fields into the input file
        var2add=conf.dpol2add
        if (conf.compute_attenuation==True):
            var2add+=['Zh_att']

        if append_in_file :
            del M, Nc, Fw, Alt, lat, lon, Tc, elevations

            append_in_input_file(complete_input_path=input_file_path,
                                 dpolVar=dpolDict,
                                 var2add=var2add,
                                 )
        else :
            save_netcdf(X=X, Y=Y, Z=Alt, lat=lat, lon=lon, datetime=temporal_variable,
                        dpolDict=dpolDict, var2add=var2add, contentsDict=M, concentrationsDict=Nc,
                        temperature=Tc, outfile=outFilePath, config=conf,
                        )
        # For multiple iterations over different time but with the same settings, save time by
        # not reading again lookup tables and lat/lon fields (if available)
        read_tables = False
        elapsed_time = tm.time() - begin_program_timer
        print("Elapsed time :",int(elapsed_time//60),"minutes",int(elapsed_time%60),"seconds")
        print("-----------------------------------------------------------------------------")
        return read_tables, tables_content
    
    else :
        read_tables = True
        print("File exists at :",outFilePath.with_suffix('.nc'))
        print("-----------------------------------------------------------------------------")
        return read_tables, dict()




def read_tables_of_configuration(conf:Config, verbose:bool) -> tuple[dict, list, list]:
    """Read the lookup tables of the hydrometeors of the configuration."""
    hydromet_list = link_keys_with_available_hydrometeors(hydrometeorMoments=conf.hydrometeors_moments,
                                                          datatype='tables')
    return read_and_extract_tables_content(band=conf.radar_band, scheme=conf.microphysics_scheme,
                                           moments=conf.hydrometeors_moments, path_table=conf.path_tables,
                                           dpol2add=conf.dpol2add, hydrometeors=hydromet_list,
                                           cloud_water_over=conf.cloud_water_over, verbose=verbose,
                                           snow_psd=conf.snow_psd)



def operadar_profiles(conf:Config, input_file_path:Path, read_tables:bool, tables_content:dict, verbose:bool,
                      append_in_file:bool, begin_timer:float) -> tuple[bool,dict]:
    """Radar variables along the vertical profiles of a MesoNH time series file (group Profilers of the .000.nc
    file), at every time of the file: one output file with the variables (profiler, time, level).

    The radar looks along a constant direction at each point of the profiles (cnst_angle: 90 for a vertically
    pointing radar, 0 for a horizontal beam); radarloc and subDomain are not used. With cnst_angle = 90 the
    sensitivity threshold and the attenuation use the range from radar_altitude."""
    if append_in_file:
        exit('--append is not possible with a MesoNH time series file (vertical profiles): run without --append.')
    for option, unused in (('subDomain', conf.subDomain), ('radarloc', conf.radarloc)):
        if unused is not None:
            print(f"\t{option} = {unused} is not used for vertical profiles (all the profilers of the file are simulated)")
    if conf.save_netcdf_single_hydrometeor:
        print("\tsave_netcdf_single_hydrometeor is not available for vertical profiles: set to False")
        conf.save_netcdf_single_hydrometeor = False

    print("Reading model variables"); deb = tm.time()
    from operadar.read.with_netCDF4 import explain_compression_errors
    with explain_compression_errors(input_file_path):
        profiles = read_mesonh_profiles(filePath=input_file_path, hydrometeorMoments=conf.hydrometeors_moments,
                                        verbose=verbose)
    set_pristine_ice_concentration(profiles.Nc, profiles.Tc, conf.hydrometeors_moments,
                                   conf.pristine_ice_concentration)
    print("\t--> Done in", round(tm.time() - deb, 2), "seconds")
    outFilePath = define_profiles_output_path(out_dir_path=conf.output_filePath, model=conf.model,
                                              scheme=conf.microphysics_scheme, radar_band=conf.radar_band,
                                              times=profiles.times)
    if outFilePath.with_suffix('.nc').exists():
        print("File exists at :", outFilePath.with_suffix('.nc'))
        print("-----------------------------------------------------------------------------")
        return True, dict()

    # one file holds the whole period: the tables are read for each file
    tables_content, _, columns_to_retrieve = read_tables_of_configuration(conf, verbose)

    shape = profiles.Tc.shape
    elevations = np.full(shape, float(conf.cnst_angle))
    mask_precip = mask_precipitations(contents=profiles.M, expMmin=tables_content['expMmin']["rr"],
                                      hydrometeors_moments=conf.hydrometeors_moments)
    M, Nc, Fw = compute_mixed_phase(contents=profiles.M, concentrations=profiles.Nc,
                                    hydrometeorMoments=conf.hydrometeors_moments,
                                    expMmin=tables_content['expMmin']["rr"],
                                    parametrization=conf.mixed_phase_parametrization,
                                    temperature=profiles.Tc)
    dpolDict = compute_dualpol_variables(temperature=profiles.Tc, mask_precip_dist=mask_precip, elev=elevations,
                                         Fw=Fw, contents=M, concentrations=Nc, tables_dict=tables_content,
                                         columns_to_retrieve=columns_to_retrieve,
                                         X=None, Y=None, Z=profiles.Alt, lat=None, lon=None,
                                         date_time=profiles.times[0], output_file_path=outFilePath,
                                         append_in_fa=False, config=conf)
    if conf.compute_attenuation:
        kext = compute_extinction(temperatureC=profiles.Tc, pressure=profiles.p, qv=profiles.qv,
                                  radar_lam=table_wavelength_m(tables_content), ah=dpolDict['Ah'])
        dpolDict['Zh_att'] = compute_attenuated_zh_3D(kext=kext, model_altitude=profiles.Alt, zh=dpolDict['Zh'],
                                                      radar_altitude=conf.radar_altitude)
        if 'Zh_att' not in conf.dpol2add:
            conf.dpol2add = conf.dpol2add + ['Zh_att']
    if getattr(conf, 'sensitivity_threshold', True):
        slant_range = vertical_range(profiles.Alt, conf.radar_altitude, shape) if conf.cnst_angle == 90 else None
        dpolDict = apply_sensitivity_threshold(dpolDict, band=conf.radar_band,
                                               zmin_1km=getattr(conf, 'Zmin_1km', None), slant_range=slant_range)
    profiles.M, profiles.Nc = M, Nc
    save_profiles_netcdf(profiles=profiles, dpolDict=dpolDict, outfile=outFilePath, config=conf)
    elapsed_time = tm.time() - begin_timer
    print("Elapsed time :", int(elapsed_time//60), "minutes", int(elapsed_time%60), "seconds")
    print("-----------------------------------------------------------------------------")
    return False, tables_content
