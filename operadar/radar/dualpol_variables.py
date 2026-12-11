#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.

import math
import time as tm
import numpy as np
from pathlib import Path
from pandas import Timestamp
from typing import List

from operadar.utils.formats_data import Fw_or_Nc
from operadar.save.save_dpolvar import save_netcdf
from operadar.utils.masking import mask_hydrometeor
from operadar.utils.make_links import link_keys_with_available_hydrometeors
from operadar.read.interpolate_tables import hypercube_interpolation
from operadar.radar.dielectric_factor import radar_constant


def compute_dualpol_variables(temperature: np.ndarray,
                              mask_precip_dist: np.ndarray,
                              elev: np.ndarray,
                              Fw: np.ndarray,
                              contents: dict[str, np.ndarray],
                              concentrations: dict[str, np.ndarray],
                              tables_dict: dict,
                              columns_to_retrieve: List[str],
                              X: np.ndarray,
                              Y: np.ndarray,
                              Z: np.ndarray,
                              lon: np.ndarray,
                              lat: np.ndarray,
                              date_time: Timestamp,
                              output_file_path: Path,
                              append_in_fa: bool,
                              config,
                              ) -> dict[str, np.ndarray]:
    """Compute synthetic radar dual-polarimetrization variables
    for a given wavelength, microphysics, and mixed phase parametrization.

    Args:
        temperature (np.ndarray): 3D array.
        mask_precip_dist (np.ndarray): 3D array of bool.
        elev (np.ndarray): 3D array.
        Fw (np.ndarray): 3D array.
        contents (dict[np.ndarray]): dict of 3D array (one per hydrometeor).
        concentrations (dict[np.ndarray]): dict of 3D array (one per hydrom.)
        tables_dict (dict): dict containing the tables parameters
                            and required columns.
        columns_to_retrieve: List[str]
        hydrometeorMoments (dict of form {str : int})): dict containing the
        number of moments for each hydrometeor of the microphysics scheme.
        X (np.ndarray): 1D array of horizontal grid coordinates.
        Y (np.ndarray): 1D array of horizontal grid coordinates.
        Z (np.ndarray): vertical coordinates.
        lon (np.ndarray): 2D array.
        lat (np.ndarray): 2D array.
        date_time (Timestamp): temporal variable.
        output_file_path (Path): out file path.
        append_in_fa (bool): if True, delete contents and concentrations field
        when used in the calculation of the dpol variables to save space.

    Returns:
        dict[np.ndarray]: dictionary containing all the dual-polarimetrization
        fields.
    """
    hydrometeors = link_keys_with_available_hydrometeors(
                                hydrometeorMoments=config.hydrometeors_moments,
                                datatype='tables'
                                                         )
    print("Computation of",config.dpol2add,"for :") ; deb_timer = tm.time()
    
    initialize_dict = 0
    mask_any = np.zeros(temperature.shape, dtype=bool)
    
    for h in hydrometeors:
        print('\t- hydrometeor :', h)
    
        mask_content = mask_hydrometeor(content=contents[h],
                                        expMmin=tables_dict['expMmin'][h])
        mask_tot = mask_precip_dist & mask_content
    
        dpolDict = compute_scatcoeffs_single_hydrometeor(
            hydrometeor=h,
            dpol2add=config.dpol2add,
            mask_tot=mask_tot,
            Tc=temperature,
            el=elev,
            Fw=Fw,
            content_h=contents[h],
            concentration_h=concentrations[h],
            tables_dict=tables_dict,
            columns_to_retrieve=columns_to_retrieve,
            hydrometeorMoments=config.hydrometeors_moments,
            micro=config.microphysics_scheme,
            K2=getattr(config, 'radar_K2', None),
        )

        if initialize_dict == 0:
            fields2sum = {var: np.zeros(temperature.shape) for var in dpolDict.keys()}
            initialize_dict = 1
    
        mask_any |= mask_tot
        
        # Sum of the contribution of all hydrometeor species
        for var in dpolDict.keys():
            fields2sum[var][mask_tot]+=dpolDict[var]
        
        # If saving single type, compute final polarimetric values
        if config.save_netcdf_single_hydrometeor :
            dpol_h = {var:np.zeros(temperature.shape) for var in dpolDict.keys()}
            for var in dpolDict.keys():
                dpol_h[var][mask_tot]=dpolDict[var]
                dpol_h[var][~mask_tot]= np.nan
            dpol_h = compute_dpol_var(dpolDict=dpol_h,dpol2add=config.dpol2add)
            
            parent_directory = output_file_path.parent
            new_filename=Path(f"{output_file_path.stem}_{h}")
            path_single_netcdf = parent_directory.joinpath(new_filename)
            save_netcdf(X=X, Y=Y, Z=Z,
                        lat=lat, lon=lon,
                        datetime=date_time,
                        dpolDict=dpol_h,
                        var2add=config.dpol2add,
                        contentsDict={h:contents[h]},
                        concentrationsDict={h:concentrations[h]},
                        temperature=temperature,
                        outfile=path_single_netcdf,
                        config=config,
                        )
                 
            del dpol_h   
        del dpolDict
        if append_in_fa : del concentrations[h],contents[h]
        
    for var in fields2sum.keys():
        fields2sum[var][~mask_any] = np.nan 
        
    # Dpol var calculation over the sum of scatering coefficients and linear Z
    fields2sum = compute_dpol_var(dpolDict=fields2sum,dpol2add=config.dpol2add)
    
    print("\t--> Done in",round(tm.time() - deb_timer,2),"seconds")    
    return fields2sum  



def compute_scatcoeffs_single_hydrometeor(hydrometeor:str,
                                          dpol2add:list,
                                          Tc:np.ndarray,
                                          el:np.ndarray,
                                          Fw:np.ndarray,
                                          content_h:np.ndarray,
                                          mask_tot:np.ndarray,
                                          concentration_h:np.ndarray,
                                          tables_dict:dict,
                                          columns_to_retrieve:List[str],
                                          hydrometeorMoments:dict[str,int],
                                          micro:str,
                                          K2:float=None,
                                        ) -> dict[str,np.ndarray]:
    """Compute radar scattering coefficients for a single hydrometeor class."""

    elev_temp=el[mask_tot]
    Tc_temp=Tc[mask_tot]
    Fw_temp=Fw[mask_tot]
    content_temp=content_h[mask_tot]
    concentration_temp=concentration_h[mask_tot]
    
    if tables_dict['layout'][hydrometeor] == 'per_particle':
        # 2-moment tables since 12/2026: coefficients of one particle per m3 on (Tc, ELEV, Fw, M/N), times N
        fields3D_from_table = per_particle_interpolation(tables_dict, hydrometeor, elev_temp, Tc_temp, Fw_temp,
                                                         content_temp, concentration_temp, columns_to_retrieve)
    else:
        # Define P3 : Nc (2 moments) or Fw (1 moment)
        field_temp, colName = Fw_or_Nc(momentsDict=hydrometeorMoments,
                                       hydrometeor=hydrometeor,
                                       concentration=concentration_temp,
                                       Fw=Fw_temp,
                                       micro=micro,
                                       )
        # Estimate for each grid point the scattering coefficients values based on the lookup tables
        # (return a dict containing 3D fields of scattering coefficients)
        fields3D_from_table = hypercube_interpolation(tableDict=tables_dict,
                                                      hydrometeor=hydrometeor,
                                                      colName=colName,
                                                      elev=elev_temp,
                                                      T=Tc_temp,
                                                      P3=field_temp,
                                                      content=content_temp,
                                                      columns_to_retrieve=columns_to_retrieve,
                                                     )
    # Compute dualpol variables from scattering coefficients
    dpolDict_h = dpol_var_from_scatcoefs(wavelength=tables_dict['LAM'][hydrometeor],
                                         interpolated_from_table=fields3D_from_table,
                                         dpol2add=dpol2add,K2=K2,
                                         )
    del fields3D_from_table
    del elev_temp, Tc_temp, content_temp, Fw_temp, concentration_temp
    
    return dpolDict_h



def per_particle_interpolation(tables_dict: dict, hydrometeor: str, elev: np.ndarray, Tc: np.ndarray,
                               Fw: np.ndarray, content: np.ndarray, concentration: np.ndarray,
                               columns_to_retrieve: List[str]) -> dict[str, np.ndarray]:
    """Coefficients of a 2-moment species from a table of layout per_particle: coefficients of one particle per
    m3 interpolated at (Tc, ELEV, Fw, mean mass M/N), multiplied by the concentration N (m-3). The coefficients
    are 0 where N is not positive (no particle: the mean mass is not defined)."""
    ok = concentration > 0
    mean_mass = np.where(ok, content / np.where(ok, concentration, 1.), 0.)
    coefs = hypercube_interpolation(tableDict=tables_dict, hydrometeor=hydrometeor, colName='Fw', elev=elev,
                                    T=Tc, P3=Fw, content=mean_mass, columns_to_retrieve=columns_to_retrieve,
                                    content_axis='expMmean')
    n = np.where(ok, concentration, 0.)
    if (~ok).any():
        print(f"\t\t/!\\ {hydrometeor}: {(~ok).sum()} points with a content but no concentration (not computed)")
    return {c: v * n for c, v in coefs.items()}



def dpol_var_from_scatcoefs(wavelength:float,
                            interpolated_from_table:dict,
                            dpol2add:list,
                            K2:float=None,
                            ) -> dict[str,np.ndarray]:
    """Compute linear polarimetric variables. wavelength in mm; K2: |K|^2 of the radar constant
    (None: conventional value of the radar band, see radar/dielectric_factor.py)."""
    temp_dict = {}
    radar_cnst = radar_constant(wavelength_mm=wavelength, K2=K2)
    if "Zh" in dpol2add or "Zdr" in dpol2add :
        temp_dict["Zhhlin"]= radar_cnst*interpolated_from_table['sighh']
    if "Zdr" in dpol2add :
        temp_dict["Zvvlin"]= radar_cnst*interpolated_from_table['sigvv']
    if "Kdp" in dpol2add :
        temp_dict["Kdp"] = interpolated_from_table['kdp']
    if "Rhohv" in dpol2add :
        # The covariance <Shh Svv*> (REdeltaco + i IMdeltaco) and the cross sections add up over the species:
        # rhohv of the mixture = 4 pi |sum delta| / sqrt(sum sighh * sum sigvv) (computed in compute_dpol_var).
        # Summing |delta|^2 and sighh*sigvv species by species ignored the decorrelation between species.
        temp_dict["REdeltaco"] = interpolated_from_table['REdeltaco']
        temp_dict["IMdeltaco"] = interpolated_from_table['IMdeltaco']
        temp_dict["sighh"] = interpolated_from_table['sighh']
        temp_dict["sigvv"] = interpolated_from_table['sigvv']
    if "Ah" in dpol2add :
        temp_dict["Ah"] = interpolated_from_table['Ah']
    if "Av" in dpol2add :
        temp_dict["Av"] = interpolated_from_table['Av']
    return temp_dict



def compute_dpol_var(dpolDict:dict[str,np.ndarray],dpol2add:list) -> dict[str,np.ndarray]:
    """Compute polarimetric variables."""
    finalDict = {}
    if 'Zh' in dpol2add :
        # NaN where the linear reflectivity is 0 (no signal from the tables): copying the linear value
        # would write Zh = 0 dBZ there, a false echo that the sensitivity threshold would keep
        finalDict["Zh"] = np.full_like(dpolDict["Zhhlin"], np.nan, dtype=float)
        mask_Zh = dpolDict["Zhhlin"] > 0
        finalDict["Zh"][mask_Zh] = linear_to_dBZ(dpolDict["Zhhlin"][mask_Zh])
    if 'Zdr' in dpol2add :       
        finalDict["Zdr"] = np.full_like(dpolDict["Zhhlin"], np.nan, dtype=float)
        mask_Zdr = (dpolDict["Zhhlin"] > 0) & (dpolDict["Zvvlin"] > 0)
        finalDict["Zdr"][mask_Zdr] = linear_to_dBZ(
        dpolDict["Zhhlin"][mask_Zdr] / dpolDict["Zvvlin"][mask_Zdr]
        )
    if "Kdp" in dpol2add :
        finalDict["Kdp"] = np.copy(dpolDict["Kdp"])
    if 'Rhohv' in dpol2add :
        finalDict["Rhohv"] = np.full_like(dpolDict["sighh"], np.nan, dtype=float)
        denom = dpolDict["sighh"] * dpolDict["sigvv"]
        ok = denom > 0
        finalDict["Rhohv"][ok] = 4*math.pi * np.sqrt((dpolDict["REdeltaco"][ok]**2 + dpolDict["IMdeltaco"][ok]**2)
                                                    / denom[ok])
        # the tables store 4 significant digits: rhohv can exceed 1 by up to ~1e-3
        finalDict["Rhohv"] = np.minimum(finalDict["Rhohv"], 1.)
    if "Ah" in dpol2add :
        finalDict["Ah"] = np.copy(dpolDict["Ah"])
    if "Av" in dpol2add :
        finalDict["Av"] = np.copy(dpolDict["Av"])
    
    return finalDict



def linear_to_dBZ(Z:np.ndarray) -> np.ndarray:
    """Linear to dBZ conversion.""" 
    Ztemp = np.copy(Z)
    Ztemp[Z > 0.] = 10.*np.log10(Ztemp[Z > 0.])
    Ztemp[Z == 0.] = -999.
    Ztemp[Z < 0.] = -9999.
    return Ztemp
