#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""
@author: augros & davidcl        
"""

import sys
import time as tm
import numpy as np
from operadar.read.table_io import table_path, read_table_params, read_table_columns
from typing import Dict, List, Tuple


def initialize_table_dictionary(dpol2add:list,
                                method:str='Tmatrix',
                                test_mode:bool=False,
                                ) -> tuple[dict, list[str], list[str]] :
    """Initializes the dictionary to store all the necessary parameters and columns of the tables"""
    empty_table_dict = {}
    list_of_parameters = ['LAM',
                          'ELEVmin', 'ELEVstep', 'ELEVmax',
                          'Tcmin', 'Tcstep', 'Tcmax',
                          'Fwmin', 'Fwstep', 'Fwmax', 
                          'expMmin', 'expMstep', 'expMmax',
                          'expMmeanmin', 'expMmeanstep', 'expMmeanmax',
                          'layout',
                          ]
    columns_to_loop_over = ['Tc', 'ELEV', 'M', 'Fw']
    columns_to_retrieve = retrieve_needed_columns(dpol2add=dpol2add,
                                                  scattering_method=method,
                                                  test_mode=test_mode,
                                                  )
    for key in list_of_parameters + columns_to_loop_over + columns_to_retrieve :
        empty_table_dict[key] = {}
        
    return empty_table_dict, list_of_parameters, columns_to_retrieve

def retrieve_needed_columns(dpol2add: List[str],
                            scattering_method: str = 'Tmatrix',
                            test_mode: bool = False,
                            ) -> List[str]:
    """Depending on the variables the user wants to compute and the chosen scattering method,
    creating a list of the table's column names to extract."""
    
    table_columnNames = []
    
    # Check for Tmatrix or Both
    if scattering_method in ['Tmatrix', 'both']:
        if 'Zh' in dpol2add:
            table_columnNames.append('sighh')
            if test_mode: table_columnNames.append('zhh')
        if 'Zdr' in dpol2add:
            table_columnNames.extend(['sighh', 'sigvv'])
        if 'Kdp' in dpol2add:
            table_columnNames.append('kdp')
        if 'Rhohv' in dpol2add:
            table_columnNames.extend(['REdeltaco', 'IMdeltaco', 'sighh', 'sigvv'])
        if 'Ah' in dpol2add:
            table_columnNames.append('Ah')
        if 'Av' in dpol2add:
            table_columnNames.append('Av')
            
    # Check for Rayleigh or Both
    if scattering_method in ['Rayleigh', 'both']:
        if 'Zh' in dpol2add:
            table_columnNames.append('sighhR')
        if 'Zdr' in dpol2add:
            # FIX: Corrected syntax error (double quote)
            table_columnNames.extend(['sighhR', 'sigvvR']) 
        if 'Kdp' in dpol2add:
            table_columnNames.append('kdpR')
        if 'Rhohv' in dpol2add:
            table_columnNames.extend(['REdeltacoR', 'IMdeltacoR', 'sighhR', 'sigvvR'])
        if 'Ah' in dpol2add:
            table_columnNames.append('AhR')
        if 'Av' in dpol2add:
            table_columnNames.append('AvR')    
    
    return list(set(table_columnNames)) # return unique list of strings


# Snow PSD: an option of the microphysics scheme (config snow_psd), not a scheme of its own
SNOW_PSDS = ('W23', 'F07ML', 'F07TR')
SCHEME_BASE = {'ICJW': 'ICE3', 'LIMC': 'LIMA'}         # = ICE3 / LIMA with the Wurtz et al. (2023) snow PSD
SCHEME_DEFAULT_SNOW_PSD = {'ICJW': 'W23', 'LIMC': 'W23'}
# names of the snow tables integrated by the Fortran TmatInt, still read if the new name is not found
LEGACY_SNOW_TABLES = {('ICE3', 'W23'): ['ICJW'], ('LIMA', 'W23'): ['LIMC'],
                      ('ICE3', 'F07ML'): ['F7ML'], ('ICE3', 'F07TR'): ['F7TR'],
                      ('LIMA', 'F07ML'): ['F7ML'], ('LIMA', 'F07TR'): ['F7TR']}


# snow and melting snow: their tables have the snow PSD option
SNOW_SPECIES = ('ss', 'ws')


def table_micro_names(scheme: str, h: str, snow_psd: str = None) -> List[str]:
    """Names of the scheme in the integrated table names TmatCoefInt_<name>_<n>M_<band><h>, in the order they are
    looked for (same names as table_micro_name of tables_generator/src/tmat_integration.py).

    Snow (h = 'ss', and the solid part of 'ws') with a snow PSD option: <base scheme>-<snow_psd>, e.g. ICE3-F07ML
    (base scheme ICE3 for ICE3 and ICJW, LIMA for LIMA and LIMC: the mass-size relation of snow is the one of
    the scheme). The snow PSD is snow_psd, or the default one of the scheme (W23 for ICJW and LIMC, none for
    ICE3 and LIMA):
        None    gamma PSD of the scheme
        'W23'   Wurtz et al. (2023), slope parameter function of the temperature
        'F07ML' Field et al. (2007) mid-latitude, 'F07TR' tropical (as in RTTOV-SCATT)
    Other species: the scheme, then its base scheme (ICJW and LIMC tables are the ICE3 and LIMA ones).
    """
    base = SCHEME_BASE.get(scheme, scheme)
    psd = snow_psd if snow_psd is not None else SCHEME_DEFAULT_SNOW_PSD.get(scheme)
    if psd is not None and psd not in SNOW_PSDS:
        raise ValueError(f"snow_psd = {psd!r}: must be None or one of {SNOW_PSDS}")
    if h in SNOW_SPECIES and psd is not None:
        return [f'{base}-{psd}'] + LEGACY_SNOW_TABLES.get((base, psd), [])
    return list(dict.fromkeys([scheme, base]))


def find_integrated_table(path_table: str, scheme: str, h: str, hfile: str, moment: int, band: str,
                          snow_psd: str = None) -> str:
    """Path of the integrated table of species h (file name with hfile) for the scheme and snow PSD."""
    names = [f'{path_table}TmatCoefInt_{m}_{moment}M_{band}{hfile}' for m in table_micro_names(scheme, h, snow_psd)]
    for name in names:
        try:
            return table_path(name)
        except FileNotFoundError:
            pass
    raise FileNotFoundError("Lookup table not found: " + " or ".join(f"{n}(.nc)" for n in names))


WET_SPECIES = {'ws': 'ss', 'wg': 'gg', 'wh': 'hh'}


def check_moments(moments: Dict[str, int], scheme: str, snow_psd: str = None) -> None:
    """Stop if the numbers of moments of the configuration have no lookup tables:
    * snow, graupel and hail are 2-moment only with LIMA (NMOM_S, NMOM_G, NMOM_H = 2), and 2-moment snow only
      with the gamma PSD of LIMA or the W23 PSD (LSNOW_T), not with the Field et al. (2007) PSDs;
    * a 2-moment melting species (ws, wg, wh) needs its dry species with 2 moments (it takes its concentration).
      With a 2-moment dry species and a 1-moment melting species, the melting species uses the 1-moment PSD of
      the scheme (its concentration is not used): a note is printed."""
    errors = []
    for h in ('ss', 'gg', 'hh', 'ws', 'wg', 'wh'):
        if moments.get(h, 1) == 2 and scheme[0:3] != 'LIM':
            errors.append(f"{h}: 2 moments only with LIMA (scheme {scheme})")
    psd = snow_psd if snow_psd is not None else SCHEME_DEFAULT_SNOW_PSD.get(scheme)
    for h in ('ss', 'ws'):
        if moments.get(h, 1) == 2 and psd in ('F07ML', 'F07TR'):
            errors.append(f"{h}: 2 moments not possible with snow_psd = '{psd}' (1-moment PSD)")
    for w, dry in WET_SPECIES.items():
        if moments.get(w, 1) == 2 and moments.get(dry, 1) != 2:
            errors.append(f"{w}: 2 moments need {dry} with 2 moments (the melting species takes the concentration "
                          f"of {dry}), set '{dry}':2 or '{w}':1")
    if errors:
        raise SystemExit("\n/!\\ ERROR /!\\ hydrometeors_moments = " + str(moments) + ":\n    "
                         + "\n    ".join(errors))
    for w, dry in WET_SPECIES.items():
        if moments.get(w, 0) == 1 and moments.get(dry, 1) == 2:
            print(f"\tNote: {dry} is 2-moment but {w} is 1-moment: {w} is computed with the 1-moment PSD of the "
                  f"scheme (set '{w}':2 to use the concentration of {dry})")


def cloud_water_species(hydrometeor:str,
                        cloud_water_over:str,
                        scheme:str='ICE3',
                        ) -> str :
    """Handle the different name of the cloud water lookup tables (there is
    one for cloud water over sea and one for cloud water over land).
    ICE3 has two droplet size distributions: over land (alpha = 1, nu = 3, 300 cm-3, table cl) and over sea
    (alpha = 3, nu = 1, 100 cm-3, table cs). LIMA has one, alpha = 3, nu = 1 (XALPHAC, XNUC of PHYEX), over
    land and sea, with the concentration of the model: that of the cs tables."""
    if scheme[0:3] == 'LIM' and cloud_water_over in ('land', 'sea'):
        return 'cs'
    if cloud_water_over == 'land' :
        hydrometeor = 'cl'
    elif cloud_water_over == 'sea' :
        hydrometeor = 'cs'
    else :
        print('_____________')
        print('/!\\ ERROR /!\\ :',cloud_water_over,'is not a valid option for cloud water')
        print('                can only be cloud water over "sea" or "land"')
        sys.exit()
    return hydrometeor



def read_and_extract_tables_content(band: str,
                                    hydrometeors: List[str],
                                    moments: Dict,
                                    scheme: str,
                                    dpol2add: List[str],
                                    path_table: str,
                                    verbose: bool = True,
                                    cloud_water_over: str = 'land',
                                    test_interpolation: bool = False,
                                    snow_psd: str = None,
                                    ) -> Tuple[dict, List[str], List[str]]:
    """Extract min/step/max parameters and necessary columns in the table for later
    computation of the dual-pol variables.

    Args:
        band (str): radar band.
        hydrometeors (list): list of hydrometeors for which tables must be read.
        moments (dict): based on the dictionnary in the configuration file
        scheme (str): microphysics scheme.
        dpol2add (list): list of dual-polarization variables used to retrieve the relevant columns in the table
        path_table (str): table's directory path.
        verbose (bool): if True, print details about ongoing progress.
        cloud_water_over (str): wether to read cloud water tables over sea or over land
        test_interpolation: bool
        snow_psd (str): snow PSD option of the scheme: None (default PSD of the scheme), 'W23', 'F07ML' or
            'F07TR'; the snow tables TmatCoefInt_<scheme>-<snow_psd>_* are read (see table_micro_names)

    Returns table_dict, parameters_to_retrieve, columns_to_retrieve
    """
    print("Reading tables for", band, "band")
    deb_timer = tm.time()
    micro_for_table = scheme[0:4]
    
    table_dict, parameters_to_retrieve, columns_to_retrieve = initialize_table_dictionary(
        dpol2add=dpol2add,
        test_mode=test_interpolation,
    )
    
    # If testing interpolation, ensure we have the grid coordinates in the dict
    if test_interpolation: 
        columns_to_retrieve.extend(['Tc', 'ELEV', 'M', 'Fw'])
    
    for h in hydrometeors:
        if h == 'cc':
            hfile = cloud_water_species(hydrometeor=h, cloud_water_over=cloud_water_over,
                                            scheme=micro_for_table)
        else:
            hfile = h
        
        nomfileCoefInt = find_integrated_table(path_table, micro_for_table, h, hfile, moments[h], band, snow_psd)

        if verbose: print("\tReading min/step/max for", h, "in", nomfileCoefInt)
        params = read_table_params(nomfileCoefInt)
        # layout of the table: 'content' (1-moment species: axes Tc, ELEV, Fw, content M) or 'per_particle'
        # (2-moment species and pristine ice: coefficients of one particle per m3 on Tc, ELEV, Fw, mean mass M/N,
        # see tables_generator/src/tmat_integration.py)
        params.setdefault('layout', 'content')
        per_particle = params['layout'] == 'per_particle'
        if (moments[h] == 2 or h == 'ii') and not per_particle:
            raise ValueError(
                f"{nomfileCoefInt}: 2-moment table of the former layout (concentration axis N, made before 12/2026), "
                "no longer read by operadar. Make it again per particle from the TmatCoefDiff table of the same "
                "folder (a few seconds, no T-matrix computation): generate_tables.sh, or "
                "python tables_generator/src/tmat_integration.py <folder> <type> <band> <scheme> <moment> "
                "--out <table>.nc. To reproduce results of operadar v1.1.0 or earlier, use that version with its "
                "tables.")
        optional = ('expMmeanmin', 'expMmeanstep', 'expMmeanmax')
        for value in parameters_to_retrieve:
            if value in params:
                table_dict[value][h] = params[value]
            else:
                if value not in optional:
                    print(f"Warning: Parameter '{value}' not found in header for {h}")
                table_dict[value][h] = np.nan

        # Only the needed columns are read (NetCDF: only these variables are loaded)
        if verbose: print("\tRetrieving necessary columns in the table for", h)
        # fourth axis: content M (1 moment) or mean mass Mmean = M/N (per_particle), stored under 'M'
        fourth = 'Mmean' if per_particle else 'M'
        to_read = list(dict.fromkeys(fourth if c == 'M' else c for c in columns_to_retrieve))
        columns = read_table_columns(nomfileCoefInt, to_read)  # 'Infinity' values are read as NaN
        # float64 for the computations (products like sighh*sigvv underflow in float32)
        columns = {c: v.astype(np.float64, copy=False) for c, v in columns.items()}

        for columnName in columns_to_retrieve:
            table_dict[columnName][h] = columns[fourth if columnName == 'M' else columnName]

        del columns

    print("\t--> Done in", round(tm.time() - deb_timer, 2), "seconds")
    return table_dict, parameters_to_retrieve, columns_to_retrieve




# def variables_to_interpolate(which_dpol:list,scattering_method:str='Tmatrix'):
#     """Depending on the variables user wants to add and the chosen scattering method, creating lists of linear variables and scattering coefficients to compute."""
#     to_be_summed = []
    
#     if scattering_method == 'Tmatrix' or scattering_method == 'both' :
#         if 'Zh' in which_dpol :
#             to_be_summed += ['sighh']
#         if 'Zdr' in which_dpol :
#             to_be_summed += ['sighh','sigvv']
#         if 'Kdp' in which_dpol :
#             to_be_summed += ['kdp']
#         if 'Rhohv' in which_dpol :
#             to_be_summed += ['REdeltaco','IMdeltaco','sighh','sigvv']
#         if 'Ah' in which_dpol :
#             to_be_summed += ['Ah']
#         if 'Av' in which_dpol :
#             to_be_summed += ['Av']
            
#     if scattering_method == 'Rayleigh' or scattering_method == 'both' :
#         if 'Zh' in which_dpol :
#             to_be_summed += ['sighhR']
#         if 'Zdr' in which_dpol :
#             to_be_summed += ['sighhR','sigvvR']
#         if 'Kdp' in which_dpol :
#             to_be_summed += ['kdpR']
#         if 'Rhohv' in which_dpol :
#             to_be_summed += ['REdeltacoR','IMdeltacoR','sighhR','sigvvR']
#         if 'Ah' in which_dpol :
#             to_be_summed += ['AhR']
#         if 'Av' in which_dpol :
#             to_be_summed += ['AvR']
    
#     return list(set(to_be_summed)) # return unique list of strings
