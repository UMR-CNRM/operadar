#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.

import time as tm
import numpy as np
from operadar.utils.masking import mask_bright_band
from operadar.utils.make_links import link_keys_with_available_hydrometeors



def compute_mixed_phase(contents:dict[str,np.ndarray],
                        concentrations:dict[str,np.ndarray],
                        hydrometeorMoments:dict[str,int],
                        expMmin:float,
                        parametrization:str,
                        temperature:np.ndarray=None,
                        ) -> tuple[dict[str,np.ndarray],dict[str,np.ndarray],np.ndarray]:
    """Compute the mixed phase following the parametrization set in the configuration file.

    Args:
        contents (dict[np.ndarray]): dict of 3D arrays (one per hydrometeor).
        concentrations (dict[np.ndarray]): dict of 3D arrays (one per hydrometeor).
        hydrometeorMoments (dict of form {str : int})): dict containing the number of moments for each hydrometeor of the microphysics scheme.
        expMmin (float): value stored in the table dict.
        parametrization (str): Mixed phase parametrization (T_pos, Fw_pos or Fw_posg).
        temperature (np.ndarray): temperature (degC), needed with T_pos.

    Returns:
        contents (dict[np.ndarray]): dict of 3D arrays.
        concentrations (dict[np.ndarray]): dict of 3D arrays.
        Fw (np.ndarray): liquid water fraction (3D) .
    """
    
    deb_timer = tm.time()
    hydrometeors = link_keys_with_available_hydrometeors(hydrometeorMoments=hydrometeorMoments,
                                                         datatype='tables',
                                                         )
   # More robust way to find the dry counterpart (e.g., 'wg' -> 'gg')
    wet_species = [k for k in hydrometeors if k.startswith('w') and (k[1] * 2)
                   in hydrometeors]

    if parametrization == "T_pos":
        print('Estimating mixed phase: wet graupel at positive temperatures (T_pos).')
        contents, concentrations, Fw = apply_t_pos(contents, concentrations, temperature, wet_species)
        print("\t--> Done in", round(tm.time() - deb_timer, 2), "seconds")
        return contents, concentrations, Fw
    
    print('Estimating mixed phase where rain water coexists with iced species (even at negative temperatures).')
    mask_BB = mask_bright_band(contents=contents,
                               hydrometeors_moments=hydrometeorMoments,
                               expMmin=expMmin,
                               )
    
    Fw = compute_liquid_water_fraction(contents, mask_BB, wet_species)
    
    for wspec in wet_species:
        dry_spec = wspec[1] * 2  # Converts 'wg' to 'gg'
        contents[wspec] = np.copy(contents[dry_spec])
        concentrations[wspec] = np.copy(concentrations[dry_spec])
    
    
    contents = apply_mixed_phase_parametrization(contents, Fw, mask_BB, wet_species,parametrization) 
    
    print("\t--> Done in",round(tm.time()- deb_timer,2),"seconds")       
    return contents, concentrations, Fw



def compute_liquid_water_fraction(contents:dict[str,np.ndarray],
                                  mask_BB:np.ndarray,
                                  wet_species:list
                                  ) -> np.ndarray:
    """Computing the liquid water fraction depending on the wet species in the config file."""
    print("\tComputing the liquid water fraction for wet species :",wet_species)

    Fw = np.zeros_like(contents["rr"])
    
    # Sum the dry species element-wise
    sum_dry = np.zeros_like(contents["rr"])
    for wspec in wet_species:
        sum_dry += contents[wspec[1] * 2]
    
    # Prevent division by zero by adding a tiny epsilon or using a mask
    denominator = contents["rr"] + sum_dry
    denominator[denominator == 0] = 1e-12 
    
    Fw[mask_BB] = contents["rr"][mask_BB] / denominator[mask_BB]
    return Fw



def apply_mixed_phase_parametrization(contents:dict[str,np.ndarray],
                                      Fw:np.ndarray,
                                      BB:np.ndarray,
                                      wet_species:list,
                                      parametrization:str,
                                      ) -> dict[str,np.ndarray]:
    """Available parametrizations :
    * T_pos : see apply_t_pos (Caumont et al. 2006, operational AROME operator), handled before this function.
    * Fw_pos : the rain and graupel content are emptied and transferred into the wet graupel content within the melting layer.
    * Fw_posg : only the graupel content is emptied and transferred to the wet graupel content within the melting layer.
    The same for hail (wet hail 'wh') and snow (melting snow 'ws') when they are in the configuration: with
    Fw_pos the rain is shared between the melting species in proportion to their dry contents, so that they all
    get the liquid water fraction Fw = rr / (rr + sum of the dry contents) and the total content is conserved.
    """
    
    if parametrization == "Fw_pos":
        # The rain of the melting layer is shared between the melting species in proportion to their dry
        # contents (wet graupel only: all the rain goes to wet graupel, as before 12/2026)
        denom = np.zeros(np.count_nonzero(BB))
        for wspec in wet_species:
            denom += contents[wspec[1] * 2][BB]
        # no dry content of the melting species (mixed phase from hail without 'wh'): all the rain to 'wg'
        none = denom == 0
        denom[none] = 1.
        rain = contents["rr"][BB]
        for wspec in wet_species:
            dry = contents[wspec[1] * 2]
            share = dry[BB] / denom
            if wspec == 'wg':
                share[none] = 1.
            contents[wspec][Fw == 0] = 0
            contents[wspec][BB] = dry[BB] + rain * share
        for wspec in wet_species:
            contents[wspec[1] * 2][BB] = 0  # in the mixed phase, there is no dry graupel, hail or snow
        contents["rr"][BB] = 0

    if parametrization == "Fw_posg" :
        for wspec in wet_species:  # wet_species only holds wet keys ('wg', 'wh', 'ws')
            dry = wspec[1] * 2
            contents[wspec][Fw == 0] = 0
            contents[wspec][BB] = contents[dry][BB]
            contents[dry][BB] = 0  # in the mixed phase, there is no dry graupel, hail or snow
    
    return contents


# T_pos: bright band of the radar simulator of Meso-NH and of the operational AROME reflectivity operator
# (Caumont et al. 2006, section 2d; Wattrelot et al. 2014): below the melting level (T > 0 degC) the graupel is
# fully wetted and the snow is converted into graupel; above it, all the ice species are dry; the rain is unchanged.
# Wetted graupel: equivalent-mass sphere of 14 % water and 86 % ice (volume fractions, Rasmussen et al. 1984),
# i.e. the liquid water mass fraction below.
TPOS_WATER_VOLUME = 0.14
TPOS_FW = TPOS_WATER_VOLUME * 1000. / (TPOS_WATER_VOLUME * 1000. + (1. - TPOS_WATER_VOLUME) * 916.7)


def apply_t_pos(contents: dict[str, np.ndarray],
                concentrations: dict[str, np.ndarray],
                temperature: np.ndarray,
                wet_species: list,
                ) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray], np.ndarray]:
    """Mixed phase 'T_pos' (Caumont et al. 2006, AROME operational operator): at T > 0 degC, graupel and snow
    become wet graupel with the fixed liquid water fraction TPOS_FW (hail becomes wet hail when 'wh' is in the
    configuration); at T <= 0 degC nothing is wet; rain is unchanged whatever the temperature. The melting snow
    'ws' is not used (the snow melts as graupel). The total content is conserved.
    Differences with the AROME operator: the wet graupel of the lookup tables (shape, density, mixing rule of the
    tables) instead of a sphere of ice and water, and T-matrix unless scattering_method = 'Rayleigh'."""
    if temperature is None:
        raise ValueError("mixed_phase_parametrization 'T_pos' needs the temperature")
    if 'wg' not in wet_species:
        raise ValueError("mixed_phase_parametrization 'T_pos' needs the wet graupel: add 'wg' to hydrometeors_moments")
    melt = temperature > 0
    Fw = np.zeros_like(contents['rr'])
    for w in wet_species:
        contents[w] = np.zeros_like(contents[w[1] * 2])
        concentrations[w] = np.zeros_like(concentrations[w[1] * 2])
    for dry, wet in (('gg', 'wg'), ('ss', 'wg'), ('hh', 'wh')):
        if dry not in contents or wet not in wet_species:
            continue   # hail without 'wh' stays dry
        contents[wet][melt] += contents[dry][melt]
        concentrations[wet][melt] += concentrations[dry][melt]
        contents[dry][melt] = 0.
        concentrations[dry][melt] = 0.
    for w in ('wg', 'wh'):
        if w in contents:
            Fw[melt & (contents[w] > 0)] = TPOS_FW
    return contents, concentrations, Fw
