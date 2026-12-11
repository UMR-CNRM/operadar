#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""
 *    Example configuration: AROME, W band, airborne cloud radar (RASTA-like, on the SAFIRE Falcon 20)
 *   ----------------------------------------------------------------------------------------------
 *   Radar at the flight altitude at each grid point, looking down (nadir) and up (zenith): cnst_angle = 90,
 *   radar_altitude = flight altitude; the two-way attenuation is integrated from the aircraft, downwards below it
 *   and upwards above it (Zh_att). RASTA: 95 GHz multi-beam Doppler cloud radar of LATMOS; sensitivity about
 *   -35 dBZ at 1 km for the nadir antenna (about -28 dBZ for the zenith antenna, i.e. Zh_att is a little too
 *   sensitive above the aircraft).
 *   File: modelFiles/AROME/historic.arome.franmg-01km30+0018:00.fa (31 Aug. 2025, 18 UTC), subdomain over the
 *   north-east of France. Needs epygram and the FA library to read the .fa file.
 *       python -m operadar "historic.arome.franmg-01km30+0018:00.fa" test_AROME_Wband_RASTA
 *   Section along a flight track (plot_tools/tracks/RASTA_example_track.csv: a synthetic level flight at 7 km,
 *   not a real flight; columns time_s lon lat alt_m), from plot_tools/:
 *       python plot_cross_section.py ../operadarFiles/AROME/RASTA/dpolvar_Arome_ICE3_Wband_20250831_1800.nc \
 *              --track tracks/RASTA_example_track.csv --vars Zh Zh_att Ah --contents \
 *              --bounds Zh -35 25 5 --bounds Zh_att -35 25 5 --bounds Ah 0 10 1
 *   IMPORTANT - comparison with observations, leg by leg: operadar uses one radar altitude per run (Zh_att,
 *   sensitivity threshold Zmin(r) and nadir/zenith geometry all depend on it). Compare with RASTA flight leg by
 *   flight leg: for each leg, one run with radar_altitude = actual altitude of the aircraft on that leg and
 *   subDomain = the area of the leg, then take the simulated columns along the track of that leg (time, model
 *   output closest to the leg). Do not compare a whole flight (climbs, descents, several levels) with one run.
 *   plot_cross_section.py warns if the track altitude differs from radar_altitude.
"""

# ----- INPUT file path (path to folder containing the files), e.g. "./modelFiles/AROME/" or "./modelFiles/MesoNH/"
input_filePath  = f"./modelFiles/AROME/"
# ----- OUPUT file(s) directory, e.g. "./operadarFiles/AROME/" (keeps the outputs apart from the model files)
output_filePath = f"./operadarFiles/AROME/RASTA/"

# ----- Lookup tables directory path
path_tables = f"./tables_generator/tables/David2026PhD/"   # default configuration, all bands (David2025AMT: C band only)

# ----- Model name : can be 'Arome' or 'MesoNH'
model = 'Arome'
real_case=True

# ----- Microphysics scheme name : can be 'ICE3', 'ICJW', 'LIMA' or 'LIMC'
#       + a name extension (e.g. 'LIMA_noHail' or 'ICE3_CIBU_moins', optional)
#       Note : only the four first characters are used to select the right table
microphysics_scheme = 'ICE3'

# ----- Snow particle size distribution: an option of the microphysics scheme (snow mass-size relation of the scheme)
#       None    : default PSD of the scheme (gamma PSD for ICE3 and LIMA, Wurtz et al. 2023 for ICJW and LIMC)
#       'W23'   : Wurtz et al. (2023), slope parameter function of the temperature (ICJW = ICE3 + 'W23', LIMC = LIMA + 'W23')
#       'F07ML' or 'F07TR' : Field et al. (2007) mid-latitude or tropical, function of the snow content and of the
#                 temperature, as in RTTOV-SCATT
#       Reads the snow tables TmatCoefInt_<ICE3 or LIMA>-<snow_psd>_1M_<band>ss in path_tables.
snow_psd = None

# ----- Number of moments for each hydrometeor of the microphysics scheme
#       /!\ Depending on your simulation, please chose cloud water (cc) over land or sea
#       LIMA: 'cc', 'rr', 'ii' with 2 moments; LIMA full 2-moment (NMOM_S, NMOM_G, NMOM_H = 2): also 'ss', 'gg', 'hh'
#       and the melting species 'wg', 'wh' (concentration of 'gg', 'hh'); tables of generate_tables.sh --lima-2m.
hydrometeors_moments = {'cc':1,'rr':1,'ss':1,'gg':1,'ii':1,'wg':1}   # add 'hh':1,'wh':1 for hail and wet hail (L, S, C, X bands)
cloud_water_over='land'     # 'land' or 'sea' --> will read either the cl (land) or cs (sea) lookup table (ICE3; LIMA: always cs)

# ----- Subdomain : written as [lon_min,lon_max,lat_min,lat_max] for a real case
#                           or as [i_min,i_max,j_min,j_max] for an idealized case
#                           or None (will use all the points in the file)
#       e.g. [2.0,4.0,45.0,46.5] (AROME, south-east of France), [53.,60.,-24.,-17.] (MesoNH 3BL13, cyclone near
#       La Reunion). Large MesoNH domains (e.g. 1202 x 1202 x 82) do not fit in ~23 GB of memory: use a subdomain.
subDomain = [2.0,4.5,46.0,49.0]

# ----- Mixed phase simulation: 'Fw_posg' (recommended: graupel melting where it coexists with rain, Fw from
#       the contents), 'Fw_pos' (rain also moved to wet graupel) or 'T_pos' (as the operational AROME operator,
#       Caumont et al. 2006: wet graupel and snow at T > 0 degC only, Fw = 0.15)
mixed_phase_parametrization = 'Fw_posg'


# ----- Pristine ice concentration of the 1-moment schemes (ICE3, ICJW): 'ICE3' (CIT of the model file, or
#       528 m-3 as ICE3 after nucleation when the file has none, e.g. AROME), 'Meyers_wsat' (ICE3 nucleation at
#       water saturation: increases from 1000 m-3 at -5 C to 50000 m-3 below -30 C), or a number (m-3, constant;
#       800 = operadar before December 2026). 'Meyers_wsat' and a number replace CIT.
pristine_ice_concentration = 'ICE3'

# ----- Additional output : if True, compute the dual-pol variables for each hydrometeor class
#                           and save the resultant netcdf (1 file/hydrometeor class)
save_netcdf_single_hydrometeor = False

# ----- Output file size
#       full_precision_output = False (default): the values are rounded to a useful precision before compression,
#       which makes the output files about 2.4 times smaller: contents and concentrations 3 significant digits,
#       T, Zh, Zh_att 0.01, Zdr, Kdp 0.001, Rhohv 0.00001, Ah, Av 0.0001 dB/km. True keeps the float32 values.
#       save_contents = False: the hydrometeor contents and concentrations are not saved (files about 1.7 times
#       smaller; the plot tools that use the contents, e.g. plot_cross_section.py --contents, then do not work).
full_precision_output = False
save_contents = True

# ----- Dual-pol variables to add in the output file : provide a list of at least one element 
#                                                      in ['Zh','Zdr','Kdp','Rhohv', 'Ah', 'Av'] 
dpol2add = ['Zh','Ah']   # Ah is needed for the attenuation

# ----- Scattering method (TO COME)
#       The user can specify if one method ('Tmatrix' or 'Rayleigh') or 'both' methods are employed to 
#       compute the polarimetric variables, or, specify the method for each hydrometeor individually.
#       See the examples below.
#       * scattering_method = 'both' will create two output files instead of one, respectively named *_Tmatrix.nc and *_Rayleigh.nc
#                                    + option --append --> will instead append fieldName_Tmatrix and fieldName_Rayleigh in the input file
#       * scattering_method = 'Tmatrix' or 'Rayleigh' will create one output file named *_{scattering_method}.nc
#                                                     + option --append --> will instead append fieldName_{scattering_method} in the input file
#       * scattering_method = {'cc':'Rayleigh','rr':'Rayleigh','ss':'Tmatrix','gg':'Tmatrix','ii':'Tmatrix','wg':'Tmatrix'}
#                             --> will create a unique file with the polarimetric fields resulting from the combinations
#                                 of the chosen methods in this dictionnary
scattering_method = "Tmatrix"

# ---- Compute attenuation for vertical pointing radar
# If compute_attenuation = True, Ah must be included in dpol2add (e.g. dpol2add = ['Zh','Zdr','Kdp','Ah']);
# Zh_att is then added to the output. The attenuation is integrated along the vertical from radar_altitude
# (radar at the ground looking up, or airborne radar), whatever cnst_angle: use cnst_angle = 90 below for
# Zh, Zdr, Kdp consistent with that geometry (with cnst_angle = 0, Zdr and Kdp are those of a horizontal beam).

compute_attenuation = True
radar_altitude = 7000.   # altitude of the synthetic track; real flight: actual altitude of each leg


# ----- Radar sensitivity : Zh, Zdr, Kdp and Rhohv are set to NaN where Zh is below the minimum detectable
#       reflectivity Zmin(r) = Zmin_1km + 20 log10(r / 1 km), r = range from the radar (when radarloc is set, or
#       for a vertical pointing radar, cnst_angle=90); constant Zmin_1km when the range is not known.
#       Zmin_1km = None uses a default per band (dBZ at 1 km): L, S, C, X: -30 ; Ku, K, Ka: -40 ; W: -50
sensitivity_threshold = True
Zmin_1km = -35.   # RASTA nadir antenna: about -35 dBZ at 1 km (zenith: about -28)

# ----- Radar simulation options 
radar_band = 'W'                    # radar band (C, X, S, W or K)
radar_K2 = None                     # |K|^2 of the radar constant: None = conventional value of the band (L, S, C, X: 0.93 ;
                                    #  Ku: 0.925 ; K: 0.92 ; Ka: 0.88 ; W: 0.75), or the value used by the simulated radar
distmax_rad = 1000.*1000             # maximum radius of the radar data to compute pseudo-observations
radarloc=None                       # radar location: 'center' or [lat_radar,lon_radar] or None (None will not simulate radar beams)
cnst_angle=90                      # will be used when radarloc=None to simulate either a horizontal (cnst_angle=0°)
                                    #  or a vertical (cnst_angle=90°) pointing radar at each grid point
