# Description of the software
OPERADAR (Observation oPErator for polarimetric RADAR) is a polarimetric radar forward operator developed at CNRM
(Centre National de Recherches Météorologiques, Météo-France and CNRS). From the 3D fields of a numerical weather
prediction model, it simulates what a polarimetric radar would observe:

* reflectivity $Z_{H}$, differential reflectivity $Z_{DR}$, specific differential phase $K_{DP}$ and co-polar
  correlation coefficient $\rho_{HV}$;
* specific attenuation at horizontal and vertical polarization, $A_{H}$ and $A_{V}$, and the attenuated
  reflectivity along the vertical for ground-based, airborne or spaceborne vertically pointing radars.

OPERADAR reads AROME (`.fa`) and Meso-NH (`.nc`) files. Its microphysical assumptions (mass-size relations,
particle size distributions, number of moments) follow the ICE3 and LIMA schemes of these models, so that the
simulated radar variables are consistent with the model microphysics. The scattering properties of each
hydrometeor type are precomputed with the T-matrix method in lookup tables, for eight radar bands from L to W.

OPERADAR is a research tool, used mainly to evaluate the microphysics of AROME and Meso-NH against polarimetric
radar observations, from weather radars (S, C, X bands) to cloud radars (Ka, W bands).

# Using OPERADAR in your work
OPERADAR is free software (CeCILL-C licence). If you plan to use it in a study, I would be grateful if you could let
me know (clotilde.augros@meteo.fr), and in any case **before any publication or presentation of results obtained
with it**. The right options (lookup tables, mixed phase, snow and ice assumptions, radar band and geometry) depend
on the model, the microphysics scheme and the radar, and some combinations are still being evaluated: I would be
happy to help you choose the most suitable ones and, where it makes sense, to be involved in the work. This also
helps to follow and acknowledge the uses of OPERADAR, which is essential to keep developing it. Before the
submission of a paper, I can also make a release of OPERADAR (Git tag and Zenodo DOI) that corresponds exactly to the
version used in the study, to be cited in the code availability section (see [How to cite](#how-to-cite)).

# Documentation
* This wiki: [Installation](https://github.com/UMR-CNRM/operadar/wiki/Installation-tutorial), [Simulation configuration](https://github.com/UMR-CNRM/operadar/wiki/Simulation-configuration) (all the options), [Execution](https://github.com/UMR-CNRM/operadar/wiki/Execution-of-operadar), [Recommended options by use case](https://github.com/UMR-CNRM/operadar/wiki/Recommended-options) (including the snow options), [Lookup tables](https://github.com/UMR-CNRM/operadar/wiki/Generation-of-the-lookup-tables), [Plot tools](https://github.com/UMR-CNRM/operadar/wiki/Plot-tools).
* The complete user and reference documentation (how operadar works, all the options, snow PSD and scattering methods, radar constant, recommended options): [PDF](https://raw.githubusercontent.com/wiki/UMR-CNRM/operadar/operadar_documentation.pdf), built from the LaTeX source `docs/latex/` of the repository. The wiki and the PDF are checked against the code and against each other by `tests/test_docs.py`.

# OPERADAR in a glimpse
###  INPUTs
To work properly `operadar` requires the following elements or files : 
* Model file (`.fa` for AROME files, `.nc` for MesoNH: 3D files or `.000.nc` profiler time series)
* Configuration file
* Lookup tables (created beforehand with the table generator executable). 

### OUTPUTs
The output fields are stored in a `.nc` file. An `--append` option is available to write the dual-pol fields into the input model file (see [Execution of the forward operator](https://github.com/UMR-CNRM/operadar/wiki/Execution-of-operadar) for more).
* X/Y grid horizontal coordinates (1D)
* model pressure levels vertical coordinates (1D)
* latitude/longitude fields (2D)
* dual-pol variables : $Z_{H}$, $Z_{DR}$, $K_{DP}$, $\rho_{HV}$ (3D)
* specific attenuation : $A_{H}$, $A_{V}$ (3D)
* temperature, altitude, contents and concentrations fields (3D)
* dataset attributes such as the horizontal resolution, the options used to compute the mixed-phase or simulate the radar data.

To check and analyse the outputs (CFADs as in David et al. 2025, quick look and sanity checks, cross-sections,
comparison of two runs, storm swaths), see [Plot tools](https://github.com/UMR-CNRM/operadar/wiki/Plot-tools).

### How to get the tables
* you can generate the tables with `generate_tables.sh` (see [Generation of the lookup tables](https://github.com/UMR-CNRM/operadar/wiki/Generation-of-the-lookup-tables) and the predefined [Lookup table configurations](https://github.com/UMR-CNRM/operadar/wiki/Lookup-table-configurations))
* at Météo-France you can access the default tables on HPC or Lustre (contact clotilde.augros@meteo.fr)

### Available radar bands :satellite: 
| Name | Wavelength | Frequency |
|:----:|:----------:|:---------:|
|`W`| 3.15 mm | 95.2 GHz |
|`Ka`| 8.4 mm | 35.7 GHz |
|`K`| 15.0 mm | 20.0 GHz |
|`Ku`| 20.0 mm | 15.0 GHz |
|`X`| 31.9 mm | 9.40 GHz |
|`C`| 53.2 mm | 5.64 GHz |
|`S`| 106.2 mm | 2.82 GHz |
|`L`| 190.4 mm | 1.57 GHz |

### Available hydrometeor types :snowflake:
| Shortcut | Corresponding type |
|:--------:|:------------------:|
|`cl`| cloud water over land |
|`cs`| cloud water over sea |
|`rr`| rain |
|`gg`| graupel |
|`hh`| hail |
|`ss`| snow |
|`ii`| pristine ice |
|`wh`| wet hail |
|`wg`| wet graupel |
|`ws`| melting snow (optional, Ryzhkov et al. 2011) |

# How to cite

If you use `operadar` in a published work, please cite the following papers:

* Augros, C., Caumont, O., Ducrocq, V., Gaussiat, N., & Tabary, P. (2016). Comparisons between S, C, and X band polarimetric radar observations and convective-scale simulations of HyMeX first special observing period. Quarterly Journal of the Royal Meteorological Society, 142, Issue S1, 347–362. [https://doi.org/10.1002/qj.2572](https://doi.org/10.1002/qj.2572)

* David, Cloé, et al. “Improved Simulation of Thunderstorm Characteristics and Polarimetric Signatures with LIMA Two-Moment Microphysics in AROME.” Atmospheric Measurement Techniques, vol. 18, no. 15, Aug. 2025, pp. 3715–45. Copernicus Online Journals, https://doi.org/10.5194/amt-18-3715-2025.


**Code availability section** of a paper: cite the version of OPERADAR used, archived on Zenodo (ask me for a
release matching the state of the code you used, see [Using OPERADAR in your work](#using-operadar-in-your-work)).
For example (Copernicus journals such as GMD or AMT):

> *Code availability.* The polarimetric radar forward operator OPERADAR (version vX.Y.Z) used in this study is
> available under the CeCILL-C licence at https://github.com/UMR-CNRM/operadar and is archived on Zenodo
> (Augros and David, YYYY, https://doi.org/10.5281/zenodo.NNNNNNN). The lookup tables were computed with the
> table generator of OPERADAR (configuration David2026PhD, X and W bands), based on the T-matrix code of
> Mishchenko and Travis (1994).

with the reference: Augros, C. and David, C.: OPERADAR: polarimetric radar forward operator for AROME and
Meso-NH, version vX.Y.Z, Zenodo [code], https://doi.org/10.5281/zenodo.NNNNNNN, YYYY.
(vX.Y.Z, YYYY and the DOI are those of the Zenodo record of the version used; the lookup table configuration and
bands are those of the study.)

You should also cite the Fortran 77 T-matrix code that is employed to generate the scattering coefficients with the T-matrix method:

* Mishchenko, M. I., & Travis, L. D. (1994). T-matrix computations of light scattering by large spheroidal particles. Optics Communications, 109(1), 16–21. [http://www.sciencedirect.com/science/article/pii/0030401894907315](http://www.sciencedirect.com/science/article/pii/0030401894907315)



# Major updates

## After v1.1.0 (in master, not yet in a release)
* **LIMA full 2-moment**: 2-moment snow, graupel and hail of LIMA (`NMOM_S`, `NMOM_G`, `NMOM_H` = 2; concentrations `CSNOW`, `CGRAUPEL`, `CHAIL` of Meso-NH), 2-moment melting graupel and hail; tables of `generate_tables.sh --lima-2m` with the PSD shape of PHYEX, as coefficients of one particle as a function of the mean mass M/N (2-moment tables about 100 times smaller and faster to make; 2-moment tables of the former layout, with a concentration axis, no longer read: `generate_tables.sh` makes them again per particle in a few seconds); check of the numbers of moments of the configuration; several ice habits of LIMA (`LCRYSTAL_SHAPE`): the concentrations `CICE2` to `CICE4` are added to `CICE` (see [Simulation configuration](https://github.com/UMR-CNRM/operadar/wiki/Simulation-configuration)).
* **Melting snow `ws`** (optional, Ryzhkov et al. 2011): lookup tables up to 5 °C (see [Generation of the lookup tables](https://github.com/UMR-CNRM/operadar/wiki/Generation-of-the-lookup-tables)).
* **`mixed_phase_parametrization = 'T_pos'`** restored: bright band of the operational AROME operator and of the Meso-NH radar simulator (Caumont et al. 2006), for comparisons with these operators; `'Fw_posg'` stays recommended.

## December 2026 (version v1.1.0)
Version v1.1.0 gathers the changes of November and December 2026. The report [What changes in operadar v1.1.0](https://github.com/UMR-CNRM/operadar/blob/master/docs/reports/2026-12_release_v1.1.0.md) lists them and shows their effect on AROME and MesoNH files, with a one-minute summary and the settings that give the results of v1.0.1. New options and models:
* **Snow PSD option** of the microphysics scheme, `snow_psd`: Wurtz et al. 2023 (W23) or Field et al. 2007 (F07ML, F07TR), with the integration of the lookup tables in Python (see [Recommended options](https://github.com/UMR-CNRM/operadar/wiki/Recommended-options)).
* **Pristine ice concentration** of the 1-moment schemes, `pristine_ice_concentration`: `'ICE3'` (default: `CIT` of the model file, or 528 m<sup>-3</sup> as ICE3 after nucleation when the file has none, e.g. AROME), `'Meyers_wsat'` (ICE3 nucleation at water saturation, increasing when the temperature decreases) or a constant (see [Simulation configuration](https://github.com/UMR-CNRM/operadar/wiki/Simulation-configuration)).
* **W band cloud radars**: ground-based (BASTA), airborne (RASTA) and spaceborne (EarthCARE-like) examples, attenuation along the vertical from `radar_altitude`, flight track sections.
* **MesoNH**: time series files (`.000.nc`): radar variables along the vertical profiles of the profilers over the whole period, compared with the reflectivity simulated by MesoNH (RARE); output files written without the boundary points; altitude of the levels as in MesoNH; clear list of the missing variables; files compressed with zstandard (netCDF4 >= 1.7.4, see the [FAQ](https://github.com/UMR-CNRM/operadar/wiki/FAQ)).
* **Smaller output files** (values rounded to a useful precision; options `full_precision_output` and `save_contents`), memory and disk space checks.
* **Documentation**: complete PDF documentation built from LaTeX, recommended options by use case, licence (CeCILL-C) and citation files.

**Changes of the results** (compared with v1.0.1, besides the corrections of the lookup tables of November 2026):
* **Radar constant**: \|K\|² is the conventional value of the band (0.93 at L, S, C and X bands, 0.75 at W band...), option `radar_K2`; Zh changes slightly, mostly at the high frequencies.
* **Gas attenuation** (`compute_attenuation = True`): the radar wavelength was passed in mm instead of metres, and the gas attenuation was almost zero. At W band it now reaches about 2.5-3 dB two-way across the troposphere in winter at mid-latitudes (more in humid air): `Zh_att` is lower.
* **Pristine ice concentration** of AROME (and MesoNH files without `CIT`): 528 m<sup>-3</sup> instead of 800 m<sup>-3</sup>; Zh of the pristine ice +1.8 dB, Kdp about -10 %. Set `pristine_ice_concentration = 800` to keep the previous value.
* epygram < 2.2 (epygram 2.2.0 crashes on import).

## November 2026
Bug fixes and speed-up (x5, x13 in parallel) of the lookup-table generator, David2025AMT and David2026PhD configurations, NetCDF tables, wet hail, sensitivity threshold, MesoNH reader fixes, plot tools, tests and documentation.

## April 2026
first release v1.0.0
include attenuation (gaz + hydrometeors) integration along the beam (for vertical pointing radar)
improve code robustness (addition of test functions, improvement of the hypercube interpolation function for LUT) 

## June 2025
OPERADAR software now includes an executable to generate the lookup tables. The scattering coefficients stored in the tables are computed both in the Rayleigh approximation and using the T-matrix method (see [Mishchenko and Travis 1994](https://www.sciencedirect.com/science/article/pii/0030401894907315?via%3Dihub)).

## April 2025
OPERADAR software now handles Meso-NH model files
