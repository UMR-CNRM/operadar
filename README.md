# OPERADAR "Observation oPErator for polarimetric RADAR"
OPERADAR is developed at CNRM (National Centre for Meteorological Research) 
to compute synthetic dual-polarization radar variables from model fields in a 3D grid.

The computed variables include reflectivity $Z_{H}$ , differential reflectivity $Z_{DR}$ , specific differential phase shift $K_{DP}$ , cross-correlation coefficient $\rho_{HV}$ and specific attenuation at horizontal and vertical polarizations $A_{H}$ and $A_{v}$ (3D).

It is adapted to read AROME and MesoNH atmospheric model files, and the available options (mass-density relations, particle size distributions) are consistent with the microphysics options currently available for these models.

OPERADAR is used for research applications, mainly for the evaluation of AROME and MesoNH microphysics schemes in the polarimetric radar space.
It currently requires a repository of lookup tables. These tables contain the scattering coefficients to compute the polarimetric variables, either in the Rayleigh or Mie scattering regime (with the T-matrix method). 

<span style='color:DodgerBlue;font-weight:bold'>------- NEW SINCE JUNE 2025 ! -------</span>
<br>OPERADAR software now includes an executable to generate the lookup tables. The scattering coefficients stored in the tables are computed both in the Rayleigh approximation and using the T-matrix method (see [Mishchenko and Travis 1994](https://www.sciencedirect.com/science/article/pii/0030401894907315?via%3Dihub)).

### INPUT
* Model file (`.fa` for AROME files or `.nc` for MesoNH)
* Configuration file
* Lookup tables (created beforehand with the table generator executable).
* For colleagues at CNRM, the default configuration of the tables can be found on HPC at `/home/augros/TmatCoefInt_SCXKaW/`

### OUTPUT : netcdf file with
* X/Y grid horizontal coordinates (1D)
* model pressure levels vertical coordinates (1D)
* latitude/longitude fields (2D)
* dual-pol variables : $Z_{H}$ , $Z_{DR}$ , $K_{DP}$ , $\rho_{HV}$ (3D)
* specific attenuation : $A_{H}$ , $A_{v}$ (3D)
* temperature, altitude, contents and concentrations fields (3D)
* dataset attributes such as the horizontal resolution, the options used to compute the mixed-phase or simulate the radar data.

# How to install
Install `operadar` in a dedicated virtual environment: [Installation-tutorial](https://github.com/UMR-CNRM/operadar/wiki/Installation-tutorial).

**Update**: `git pull` then `pip install -e .`, see [Updating OPERADAR](https://github.com/UMR-CNRM/operadar/wiki/Installation-tutorial#updating).
:warning: **Clone made before 1 December 2026**: the history of `master` was rewritten; do not run `git pull`, follow
[these commands](https://github.com/UMR-CNRM/operadar/wiki/Installation-tutorial#resync-clone) once instead.


# How to run
1) To work properly, lookup tables should be generated **before** running `operadar` (unless you have a direct access to the tables).
Steps to create the tables are available in [Generation of the lookup tables](https://github.com/UMR-CNRM/operadar/wiki/Generation-of-the-lookup-tables).<br>*--> If you already have access to the tables, you may skip this step.*
2) A configuration file is red by `operadar` to compute the polarimetric fields, according to your chosen parameterization. See [Simulation configuration](https://github.com/UMR-CNRM/operadar/wiki/Simulation-configuration) for extended explanations.
3) Finally, a shell executable is provided to launch the forward operator for one file at a time. However, `operadar` can be used within other algorithm, to loop on multiple files and eventually with varying configurations over files that share certain common parameters. Explanations are in [Execution of the forward operator](https://github.com/UMR-CNRM/operadar/wiki/Execution-of-operadar)

# Checking the lookup tables
Plot scripts to look at the tables (curves and 2D maps of the full tables) and to analyse the operadar outputs (CFADs as in David et al. 2025, quick look and sanity checks, cross-sections, comparison of two runs, storm swaths) are in `plot_tools/`; see [plot_tools/README.md](plot_tools/README.md) and the wiki page [Plot tools](https://github.com/UMR-CNRM/operadar/wiki/Plot-tools).
The changes made to the table generator in November 2026 are described in [docs/reports/2026-11_lookup_tables_update.md](docs/reports/2026-11_lookup_tables_update.md).

# Contributing
If you wish to contribute to the project, first, fork the code to create your own copy of the project (see https://docs.github.com/en/get-started/exploring-projects-on-github/contributing-to-a-project#creating-your-own-copy-of-a-project).

# How to cite
If you use `operadar` in a published work, please cite the following papers:
* Augros, C., Caumont, O., Ducrocq, V., Gaussiat, N., & Tabary, P. (2016). Comparisons between S, C, and X band polarimetric radar observations and convective-scale simulations of HyMeX first special observing period. Quarterly Journal of the Royal Meteorological Society, 142, Issue S1, 347–362. [https://doi.org/10.1002/qj.2572](https://doi.org/10.1002/qj.2572)
* David, Cloé, et al. “Improved Simulation of Thunderstorm Characteristics and Polarimetric Signatures with LIMA Two-Moment Microphysics in AROME.” Atmospheric Measurement Techniques, vol. 18, no. 15, Aug. 2025, pp. 3715–45. Copernicus Online Journals, https://doi.org/10.5194/amt-18-3715-2025.

You should also cite the Fortran 77 T-matrix code that is employed to generate the scattering coefficients with the T-matrix method:
* Mishchenko, M. I., & Travis, L. D. (1994). T-matrix computations of light scattering by large spheroidal particles. Optics Communications, 109(1), 16–21. [http://www.sciencedirect.com/science/article/pii/0030401894907315](http://www.sciencedirect.com/science/article/pii/0030401894907315)

# Testing
- After installing the environment (Python 3.12 or 3.13), run:
```bash
python -c "import operadar; import epygram; print('operadar OK, epygram', getattr(epygram,'__version__','unknown'))"
```
- To run the tests (from the repository root):
```bash
pip install -e ".[dev]"
pytest
```


Before making changes to the project, you should create a new branch and check it out. Try to be self explanatory for the name of the branch. Then, install operadar as a package with the aforementioned procedure.
**Documentation:** the wiki pages are generated from [docs/wiki/](docs/wiki/) (published to the wiki when master changes): edit them there, in the same pull request as the code. `tests/test_docs.py` checks that they stay consistent with the code (configuration options, `operadar()` arguments, files named, links, Python versions), and the tests run on GitHub for every push and pull request.

To ask for integration of your modifications, please open a pull request following https://docs.github.com/en/get-started/exploring-projects-on-github/contributing-to-a-project#making-a-pull-request.

# License
Copyright © 2018-2026 Météo-France and CNRS (CNRM). This software is governed by the open-source CeCILL-C license under French law, cf. [LICENCE.txt](LICENCE.txt); authors, contributors and third-party code are listed in [NOTICE.md](NOTICE.md), and how to cite operadar in [CITATION.cff](CITATION.cff). Downloading and using this code means that you have had knowledge of the CeCILL-C license and that you accept its terms.

