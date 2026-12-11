# OPERADAR "Observation oPErator for polarimetric RADAR"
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

The documentation is in the [wiki](https://github.com/UMR-CNRM/operadar/wiki) (installation, configuration, recommended options, lookup tables, plot tools, latest changes in [Major updates](https://github.com/UMR-CNRM/operadar/wiki#major-updates)) and in the [PDF documentation](https://raw.githubusercontent.com/wiki/UMR-CNRM/operadar/operadar_documentation.pdf).

# Using OPERADAR in your work
OPERADAR is free software (CeCILL-C licence). If you plan to use it in a study, I would be grateful if you could let
me know (clotilde.augros@meteo.fr), and in any case **before any publication or presentation of results obtained
with it**. The right options (lookup tables, mixed phase, snow and ice assumptions, radar band and geometry) depend
on the model, the microphysics scheme and the radar, and some combinations are still being evaluated: I would be
happy to help you choose the most suitable ones and, where it makes sense, to be involved in the work. This also
helps to follow and acknowledge the uses of OPERADAR, which is essential to keep developing it. Before the
submission of a paper, I can also make a release of OPERADAR (Git tag and Zenodo DOI) that corresponds exactly to the
version used in the study, to be cited in the code availability section (see [How to cite](#how-to-cite)).

# Inputs and output
### Inputs
* Model file (`.fa` for AROME files, `.nc` for MesoNH: 3D files or `.000.nc` profiler time series)
* Configuration file
* Lookup tables (created beforehand with the table generator, see [Generation of the lookup tables](https://github.com/UMR-CNRM/operadar/wiki/Generation-of-the-lookup-tables)); at Météo-France, the default tables are available on HPC and Lustre (ask for the path by e-mail).

### Output
A NetCDF file with the polarimetric variables, the specific attenuations, the model temperature, altitude, contents and concentrations, and the options of the simulation as attributes (see the [wiki](https://github.com/UMR-CNRM/operadar/wiki#outputs)).


# How to install
Install `operadar` in a dedicated virtual environment: [Installation-tutorial](https://github.com/UMR-CNRM/operadar/wiki/Installation-tutorial).

**Update**: `git pull` then `pip install -e .`, see [Updating OPERADAR](https://github.com/UMR-CNRM/operadar/wiki/Installation-tutorial#updating).
:warning: **Clone made before 1 December 2026**: the history of `master` was rewritten; do not run `git pull`, follow
[these commands](https://github.com/UMR-CNRM/operadar/wiki/Installation-tutorial#resync-clone) once instead.


# How to run
1) To work properly, lookup tables should be generated **before** running `operadar` (unless you have a direct access to the tables).
Steps to create the tables are available in [Generation of the lookup tables](https://github.com/UMR-CNRM/operadar/wiki/Generation-of-the-lookup-tables).<br>*--> If you already have access to the tables, you may skip this step.*
2) A configuration file is read by `operadar` to compute the polarimetric fields, according to your chosen parameterization. See [Simulation configuration](https://github.com/UMR-CNRM/operadar/wiki/Simulation-configuration) for extended explanations.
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

**Use of generative AI:** parts of the code were refactored and optimised with the help of a generative AI coding
assistant. All changes are reviewed by the developers and checked systematically (automated tests, comparison of the
lookup tables and of the outputs with reference versions).

# License
Copyright © 2018-2026 Météo-France and CNRS (CNRM). This software is governed by the open-source CeCILL-C license under French law, cf. [LICENCE.txt](LICENCE.txt); authors, contributors and third-party code are listed in [NOTICE.md](NOTICE.md), and how to cite operadar in [CITATION.cff](CITATION.cff). Downloading and using this code means that you have had knowledge of the CeCILL-C license and that you accept its terms.

