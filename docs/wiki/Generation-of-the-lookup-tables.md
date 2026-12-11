To work properly, the forward operator needs to have access to lookup tables. The codes that generate the tables are in Fortran, and require the installation of a Fortran compiler. There is one table per hydrometeor type and per frequency band (combinations among those available, see [here](https://github.com/UMR-CNRM/operadar/wiki#available-radar-bands)).

# 1. Fortran compiler installation
For this installation, we will use the `lapack` library.
1) First, clone the last version of `lapack` ([check here](https://github.com/Reference-LAPACK/lapack)).
   ```
   cd tables_generator/src
   mkdir libFortran
   cd libFortran
   git clone https://github.com/Reference-LAPACK/lapack.git
   ```
2) To compile the library, you need a `make.inc` file. Multiple examples of such a configuration file are available in the `INSTALL` folder, or you can simply use the `make.inc.example`. Go to the `lapack/` directory and do :
   ```
   cp make.inc.example make.inc
   make
   ```
   When the installation is completed, you should see on your terminal :
   ```
               -->   LAPACK TESTING SUMMARY  <--
      Processing LAPACK Testing output found in the TESTING directory
   SUMMARY             	nb test run numerical error   other error  
   ================   	===========	=================	================  
   REAL             	   1569648		0	(0.000%)	      0	(0.000%)	
   DOUBLE PRECISION	   1570470		0	(0.000%)	      0	(0.000%)	
   COMPLEX          	   980455		0	(0.000%)	      0	(0.000%)	
   COMPLEX16         	1030797		0	(0.000%)	      0	(0.000%)	

   --> ALL PRECISIONS	5151370		0	(0.000%)	      0	(0.000%)
   ```
3) Go back to `src/` and open `makefile_createTable`. Make sure the `LIBS` variable points to the previously installed version of `lapack` :
   ```shell
   LIBS = -L ./libFortran/lapack -llapack -lrefblas
   ```
   :pencil2: NOTE : You can install `lapack` wherever you like, but you need to check that the path specified in the makefile corresponds to your installation.

# 2. Creation of the lookup tables

Now that a compiler is installed, in `tables_generator/src/`, compile the Fortran code thanks to the makefile:
```
make -f makefile_createTable
```
An executable named `Tmat` should have appeared. Check that it is executable (if not, `chmod u+x Tmat`).  
:warning: The executable is not stored in git: compile it once after cloning, and again after any change of the Fortran source (e.g. after a `git pull`). If it is missing, `generate_tables.sh` stops at once and prints this command.  
`Tmat` and the integration over the PSD (`tables_generator/src/tmat_integration.py`) are launched by the shell script `generate_tables.sh` located at the root of the project. Thus, tables can be generated for different frequency bands, either with the default configuration or your personal configuration. They are stored under the `tables_generator/tables/` directory.
<!--- In `generate_tables.sh`, the creation of the tables is parallelized, and each output of the loop over the hydrometeor types is redirected to a `{band}_{hydrometeor}.log` file in the `./log/` directory. ---> 

Tables are created in a two-step process.
1) For a range of temperature, elevation, liquid water fraction (if applicable) and diameters, scattering coefficients of each hydrometeor class are computed and arranged in a first table by `Tmat`.
2) This first table is read by `tables_generator/src/tmat_integration.py` and an integration over a given particle size distribution (PSD) is performed, so new tables are created as a function of the hydrometeor content. Here, the PSD is inherited from one of the two French microphysics schemes : ICE3 (1-moment ; [Pinty and Jabouille, 1998](http://195.83.22.22/mesonh/dir_publication/pinty_jabouille_ams_ccp1998.pdf)) or LIMA (2-moments ; [Vié et al. (2016)](https://doi.org/10.5194/gmd-9-567-2016) and [Taufour et al. (2024)](https://doi.org/10.1002/qj.3283)). Currently, tables are generated twice (once with ICE3 PSD and once with LIMA PSD).

`tmat_integration.py` replaced the Fortran program `TmatInt` in December 2026 (same algorithm and same tables, within the 4 significant digits of the text output of `TmatInt`), and writes the tables directly in NetCDF. The options `--fortran-int` and `--text` of `generate_tables.sh` were removed with `TmatInt`.

**Snow PSD options.** The snow PSD is an option of the microphysics scheme (the mass-size relation of snow is the one of the scheme), integrated for snow (`ss`) and the solid part of melting snow (`ws`):
* default: gamma PSD of the scheme;
* `W23`: Wurtz et al. (2023), slope parameter a function of the temperature (the former scheme names `ICJW` and `LIMC` are ICE3 and LIMA with this option, still accepted by `tmat_integration.py`);
* `F07ML`, `F07TR`: [Field et al. (2007)](https://doi.org/10.1002/qj.104) mid-latitude and tropical (used by RTTOV-SCATT), a function of the snow content and of the temperature (limited to -60 to 0 °C).

The tables are named `TmatCoefInt_<scheme>-<option>_1M_<band>ss.nc` (e.g. `TmatCoefInt_ICE3-F07ML_1M_Css.nc`) and used by operadar with `snow_psd = 'F07ML'` (for example) in the configuration file. They are made by `generate_tables.sh --snow-psd F07ML,F07TR,W23 ...` or, for an existing table folder, e.g. C band of David2026PhD:
```
python tables_generator/src/tmat_integration.py David2026PhD ss C ICE3 1M --snow-psd F07ML --jobs 8
```

**LIMA full 2-moment** (`NMOM_S`, `NMOM_G`, `NMOM_H` = 2 in Meso-NH): `generate_tables.sh --lima-2m ...` adds the
2-moment LIMA tables of snow, graupel, hail and of the melting graupel and hail, `TmatCoefInt_LIMA_2M_<band>ss.nc`,
`gg`, `hh`, `wg`, `wh` (and `TmatCoefInt_LIMA-W23_2M_<band>ss.nc` for `LSNOW_T` when `W23` is in `--snow-psd`), with
the PSD shape of PHYEX for 2 moments (`tables_generator/param/LIMA_2M_constants.txt`). For an existing table
folder, e.g. W band of David2026PhD:
```
python tables_generator/src/tmat_integration.py David2026PhD gg W LIMA 2M --jobs 8
```

**2-moment tables: coefficients of one particle.** For a PSD of fixed shape (α, ν), the PSD of the content M and
of the concentration N is N times the PSD of one particle per m<sup>3</sup> of mass M/N. The 2-moment tables
(layout `per_particle`) therefore hold the coefficients of one particle per m<sup>3</sup> on the grid
`(Tc, ELEV, Fw, Mmean)`, Mmean = M/N the mean mass of the particles (kg), and operadar interpolates them at M/N and
multiplies them by N. Fw is a true axis for the melting species (one value, 0, for the dry species). Before
December 2026 the 2-moment tables had a concentration axis (`(Tc, ELEV, N, M)`, 91 values of N): the same
information 91 to 131 times larger, and no 2-moment melting species. These tables are no longer read by operadar
(message giving the command to make them again): `generate_tables.sh` makes them again per particle from the
`TmatCoefDiff` tables of the folder, in a few seconds per table, without T-matrix computation. To reproduce results
of operadar v1.1.0 or earlier, use that version with its tables. Sizes at W band: 2-moment graupel 157 MB → 0.6 MB, integrated in about 1 s instead of 1 minute;
2-moment melting graupel 1.0 GB (1-moment: 0.6 GB; with a concentration axis it would be about 76 GB).

**Melting snow (`ws`)**: parameter files `TmatParam_<band>ws_David2026PhD`, melting snow of
[Ryzhkov et al. (2011)](https://doi.org/10.1175/2010JAMC2363.1) (`DIEL = RY11ws`, `ARfunc = RYws`): the melted water
does not soak the snowflake (volume (1-Fw) m/ρs + Fw m/ρw, eq. 10), the permittivity mixes a dry snow matrix with water
inclusions and a water matrix with snow inclusions (Maxwell Garnett, eqs. 6-9), the axis ratio and the width of the
canting angle distribution change linearly with Fw to those of the raindrop (eqs. 14 and 21). `ws` is not in the
default list of `generate_tables.sh` (Tmat takes about 15 hours for the W band with 8 processes). The ws tables
stop at Tcmax = 5 °C (4 °C for the bands with a 2 °C step): at W band the T-matrix does not converge above
(large melting flakes), melting snow is
negligible above +5 °C, and operadar uses the last row above it. At C band and
0 °C, at constant precipitation rate, this uniform model gives a bright band about 2 dB above the rain (1 and
5 mm/h); the wet graupel model of Le Bastard used before (`DIEL = LBwetgr`, a shell that is 90 % water at once) gave
about 20 dB. Ryzhkov et al. (2011) note that a non-uniform water distribution gives a more realistic bright band.
operadar computes the melting snow when `'ws'` is in `hydrometeors_moments` and its tables exist (mixed phase where
rain coexists with snow, as graupel and hail).

## a. Predefined configurations
These modes create the tables for a given frequency band and for all hydrometeor types (some might be unavailable depending on the chosen band), from predefined parameter files that **should not** be modified. Two configurations are available (see [Lookup table configurations](https://github.com/UMR-CNRM/operadar/wiki/Lookup-table-configurations) for their options and their differences):
* `--David2026PhD` (all bands: L, S, C, X, Ku, K, Ka, W), the **default** configuration: `--default` is an alias for it;
* `--David2025AMT` (C band): the options of [David et al. (2025)](https://doi.org/10.5194/amt-18-3715-2025), no canting and spherical pristine ice.

Both cover elevations from 0° to 90° every 10° (ground, vertically pointing and spaceborne radars).

To generate the default tables in C band, at the root of the project, run :
```
./generate_tables.sh --default --band C -j 8
```
or
```
nohup ./generate_tables.sh --default --band C -j 8 > resuCband 2>&1 &
```
and for another band or configuration, e.g. `./generate_tables.sh --default --band W -j 8` or `./generate_tables.sh --David2025AMT --band C -j 8`.
The option `-j N` runs `Tmat` and the integration over the PSD as N parallel processes (blocks of temperatures; the tables are identical to a run with `-j 1`). Use the number of cores of your machine, e.g. `-j $(nproc)`. With `-j 8`, the whole C band set (ICE3 and LIMA, 10 elevations) takes about 25 minutes for David2025AMT and 30 minutes for David2026PhD (the averaging over the orientations of `canting=orient` costs a little more); in NetCDF, the tables of one band take about 1 GB.

Tables will be stored under `tables_generator/tables/<configuration>/` (e.g. `tables/David2026PhD/`) and named after the hydrometeor type, the frequency band, and the microphysics scheme and number of moments used for the integration over the diameters. For example, `TmatCoefInt_ICE3_1M_Crr.nc` will be the table of scattering coefficients in rain, simulated by a C band radar and with the ICE3 PSD (`TmatCoefInt_LIMA_2M_Crr.nc` with the 2-moment LIMA PSD). The single-particle tables are `TmatCoefDiff_Crr.nc`, and the `Tmat` logs `Tmat_Crr.log`.

### Table format (NetCDF)
`Tmat` writes text tables, which `generate_tables.sh` converts to NetCDF (`<table>.nc`, about 10 times smaller) before deleting the text files; `tmat_integration.py` reads them and writes the integrated tables directly in NetCDF. This needs a Python with `xarray`, `netCDF4` and `scipy` (the operadar environment): activate it before running the script, or give it with `PYTHON=/path/to/python ./generate_tables.sh ...`.

In a NetCDF table, each column of the former text table is a variable on the grid of the table:
* `TmatCoefInt_*`: dimensions `(Tc, ELEV, Fw, M)` for 1-moment species (M in kg/m³), `(Tc, ELEV, Fw, Mmean)` for 2-moment species and pristine ice (coefficients of one particle per m³, Mmean = M/N in kg, attribute `layout = per_particle`; tables made before December 2026: `(Tc, ELEV, N, M)`, N in m⁻³, no longer read by operadar);
* `TmatCoefDiff_*`: dimensions `(Tc, ELEV, Fw, D)` (D in mm).

Variables: `sighh`, `sigvv`, `REdeltaco`, `IMdeltaco`, `zhh`, `zdr`, `kdp`, `rhohv`, `Ah`, `Av` (T-matrix), the same with the suffix `R` (Rayleigh), `RR` (rain rate) and `Mfrac` for the integrated tables, and `Dm`, `Deq`, `Deqm`, `Deqr`, `Deqrm` for the single-particle tables. The header parameters (`Tcmin`, `Tcstep`, `ELEVmax`, `expMmin`, `LAM`, `canting`, `ARfunc`...) are global attributes. Values are stored in single precision (as computed by the Fortran programs) and compressed.

**Radar constant.** `zhh` and `zhhR` are 10 log10(λ⁴/(π⁵ |K|²) σ<sub>hh</sub>) with the conventional |K|² of the radar band, the value used by the radar processing and by operadar (option `radar_K2`): 0.93 (L, S, C, X), 0.925 (Ku), 0.92 (K), 0.88 (Ka), 0.75 (W), whatever the temperature (global attribute `K2` of the tables). Tables generated before December 2026 used |K|² of water at each temperature; `python tables_generator/tools/set_radar_constant.py <table folder>` recomputes their `zhh` and `zhhR` from `sighh` and `sighhR` (the other variables do not depend on |K|²). operadar computes Zh from `sighh`, so its results do not depend on these columns.

The tables can be read and plotted directly with `xarray`, e.g.
```python
import xarray as xr
ds = xr.open_dataset("tables_generator/tables/David2026PhD/TmatCoefInt_ICE3_1M_Crr.nc")
ds.zdr.sel(Tc=10, ELEV=0, Fw=0).plot(x="M", xscale="log")
ds.kdp.sel(Tc=10, Fw=0).sel(M=1e-3, method="nearest").plot()   # Kdp as a function of the elevation
```
or looked at with `ncdump -h` or `ncview`. operadar reads only the variables it needs. `python operadar/read/table_io.py to-netcdf TABLE` converts a text table (e.g. from an older version) to NetCDF; `generate_tables.sh` also converts the text tables it finds in the output folder.

:warning: Existing tables are kept: `generate_tables.sh` only computes the missing ones. To regenerate a table (e.g. after an update of the code or of the parameter files), delete the old `TmatCoefDiff_*` and `TmatCoefInt_*` files (`.nc` or text) first.

:pencil2: NOTE : Hail and wet hail tables are not computed at Ku, K, Ka and W bands for now (`SKIP_TYPES` in `generate_tables.sh`). Dry graupel and hail tables stop at 0 °C (solid ice cannot be warmer); operadar uses the 0 °C values above. Wet graupel and wet hail tables go up to 30 °C.


## b. Customized configuration
To increase the program's flexibility, you are allowed to modify, for each hydrometeor class and frequency band combination, the parameters used to compute the tables. These files are stored in the `tables_generator/param/` folder, and named as follows : `TmatParam_{band}{hydrometeor}`. **Please do not modify** the `TmatParam_*_David2025AMT` and `TmatParam_*_David2026PhD` files.  
If you take a closer look at the `TmatParam_Crr` file, you will see that all options are filled in. The base files `TmatParam_{band}{hydrometeor}` are the default configuration (David2026PhD) at all bands, so a new configuration only needs the options you want to change. You can refer to the next section to learn more about the available parameterizations.

To use these customized files (e.g. for band C), run
```
./generate_tables.sh --newConf nameOfMyNewConf --band C
```
The base files are copied to `TmatParam_{band}{hydrometeor}_nameOfMyNewConf` (kept for traceability) and the tables are stored under `tables_generator/tables/nameOfMyNewConf/`, still named `TmatCoefInt_{microphysics}_{moments}_{band}{hydrometeor}.nc`.

# Parameterization options and references
`TmatParam_{band}{hydrometeor}` are used to launch the creation of the tables for individual hydrometeor type and frequency band. All files contain the following parameterization options that you may want to adjust for a customized configuration of the radar forward operator. Please note that some options are only available for specific types of hydrometeor.

| Key | Description | Used for | Options |
| :---: | --- | :---: | --- |
|`canting`|Turn on/off the oscillation of the particle|all hydrometeors|<ul><li>`nocant`= no canting</li><li>`orient`= canting by averaging the scattering over the orientations of the particles (Gaussian distribution of the axis around the vertical, of standard deviation `sigbeta`, uniform azimuth), valid at any elevation (recommended)</li><li>`analyt`= canting based on the analytical solutions of Ryzhkov et al. 2011, eq. 20: only valid at low elevation (a warning is printed above 10°)</li></ul>|
|`sigbeta`|Standard deviation of the canting angle.<br>If canting is turned off, this parameter will have no effect|all hydrometeors|Any float value (in degree)|
|`DIEL`|Complex dielectric function|all hydrometeors|<ul><li>Only applicable for `rr` :</li><ul><li>`Liebe91` [Liebe et al. (1991)](https://doi.org/10.1007/BF01008897)</li></ul><li>Applicable for `ss`, `gg`, `ii`, `hh` :</li><ul><li>`RY19dry` [Ryzhkov et al. (2019)](https://doi.org/10.1007/978-3-030-05093-1_4)</li></ul><li>Applicable for wet hydrometeors (`wg`, `wh`) :</li><ul><li>`LBwetgr` [Le Bastard (2019)](https://theses.hal.science/tel-04169882v1)</li></ul><li>Applicable for melting snow (`ws`) :</li><ul><li>`RY11ws` [Ryzhkov et al. (2011)](https://doi.org/10.1175/2010JAMC2363.1), eqs. 4-10</li></ul><li>Applicable for all hydrometeors :</li><ul><li>`MGwMA08` [Matrosov (2008)](https://doi.org/10.1109/TGRS.2008.915757) using the Maxwell Garnett weighted rule</li></ul></ul>|
|`ARfunc`| Axis ratio function |all hydrometeors|<ul><li>Only applicable for `rr`:</li> <ul><li>`BR02` [Brandes et al. (2002)](https://doi.org/10.1175/1520-0450(2002)041%3C0674:EIREWA%3E2.0.CO;2)</li></ul><li>Only applicable for `ss`:</li><ul><li>`AUds` [Augros et al. (2016)](https://doi.org/10.1002/qj.2572)</li></ul><li>Applicable for `gg` and `hh` :</li> <ul><li>`RYdg` [Ryzhkov et al. (2011)](https://doi.org/10.1175/2010JAMC2363.1)</li></ul><li>Applicable for wet hydrometeors (`wg`, `wh`) :</li><ul><li>`RYwg` [Ryzhkov et al. (2011)](https://doi.org/10.1175/2010JAMC2363.1)</li></ul><li>Applicable for all hydrometeors :</li> <ul><li>`CNST` constant axis ratio</li></ul></ul>|
|`ARcnst`| Axis ratio value |all hydrometeors|Any float value (no unit)|
|`DSTYfunc`|Density function|all hydrometeors|<ul><li>Only applicable for `ss` :<ul><li>`ZA05`= [Zawadzki et al. (2005)](https://doi.org/10.1175/JAS3563.1) --> the density formula is multiplied by `Frim` </li> <li>`BR07`= [Brandes et al. (2007)](https://doi.org/10.1175/JAM2489.1) climatological relationship</li> <li>`LS15`= [Leinonen and Szyrmer (2015)](https://doi.org/10.1002/2015EA000102) --> the selection of their density model (A or B) is based on `Frim` parameter. </li></ul></li><li>Applicable for all hydrometeors :<ul><li>`RHOX`= classic density calculation (mass/volume)</li></ul></li></ul>|
|`Frim`|Degree of riming|`ss`|This parameter is used in conjunction with the `DSTYfunc` (when applicable):<ul><li>Unrimed snow :</li><ul><li>`Frim=1` + `DSTYfunc=ZA05` (green plain curve in <a href="#rho-D_fig">Figure 1</a>) or `DSTYfunc=LS15` (red plain curve in <a href="#rho-D_fig">Figure 1</a>)</li></ul><li>Rimed snow :</li><ul><li>`Frim > 1` + `DSTYfunc=ZA05` (e.g. green dashed curve for `Frim=20` in <a href="#rho-D_fig">Figure 1</a>)</li><li>`1<Frim<3` + `DSTYfunc=LS15` : use the formula of model A (red dashed curve in <a href="#rho-D_fig">Figure 1</a>)</li><li>`Frim>3` + `DSTYfunc=LS15` : use the formula of model B (red pointed curve, not visible in <a href="#rho-D_fig">Figure 1</a>)</li></ul></ul>|
|`LAM`|Wavelength|all hydrometeors|Any float value (in mm) that matches with the `band` argument (second line in the configuration file).|

:hammer: **N.B.** The parameters `ELEV`, `Tc`, `expD`, `Fw` + `min`, `max` or `step` (e.g. `ELEVmin` `ELEVmax` `ELEVstep`) are used to compute the scattering coefficients over a range of elevations, temperatures, diameters, and liquid water fraction. For instance, `ELEVmin=0` `ELEVmax=90` `ELEVstep=90` will produce tables with only `0` or `90°` elevation angles (simulate horizontal or vertical pointing radar). 

The steps of the predefined configurations were chosen with a grid accuracy study, so that the linear interpolation of operadar stays within 0.05 dB for Zh, 0.02 dB for Zdr and 1 % for Kdp and Ah (elevation step 10°; diameter step `expDstep` 0.02; temperature step 5 °C for ice, snow, rain and cloud (2 °C for Ka-band rain), 10 °C for graupel and hail, 2 °C for wet graupel/hail (1 °C at K, Ka, W); Fw step 0.01). See `tables_generator/tools/grid_study/SUMMARY.md` before changing them. The integrated tables use a content step of 0.02 in log10(M) and, for 2-moment species, a concentration step of 0.1 in log10(N).

***

<a name="rho-D_fig"> <img src="https://github.com/user-attachments/assets/938d2079-e345-4049-842b-9b7fffd81e94"> </a>
<p align=center>
<strong>Figure 1 : Different density-diameter relationships implemented in OPERADAR. Diameters (x-axis) are in mm.</strong>
<br>This figure has been realized with the online plot tool Desmos.</p>

***

# Constants of the microphysics schemes (PHYEX)
The particle size distributions (PSD) of the tables are those of the microphysics schemes of
[PHYEX](https://github.com/UMR-CNRM/PHYEX) (AROME and Meso-NH). Their constants are in
`tables_generator/param/<scheme>_constants.txt`, one line per species:

| Column | Meaning | PHYEX (e.g. snow) |
|---|---|---|
| `aj`, `bj` | mass-size relation m = a D<sup>b</sup> (kg, m) | `XAS`, `XBS` |
| `alphaj`, `nuj` | shape of the generalized gamma PSD N(D) = N<sub>0</sub> (α/Γ(ν)) λ<sup>αν</sup> D<sup>αν-1</sup> exp(-(λD)<sup>α</sup>) | `XALPHAS`, `XNUS` |
| `Xj`, `Cj` | N<sub>0</sub> = C λ<sup>x</sup> of the 1-moment species (for the cloud water, N = C) | `XCXS`, `XCCS` |
| `ccj`, `ddj` | fall speed v = c D<sup>d</sup>, used for the melting species (`ws`, `wg`, `wh`) | `XCS`, `XDS` |

Files: `ICE3` and `LIMA` (default options of PHYEX), `LIMA_2M` (2-moment snow, graupel and hail of LIMA: the
lines of these species with the shape parameters of `NMOM_S`, `NMOM_G`, `NMOM_H` = 2), `ICJW` and `LIMC` (snow PSD of Wurtz et al. 2023, `LSNOW_T`
in PHYEX), `F7ML` and `F7TR` (ICE3 with the snow PSD of Field et al. 2007). The concentration of the 2-moment
species (pristine ice, and rain and cloud water of LIMA) is that of the model, so `Xj` and `Cj` are not used for
them. The nucleation constants of the ICE3 pristine ice are in `operadar/microphysics/ice_concentration.py`.

**PHYEX options supported**: the tables correspond to the default options of PHYEX, which are those of
AROME-France: `CPRISTINE_ICE = 'PLAT'` (ICE3) and `CPRISTINE_ICE_LIMA = 'PLAT'`, `LCRYSTAL_SHAPE = .FALSE.`,
`LICE3 = .FALSE.` (LIMA), `LICE_T = .FALSE.`, `XFRMIN_NAM(16:17) = 0`, 1-moment snow, graupel and hail in LIMA;
`LSNOW_T = .TRUE.` with `snow_psd = 'W23'`; the 2-moment snow, graupel and hail of LIMA (`NMOM_S`, `NMOM_G`,
`NMOM_H` = 2: α = 1, ν = 2, 2 and 5; with `LSNOW_T` the snow keeps the W23 shape, α = 1, ν = 1.3) with the tables of
`--lima-2m`. With `LCRYSTAL_SHAPE = .TRUE.` (several ice habits, concentrations `CICE`, `CICE2`, `CICE3`, `CICE4`)
operadar adds the concentrations of the habits and computes all the ice with the plate table of the scheme, with a
warning: the mass-size relation and the shape of each habit are not taken into account. ICE-T needs other constants
and tables. LIMA has one cloud droplet
PSD over land and sea (α = 3, ν = 1): operadar uses the `cs` tables for LIMA whatever `cloud_water_over`.

**Checking the constants against PHYEX**: `tables_generator/tools/check_phyex.py` reads the PHYEX source files
(GitHub, or a local clone with `--phyex`), lists the changes of the constants and options since the reference
version (`tables_generator/param/phyex_reference.json`), and compares the constants of operadar with PHYEX (the
known differences, with their reason, are listed in the script). It runs on GitHub on the 1st of each month and
opens an issue when PHYEX changed. After a change of PHYEX: update the constants of operadar if needed (and the
tables), then run `python tables_generator/tools/check_phyex.py --update` to make the current PHYEX the reference.
`tests/test_phyex_constants.py` checks the constants against the reference without internet.

***

# 3. Checking the tables with the plot tools
The scripts of the `plot_tools/` folder plot the tables (run them from this folder; figures are written to `plot_tools/IMG/`). The full guide, with all the options, is [plot_tools/README.md](https://github.com/UMR-CNRM/operadar/blob/master/plot_tools/README.md).

| Script | What it shows | Configuration |
|---|---|---|
| `plot_tables_2D.py` | 2D maps of the full tables: content × temperature, content × Fw, diameter × temperature, diameter × Fw (2-moment species and pristine ice: at a chosen concentration N, option `--N`) | command line |
| `plot_D_M_varpol_alltypes.py` | curves of all types on one figure (one band), as a function of the content M or of the diameter D | variables at the top of the file |
| `plot_D_M_varpol_Rayleigh.py` | one panel per type, one curve per band, T-matrix and Rayleigh | variables at the top of the file |
| `plot_theoretical_varpol.py` | sensitivity to the table options (axis ratio, density, dielectric function, Fw, N...) | command line |
| `plot_2Dmaps.py` | maps of the simulated radar variables (operadar outputs) | variables at the top of the file |

**Verification report.** `python plot_tables_check.py --band C` (one band: 2D maps of every table) or `python plot_tables_check.py --bands all` (multi-frequency curves) chains the inventory of the tables, automatic checks (integrity, Rayleigh limit, spheres, coverage of the size distribution, smoothness, tables read by operadar) and the figures, and writes a report (`report.html`) in `plot_tools/IMG/tables_check/`: run it after each change of the tables.

**Start with the 2D maps** to check a new set of tables:
```
cd plot_tools
python plot_tables_2D.py --band C                                   # ICE3, all types, David2026PhD tables
python plot_tables_2D.py --band C --micro LIMA --types rr cl cs ii  # 2-moment LIMA species
python plot_tables_2D.py --band W --config David2025AMT --types ss --vars Zh Zdr --Tc -20
python plot_tables_2D.py --band C --types rr wg --elev 60             # at 60° elevation
```
For each type they show Zh, Zdr, Kdp, rhohv, Ah and the difference with the Rayleigh approximation (Mie effects), for the two tables of the type: the **single-particle** table (`single_particle_*.png`, one particle of diameter D, the same for every scheme: to check the T-matrix computation) and the **integrated** table (`integrated_*.png`, values for the size distribution of the scheme, those used by operadar; for the 2-moment species and pristine ice, `integrated_*_MoverN-Tc.png` shows the per-particle table as stored, as a function of the mean mass M/N, valid for every concentration, and `integrated_*_M-Tc.png` the values for the concentration of option `--N`). A caption under each figure recalls its content and what to check. The maps of the integrated tables also show `Mfrac`, a variable of the `TmatCoefInt_*` tables: the fraction of the content M carried by particles inside the diameter range of the table, computed from the size distribution. **Hatched areas (Mfrac < 0.99) are where the size distribution is cut by the table, so the values there are too low.** In realistic conditions this only happens for ICE3 snow above about 6 g/m³, for very heavy ice crystals and for drizzle-size LIMA cloud drops.

Then use the curves for a closer look, e.g. in `plot_D_M_varpol_alltypes.py` set
```python
micro="ICE3"
band,color_list,typeh_list ='C',['b','k','c','g','gray','gray','r'],['rr','cl','ss','ii','gg','wg','hh']
listplot=['M','D']
listvar=['Zh','Zdr','Kdp']
```
and run `python plot_D_M_varpol_alltypes.py`. When a requested temperature or Fw is not on the table grid, the scripts use the closest value and print a warning. The 2-moment species and pristine ice (tables per particle) are shown for the concentrations `Nii` and `N2M` set at the top of the scripts.

# 4. Comparing two versions of the tables

Before a release that changes the tables, compare the new tables with those of the previous version (and the
operadar outputs of a few reference cases) with `tables_generator/tools/compare_versions.py`:
```
python tables_generator/tools/compare_versions.py <reference folder> tables_generator/tables/David2026PhD \
       --out docs/reports/<date>_tables_vs_<version> --bands C W \
       --expected tables_generator/tools/expected_differences_since_v1.0.1.txt \
       --outputs <reference output 1>.nc <new output 1>.nc ...
```
The tables may be of any version and format (text tables of the Fortran `TmatInt`, 2-moment tables with a
concentration axis, per-particle tables): both versions are evaluated at the same points (temperature, elevation,
Fw, content M, concentration N), the nodes of the reference table, leaving out the points where the size
distribution is mostly outside the table (`Mfrac` < 0.9). The report (`report.md`) gives:
* the integrity of the new tables (layout, column names, non-finite values) and the tables read by operadar for
  each band and scheme;
* the tables found in one version only;
* the differences per table and variable (median, 99th percentile, maximum; zhh, zdr in dB, linear coefficients
  as 10 log10 of the ratio), and the tables above the tolerances with the explanation of the expected differences
  (file `--expected`, one rule `glob pattern[:variables] | explanation` per line): **a flagged table without
  explanation must be understood before the release**;
* the differences of the operadar outputs (`--outputs`, points with Zh > -20 dBZ);
* figures: curves of each type for the two versions (`fig/curves_<band>_<scheme>.png`) and maps of the
  differences of the flagged tables (`fig/change_<table>.png`).

The full set of curves and 2D maps of section 3 is only needed for a major change (scattering method, particle
parameters); for the other changes the figures of the comparison are enough. The tables are too large for the
continuous integration: run the comparison locally before each release, and keep the tables of each released
version (with the version number) so that the next version can be compared with them.
