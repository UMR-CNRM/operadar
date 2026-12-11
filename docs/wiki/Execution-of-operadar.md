# Tmatrix lookup tables
To run, operadar needs pre-computed tmatrix lookup tables.
You can either create these tables yourself following the [lookup tables wiki](https://github.com/UMR-CNRM/operadar/wiki/Generation-of-the-lookup-tables) or request them to clotilde.augros@meteo.fr. The location of the tmatrix tables (directory) has to be written in the configuration file (see below).  

# Configuration file
The user must set up, beforehand, a configuration file based on the template provided `./configFiles/template.py`. Please, do not modify the template directly. Instead, make a copy of the file in `./configFiles/` and name it differently. The configuration file options are explained [here](https://github.com/UMR-CNRM/operadar/wiki/Simulation-configuration).

Ready-to-use examples are provided in `./configFiles/`:

| File | Model | Radar |
|---|---|---|
| `test_AROME_Cband.py` | AROME `.fa`, subdomain over the south-east of France | C band, horizontal beam at each grid point (`cnst_angle = 0`) |
| `test_AROME_Wband_BASTA.py` | AROME `.fa`, subdomain around SIRTA (Palaiseau) | W band, ground-based cloud radar looking up (BASTA-like, -50 dBZ at 1 km), attenuation from the ground (`Zh_att`) |
| `test_AROME_Wband_RASTA.py` | AROME `.fa`, subdomain over the north-east of France | W band, airborne cloud radar at 7 km looking down and up (RASTA-like, -35 dBZ at 1 km), attenuation from the aircraft (`Zh_att`); example flight track `plot_tools/tracks/RASTA_example_track.csv` |
| `test_AROME_Wband_EarthCARE.py` | AROME `.fa`, subdomain over the centre-east of France | W band, spaceborne cloud radar looking down from 393 km (EarthCARE-like): attenuation from the model top (`Zh_att`), sensitivity about -35 dBZ |
| `test_MesoNH_Cband.py` | MesoNH `.nc`, subdomain around a cyclone near La Réunion | C band, horizontal beam at each grid point |
| `test_MesoNH_LIMA2M_Wband_RASTA.py` | MesoNH `.nc` of a LIMA run with 2-moment snow and graupel (no file distributed) | W band, airborne cloud radar looking down and up (RASTA-like), LIMA full 2-moment tables (option lima-2m of `generate_tables.sh`, see Generation of the lookup tables), attenuation from the aircraft (`Zh_att`) |
| `test_MesoNH_profiles.py` | MesoNH time series file `.000.nc` (vertical profiles of the profilers, see below) | W band, cloud radar at the ground looking up, attenuation (`Zh_att`), comparison with the reflectivities of MesoNH |

The paths in the configuration files (`./modelFiles/...`, `./operadarFiles/...`, `./tables_generator/tables/...`) are relative to the directory where operadar is launched: **run operadar from the root of the repository** (`cd $HOME/operadar`).


# MesoNH files
operadar reads the 3D fields of the MesoNH netCDF files of a simulation:
* backup files (e.g. `HUM25.2.SEG07.001.nc`) and diagnostic files that contain the 3D mixing ratios;
* output files of MesoNH 6 written without the boundary points (halo: one extra point on each side of the domain
  and one level below the ground) and without the absorbing layer at the top (e.g. `HUM25.2.SEG07.OUT.004.nc`):
  without `ZS` (orography), the orography is read in another file of the same simulation in the same folder
  (same name up to the second dot, grid containing the grid of the file), otherwise the altitudes are the
  heights above the ground (warning); without `RHOREFZ`, the dry air density is computed from the pressure,
  temperature and water vapour; without `CIT`, the pristine ice concentration is set by the option `pristine_ice_concentration` (528 m<sup>-3</sup> by default);
* time series files (`.000.nc`): vertical profiles of the profilers (see below).

The altitude of the levels is that of MesoNH: its terrain-following levels (Gal-Chen and Somerville 1975 coordinate)
follow the orography near the ground and become flat at the model top, Z = ZS + z (1 - ZS / ZTOP), z being the
height of the level over a flat ground (variable `level`, centre of the grid cells).
If variables needed by the configuration are missing, operadar stops at once with their list, e.g. for a
diagnostic file written without the hydrometeors:
```
/!\ ERROR /!\ The MesoNH file ./modelFiles/MesoNH/ARP2KM_6H.1.SEG02.001diag.nc cannot be used: variables missing ...
    RCT                       mixing ratio of cloud water
    RRT                       mixing ratio of rain
    ...
  The file has no hydrometeor mixing ratio (RCT, RRT, RIT, RST, RGT...): it is probably a diagnostic file ...
```

# MesoNH time series files (vertical profiles)
A MesoNH time series file (the `.000.nc` file of a segment, e.g. `ARP2KM_6H.1.SEG02.000.nc`) has no 3D field:
it holds the time series of the virtual profilers of the simulation (group `Profilers`: one subgroup per profiler,
with the variables on the model levels at each output time). operadar recognizes this type of file (group
`Profilers`, no 3D field) and simulates the radar variables **along the vertical profiles of all the profilers, at
every time of the file**, with the same options as for a 3D file:
```
$ python -m operadar ARP2KM_6H.1.SEG02.000.nc test_MesoNH_profiles
```
* Output: one file `dpolvar_MesoNH_<scheme>_<band>band_profiles_<first time>-<last time>.nc` with the variables
  (profiler, time, level), the altitude of the levels `Alt` (profiler, level), the latitude and longitude of the
  profilers, and the temperature, contents and concentrations of the profiles.
* The reflectivities simulated by MesoNH along the profiles (`RARE`, `RAREatt`, with the radar of the MesoNH
  configuration) are added as `Zh_MesoNH` and `Zh_att_MesoNH`, for comparison.
* The radar looks along `cnst_angle` at each point (90: vertically pointing radar; the sensitivity and the
  attenuation then use the range from `radar_altitude`). `subDomain`, `radarloc`, `--append` and
  `save_netcdf_single_hydrometeor` are not used.
* Time-height plots: `plot_tools/plot_profiles.py` (see [Plot tools](https://github.com/UMR-CNRM/operadar/wiki/Plot-tools)).

# Activate your environment
See the [Installation tutorial](https://github.com/UMR-CNRM/operadar/wiki/Installation-tutorial) section. If not already activated, run :
```
$ source $HOME/virtual_envs/operadar_env/bin/activate
```
If you forgot the name of your environment, you can list the available environments with :
```
find $HOME -name "*activate" -type f
```

# Quick execution
For example, from the root of the repository:
```
$ cd $HOME/operadar
$ python -m operadar "historic.arome.franmg-01km30+0018:00.fa" test_AROME_Cband
```

OPERADAR comes with a command line interface. This method is suitable for one file at a time and runs in a terminal. To show the help :
```
>>> $ python -m operadar --help

usage: python3 -m operadar [-h] [--append] [--verbose] filename config

positional arguments:
  filename    Only the name of the input file, not the entire path. Use the
              config file to provide the path to access the file.
  config      Name of the configuration file. Before running the code, you
              need to create a configuration file in ./configFiles/ based on
              the template provided.

options:
  -h, --help  show this help message and exit
  --append    Append the computed dual-polarimetric fields into the input file
              (default value: False)
  --verbose   If argument provided, show more details if activated (default
              value: False)
```

A bash script can also be used for the execution:
```
>>> $ ./exec_operadar.sh 
----------------------------------------------------------------
 This radar forward operator is developped at the CNRM, France. 
----------------------------------------------------------------

Usage: ./exec_operadar.sh -f FILENAME -c CONFIG [--verbose]

  -f FILENAME : Only the filename. Please use the config file to provide the path to access the file.
  -c CONFIG   : Before running the code, you need to create a configuration file in ./configFiles/ based on the template provided.
  --verbose   : Optional, show more details if activated (default value: False)
  --append    : Optional, append the computed dual-polarimetric fields into the input file (default value: False)
                /!\ If this option is activated, no netcdf output file will be saved. Only working for AROME .fa files
```


# Call `operadar()`
`operadar()` can be called inside any python program (run from the root of the repository). This is best adapted
to working with multiple files, or with varying parameters across files. A complete example is
`operadar_multi.py`.

```python
import datetime as dt
import pandas as pd
from operadar.forward_operator import operadar
from operadar.load_config_file import load_configuration_file

config = load_configuration_file('test_AROME_Cband')     # a file of ./configFiles/, with or without .py
read_tables, tables = True, {}
time, end = pd.Timestamp('2025-08-31 18:00'), pd.Timestamp('2025-08-31 19:00')
while time <= end:
    fname = f"historic.arome.franmg-01km30+00{time.strftime('%H:%M')}.fa"
    # the tables are read at the first call only, then passed from one call to the next
    read_tables, tables = operadar(filename=fname,
                                   configuration=config,
                                   read_tables=read_tables,
                                   tables_content=tables,
                                   )
    time += dt.timedelta(minutes=5)
```

**Every option of the configuration file can be overridden** by the argument of the same name when calling
`operadar()` (e.g. `radar_band='X'`, `out_dir_path='./operadarFiles/X/'`); the arguments left to `None` keep the
value of the configuration file.

# `operadar()` arguments

| Argument | Status | Description |
| -------- | ------ | ----------- |
| `filename` | <span style='color:red'>mandatory</span> | Only the name of the file (the folder is `in_dir_path`). |
| `configuration` | <span style='color:red'>mandatory</span> | Configuration loaded with `load_configuration_file('name')`. |
| `read_tables` | <span style='color:green'>optional</span> | Read the lookup tables (`True` at the first call). `operadar()` returns `(read_tables, tables_content)` to pass to the next call. Defaults to `True`. |
| `tables_content` | <span style='color:green'>optional</span> | Content of the lookup tables returned by the previous call (see [To go further](#2gofurther)). |
| `in_dir_path` | <span style='color:green'>optional</span> | Folder of the input files (config: `input_filePath`). |
| `out_dir_path` | <span style='color:green'>optional</span> | Folder of the output files (config: `output_filePath`). |
| `tables_path` | <span style='color:green'>optional</span> | Folder of the lookup tables (config: `path_tables`). |
| `modelname` | <span style='color:green'>optional</span> | `'Arome'` or `'MesoNH'` (config: `model`). |
| `real_case` | <span style='color:green'>optional</span> | `True` or `False` (MesoNH idealized cases). |
| `microphysics_scheme` | <span style='color:green'>optional</span> | `'ICE3'`, `'ICJW'`, `'LIMA'` or `'LIMC'` + an optional name extension (e.g. `'LIMA_noHail'`); only the four first characters select the tables. |
| `hydrometeorMoments` | <span style='color:green'>optional</span> | Dictionary `{'hydrometeor': number of moments}` (config: `hydrometeors_moments`). |
| `cloud_water_over` | <span style='color:green'>optional</span> | `'land'` or `'sea'`: cloud water tables `cl` or `cs`. |
| `subDomain` | <span style='color:green'>optional</span> | `[lon_min,lon_max,lat_min,lat_max]` (real case), `[i_min,i_max,j_min,j_max]` (idealized case) or `None` (all the points). |
| `mixed_phase_parametrization` | <span style='color:green'>optional</span> | `'Fw_posg'`, `'Fw_pos'` or `'T_pos'` (see [Simulation configuration](https://github.com/UMR-CNRM/operadar/wiki/Simulation-configuration)). |
| `save_netcdf_single_hydrometeor` | <span style='color:green'>optional</span> | Also save one file per hydrometeor type. |
| `dpol2add` | <span style='color:green'>optional</span> | List of variables among `['Zh','Zdr','Kdp','Rhohv','Ah','Av']`. |
| `scattering_method` | <span style='color:green'>optional</span> | `'Tmatrix'` (only method currently used). |
| `compute_attenuation` | <span style='color:green'>optional</span> | Compute `Zh_att`, attenuated reflectivity of a vertically pointing radar (needs `'Ah'` in `dpol2add`). |
| `radar_altitude` | <span style='color:green'>optional</span> | Altitude of the vertically pointing radar (m): 0 at the ground, or the aircraft altitude. |
| `radar_band` | <span style='color:green'>optional</span> | `'L'`, `'S'`, `'C'`, `'X'`, `'Ku'`, `'K'`, `'Ka'` or `'W'`. |
| `radarloc` | <span style='color:green'>optional</span> | Radar location for the beam geometry (MesoNH only): `'center'`, `[lat_radar,lon_radar]` or `None`. |
| `distmax_rad` | <span style='color:green'>optional</span> | Maximum range (m) when `radarloc` is set. |
| `cnst_angle` | <span style='color:green'>optional</span> | Elevation (°) when `radarloc=None`: 0 for a horizontal beam, 90 for a vertically pointing radar at each grid point. |
| `get_more_details` | <span style='color:green'>optional</span> | Print more details. Defaults to `False`. |
| `append_in_file` | <span style='color:green'>optional</span> | Write the fields into the input AROME `.fa` file instead of a netCDF file. Defaults to `False`. |

The sensitivity options (`sensitivity_threshold`, `Zmin_1km`) are only set in the configuration file.

# <a name="memory-disk"></a>Memory and disk space

**Memory.** operadar keeps the 3D fields of the whole (sub)domain in memory. It needs about
**1.6 GB + 56 kB per column of 90 levels** (AROME, ICE3, 6 hydrometeors; the same in C and W band, with or without
attenuation; measured in December 2026):

| Domain (AROME franmg, 1.3 km) | Columns | Memory |
|---|---|---|
| `test_AROME_Cband.py` subdomain `[2.0,4.0,45.0,46.5]` | 130 x 119 | 2.5 GB |
| `test_AROME_Wband_EarthCARE.py` subdomain `[0.2,4.5,46.0,50.0]` | 246 x 345 | 6.4 GB |
| whole domain (`subDomain = None`) | 1440 x 1536 | about 105-125 GB |

Before reading the 3D fields, operadar compares this estimate with the memory available (including the memory limit
of a SLURM job). If the domain does not fit, it **stops with a message** giving the size of a subdomain that fits;
it warns when the estimate is above 80 % of the available memory. Without this check, the system would kill
operadar: it stops with no message (or just `Killed`) and writes no output file. If the estimate is wrong for your
configuration, run anyway with `export OPERADAR_SKIP_MEMORY_CHECK=1`.

What to do when the domain is too large: set `subDomain` in the configuration file (e.g. the area of a radar or
of a satellite track), or run on a machine or an HPC node with more memory (`free -g` gives the memory of the
machine).

**Disk space.** An output file takes about 8 bytes per grid point with the default rounding of the values (60 MB
for the EarthCARE example above, about 1.6 GB for the whole franmg domain), 20 bytes with
`full_precision_output = True`, and 40 % less with `save_contents = False` (see
[Output file size](https://github.com/UMR-CNRM/operadar/wiki/Simulation-configuration#output-size)). operadar warns before writing if the output folder has less free space, and if
the writing fails (disk full, quota, permissions) it removes the incomplete file and says what to check
(`df -h`, quota, `output_filePath`).

**An output file that already exists is not computed again** (message `File exists at`): delete it, or change
`output_filePath`, to run the same file and configuration again.

# <a name="2gofurther"></a>To go further
- `radar_band` and `read_tables`: the lookup tables are read for one radar band. As long as the band stays the
  same, pass `read_tables` and `tables_content` returned by the previous call. To change the band, set
  `read_tables=True` again:
   ```python
   import itertools
   fname_list = ['historic.arome.franmg-01km30+0006:00.fa', 'historic.arome.franmg-01km30+0006:05.fa']
   for band in ['C', 'S', 'X']:
       read_tables, tables = True, {}
       for fname in fname_list:
           read_tables, tables = operadar(filename=fname, configuration=config, radar_band=band,
                                          read_tables=read_tables, tables_content=tables,
                                          out_dir_path=f'./operadarFiles/{band}band/')
   ```
- `in_dir_path`: files from different folders, same band:
   ```python
   read_tables, tables = True, {}
   for fpath, fname in itertools.product(['xp_arome/GOV2/', 'xp_arome/GOV5/'], fname_list):
       read_tables, tables = operadar(filename=fname, configuration=config, in_dir_path=fpath,
                                      read_tables=read_tables, tables_content=tables)
   ```
