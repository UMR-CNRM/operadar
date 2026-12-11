# Configuration file
The user must set up, beforehand, a configuration file based on the template provided `./configFiles/template.py`. Please, do not modify the template directly. Instead, make a copy of the file in `./configFiles/` and name it differently. Examples ready to use are `test_AROME_Cband.py`, `test_AROME_Wband_BASTA.py`, `test_AROME_Wband_RASTA.py`, `test_AROME_Wband_EarthCARE.py` and `test_MesoNH_Cband.py` (see [Execution of operadar](https://github.com/UMR-CNRM/operadar/wiki/Execution-of-operadar)). The options to use for the main use cases (weather and cloud radars, snow options) are given in [Recommended options](https://github.com/UMR-CNRM/operadar/wiki/Recommended-options).

The options of the configuration file are:

| Parameter      | Description |
| -----------    | ----------- |
| `input_filePath` | Path to the folder containing the model file(s), e.g. `"./modelFiles/AROME/"` |
| `output_filePath` | Folder where the output files are stored, e.g. `"./operadarFiles/AROME/"` |
| `path_tables` | Lookup tables directory, e.g. `"./tables_generator/tables/David2026PhD/"` (see [Lookup table configurations](https://github.com/UMR-CNRM/operadar/wiki/Lookup-table-configurations)) |
| `model` | Model name: `'Arome'` or `'MesoNH'` |
| `real_case` | `True` or `False` (MesoNH idealized cases) |
| `microphysics_scheme` | Microphysics scheme: `'ICE3'`, `'ICJW'`, `'LIMA'` or `'LIMC'` + an optional name extension (e.g. `'LIMA_noHail'` or `'ICE3_CIBU_moins'`); only the four first characters select the tables |
| `snow_psd` | Snow PSD, an option of the microphysics scheme (the snow mass-size relation is the one of the scheme): `None` (default PSD of the scheme: gamma PSD for ICE3 and LIMA, Wurtz et al. 2023 for ICJW and LIMC), `'W23'` (Wurtz et al. 2023, slope parameter function of the temperature), `'F07ML'` or `'F07TR'` (Field et al. 2007 mid-latitude or tropical, a function of the snow content and temperature, as in RTTOV-SCATT). Reads the snow tables `TmatCoefInt_<ICE3 or LIMA>-<snow_psd>_1M_<band>ss` in `path_tables`, see [Generation of the lookup tables](https://github.com/UMR-CNRM/operadar/wiki/Generation-of-the-lookup-tables) |
| `hydrometeors_moments` | Number of moments of each hydrometeor of the scheme, e.g. `{'cc':1,'rr':1,'ss':1,'gg':1,'ii':1,'wg':1}` (add `'hh':1,'wh':1` for hail and wet hail, L to X bands). LIMA: `'cc':2,'rr':2,'ii':2`; LIMA full 2-moment (`NMOM_S`, `NMOM_G`, `NMOM_H` = 2 in Meso-NH): also `'ss':2,'gg':2,'hh':2` (concentrations `CSNOW`, `CGRAUPEL`, `CHAIL`; tables of `generate_tables.sh --lima-2m`), and the melting species `'wg':2,'wh':2`, which take the concentration of `gg`, `hh` (with `'wg':1` the melting graupel uses the 1-moment PSD of the scheme). operadar stops if a species has no table for its number of moments (2-moment snow, graupel or hail with ICE3 or ICJW, 2-moment snow with `snow_psd = 'F07ML'` or `'F07TR'`, 2-moment melting species with a 1-moment dry species) |
| `cloud_water_over` | `'land'` or `'sea'`: the cloud water tables `cl` (land) or `cs` (sea) are used (ICE3: droplet PSDs of ICE3 over land and sea). LIMA has one droplet PSD: the `cs` tables are used whatever this option |
| `subDomain` | Written as one of the following : <ul><li>`[lon_min,lon_max,lat_min,lat_max]` if `real_case=True`</li> <li>`[i_min,i_max,j_min,j_max]` if `real_case=False`</li> <li>`None` (all the points in the file). Large MesoNH domains may not fit in memory: use a subdomain</li> </ul>|
| `mixed_phase_parametrization` | How the mixed phase is simulated: `'Fw_pos'` (rain and graupel moved into wet graupel in the melting layer) or `'Fw_posg'` (only the graupel moved into wet graupel, recommended), or `'T_pos'` (bright band of the Meso-NH radar simulator and of the operational AROME reflectivity operator, Caumont et al. 2006, Wattrelot et al. 2014: at T > 0 °C graupel and snow become wet graupel with 14 % water by volume, Fw = 0.15, the rain is unchanged; nothing is wet at T ≤ 0 °C; needs `'wg'`) |
| `pristine_ice_concentration` | Number concentration of the 1-moment pristine ice (ICE3, ICJW): `'ICE3'` (default: the concentration `CIT` of the model file, or 528 m<sup>-3</sup> where the file has none, e.g. AROME: the value of the ICE3 nucleation at ice saturation, where `CIT` stays in ICE3), `'Meyers_wsat'` (the ICE3 nucleation of Meyers et al. 1992 at water saturation, the largest concentration of ICE3 at the temperature: about 1000 m<sup>-3</sup> at -5 °C, 9000 at -20 °C, 50000 below -30 °C; replaces `CIT`) or a number (constant concentration in m<sup>-3</sup>, replaces `CIT`; 800 = operadar before December 2026). It changes the size of the pristine ice for a given content: Zh decreases and Kdp increases (about as N<sup>0.2</sup>) when the concentration increases. Not used for the 2-moment pristine ice (LIMA) |
| `save_netcdf_single_hydrometeor` | If `True`, also compute the dual-pol variables of each hydrometeor type and save them (1 file per type) |
| `full_precision_output` | If `False` (default), the values are rounded to a useful precision before compression (files about 2.4 times smaller, see [Output file size](#output-size)); `True` keeps the full float32 values |
| `save_contents` | If `True` (default), the hydrometeor contents and concentrations of the model are saved with the radar variables; `False` makes the files about 1.7 times smaller |
| `dpol2add` | List of at least one variable among `['Zh','Zdr','Kdp','Rhohv','Ah','Av']` |
| `scattering_method` | `'Tmatrix'` (only method currently used) |
| `compute_attenuation` | If `True`, operadar computes the attenuated reflectivity `'Zh_att'` (dBZ) of a vertically pointing radar. Needs `'Ah'` in `dpol2add` |
| `radar_altitude` | Altitude of the vertically pointing radar (m): 0 for a radar at the ground, the aircraft altitude for an airborne radar, or the orbit altitude for a spaceborne radar (e.g. 393 km for EarthCARE) |
| `sensitivity_threshold` | If `True` (default), the variables are removed where Zh is below the minimum detectable reflectivity (see [Radar sensitivity](#radar-sensitivity)) |
| `Zmin_1km` | Minimum detectable reflectivity at 1 km (dBZ); `None` uses a default per band |
| `radar_band` | Radar band name (see [Available radar bands](https://github.com/UMR-CNRM/operadar/wiki#available-radar-bands)) |
| `radar_K2` | Dielectric factor \|K\|² of the radar constant Zh = λ⁴/(π⁵ \|K\|²) σ<sub>hh</sub>. `None` (default) uses the conventional value of the band, the one of the radar processing and of the lookup tables: 0.93 (L, S, C, X), 0.925 (Ku), 0.92 (K), 0.88 (Ka), 0.75 (W). Set it to the value used by the simulated radar if it is different |
| `distmax_rad` | Maximum range (m) of the simulated radar, used when `radarloc` is set |
| `radarloc` | Radar location (MesoNH only; not used for AROME):<ul><li>`'center'` places the radar at the center of the domain</li><li>`[lat_radar,lon_radar]` places the radar at the given coordinates</li><li>`None` does not simulate the radar beam geometry</li></ul> |
| `cnst_angle` | Used when `radarloc=None` to simulate either a horizontal (`cnst_angle=0`) or a vertically pointing (`cnst_angle=90`) radar at each grid point |

### Attenuation geometry

The attenuation (`compute_attenuation = True`) is integrated **along the vertical** from `radar_altitude`, whatever
`cnst_angle`: it is the attenuation seen by a vertically pointing radar (at the ground looking up, or airborne).
Use `cnst_angle = 90` so that Zh, Zdr and Kdp are consistent with that geometry (with `cnst_angle = 0`, Zdr and Kdp
are those of a horizontal beam). Examples:
- `configFiles/test_AROME_Wband_BASTA.py`: radar at the ground looking up (BASTA at SIRTA, `radar_altitude` = 156 m);
- `configFiles/test_AROME_Wband_RASTA.py`: airborne radar (RASTA, `radar_altitude` = flight altitude). The
  attenuation is integrated from the aircraft downwards below it (nadir antenna) and upwards above it (zenith
  antenna). operadar uses **one** radar altitude for the whole domain: for a real flight, run each level leg with
  its own `radar_altitude` (and a subdomain around the leg);
- `configFiles/test_AROME_Wband_EarthCARE.py`: spaceborne radar above the model top, looking down: the attenuation
  is integrated from the top of the model; the gases above it are neglected.

### <a name="output-size"></a>Output file size

```python
full_precision_output = False
save_contents = True
```

The output files are compressed (zlib). By default, the values are first **rounded to a useful precision**, which
makes the files about 2.4 times smaller (EarthCARE example: 145 MB -> 60 MB, and 35 MB with `save_contents = False`):

| Variables | Precision kept |
|---|---|
| `Contents` (g/m³), `Concentrations` | 3 significant digits (relative error < 0.5 %) |
| `T` (°C), `Zh`, `Zh_att` (dBZ) | 0.01 |
| `Zdr` (dB), `Kdp` (°/km) | 0.001 |
| `Rhohv` | 0.00001 |
| `Ah`, `Av` (dB/km) | 0.0001 |
| `Alt` (m) | integer, not rounded |

These errors are far below the uncertainty of the simulation (lookup tables, microphysics). The precision used is
written in the global attribute `output_precision` of the file. `full_precision_output = True` keeps the float32
values (e.g. to compare two versions of operadar bit for bit).

`save_contents = False` does not save the hydrometeor contents and concentrations of the model, which take about
40 % of the rounded file: use it when only the radar variables are needed. The temperature
`T` and the altitude `Alt` are always saved (the plot tools need them); the plots of the contents
(`plot_cross_section.py --contents`, contents maps of `plot_output_check.py`, contents CFADs) are then skipped.
Small contents (below 10⁻⁴ g/m³) are kept.

### Radar sensitivity

```python
sensitivity_threshold = True
Zmin_1km = None
```

A real radar does not measure anything where the reflectivity is below its minimum detectable reflectivity, and
the polarimetric variables computed from an extremely small signal (rhohv especially) are meaningless. With
`sensitivity_threshold = True`, operadar sets **Zh, Zdr, Kdp and Rhohv** (and `Zh_att`) to NaN where Zh is below

    Zmin(r) = Zmin_1km + 20 log10(r / 1 km)     [dBZ]

where r is the distance to the radar: it is known when the radar geometry is simulated (`radarloc`), and for a
vertically pointing radar (`cnst_angle = 90`: r = |altitude - radar_altitude|, zenith or nadir). Otherwise
(horizontal beam at every grid point) the threshold is `Zmin_1km` everywhere. When the attenuation is computed,
the attenuated reflectivity `Zh_att` is compared with Zmin. Ah and Av are kept.

`Zmin_1km = None` uses a default per band (dBZ at 1 km), an order of magnitude for typical radars:

| Band | L, S, C, X | Ku, K, Ka | W |
|---|---|---|---|
| Zmin at 1 km (dBZ) | -30 | -40 | -50 |

Set `Zmin_1km` to the value of the simulated radar (e.g. from its minimum detectable reflectivity at a given
range r0: Zmin_1km = Zmin(r0) - 20 log10(r0 / 1 km)). For a spaceborne radar the default is far too high: at
393 km the W-band default gives Zmin = +2 dBZ, which removes most clouds; the cloud radar of EarthCARE detects
about -35 dBZ, i.e. `Zmin_1km = -87`. `sensitivity_threshold = False` keeps all the values.
