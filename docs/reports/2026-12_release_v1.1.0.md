# What changes in operadar v1.1.0 (December 2026)

This report lists what changes for users between operadar **v1.0.1** and **v1.1.0**, and shows the effect on
the model files of the repository (AROME and MesoNH). Read the first section for a quick view; the next sections
give the details, case by case and change by change.

---

## In one minute

**What you need to do**
* Update the code and reinstall (`pip install -e .`), with **epygram < 2.2** (2.2.0 crashes on import).
  **Clone made before 1 December 2026: do not run `git pull`** (the history of `master` was rewritten); follow
  [Updating a clone made before 1 December 2026](https://github.com/UMR-CNRM/operadar/wiki/Installation-tutorial#resync-clone)
  (`git fetch origin` then `git reset --hard origin/master`). Later clones: `git pull`.
* Regenerate the lookup tables, or get the new ones: the tables are now NetCDF files, and the default
  configuration (`--default`) is `David2026PhD` (all bands). The former `default` configuration is now called
  `David2025AMT` (C band). See [Generation of the lookup tables](https://github.com/UMR-CNRM/operadar/wiki/Generation-of-the-lookup-tables).
* Your configuration files still work: the new options have default values. Compare them with
  `configFiles/template.py` to see the new options.

**What changes in the results** (same lookup tables, default options; medians, figure 1)

| | C band (AROME, MesoNH) | W band (vertical radar) |
|---|---|---|
| Rain | no change (< 0.05 dB) | Zh +0.9 dB (\|K\|² of the W band) |
| Ice, AROME | Zh +0.4 to +0.6 dB (pristine ice 528 m⁻³ instead of 800 m⁻³); Zdr and Kdp: no change | Zh +2 dB |
| Ice, MesoNH | Zh -2.7 dB: v1.0.1 multiplied `CIT` by the air density (and could not read MesoNH files at all) | |
| Attenuated Zh (`Zh_att`) | | -1 to -3 dB: the **gas attenuation was missing** (wavelength unit bug) |
| Weak echoes | removed below the minimum detectable reflectivity (new option `sensitivity_threshold`, default `True`): 2 to 8 % of the points at C band, 17 % at W band | |
| Output files | 2.3 to 2.7 times smaller (values rounded to a useful precision) | |

The new lookup tables (November 2026) add their own differences, mostly in the ice and the melting layer
(ice Zdr +0.6 dB, ice Zh +0.4 dB with `David2026PhD`): see [the November report](2026-11_operadar_verification.md).

**New possibilities**: snow PSD option `snow_psd`, pristine ice concentration option
`pristine_ice_concentration`, W band cloud radars (ground-based, airborne, spaceborne) with attenuation, MesoNH
time series files (profilers), smaller output files, PDF documentation, plot tools.

---

## 1. How the comparison was made

Both versions were run on the same model files with **the same lookup tables** (`David2026PhD`; for v1.0.1,
which reads only text tables, the NetCDF tables were written back in the text format), so that the differences
come from the code only. The effect of the new tables is in the reports of November 2026.

| Case | File | Radar | Subdomain |
|---|---|---|---|
| AROME, C band (France) | `historic.arome.franmg-01km30+0018:00.fa` (31 Aug. 2025, 18 UTC) | horizontal beam | 2-4° E, 45-46.5° N |
| AROME, C band (Indian Ocean) | `historic.arome.indien-01km30+0018:00.fa` (13 Jan. 2024, 18 UTC, tropical cyclone) | horizontal beam | 52-54° E, 19-17.5° S |
| MesoNH, C band (cyclone) | `3BL13.1.MXX25.004.nc` (15 Jan. 2024, 04 UTC, near La Réunion) | horizontal beam | 53-60° E, 24-17° S |
| AROME, W band (BASTA) | `historic.arome.franmg-01km30+0018:00.fa` | vertical, at the ground (156 m), with attenuation | 1.2-3.2° E, 48.2-49.2° N |

All cases use ICE3 and `Fw_posg`. To know which change causes which difference, v1.1.0 was also run with the
changes switched off one after the other: `radar_K2 = 0.93` (the value v1.0.1 used at every band), then
`pristine_ice_concentration = 800`, then no gas attenuation, then `sensitivity_threshold = False` and
`full_precision_output = True`. The remaining difference with v1.0.1 comes from the other code changes.

**v1.0.1 could not read MesoNH files**: a Python error when the MesoNH reader is imported
(`tuple(...)` instead of `tuple[...]` in a type annotation) and two functions called without their module. These
three lines were corrected in v1.0.1 for this comparison only.

---

## 2. Changes of the results

![](figures_2026-12_release/fig1_zh_changes_by_cause.png)

*Figure 1. Median Zh difference v1.1.0 - v1.0.1 (black dots) in the rain (T ≥ 4 °C), the melting layer (0-4 °C)
and the ice (T < 0 °C), split by cause (coloured bars: median difference made by each change, on the points
valid in all the runs). (e) is the attenuated reflectivity of the W band case. For MesoNH (c), the pink bar is
the difference between `CIT` of the file and 800 m⁻³, and the green bar contains the fix of `CIT` (section 2.5).*

![](figures_2026-12_release/fig2_differences_vs_temperature.png)

*Figure 2. Median difference v1.1.0 - v1.0.1 of Zh, Zdr and Kdp as a function of the temperature (2 °C bins).
The W band case has no Zdr and Kdp.*

Median (5th, 95th percentile) of v1.1.0 - v1.0.1:

| Case | Variable | Rain (T ≥ 4 °C) | Melting layer (0-4 °C) | Ice (T < 0 °C) |
|---|---|---|---|---|
| AROME C, France | Zh (dB) | +0.01 (0.00, +0.35) | +0.02 (+0.01, +0.36) | +0.56 (+0.03, +2.19) |
| | Zdr (dB) | 0.00 | 0.00 | 0.00 (-0.16, +0.07) |
| | Kdp (° km⁻¹) | 0.00 | 0.00 | 0.00 (-0.01, 0.00) |
| AROME C, Indian Ocean | Zh (dB) | 0.00 (-0.02, +0.33) | +0.02 (+0.01, +0.35) | +0.39 (+0.03, +2.17) |
| | Zdr (dB) | 0.00 | 0.00 | 0.00 (-0.16, +0.08) |
| MesoNH C, cyclone | Zh (dB) | +0.01 (-0.02, +0.35) | +0.04 (+0.01, +0.37) | -2.74 (-6.36, +0.40) |
| | Zdr (dB) | 0.00 | 0.00 | +0.01 (-0.13, +0.57) |
| AROME W, BASTA | Zh (dB) | +1.13 (+0.93, +1.40) | +1.03 (+0.95, +1.41) | +2.12 (+0.97, +3.06) |
| | Zh_att (dB) | +0.07 (-0.93, +1.12) | -1.04 (-1.39, -0.65) | -0.70 (-1.75, +0.22) |

![](figures_2026-12_release/fig3_maps_arome_C.png)

*Figure 3. AROME, C band (France): column maximum of Zh with v1.0.1 and v1.1.0, and difference. The largest
differences (+1 to +2 dB) are in the weak echoes of ice clouds, where the pristine ice dominates. The white areas
in (b) are below the minimum detectable reflectivity of the radar (sensitivity threshold).*

### 2.1 Radar constant: |K|² of the band

Zh = λ⁴ / (π⁵ |K|²) σ<sub>hh</sub>. v1.0.1 computed |K|² from the water permittivity, but with a frequency
1000 times too low: |K|² was 0.93 at every band. v1.1.0 uses the conventional value of the band, the one of the
radar processing: 0.93 at L, S, C and X bands, 0.925 at Ku, 0.92 at K, 0.88 at Ka and **0.75 at W band**. The new
option `radar_K2` sets another value (that of the simulated radar).

* L, S, C, X bands: no change.
* W band: **Zh +0.94 dB everywhere** (10 log₁₀(0.93/0.75)); Ka band +0.24 dB.

### 2.2 Gas attenuation

With `compute_attenuation = True`, the radar wavelength was given in mm to the gas attenuation model (MPM), which
expects metres: the frequency was 1000 times too low and the gas attenuation was almost zero (0.0002 instead of
0.6 dB/km at W band near the ground). Only the hydrometeor attenuation was included.

![](figures_2026-12_release/fig4_wband_attenuation.png)

*Figure 4. AROME, W band, radar at the ground looking up (BASTA): median difference v1.1.0 - v1.0.1 as a function
of the altitude, total (black) and made by each change.*

At W band the two-way gas attenuation grows with the altitude, mostly in the humid lower troposphere: 1 dB at
1 km, 2 dB at 2.5 km, about **3 dB above 6 km** in this summer case (2.6-2.7 dB in a winter case at Lannion).
It is smaller at lower frequencies (about 0.02 dB/km at C band). `Zh_att` is therefore lower in v1.1.0; the
non-attenuated Zh is not changed.

### 2.3 Pristine ice concentration

AROME files have no pristine ice concentration: v1.0.1 used 800 m⁻³ (MesoNH: `CIT`, multiplied by the air density
by mistake, see 2.5). The new option `pristine_ice_concentration` gives, by default (`'ICE3'`), the value of ICE3:
`CIT` when the file has it (MesoNH), otherwise **528 m⁻³**, the concentration where `CIT` stays in ICE3 after the
nucleation at ice saturation (1000 exp(-0.639) m⁻³, Meyers et al. 1992; 88 % of the points with pristine ice
in a MesoNH ICE3 simulation).

With fewer crystals for the same content, the crystals are larger: Zh of the pristine ice +1.8 dB, Kdp -7 to -12 %,
Zdr -0.1 dB. In the total Zh of the ice (with snow and graupel): +0.25 to +0.37 dB in the median (figure 1),
up to +2 dB where the pristine ice dominates (figure 3). At W band, +1 dB above 6 km (figure 4).
**`pristine_ice_concentration = 800`** gives the results of v1.0.1.

### 2.4 Radar sensitivity and output precision

* **Sensitivity threshold** (`sensitivity_threshold = True` by default): Zh, Zdr, Kdp and rhohv are removed where
  Zh is below the minimum detectable reflectivity of the radar, Zmin(r) = Zmin_1km + 20 log₁₀(r / 1 km) (default
  Zmin_1km per band, option `Zmin_1km`). Here: 1.6 % (Indian Ocean), 5.1 % (France), 7.7 % (MesoNH) of the points
  at C band, 17 % at W band (weak ice echoes high above the radar). The other values are not changed. Set
  `sensitivity_threshold = False` to keep all the values.
* **Rounding**: the values are rounded to a useful precision before compression (`full_precision_output =
  False`, default): 0.01 dB for Zh, 0.001 dB for Zdr... The differences are below these precisions.

### 2.5 Other code changes

* **Interpolation in the tables**: the nearest corner index was taken with `floor` instead of `rint`: Zh was too
  low by up to 0.5 dB on about 30 % of the points (+0.01 to +0.2 dB in the median, figure 1, green).
* **Zh = 0 dBZ** written where there is no hydrometeor (false echoes): now NaN.
* **Rhohv of mixtures**: the covariances are summed before the normalization, capped at 1.
* **Mixed phase**: wet hail is computed, and hail and rain are no longer counted twice.
* **MesoNH**: v1.0.1 could not read MesoNH files (section 1). It multiplied the pristine ice concentration `CIT`
  (m⁻³) by the air density (below 1 kg m⁻³, about 0.4 kg m⁻³ at 10 km): fewer crystals, too large, so Zh of the
  ice too high by **about 4 dB in the median** (green bar of figure 1c; total difference -2.7 dB with the other
  changes, up to -6 dB at high altitude, figure 2) and Zdr of the ice slightly too low. v1.1.0 also removes the boundary points of
  MesoNH 6 output files, reads the altitude of the levels as MesoNH (terrain-following levels) and lists the
  missing variables when it stops.

---

## 3. New possibilities

### 3.1 New options

![](figures_2026-12_release/fig5_new_options_arome_C.png)

*Figure 5. AROME, C band (France): median Zh, Zdr and Kdp as a function of the temperature, with the default
options of v1.1.0 and with the new options.*

* **`snow_psd`**: snow particle size distribution, an option of the microphysics scheme (the mass-size relation is
  the one of the scheme): `None` (gamma PSD of ICE3 and LIMA), `'W23'` (Wurtz et al. 2023, slope parameter
  function of the temperature), `'F07ML'` or `'F07TR'` (Field et al. 2007, mid-latitude or tropical, function of
  the content and the temperature, as in RTTOV-SCATT). In this case: same median Zh, but a broader distribution
  (5th-95th percentile of the difference: -6 to +11 dB with W23, -6 to +6 dB with F07ML), Kdp +0.01 °/km between
  -10 and -20 °C, Zdr +0.1 to +0.2 dB between -10 and -30 °C. See
  [Recommended options](https://github.com/UMR-CNRM/operadar/wiki/Recommended-options).
* **`pristine_ice_concentration`**: `'ICE3'` (default, section 2.3), `'Meyers_wsat'` or a constant (m⁻³).
  `'Meyers_wsat'` is the ICE3 nucleation at water saturation, the largest concentration ICE3 can reach at the
  temperature: about 1000 m⁻³ at -5 °C, 2000 at -10 °C, 8700 at -20 °C, 45000 at -30 °C, 50000 m⁻³ below. More,
  smaller crystals: Kdp of the ice ×1.7 in the median (+0.015 °/km, up to +0.08 °/km), Zh of the ice lower (by up
  to 18 dB high in the cloud), Zdr of the pristine ice up to 3 dB below -30 °C. It is a sensitivity test, not the default.
* **`radar_K2`**: |K|² of the simulated radar (section 2.1).
* **`sensitivity_threshold`, `Zmin_1km`**: minimum detectable reflectivity (section 2.4).
* **`full_precision_output`, `save_contents`**: size of the output files (section 3.3).
* **`compute_attenuation`, `radar_altitude`**: attenuation of a vertically pointing radar, at the ground, on an
  aircraft or on a satellite (examples `configFiles/test_AROME_Wband_BASTA.py`, `test_AROME_Wband_RASTA.py`,
  `test_AROME_Wband_EarthCARE.py`).

### 3.2 MesoNH time series files (profilers)

operadar reads the time series files of MesoNH (`.000.nc`, group `Profilers`) and simulates the radar variables
along the vertical profiles of the virtual profilers, at every time step, in one output file (variables
(profiler, time, level)). The reflectivities simulated by MesoNH along the profiles (`RARE`, `RAREatt`) are kept
for comparison. Files compressed by MesoNH (zstandard) need netCDF4 ≥ 1.7.4 (see the
[FAQ](https://github.com/UMR-CNRM/operadar/wiki/FAQ)).

![](figures_2026-12_release/fig7_mesonh_profiles_lannion.png)

*Figure 7. MesoNH (ARP2KM, 8 January 2026, ICE3), profiler of Lannion, W band, radar at the ground: Zh and Zh_att
simulated by operadar, and Zh simulated by MesoNH (`plot_tools/plot_profiles.py`, configuration
`configFiles/test_MesoNH_profiles.py`). MesoNH writes very low values (-50 to -290 dBZ, dark) where there are
almost no hydrometeors; operadar writes nothing there.*

### 3.3 Smaller output files

![](figures_2026-12_release/fig6_output_size.png)

*Figure 6. Size of the output files, v1.0.1 and v1.1.0 (default options).*

The values are rounded to a useful precision before compression: files 2.3 to 2.7 times smaller.
`full_precision_output = True` keeps the full float32 values; `save_contents = False` does not save the contents
and concentrations of the model (files about 1.7 times smaller again). operadar also checks the memory and the disk
space before a run and stops with a clear message.

### 3.4 Documentation and tools

* Complete **PDF documentation** (how operadar works, all the options, snow and scattering methods, radar constant,
  recommended options), on the wiki, built from `docs/latex/`.
* Wiki pages generated from `docs/wiki/` and checked against the code by the tests; new pages
  [Recommended options](https://github.com/UMR-CNRM/operadar/wiki/Recommended-options) and
  [Plot tools](https://github.com/UMR-CNRM/operadar/wiki/Plot-tools).
* Plot tools: quick look and checks, CFADs, cross-sections (and flight tracks), comparison of two runs, time-height
  plots of the profilers.
* Lookup tables: generator 5 times faster (13 times in parallel), tables in NetCDF (8 to 19 times smaller, read 12
  times faster), Python integration of the tables (`tables_generator/src/tmat_integration.py`).
* Licence CeCILL-C, `CITATION.cff`, Zenodo metadata.

---

## 4. Getting the results of v1.0.1 with v1.1.0

To compare with former results, set in the configuration file:

```python
radar_K2 = 0.93                    # |K|2 of v1.0.1 at every band (changes W, Ka, K and Ku bands only)
pristine_ice_concentration = 800   # pristine ice concentration of v1.0.1 for AROME
sensitivity_threshold = False      # keep the weak echoes
full_precision_output = True       # no rounding
```

and use the `David2025AMT` tables (C band), which reproduce the former tables to within 0.1 dB
([November report](2026-11_operadar_verification.md)). The gas attenuation and the bug fixes (interpolation,
MesoNH `CIT`) cannot be switched off: they were errors.

---

## 5. Reproducing this report

Scripts in `docs/reports/figures_2026-12_release/` (run from the repository, with the tables `David2026PhD` and
the model files in `modelFiles/`):

```bash
cd docs/reports/figures_2026-12_release
# v1.0.1 source and text tables (v1.0.1 reads only text tables)
mkdir -p v101 && git archive v1.0.1 | tar -x -C v101
#   (correct the 3 lines of the MesoNH reader of v1.0.1, see section 1, to run the MesoNH case)
python nc_to_text_int.py ../../../tables_generator/tables/David2026PhD/TmatCoefInt_ICE3_1M_{C,W}{cl,rr,ss,gg,ii,wg}.nc tables_txt
# runs: CASE = arome_C, indien_C, mesonh_C, arome_W_basta; RUN = v101, new, new_K2, new_K2_ice, new_K2_ice_gas, new_old
TABLES_TXT=tables_txt python run_case.py v101 arome_C v101 out/arome_C/v101
python run_case.py ../../.. arome_C new out/arome_C/new             # and the other runs
python run_feature.py ../../.. snowW23 feat/snowW23                # snowW23, snowF07ML, meyers
python analyse.py out stats.json
python figures.py out feat stats.json .
```

The text tables take 13 GB (C and W bands); delete them afterwards.
