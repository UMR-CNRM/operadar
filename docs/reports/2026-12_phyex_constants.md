# Microphysics constants of operadar compared with PHYEX (December 2026)

operadar copies by hand the constants of the microphysics schemes of PHYEX (ICE3 and LIMA, used by AROME and
Meso-NH): in `tables_generator/param/<scheme>_constants.txt` (mass-size relations, size distributions and fall
speeds used to build the lookup tables) and in `operadar/microphysics/ice_concentration.py` (nucleation of the
ICE3 pristine ice). This report checks them against PHYEX (commit
[e623b0b](https://github.com/UMR-CNRM/PHYEX/commit/e623b0b269bbd65a79a9201d08e0e8bf6d43556c), 9 December 2026) and
describes how they are now kept in step with PHYEX.

## In one minute

| What | Result |
|---|---|
| Mass-size relations (a, b) and PSD shapes (α, ν) of ICE3 and LIMA, all species | **Identical to PHYEX** (default options) |
| N<sub>0</sub> = C λ<sup>x</sup> of the 1-moment species, cloud droplet concentrations (ICE3) | Identical to PHYEX |
| Nucleation of the ICE3 pristine ice (528 m<sup>-3</sup>, `Meyers_wsat`) | Identical to PHYEX |
| **Cloud droplets of LIMA** | **Bug fixed**: with `cloud_water_over = 'land'` (default of the configuration files), operadar used the ICE3 droplet PSD over land (α = 1, ν = 3) instead of the one of LIMA (α = 3, ν = 1): Zh of the cloud water too high by **4.5 dB** (median over the W band table). operadar now uses the `cs` tables for LIMA |
| Fall speeds of snow, graupel and hail in the LIMA files | ICE3 values (5.1, 124, 207) instead of LIMA (5.0, 122, 201): **to correct** (small effect, melting species only) |
| Fall speed of snow with `snow_psd = 'W23'` (`LSNOW_T`) | ICE3 law (5.1 D<sup>0.27</sup>) instead of the one of `LSNOW_T` (11.52 D<sup>0.39</sup>, with `XFVELOS`): **to correct** (melting snow only) |
| `operadar/read/psd.py` | Unused (and wrong: `^` instead of `**`): removed |
| Synchronisation | New script `tables_generator/tools/check_phyex.py`, reference `tables_generator/param/phyex_reference.json`, offline tests `tests/test_phyex_constants.py`, monthly check on GitHub (`.github/workflows/phyex.yml`) that opens an issue when PHYEX changes |

## 1. What was compared

The script reads the PHYEX source files (`mode_ini_rain_ice.F90`, `mode_ini_lima_warm.F90`,
`mode_ini_lima_cold_mixed.F90`, `modd_param_lima.F90`, `modd_param_icen.F90`, `ice4_nucleation.func.h`), extracts
every assignment of the constants and of the options that select them, with the `IF` / `SELECT CASE` branch around
it, and compares each column of each `*_constants.txt` file with the PHYEX value of the right branch:

| File | PHYEX scheme and options |
|---|---|
| `ICE3_constants.txt` | ICE3 (`rain_ice`), `CPRISTINE_ICE = 'PLAT'`, `LSNOW_T = LICE_T = .FALSE.` (AROME-France) |
| `ICJW_constants.txt` | ICE3 with `LSNOW_T = .TRUE.` (Wurtz et al. 2023 snow, `snow_psd = 'W23'`) |
| `LIMA_constants.txt` | LIMA, default namelist: `LICE3 = .FALSE.`, `CPRISTINE_ICE_LIMA = 'PLAT'`, 2-moment cloud, rain and ice, 1-moment snow and graupel |
| `LIMC_constants.txt` | LIMA with `LSNOW_T = .TRUE.` |
| `F7ML_constants.txt`, `F7TR_constants.txt` | ICE3 (the snow PSD of Field et al. 2007 is computed in the integration) |

The options of AROME-France (namelist `49t1.arome@france-op1` in PHYEX) are the PHYEX defaults for these
constants. The default options of PHYEX are also followed by the script: a change of default is reported.

## 2. Results

**Identical** (relative difference < 0.2 %): for every scheme and species, a, b, α, ν; x and C of the 1-moment
rain, snow, graupel and hail; α, ν and concentration of the ICE3 cloud droplets over land (1, 3, 300 cm<sup>-3</sup>)
and over sea (3, 1, 100 cm<sup>-3</sup>); the fall speeds of ICE3; the nucleation constants XNU10, XALPHA1, XBETA1,
XNU20, XALPHA2, XBETA2 and the habit factors 1, 25, 17 of `ice_concentration.py`.

**Different** (listed with their reason in `KNOWN_DIFFERENCES` of the script):

1. **Cloud droplets of LIMA (fixed).** LIMA has one droplet PSD, `XALPHAC = 3`, `XNUC = 1` (namelist defaults of
   `modd_param_lima.F90`), over land and sea, with the concentration of the model. The `cl` line of
   `LIMA_constants.txt` had the ICE3 land values (1, 3). For the same content and concentration the reflectivity
   (Rayleigh) scales as Γ(ν+6/α)Γ(ν)/Γ(ν+3/α)<sup>2</sup>: 5.6 for (1, 3), 2.0 for (3, 1), i.e. 4.5 dB; the median
   of `sighh` between the `LIMA_2M_Wcl` and `LIMA_2M_Wcs` tables is 4.45 dB. This matters for clouds at W (and Ka)
   band. Fix: operadar uses the `cs` tables for LIMA whatever `cloud_water_over`; the `cl` line of the LIMA files is
   corrected for the next tables.
2. **Fall speeds of LIMA (to correct).** The LIMA files use the ICE3 coefficients for snow (5.1), graupel (124)
   and hail (207); LIMA uses 5.0, 122 and 201. They only enter the melting species (the fall speeds weight the
   snow / rain mixture in `ws`, `wg`, `wh`): 2-3 % of the fall speed, a very small effect.
3. **Fall speed of snow with `LSNOW_T` (to correct).** PHYEX uses v = 11.52 D<sup>0.39</sup> with `LSNOW_T`
   (and a correction factor `XFVELOS` = 0.097 in the sedimentation); the `ICJW` and `LIMC` files use the default
   law 5.1 D<sup>0.27</sup>: same speed at 1 mm, 16 % lower at 5 mm. Only the wet snow tables (`ws`) with
   `snow_psd = 'W23'` are concerned.
4. **Not used by the tables** (no correction needed): C and x of the pristine ice (always 2-moment tables), fall
   speed of the LIMA pristine ice (747 instead of 800) and of the LIMA cloud droplets (no melting tables), C of the
   LIMA cloud droplets (2-moment).

Corrections 2 and 3 change the melting tables of LIMA and of `snow_psd = 'W23'`, so they need new tables; they are
left for a decision (with the regeneration of the LIMA tables for the 2-moment snow and graupel, which also need
ν = 2 for snow and graupel and ν = 5 for hail in PHYEX).

## 3. Pristine ice concentration of ICE3 (528 m<sup>-3</sup>)

Checked again in `ice4_nucleation.func.h`: below -5 °C, N = XNU20 exp(XALPHA2 S<sub>i</sub> - XBETA2) with XNU20 =
1000 ZFACT_NUCL (ZFACT_NUCL = 1 for plates), `CIT` only increases and is reset to 0 without pristine ice. At ice
saturation (S<sub>i</sub> → 0) N = 1000 e<sup>-0.639</sup> = 527.8 m<sup>-3</sup>, the lowest value of the
nucleation; 88 % of the points with pristine ice of a Meso-NH ICE3 simulation are between 500 and 560
m<sup>-3</sup>. Limits:

* where the supersaturation was high (updraughts, cirrus) `CIT` is larger, up to 50 000 m<sup>-3</sup>;
* the value depends on options: `CPRISTINE_ICE` (×25 for columns, ×17 for bullet rosettes), `LOCND2` (another
  nucleation, `.FALSE.` in AROME-France), and the SPP perturbation of the nucleation in ensembles (`PICENU`);
* how AROME keeps `CIT` from one time step to the next is in the AROME interface of PHYEX (IAL), not in the public
  PHYEX repository: to be confirmed with the PHYEX developers.

## 4. Keeping operadar in step with PHYEX

* `python tables_generator/tools/check_phyex.py` (PHYEX master), `--ref <commit>`, `--phyex <local clone>`:
  1. changes of the PHYEX constants, options and nucleation code since the reference version
     `tables_generator/param/phyex_reference.json`;
  2. constants of operadar different from PHYEX that are not in `KNOWN_DIFFERENCES`.
* `.github/workflows/phyex.yml` runs it on the 1st of each month (and by hand, Actions > phyex) and opens or
  comments an issue "PHYEX changed" when something changed.
* After a change: update the constants (and the tables if needed), the list of known differences, then
  `python tables_generator/tools/check_phyex.py --update` (new reference).
* `tests/test_phyex_constants.py` checks the constants against the reference at every push, without internet.
