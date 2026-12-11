# Recommended options by use case

Start from `configFiles/template.py` (or the closest example of `configFiles/`) and change the options below; the
options not listed keep the values of the template. `path_tables` is given as the name of the folder of
`tables_generator/tables/` (e.g. `path_tables=David2026PhD` means
`path_tables = "./tables_generator/tables/David2026PhD/"`). All the options are described in
[Simulation configuration](https://github.com/UMR-CNRM/operadar/wiki/Simulation-configuration).

The same recommendations are in the
[PDF documentation](https://raw.githubusercontent.com/wiki/UMR-CNRM/operadar/operadar_documentation.pdf)
(LaTeX source in `docs/latex/`, section *Recommended options by use case*). The two are checked against each other
by `tests/test_docs.py`.

| Use case | Options | Notes |
|:---------|:--------|:------|
| Ground-based weather radar, C band (operational baseline) | `path_tables=David2026PhD`; `microphysics_scheme='ICE3'`; `snow_psd=None`; `mixed_phase_parametrization='Fw_posg'`; `radar_band='C'`; `cnst_angle=0`; `dpol2add=['Zh','Zdr','Kdp','Rhohv']`; `sensitivity_threshold=True`; `radar_K2=None` | Default tables and PSDs of the scheme. Same options at S and X bands. Set `Zmin_1km` to the sensitivity of the radar if it is known; with Meso-NH, `radarloc` simulates the beam geometry of a radar |
| Reproducing David et al. (2025) | `path_tables=David2025AMT`; `radar_band='C'` | Configuration of the paper (no canting, spherical pristine ice), C band only |
| AROME with the ICJW scheme | `microphysics_scheme='ICJW'`; `snow_psd=None` | ICE3 with the Wurtz et al. (2023) snow PSD: reads `TmatCoefInt_ICE3-W23_1M_<band>ss.nc` (made with `--snow-psd W23`). Same with `'LIMC'` for LIMA |
| LIMA two moments with hail | `microphysics_scheme='LIMA'`; `hydrometeors_moments={'cc':2,'rr':2,'ii':2,'ss':1,'gg':1,'hh':1,'wg':1,'wh':1}`; `mixed_phase_parametrization='Fw_posg'`; `radar_band='C'` | Rain, cloud water and pristine ice with their concentrations; hail and wet hail tables at L, S, C, X bands only |
| Sensitivity to the snow PSD | `snow_psd='F07ML'` | Run the same case with `snow_psd=None`, `'W23'` and `'F07ML'`: the snow PSD can change the snow Zh by several dB. The tables of the options must be in `path_tables` (made with `--snow-psd`) |
| Ground-based W-band cloud radar | `path_tables=David2026PhD`; `radar_band='W'`; `cnst_angle=90`; `dpol2add=['Zh','Ah']`; `compute_attenuation=True`; `radar_altitude=156.0`; `Zmin_1km=-50.0`; `radar_K2=None` | BASTA-like (example `test_AROME_Wband_BASTA.py`); set `radar_altitude` and `Zmin_1km` of your radar. The snow Zh of large contents is uncertain at W band (see below) |
| Airborne W-band cloud radar | `path_tables=David2026PhD`; `radar_band='W'`; `cnst_angle=90`; `dpol2add=['Zh','Ah']`; `compute_attenuation=True`; `radar_altitude=7000.0`; `Zmin_1km=-35.0` | RASTA-like (`test_AROME_Wband_RASTA.py`): one radar altitude per run, run each level leg with its altitude and a subdomain around it |
| Spaceborne W-band cloud radar (EarthCARE) | `path_tables=David2026PhD`; `radar_band='W'`; `cnst_angle=90`; `dpol2add=['Zh','Ah']`; `compute_attenuation=True`; `radar_altitude=393000.0`; `Zmin_1km=-87.0` | `test_AROME_Wband_EarthCARE.py`: attenuation integrated from the model top; −87 dBZ at 1 km is about −35 dBZ at 393 km |
| Comparison with RTTOV-SCATT or satellite products | `snow_psd='F07ML'` | The Field et al. (2007) mid-latitude snow PSD of RTTOV-SCATT and ARTS, here with the ICE3 snow mass-size relation and the snow particles of the tables |

## Snow options in short

* **Snow PSD** (`snow_psd`): `None` (PSD of the scheme), `'W23'` (Wurtz et al. 2023, slope parameter function of the
  temperature, used by ICJW and LIMC), `'F07ML'` / `'F07TR'` (Field et al. 2007 mid-latitude or tropical, as in
  RTTOV-SCATT). The snow mass-size relation of the scheme is kept, so the simulated snow has the mass of the model.
* **Snow scattering**: the default tables use soft oblate spheroids (T-matrix), adequate at the weather radar bands.
  At Ka and W bands they do not represent well the backscattering of large snowflakes; snow tables based on
  aggregate models are being evaluated and will be released later.

## Bright band as in AROME

`mixed_phase_parametrization='T_pos'` reproduces the bright band of the operational AROME reflectivity
operator and of the Meso-NH radar simulator (Caumont et al. 2006): wet graupel at positive temperatures only,
with a fixed liquid water fraction. It is meant for comparisons with these operators; `'Fw_posg'` remains the
recommended option (melting where rain and graupel coexist, Fw from their contents).
