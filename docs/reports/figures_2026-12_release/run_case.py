"""Run one case with operadar v1.0.1 or v1.1.0 (or v1.1.0 with options of v1.0.1), same lookup tables.
usage: python run_case.py VERSION_DIR CASE RUN OUTDIR
VERSION_DIR: source of operadar (v1.0.1 extracted, or the v1.1.0 repository)
CASE: arome_C | arome_W_basta | mesonh_C | indien_C
RUN: v101 (old code, text tables) | new (v1.1.0 defaults) | new_K2 (radar_K2 0.93) | new_K2_ice (+800 m-3)
     | new_K2_ice_gas (+ no gas attenuation) | new_old (all of these + no sensitivity threshold + full precision)"""
import os, sys, types
from pathlib import Path
ROOT = Path(__file__).resolve().parents[3]          # operadar repository
import numpy as np
vdir, case, run, outdir = sys.argv[1:5]
MODEL = f'{ROOT}/modelFiles/'
TABLES_NC = f'{ROOT}/tables_generator/tables/David2026PhD/'
TABLES_TXT = os.environ.get('TABLES_TXT', 'tables_txt') + '/'   # text tables for v1.0.1 (nc_to_text_int.py)
MOM = {'cc': 1, 'rr': 1, 'ss': 1, 'gg': 1, 'ii': 1, 'wg': 1}
CASES = {
    'arome_C': dict(file='historic.arome.franmg-01km30+0018:00.fa', model='Arome', sub=[2.0, 4.0, 45.0, 46.5],
                    band='C', angle=0, att=False, alt=0., dpol=['Zh', 'Zdr', 'Kdp', 'Ah']),
    'arome_W_basta': dict(file='historic.arome.franmg-01km30+0018:00.fa', model='Arome', sub=[1.2, 3.2, 48.2, 49.2],
                          band='W', angle=90, att=True, alt=156., dpol=['Zh', 'Ah']),
    'mesonh_C': dict(file='3BL13.1.MXX25.004.nc', model='MesoNH', sub=[53.0, 60.0, -24.0, -17.0],
                     band='C', angle=0, att=False, alt=0., dpol=['Zh', 'Zdr', 'Kdp', 'Ah']),
    'indien_C': dict(file='historic.arome.indien-01km30+0018:00.fa', model='Arome', sub=[52.0, 54.0, -19.0, -17.5],
                     band='C', angle=0, att=False, alt=0., dpol=['Zh', 'Zdr', 'Kdp', 'Ah']),
}
c = CASES[case]
cfg = dict(input_filePath=MODEL + ('AROME/' if c['model'] == 'Arome' else 'MesoNH/'),
           output_filePath=os.path.abspath(outdir) + '/', path_tables=TABLES_TXT if run == 'v101' else TABLES_NC,
           model=c['model'], real_case=True, microphysics_scheme='ICE3', hydrometeors_moments=MOM,
           cloud_water_over='land', subDomain=c['sub'], mixed_phase_parametrization='Fw_posg',
           save_netcdf_single_hydrometeor=True, dpol2add=c['dpol'], scattering_method='Tmatrix',
           compute_attenuation=c['att'], radar_altitude=c['alt'], radar_band=c['band'], distmax_rad=1e6,
           radarloc=None, cnst_angle=c['angle'])
if run != 'v101':
    if run in ('new_K2', 'new_K2_ice', 'new_K2_ice_gas', 'new_old'):
        cfg['radar_K2'] = 0.93
    if run in ('new_K2_ice', 'new_K2_ice_gas', 'new_old'):
        cfg['pristine_ice_concentration'] = 800.
    if run == 'new_old':
        cfg['sensitivity_threshold'] = False; cfg['full_precision_output'] = True
os.chdir(vdir); sys.path.insert(0, vdir)
if run in ('new_K2_ice_gas', 'new_old') and c['att']:
    import operadar.radar.attenuation as att
    att.compute_gaz_attenuation = lambda tc, p, qv, lam: np.zeros(np.shape(tc))
from operadar.forward_operator import operadar
conf = types.ModuleType('cfg'); conf.__dict__.update(cfg)
operadar(filename=c['file'], configuration=conf)
