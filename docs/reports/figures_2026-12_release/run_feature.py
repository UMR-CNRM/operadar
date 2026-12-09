"""New options of v1.1.0 on the AROME C band case (franmg, subdomain of test_AROME_Cband).
usage: python run_feature.py REPO OPTION OUTDIR   (OPTION: snowW23 | snowF07ML | meyers)"""
import os, sys, types
from pathlib import Path
ROOT = Path(__file__).resolve().parents[3]          # operadar repository
repo, option, outdir = sys.argv[1:4]
cfg = dict(input_filePath=f'{ROOT}/modelFiles/AROME/', output_filePath=os.path.abspath(outdir) + '/',
           path_tables=f'{ROOT}/tables_generator/tables/David2026PhD/', model='Arome',
           real_case=True, microphysics_scheme='ICE3', hydrometeors_moments={'cc': 1, 'rr': 1, 'ss': 1, 'gg': 1, 'ii': 1, 'wg': 1},
           cloud_water_over='land', subDomain=[2.0, 4.0, 45.0, 46.5], mixed_phase_parametrization='Fw_posg',
           save_netcdf_single_hydrometeor=True, dpol2add=['Zh', 'Zdr', 'Kdp', 'Ah'], scattering_method='Tmatrix',
           radar_band='C', distmax_rad=1e6, radarloc=None, cnst_angle=0)
cfg.update({'snowW23': dict(snow_psd='W23'), 'snowF07ML': dict(snow_psd='F07ML'),
            'meyers': dict(pristine_ice_concentration='Meyers_wsat')}[option])
os.chdir(repo); sys.path.insert(0, repo)
from operadar.forward_operator import operadar
conf = types.ModuleType('cfg'); conf.__dict__.update(cfg)
operadar(filename='historic.arome.franmg-01km30+0018:00.fa', configuration=conf)
