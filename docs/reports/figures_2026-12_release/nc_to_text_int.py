"""Write TmatCoefInt NetCDF tables in the text format read by operadar v1.0.1 (same rows: Tc, ELEV, P3, M).
usage: python nc_to_text_int.py TABLE.nc [...] OUTDIR"""
import sys, os
import numpy as np, xarray as xr
out = sys.argv[-1]
for path in sys.argv[1:-1]:
    d = xr.open_dataset(path)
    cols = d.attrs['header_line3'].split(';')
    p3 = 'N' if 'N' in d.dims else 'Fw'
    dims = ('Tc', 'ELEV', p3, 'M')
    grid = np.meshgrid(*[d[k].values for k in dims], indexing='ij')
    data = {'Tc': grid[0], 'ELEV': grid[1], 'P3': grid[2], 'M': grid[3]}
    for c in cols[4:]:
        data[c] = d[c].transpose(*dims).values
    name = os.path.join(out, os.path.basename(path)[:-3])
    with open(name, 'w') as f:
        f.write(d.attrs['header_line1'] + '\n' + d.attrs['header_line2'] + '\n' + ';'.join(cols) + '\n')
        arr = np.column_stack([np.ravel(data[c]) for c in cols])
        np.savetxt(f, arr, fmt='%.6E', delimiter=';')
    print('written', name)
