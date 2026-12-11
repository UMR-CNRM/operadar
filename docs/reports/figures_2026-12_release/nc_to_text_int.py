"""Write TmatCoefInt NetCDF tables in the text format read by operadar v1.0.1 (rows Tc, ELEV, Fw or N, M; the
third column is named P3 in that format, as in the files of the Fortran TmatInt).
usage: python nc_to_text_int.py TABLE.nc [...] OUTDIR"""
import sys, os
import numpy as np, xarray as xr
out = sys.argv[-1]
for path in sys.argv[1:-1]:
    d = xr.open_dataset(path)
    dims = ('Tc', 'ELEV', 'N' if 'N' in d.dims else 'Fw', 'M')
    variables = d.attrs['header_line3'].split(';')[4:]
    grid = np.meshgrid(*[d[k].values for k in dims], indexing='ij')
    data = dict(zip(dims, grid))
    for c in variables:
        data[c] = d[c].transpose(*dims).values
    cols = list(dims) + variables
    name = os.path.join(out, os.path.basename(path)[:-3])
    with open(name, 'w') as f:
        header3 = ['Tc', 'ELEV', 'P3', 'M'] + variables   # column names of the operadar v1.0.1 format
        f.write(d.attrs['header_line1'] + '\n' + d.attrs['header_line2'] + '\n' + ';'.join(header3) + '\n')
        arr = np.column_stack([np.ravel(data[c]) for c in cols])
        np.savetxt(f, arr, fmt='%.6E', delimiter=';')
    print('written', name)
