This page will be updated regularly to include the most frequently asked questions.

### operadar stops without any message, or with `Killed`, and writes no output file
The machine has run out of memory: the (sub)domain is too large. Recent versions stop before that with the message
*Not enough memory* and the size of a subdomain that fits. Use a smaller `subDomain`, or a machine with more memory.
See [Memory and disk space](https://github.com/UMR-CNRM/operadar/wiki/Execution-of-operadar#memory-disk).

### operadar says `File exists at` and computes nothing
The output file of this model file and configuration already exists: delete it or change `output_filePath`.

### `Segmentation fault` when importing operadar or epygram
epygram 2.2.0 crashes on import: run `pip install -e .` again from the root of the repository (operadar requires
epygram < 2.2). See the [Installation tutorial](https://github.com/UMR-CNRM/operadar/wiki/Installation-tutorial).


### `NetCDF: Filter error: undefined filter encountered` when reading a MesoNH file
The file is compressed with zstandard (MesoNH option `MNH_COMPRESS`) and the installed netCDF4 library cannot decode
it (netCDF4 < 1.7.4 installed with pip). Recent versions of OPERADAR stop with a message that names the missing
filters. Run `pip install -U "netCDF4>=1.7.4"`: pip then warns that epygram requires netCDF4==1.7.2, which can be
ignored (OPERADAR, including the reading of AROME FA files, works with both). Or decompress the file with
`nccopy -d0 <file> <new file>` (netCDF-C built with zstandard).
