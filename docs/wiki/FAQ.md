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

