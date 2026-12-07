# OPERADAR: copyright and licence

OPERADAR (Observation oPErator for polarimetric RADAR)

Copyright © 2018-2026 Météo-France and CNRS, Centre National de Recherches Météorologiques (CNRM, UMR 3589),
Toulouse, France.

This software is governed by the CeCILL-C licence under French law (see [LICENCE.txt](LICENCE.txt),
SPDX identifier `CECILL-C`). Downloading and using this code means that you have had knowledge of the CeCILL-C
licence and that you accept its terms.

## Authors

* Clotilde Augros (CNRM, Météo-France)
* Cloé David (CNRM)

## Contributors

* Tony Le Bastard
* Mary Borderies
* Marie Mazoyer

## How to cite

See [CITATION.cff](CITATION.cff) and the section *How to cite* of the
[wiki](https://github.com/UMR-CNRM/operadar/wiki).

## Third-party code

The following parts of the repository are not covered by the copyright above and keep the terms of their
authors:

* `tables_generator/src/Tmatrix.f`, `tables_generator/src/ampld.par.f`: T-matrix code for axially symmetric
  particles of M. I. Mishchenko (NASA Goddard Institute for Space Studies), adapted at CNRM to compute the lookup
  tables. Please cite Mishchenko and Travis (1994), Opt. Commun., 109, 16-21, when using it
  (https://www.giss.nasa.gov/staff/mmishchenko/).
* `operadar/radar/pyMPM/`: Python implementation of the millimeter-wave propagation model (MPM) of Liebe et al.
  (1993) by C. Chwala (Karlsruhe Institute of Technology), from the pycomlink package
  (https://github.com/pycomlink/pycomlink, BSD 3-Clause licence).
