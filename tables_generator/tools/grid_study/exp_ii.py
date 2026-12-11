# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""D step of pristine ice (expDstep): Zh error of the per-particle table as a function of the mean mass."""
import math, sys
from study import *
b = sys.argv[1]; h = sys.argv[2]
p0 = load_default(b, h)
steps = [0.00125, 0.0025, 0.005, 0.01, 0.02]
jobs = [dict(name=str(s), param=dict(p0, expDstep=s, Tcmin=-10.0, Tcmax=-10.0, ELEVmax=p0["ELEVmin"])) for s in steps]
res = run_all(jobs)
ref = as_derived(res[str(steps[0])]["rows"])
for s in steps[1:]:
    t = as_derived(res[str(s)]["rows"])
    # worst Zh error by decade of the mean mass M/N (per-particle table of pristine ice) where ref Zh > ZMIN
    by = {}
    for k, r in ref.items():
        if r is None or r["zref"] < ZMIN or t.get(k) is None: continue
        e = abs(t[k]["Zh"] - r["Zh"])
        dec = math.floor(math.log10(k[3]))
        if e > by.get(dec, (0,))[0]: by[dec] = (e, k[3], r["zref"])
    print("step", s, "tmat %.1fs" % res[str(s)]["t_tmat"],
          " ".join("Mmean=1e%d:%.2fdB@%.1e(Z=%.0f)" % (d, *v) for d, v in sorted(by.items())))
