"""Xuat vai bo mo phong ra CSV cho cong cu R. Chay: .venv/Scripts/python scripts/export_sim.py KICH_BAN..."""
import sys

import numpy as np
import pandas as pd

from simulate import N_PAIRS, ROOT, make_image
from simulate2 import ALTS, NULLS, SEED

out = ROOT / "data" / "sim"
out.mkdir(parents=True, exist_ok=True)
for scen in sys.argv[1:]:
    rng = np.random.default_rng([SEED, (NULLS + ALTS).index(scen), 0])
    frames = []
    for p in range(N_PAIRS):
        patient = dict(density=rng.lognormal(0, 0.2), abund=0.08 * rng.lognormal(0, 0.3),
                       nest_r=55 * rng.lognormal(0, 0.1), infil=0.6 * rng.lognormal(0, 0.25))
        for om, site in ((False, "Adnexa"), (True, "Omentum")):
            xy, target, tumour = make_image(rng, scen, om, patient)
            kind = np.where(tumour, "Tumor", np.where(target, "T", "Other"))
            frames.append(pd.DataFrame(dict(Group=site, ID=f"P{p:02d}", imageID=f"P{p:02d}_{site}",
                                            cellType=kind, x=xy[:, 0].round(3), y=xy[:, 1].round(3))))
    pd.concat(frames).to_csv(out / f"{scen}.csv", index=False)
    print(scen, sum(len(f) for f in frames), "te bao")
