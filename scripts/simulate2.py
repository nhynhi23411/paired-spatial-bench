"""Buoc 4, vong 2. Chay: .venv/Scripts/python scripts/simulate2.py [so_bo_moi_kich_ban]"""
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

import cad
from simulate import H, N_PAIRS, ROOT, W, make_image

SEED = 20261230
NULLS = ["N_same", "N_abund", "N_density", "N_tumourfrac", "N_cluster",
         "N_labelerr", "N_nestsize", "N_gradient", "N_abund4x"]
ALTS = ["A_exclude", "A_hetero", "A_combined"]
RADII = [40.0, 80.0]


def one_dataset(args):
    scen, rep = args
    rng = np.random.default_rng([SEED, (NULLS + ALTS).index(scen), rep])
    diffs = {r: [] for r in RADII}
    for _ in range(N_PAIRS):
        patient = dict(density=rng.lognormal(0, 0.2), abund=0.08 * rng.lognormal(0, 0.3),
                       nest_r=55 * rng.lognormal(0, 0.1), infil=0.6 * rng.lognormal(0, 0.25))
        pair = [make_image(rng, scen, om, patient) for om in (False, True)]
        for r in RADII:
            a, o = (cad.stroma_profile(*img, radius=r, window=(np.zeros(2), np.array([W, H]))) for img in pair)
            if a is not None and o is not None:
                diffs[r].append({k: o[k] - a[k] for k in a})
    rows = []
    for r, lst in diffs.items():
        df = pd.DataFrame(lst)
        for metric in df.columns:
            x = df[metric].to_numpy()
            p = wilcoxon(x).pvalue if np.any(x != 0) else 1.0
            rows.append(dict(scenario=scen, rep=rep, radius=r, metric=metric, n_pairs=len(x),
                             median=np.median(x), p=p))
    return rows


if __name__ == "__main__":
    reps = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    jobs = [(s, r) for s in NULLS + ALTS for r in range(reps)]
    with ProcessPoolExecutor(max_workers=20) as ex:
        res = pd.DataFrame([row for out in ex.map(one_dataset, jobs, chunksize=2) for row in out])
    res.to_csv(ROOT / "results" / f"sim2_raw_{reps}.csv.gz", index=False)
    summ = res.assign(reject=res.p < 0.05).groupby(["metric", "radius", "scenario"]).agg(
        reject=("reject", "mean"), effect=("median", "median"), pairs=("n_pairs", "min")).reset_index()
    summ.to_csv(ROOT / "results" / f"sim2_summary_{reps}.csv", index=False)
    for col in ("reject", "effect", "pairs"):
        print(col)
        print(summ.pivot_table(index=["metric", "radius"], columns="scenario", values=col)[NULLS + ALTS].round(3).T.to_string())
