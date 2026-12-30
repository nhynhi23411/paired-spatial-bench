"""Buoc 4: mo phong cap mo. Chay: .venv/Scripts/python scripts/simulate.py [so_bo_moi_kich_ban]"""
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import wilcoxon

import cad

ROOT = pathlib.Path(__file__).resolve().parents[1]
W, H, R, SEED, N_PAIRS = 650.0, 440.0, 40.0, 20261229, 23
NULLS = ["N_same", "N_abund", "N_density", "N_tumourfrac", "N_cluster"]
ALTS = ["A_exclude", "A_hetero", "A_combined"]
STRATA = {"global": dict(block=None, n_density=1), "strata": dict(block=220.0, n_density=2)}


def make_image(rng, scen, omentum, patient):
    """Mo co cac o u tron. T chi dat tren vi tri khong-u; trong o u, trong so dat = hs."""
    n = int(4000 * patient["density"] * rng.lognormal(0, 0.15))
    frac = patient["abund"] * rng.lognormal(0, 0.15)
    n_nest, rad = 12, patient["nest_r"]
    if omentum and scen == "N_density":
        n = int(n * 0.6)
    if omentum and scen == "N_tumourfrac":
        rad *= 0.7
    if scen == "N_abund" or scen == "A_combined":
        frac = frac * (2.0 if omentum else 1.0)
    if scen == "N_abund4x":
        frac = frac * (2.0 if omentum else 0.5)
    if omentum and scen == "N_nestsize":
        n_nest, rad = 24, rad / np.sqrt(2)
    xy = rng.uniform((0, 0), (W, H), (n, 2))
    centres = rng.uniform((0, 0), (W, H), (n_nest, 2))
    d, nest = cKDTree(centres).query(xy)
    in_nest = d < rad
    tumour = in_nest & (rng.random(n) < 0.8)
    free = np.flatnonzero(~tumour)

    base = patient["infil"] * rng.lognormal(0, 0.2)
    nest_w = np.full(n_nest, base)
    if omentum and scen in ("A_exclude", "A_combined"):
        nest_w *= 0.4
    weight = np.where(in_nest, nest_w[nest], 1.0)[free]
    if omentum and scen == "A_hetero":
        # nua so o bi loai tru, nua con lai tham nhiem them; tong trong so trong o giu nguyen
        order = rng.permutation(n_nest)
        low = np.isin(nest[free], order[: n_nest // 2]) & in_nest[free]
        high = in_nest[free] & ~low
        total = weight[low].sum() + weight[high].sum()
        weight[low] *= 0.15
        if high.sum():
            weight[high] *= (total - weight[low].sum()) / weight[high].sum()
    if scen == "N_cluster":
        hubs = rng.uniform((0, 0), (W, H), (4, 2))
        near = cKDTree(hubs).query(xy[free])[0] < 45
        weight = np.where(near & ~in_nest[free], weight * 6, weight)

    if scen == "N_gradient":
        weight = weight * (0.3 + 1.4 * xy[free, 0] / W)

    k = min(int(round(frac * n)), len(free))
    target = np.zeros(n, dtype=bool)
    target[rng.choice(free, size=k, replace=False, p=weight / weight.sum())] = True
    if scen == "N_labelerr":
        # 10% te bao nhan lai nhan ngau nhien theo ty le cua anh
        wrong = np.flatnonzero(rng.random(n) < 0.1)
        donor = rng.integers(0, n, len(wrong))
        tumour, target = tumour.copy(), target.copy()
        tumour[wrong], target[wrong] = tumour[donor], target[donor]
    return xy, target, tumour


def min_dist(xy, target, tumour):
    return float(np.mean(cKDTree(xy[target]).query(xy[tumour])[0]))


def one_dataset(args):
    scen, rep = args
    names = NULLS + ALTS
    rng = np.random.default_rng([SEED, names.index(scen), rep])
    scores = {s: [] for s in STRATA}
    mean_match = []
    for _ in range(N_PAIRS):
        patient = dict(density=rng.lognormal(0, 0.2), abund=0.08 * rng.lognormal(0, 0.3),
                       nest_r=55 * rng.lognormal(0, 0.1), infil=0.6 * rng.lognormal(0, 0.25))
        pair = [make_image(rng, scen, om, patient) for om in (False, True)]
        md = min_dist(*pair[1]) - min_dist(*pair[0])
        abund = pair[1][1].mean() - pair[0][1].mean()
        for s, kw in STRATA.items():
            prof = [cad.image_profile(*img, rng, radius=R, window=(np.zeros(2), np.array([W, H])), **kw)
                    for img in pair]
            if any(p is None for p in prof):
                continue
            sc = cad.paired_scores(*prof)
            sc.update(min_dist=md, abundance=abund)
            scores[s].append(sc)
    rows = []
    for s, lst in scores.items():
        df = pd.DataFrame(lst)
        for metric in df.columns:
            x = df[metric].to_numpy()
            p = wilcoxon(x).pvalue if np.any(x != 0) else 1.0
            rows.append(dict(scenario=scen, rep=rep, null=s, metric=metric, n_pairs=len(x),
                             mean=x.mean(), median=np.median(x), p=p))
    return rows


if __name__ == "__main__":
    reps = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    jobs = [(s, r) for s in NULLS + ALTS for r in range(reps)]
    with ProcessPoolExecutor(max_workers=20) as ex:
        rows = [row for out in ex.map(one_dataset, jobs, chunksize=2) for row in out]
    res = pd.DataFrame(rows)
    (ROOT / "results").mkdir(exist_ok=True)
    res.to_csv(ROOT / "results" / f"sim_raw_{reps}.csv.gz", index=False)
    summ = res.assign(reject=res.p < 0.05).groupby(["null", "metric", "scenario"]).agg(
        reject=("reject", "mean"), effect=("mean", "mean"), pairs=("n_pairs", "min")).reset_index()
    summ.to_csv(ROOT / "results" / f"sim_summary_{reps}.csv", index=False)
    print(summ.pivot_table(index=["null", "metric"], columns="scenario", values="reject")[NULLS + ALTS].round(3).to_string())
