"""Sinh kich ban theo 06_Design.md muc 2. Thay doi chi o manh omentum, tru muc 'ca hai'."""
import numpy as np
from scipy.spatial import cKDTree

W, H, N_PAIRS = 650.0, 440.0, 23
BASE = dict(nest=1.0, n_nest=12, density=1.0, abund=1.0, rule="mult", excl=1.0, hetero=False,
            labelerr=0.0, cluster=False, gradient=False)
NULL = {
    "base": {}, "nest_r085": dict(nest=0.85), "nest_r070": dict(nest=0.7),
    "nest_n18": dict(n_nest=18), "nest_n24": dict(n_nest=24),
    "density_08": dict(density=0.8), "density_06": dict(density=0.6),
    "abund_m2": dict(abund=2.0), "abund_m4": dict(abund=4.0),
    "abund_a2": dict(abund=2.0, rule="add"), "abund_a4": dict(abund=4.0, rule="add"),
    "labelerr_05": dict(labelerr=0.05), "labelerr_10": dict(labelerr=0.10),
    "cluster": dict(cluster=True), "gradient": dict(gradient=True),
}
ALT = {
    "excl_08": dict(excl=0.8), "excl_06": dict(excl=0.6), "excl_04": dict(excl=0.4),
    "hetero": dict(hetero=True), "excl_04_abund_m2": dict(excl=0.4, abund=2.0),
}
SCENARIOS = {**NULL, **ALT}


def new_patient(rng):
    # T 4% de nhan 4 lan van con cho trong mo dem
    return dict(n=4000 * rng.lognormal(0, 0.2), abund=0.04 * rng.lognormal(0, 0.25),
                rad=55 * rng.lognormal(0, 0.1), infil=0.6 * rng.lognormal(0, 0.25))


def make_image(rng, cfg, omentum, patient):
    c = {**BASE, **cfg}
    # cluster, gradient, labelerr ap dung ca hai manh; con lai chi o omentum
    t = c if omentum else {**BASE, **{k: c[k] for k in ("cluster", "gradient", "labelerr")}}
    n = int(patient["n"] * rng.lognormal(0, 0.15) * t["density"])
    n_nest = t["n_nest"]
    rad = patient["rad"] * t["nest"] * np.sqrt(12 / n_nest)
    xy = rng.uniform((0, 0), (W, H), (n, 2))
    centres = rng.uniform((0, 0), (W, H), (n_nest, 2))
    d, nest = cKDTree(centres).query(xy)
    in_nest = d < rad
    tumour = in_nest & (rng.random(n) < 0.8)
    free = ~tumour
    nest_free, stroma_free = in_nest & free, ~in_nest & free

    w = patient["infil"] * rng.lognormal(0, 0.2) * t["excl"]
    frac = patient["abund"] * rng.lognormal(0, 0.15)
    count = frac * n
    ns, nn = stroma_free.sum(), nest_free.sum()
    p_s = count / (ns + w * nn)
    p_n = w * p_s
    if t["rule"] == "add":
        delta = p_s - p_n
        p_s = (t["abund"] * count + delta * nn) / (ns + nn)
        p_n = max(p_s - delta, 0.0)
    else:
        p_s, p_n = p_s * t["abund"], p_n * t["abund"]

    pattern = np.ones(n)
    if t["gradient"]:
        pattern *= 0.3 + 1.4 * xy[:, 0] / W
    if t["cluster"]:
        hubs = rng.uniform((0, 0), (W, H), (4, 2))
        near = cKDTree(hubs).query(xy)[0] < 45
        pattern = np.where(near & ~in_nest, pattern * 6, pattern)
    if t["hetero"]:
        # nua so o gan nhu bi loai tru, nua kia tang them; trung binh trong o giu nguyen
        low = np.isin(nest, rng.permutation(n_nest)[: n_nest // 2])
        a, b = (nest_free & low).sum(), (nest_free & ~low).sum()
        if b:
            pattern = np.where(in_nest, np.where(low, 0.15, 1 + 0.85 * a / b), pattern)

    prob = np.zeros(n)
    for mask, p in ((stroma_free, p_s), (nest_free, p_n)):
        if mask.any():
            prob[mask] = p * pattern[mask] / pattern[mask].mean()
    target = rng.random(n) < np.clip(prob, 0, 1)
    if t["labelerr"] > 0:
        wrong = np.flatnonzero(rng.random(n) < t["labelerr"])
        donor = rng.integers(0, n, len(wrong))
        tumour, target = tumour.copy(), target.copy()
        tumour[wrong], target[wrong] = tumour[donor], target[donor]
    return xy, target, tumour
