"""Conditional architectural displacement (CAD): tinh cho mot anh."""
import numpy as np
from scipy import sparse
from scipy.spatial import cKDTree

GRID = np.linspace(0.005, 0.995, 100)
TAIL = (0.10, 0.25)


def incidence(xy, anchors, radius):
    """Ma tran thua (so neo x so te bao): 1 neu te bao nam trong ban kinh, khong tinh chinh neo."""
    tree = cKDTree(xy)
    nbr = tree.query_ball_point(xy[anchors], radius)
    rows = np.repeat(np.arange(len(anchors)), [len(n) for n in nbr])
    cols = np.fromiter((j for n in nbr for j in n), dtype=np.int64, count=len(rows))
    keep = cols != anchors[rows]
    return sparse.csr_matrix((np.ones(keep.sum()), (rows[keep], cols[keep])), shape=(len(anchors), len(xy)))


def make_strata(xy, radius, block, n_density):
    """Tang = khoi khong gian x nhom mat do cuc bo. block=None va n_density=1 la null toan cuc."""
    s = np.zeros(len(xy), dtype=np.int64)
    if block:
        ij = np.floor((xy - xy.min(0)) / block).astype(np.int64)
        s = ij[:, 0] * 1000 + ij[:, 1]
    if n_density > 1:
        dens = cKDTree(xy).query_ball_point(xy, radius, return_length=True)
        edges = np.quantile(dens, np.linspace(0, 1, n_density + 1)[1:-1])
        s = s * n_density + np.searchsorted(edges, dens, side="right")
    return np.unique(s, return_inverse=True)[1]


def expected_labels(target, tumour, strata):
    """Ky vong cua nhan muc tieu khi hoan vi nhan cac te bao khong-u trong tung tang (tinh chinh xac)."""
    free = ~tumour
    n = np.bincount(strata[free], minlength=strata.max() + 1)
    k = np.bincount(strata[free], weights=target[free], minlength=strata.max() + 1)
    p = np.divide(k, n, out=np.zeros_like(k), where=n > 0)
    return np.where(free, p[strata], 0.0)


def permuted_labels(target, tumour, strata, n_perm, rng):
    """Ma tran (so te bao x n_perm): nhan sau khi hoan vi trong tang, giu nguyen so luong."""
    out = np.zeros((len(target), n_perm))
    free = np.flatnonzero(~tumour)
    order = free[np.argsort(strata[free], kind="stable")]
    for b in range(n_perm):
        shuffled = free[np.lexsort((rng.random(len(free)), strata[free]))]
        out[order, b] = target[shuffled]
    return out


def image_profile(xy, target, tumour, rng, radius=40.0, block=None, n_density=1,
                  n_perm=50, pseudo=0.5, k_types=3, min_nbr=5, window=None):
    """Tra ve dict phan vi phan du cua mot anh; None neu khong du neo."""
    lo, hi = window if window is not None else (xy.min(0), xy.max(0))
    inside = np.all((xy >= lo + radius) & (xy <= hi - radius), axis=1)
    anchors = np.flatnonzero(tumour & inside)
    if len(anchors) == 0 or target.sum() == 0:
        return None
    A = incidence(xy, anchors, radius)
    total = np.asarray(A.sum(1)).ravel()
    keep = total >= min_nbr
    if keep.sum() < 20:
        return None
    A, total = A[keep], total[keep]
    strata = make_strata(xy, radius, block, n_density)
    den = total + pseudo * k_types
    q = (A @ target.astype(float) + pseudo) / den
    null_q = (A @ expected_labels(target.astype(float), tumour, strata) + pseudo) / den
    e = q - null_q
    perm_labels = permuted_labels(target.astype(float), tumour, strata, n_perm, rng)
    perm = (A @ perm_labels + pseudo) / den[:, None]
    e_perm = perm - null_q[:, None]
    u = np.concatenate([TAIL, GRID])
    obs = np.quantile(e, u)
    ref = np.quantile(e_perm, u, axis=0).mean(1)
    n = len(TAIL)
    # thang tuong doi (khong pseudocount): (quan sat - ky vong) / ky vong trung binh cua anh
    obs_frac = (A @ target.astype(float)) / total
    exp_frac = (A @ expected_labels(target.astype(float), tumour, strata)) / total
    scale = max(exp_frac.mean(), 1e-9)
    perm_frac = (A @ perm_labels) / total[:, None]
    rel = (obs_frac - exp_frac) / scale
    rel_perm = (perm_frac - exp_frac[:, None]) / scale
    ur = [*TAIL, 0.9]
    r_obs = np.quantile(rel, ur)
    r_ref = np.quantile(rel_perm, ur, axis=0).mean(1)
    return {"rel_mean": rel.mean(), "rel_tail": (r_obs - r_ref)[:n].mean(),
            "rel_spread": (r_obs[2] - r_obs[0]) - (r_ref[2] - r_ref[0]),
            "zero": (obs_frac == 0).mean() - (perm_frac == 0).mean(),
            "q_tail": obs[:n], "q_grid": obs[n:], "ref_tail": ref[:n], "ref_grid": ref[n:],
            "mean_adj": e.mean(), "mean_raw": q.mean(), "n_anchor": int(keep.sum())}


def paired_scores(adnexa, omentum):
    """Diem CAD cua mot benh nhan: omentum tru adnexa."""
    raw = omentum["q_tail"] - adnexa["q_tail"]
    cal = (omentum["q_tail"] - omentum["ref_tail"]) - (adnexa["q_tail"] - adnexa["ref_tail"])
    grid = omentum["q_grid"] - adnexa["q_grid"]
    grid_cal = grid - (omentum["ref_grid"] - adnexa["ref_grid"])
    return {"cad_raw": raw.mean(), "cad_cal": cal.mean(),
            "cad_abs": np.abs(grid).mean(), "cad_het": np.abs(grid_cal - np.median(grid_cal)).mean(),
            **{k: omentum[k] - adnexa[k] for k in ("rel_mean", "rel_tail", "rel_spread")},
            "zero_cal": omentum["zero"] - adnexa["zero"],
            "mean_adj": omentum["mean_adj"] - adnexa["mean_adj"],
            "mean_raw": omentum["mean_raw"] - adnexa["mean_raw"]}


def stroma_profile(xy, target, tumour, radius=40.0, window=None, comp_radius=40.0, comp_cut=0.2, min_free=3):
    """Vong sua 2: thâm nhiem so voi mo dem (inf_ratio) va do khong dong deu giua cac te bao u (het_cv)."""
    lo, hi = window if window is not None else (xy.min(0), xy.max(0))
    inside = np.all((xy >= lo + radius) & (xy <= hi - radius), axis=1)
    anchors = np.flatnonzero(tumour & inside)
    free = np.flatnonzero(~tumour)
    if len(anchors) == 0 or len(free) == 0:
        return None
    C = incidence(xy, free, comp_radius)
    n_all = np.asarray(C.sum(1)).ravel()
    tum_frac = (C @ tumour.astype(float)) / np.maximum(n_all, 1)
    stroma = free[tum_frac < comp_cut]
    if len(stroma) < 50 or target[stroma].sum() == 0:
        return None
    A = incidence(xy, anchors, radius)
    m = A @ (~tumour).astype(float)
    keep = m >= min_free
    if keep.sum() < 20:
        return None
    k, m = (A @ target.astype(float))[keep], m[keep]
    q = k / m
    qbar = k.sum() / m.sum()
    inv = np.mean(1 / m)
    var_true = (np.mean((q - qbar) ** 2) - qbar * (1 - qbar) * inv) / (1 - inv)
    return {"inf_ratio": float(np.log((k.sum() + 0.5) / m.sum() / target[stroma].mean())),
            "het_cv": float(var_true / max(qbar, 0.5 / m.sum()) ** 2)}
