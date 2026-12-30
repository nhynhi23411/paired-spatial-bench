import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "scripts"))
import bench_sim as bs  # noqa: E402


def fractions(cfg, reps=60):
    """Ty le T trong dem va trong vung u (te bao khong-u) o manh omentum, trung binh nhieu anh."""
    out = []
    for i in range(reps):
        rng = np.random.default_rng(i)
        patient = bs.new_patient(rng)
        xy, target, tumour = bs.make_image(rng, cfg, True, patient)
        from scipy.spatial import cKDTree
        frac = np.array([tumour[n].mean() for n in cKDTree(xy).query_ball_point(xy, 20)])
        free = ~tumour
        out.append((target[free & (frac < 0.1)].mean(), target[free & (frac > 0.6)].mean()))
    return np.nanmean(out, axis=0)


def test_multiplicative_keeps_ratio_and_additive_keeps_difference():
    s0, n0 = fractions({})
    sm, nm = fractions(dict(abund=4.0))
    sa, na = fractions(dict(abund=4.0, rule="add"))
    assert abs((nm / sm) / (n0 / s0) - 1) < 0.15
    assert abs((sa - na) - (s0 - n0)) < 0.01


def test_exclusion_lowers_nest_ratio():
    s0, n0 = fractions({})
    s1, n1 = fractions(dict(excl=0.4))
    assert n1 / s1 < 0.6 * n0 / s0


def test_scenario_count_matches_design():
    assert len(bs.NULL) == 15 and len(bs.ALT) == 5
