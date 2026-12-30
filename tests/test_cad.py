import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "scripts"))
import cad  # noqa: E402


def data(seed=0, n=1500):
    rng = np.random.default_rng(seed)
    xy = rng.uniform(0, 400, (n, 2))
    tumour = rng.random(n) < 0.4
    target = (~tumour) & (rng.random(n) < 0.2)
    return rng, xy, tumour, target


def test_neighbour_counts_match_brute_force():
    _, xy, tumour, _ = data()
    anchors = np.flatnonzero(tumour)[:30]
    A = cad.incidence(xy, anchors, 40)
    d = np.linalg.norm(xy[anchors, None] - xy[None], axis=2)
    assert np.array_equal(np.asarray(A.sum(1)).ravel(), (d <= 40).sum(1) - 1)


def test_permutation_keeps_counts_per_stratum_and_tumour():
    rng, xy, tumour, target = data()
    s = cad.make_strata(xy, 40, 100, 3)
    P = cad.permuted_labels(target.astype(float), tumour, s, 5, rng)
    for b in range(5):
        assert np.array_equal(np.bincount(s, weights=P[:, b]), np.bincount(s, weights=target))
        assert P[tumour, b].sum() == 0


def test_exact_expectation_matches_monte_carlo():
    rng, xy, tumour, target = data()
    s = cad.make_strata(xy, 40, 200, 2)
    exact = cad.expected_labels(target.astype(float), tumour, s)
    mc = cad.permuted_labels(target.astype(float), tumour, s, 4000, rng).mean(1)
    assert np.abs(exact - mc).max() < 0.04


def test_identical_pair_scores_zero():
    _, xy, tumour, target = data()
    p = cad.image_profile(xy, target, tumour, np.random.default_rng(1))
    assert all(abs(v) < 1e-12 for v in cad.paired_scores(p, p).values())


def test_random_labels_give_mean_residual_near_zero():
    means = []
    for seed in range(20):
        _, xy, tumour, target = data(seed)
        means.append(cad.image_profile(xy, target, tumour, np.random.default_rng(seed))["mean_adj"])
    assert abs(np.mean(means)) < 0.005


def test_stroma_profile_random_labels_has_no_extra_heterogeneity():
    values = []
    for seed in range(30):
        _, xy, tumour, _ = data(seed, 3000)
        rng = np.random.default_rng(seed)
        tumour = (np.linalg.norm(xy - 200, axis=1) < 120)
        target = (~tumour) & (rng.random(len(xy)) < 0.2)
        values.append(cad.stroma_profile(xy, target, tumour))
    assert abs(np.mean([v["het_cv"] for v in values])) < 0.1
    assert abs(np.mean([v["inf_ratio"] for v in values])) < 0.1
