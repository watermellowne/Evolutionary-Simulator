import numpy as np
from evosim.core import fixation_status, wright_fisher, summarize


def test_same_seed_gives_same_result():
    a = wright_fisher(N=50, p0=0.5, generations=100, replicates=5, seed=1)
    b = wright_fisher(N=50, p0=0.5, generations=100, replicates=5, seed=1)
    assert np.array_equal(a, b)


def test_shape_and_range():
    traj = wright_fisher(N=20, p0=0.3, generations=50, replicates=4, seed=2)
    assert traj.shape == (4, 51)
    assert np.all((traj >= 0) & (traj <= 1))


def test_fixed_and_lost_alleles_stay_put():
    assert np.all(wright_fisher(N=20, p0=1.0, generations=30, seed=3) == 1.0)
    assert np.all(wright_fisher(N=20, p0=0.0, generations=30, seed=3) == 0.0)


    ##################################################################################
    ##################################################################################


def test_fixation_status():
    assert fixation_status([0.5, 0.7, 1.0, 1.0]) == ("fixed", 2)
    assert fixation_status([0.5, 0.2, 0.0, 0.0]) == ("lost", 2)
    assert fixation_status([0.5, 0.6, 0.4]) == ("segregating", None)


def test_summarize_counts_every_replicate():
    traj = wright_fisher(N=10, p0=0.5, generations=200, replicates=20, seed=4)
    results, counts = summarize(traj)
    assert len(results) == 20
    assert sum(counts.values()) == 20