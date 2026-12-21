import numpy as np
from evosim.core import wright_fisher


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