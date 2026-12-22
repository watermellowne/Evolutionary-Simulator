import numpy as np
import pytest

from evosim import fast
from evosim.mutation import apply_mutation
from evosim.selection import apply_selection

ARGS = dict(N=200, p0=[0.1, 0.05, 0.85], s=[0.03, -0.02, 0.0], generations=150,
            replicates=1001, mu_forward=[1e-3, 1e-3], mu_back=[1e-4, 0.0], seed=11)


def test_numpy_backend_always_available():
    assert "numpy" in fast.available_backends()


@pytest.mark.parametrize("backend", ["scalar", "avx2"])
def test_backends_give_identical_results(backend):
    if backend not in fast.available_backends():
        pytest.skip(f"{backend} not available on this machine")
    a = fast.simulate_batch(**ARGS, backend="numpy")
    b = fast.simulate_batch(**ARGS, backend=backend)
    assert np.array_equal(a, b)     # bit-for-bit identical, not just close


def test_step_matches_mutation_and_selection_functions():
    p = np.array([0.2, 0.3, 0.5])
    s = np.array([0.05, -0.05, 0.0])
    u, v = np.array([0.01, 0.002]), np.array([0.001, 0.05])
    expected = apply_selection(apply_mutation(p, u, v), s)
    for backend in fast.available_backends():
        P = np.ascontiguousarray(np.repeat(p[:, None], 7, axis=1))
        fast.step(P, s, u, v, backend)
        assert np.allclose(P[:, 3], expected)


def test_batch_is_reproducible_and_selection_works():
    a = fast.simulate_batch(**ARGS)
    b = fast.simulate_batch(**ARGS)
    assert np.array_equal(a, b)
    # the beneficial allele (row 0) ends up more common than the deleterious one (row 1)
    assert a[0].mean() > a[1].mean()