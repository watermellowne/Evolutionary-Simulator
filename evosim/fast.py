import numpy as np
 
try:
    from evosim import _simd
except ImportError:  # no compiler when the package was installed
    _simd = None
 
 
def available_backends():
    """Backends that work on this machine."""
    backends = ["numpy"]
    if _simd is not None:
        backends.append("scalar")
        if _simd.has_avx2():
            backends.append("avx2")
    return backends
 
 
def best_backend():
    return available_backends()[-1]
 
 
def step_numpy(P, s, u, v):
    """Mutation then selection on P (K x R), in place; same order of operations as the C code."""
    K = P.shape[0]
    wt = K - 1
    U = 0.0
    for i in range(wt):
        U = U + u[i]
    p_wt = P[wt].copy()
    back = np.zeros(P.shape[1])
    for i in range(wt):
        p = P[i].copy()
        back = back + p * v[i]
        P[i] = p * (1.0 - v[i]) + p_wt * u[i]
    P[wt] = p_wt * (1.0 - U) + back
    total = np.zeros(P.shape[1])
    for i in range(K):
        P[i] = P[i] * (1.0 + s[i])
        total = total + P[i]
    positive = total > 0
    for i in range(K):
        P[i, positive] = P[i, positive] / total[positive]
 
 
def step(P, s, u, v, backend):
    if backend == "numpy":
        step_numpy(P, s, u, v)
    elif backend in ("scalar", "avx2"):
        if _simd is None:
            raise RuntimeError("the C extension is not built; use backend='numpy'")
        _simd.step(P, s, u, v, backend == "avx2")
    else:
        raise ValueError(f"unknown backend {backend!r}")
 
 
def simulate_batch(N, p0, s, generations, replicates, mu_forward=None, mu_back=None,
                   seed=None, backend=None):
    """Wright-Fisher with mutation and selection for many replicates at once.
 
    N          : population size (diploid individuals, 2N copies)
    p0         : starting frequencies [allele 1, ..., allele k, wild type] (sums to 1)
    s          : selection coefficients, same order as p0 (wild type usually 0)
    mu_forward : wild type -> allele i rates (length k), default 0
    mu_back    : allele i -> wild type rates (length k), default 0
    Returns the final frequencies, shape (K, replicates).
    """
    backend = backend or best_backend()
    p0 = np.asarray(p0, dtype=float)
    K = len(p0)
    s = np.ascontiguousarray(s, dtype=float)
    u = np.ascontiguousarray(mu_forward if mu_forward is not None else np.zeros(K - 1), dtype=float)
    v = np.ascontiguousarray(mu_back if mu_back is not None else np.zeros(K - 1), dtype=float)
 
    rng = np.random.default_rng(seed)
    P = np.ascontiguousarray(np.repeat(p0[:, None], replicates, axis=1))
    for _ in range(generations):
        step(P, s, u, v, backend)
        # Wright-Fisher sampling, one multinomial per replicate (vectorised by NumPy)
        np.clip(P, 0.0, None, out=P)
        counts = rng.multinomial(2 * N, (P / P.sum(axis=0)).T)
        P = np.ascontiguousarray(counts.T / (2 * N))
    return P
 