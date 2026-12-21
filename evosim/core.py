"""Wright-Fisher model: genetic drift in a population of fixed size."""
import numpy as np


def next_generation(freqs, N, rng):
    """Sample the allele frequencies of the next generation.

    freqs : current frequency of each allele
    N     : number of diploid individuals, so 2N gene copies
    rng   : numpy random Generator
    """
    freqs = np.asarray(freqs, dtype=float)
    counts = rng.multinomial(2 * N, freqs)
    return counts / (2 * N)


def wright_fisher(N, p0, generations, replicates=1, seed=None):
    """Simulate drift of one allele (frequency p0) against the wild type.

    Returns an array of shape (replicates, generations + 1): row r is the
    allele's frequency in every generation of replicate r (column 0 = p0).
    """
    if N < 1:
        raise ValueError("N must be at least 1")
    if not 0 <= p0 <= 1:
        raise ValueError("p0 must be between 0 and 1")

    rng = np.random.default_rng(seed)  # one generator for the whole run
    trajectories = np.empty((replicates, generations + 1))

    for r in range(replicates):
        freqs = np.array([p0, 1 - p0])  # [our allele, wild type]
        trajectories[r, 0] = p0
        for g in range(1, generations + 1):
            freqs = next_generation(freqs, N, rng)
            trajectories[r, g] = freqs[0]

    return trajectories



def fixation_status(trajectory):
    """Return (status, generation) for one replicate.

    status is "fixed" (p reached 1), "lost" (p reached 0) or
    "segregating" (neither happened); generation is when it happened, or None.
    """
    trajectory = np.asarray(trajectory)
    for g, p in enumerate(trajectory):
        if p == 1.0:
            return "fixed", g
        if p == 0.0:
            return "lost", g
    return "segregating", None


def summarize(trajectories):
    """Status of every replicate, plus how many were fixed, lost or segregating."""
    results = [fixation_status(t) for t in trajectories]
    counts = {"fixed": 0, "lost": 0, "segregating": 0}
    for status, _ in results:
        counts[status] += 1
    return results, counts