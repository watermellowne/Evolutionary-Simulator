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