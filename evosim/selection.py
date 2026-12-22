import numpy as np


def apply_selection(freqs, s):
    """Reweight allele frequencies by fitness before Wright-Fisher sampling.

    freqs : current frequency of each allele (sums to 1)
    s     : selection coefficient of each allele, same order as freqs
            (s > 0 beneficial, s = 0 neutral, s < 0 deleterious; the wild type has s = 0)

    Fitness w_i = 1 + s_i and   p_i' = p_i * w_i / sum_j (p_j * w_j)
    """
    freqs = np.asarray(freqs, dtype=float)
    w = 1.0 + np.asarray(s, dtype=float)
    if np.any(w < 0):
        raise ValueError("selection coefficients must be >= -1")
    weighted = freqs * w
    total = weighted.sum()
    if total == 0:  # every allele present has fitness 0: nothing to reweight
        return freqs
    return weighted / total