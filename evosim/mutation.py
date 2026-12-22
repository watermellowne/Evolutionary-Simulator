"""Mutation between the wild type and the other alleles.

Frequencies are stored as a vector [allele 1, ..., allele k, wild type].
"""
import numpy as np


def apply_mutation(freqs, mu_forward, mu_back):
    """Apply one generation of mutation, before Wright-Fisher sampling.

    freqs      : [p_1, ..., p_k, p_wt]
    mu_forward : [u_1, ..., u_k]  rate wild type -> allele i, per copy per generation
    mu_back    : [v_1, ..., v_k]  rate allele i -> wild type, per copy per generation

        p_i'  = p_i (1 - v_i) + p_wt u_i                       (i = 1..k)
        p_wt' = p_wt (1 - sum_i u_i) + sum_i p_i v_i
    """
    freqs = np.asarray(freqs, dtype=float)
    u = np.asarray(mu_forward, dtype=float)
    v = np.asarray(mu_back, dtype=float)
    p, p_wt = freqs[:-1], freqs[-1]
    if u.sum() > 1 or np.any(u < 0) or np.any(v < 0) or np.any(v > 1):
        raise ValueError("mutation rates must be between 0 and 1 (and forward rates sum to <= 1)")

    new_p = p * (1 - v) + p_wt * u
    new_wt = p_wt * (1 - u.sum()) + (p * v).sum()
    return np.append(new_p, new_wt)