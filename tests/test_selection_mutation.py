import math

import numpy as np

from evosim.core import next_generation
from evosim.mutation import apply_mutation
from evosim.selection import apply_selection


def test_selection_formula():
    # one allele with s = 0.1 at 50%: p' = 0.5 * 1.1 / (0.5 * 1.1 + 0.5 * 1) = 0.5238...
    p = apply_selection([0.5, 0.5], [0.1, 0.0])
    assert math.isclose(p[0], 0.55 / 1.05)
    assert math.isclose(p.sum(), 1.0)


def test_beneficial_neutral_deleterious_order():
    # three alleles at equal frequency plus the wild type
    p = apply_selection([0.25, 0.25, 0.25, 0.25], [0.05, 0.0, -0.05, 0.0])
    beneficial, neutral, deleterious = p[0], p[1], p[2]
    assert beneficial > neutral > deleterious


def test_beneficial_allele_fixes_more_often():
    rng = np.random.default_rng(1)

    def fixed_fraction(s, reps=200):
        fixed = 0
        for _ in range(reps):
            p = np.array([0.1, 0.9])
            for _ in range(400):
                p = next_generation(apply_selection(p, [s, 0.0]), 100, rng)
                if p[0] in (0.0, 1.0):
                    break
            fixed += p[0] == 1.0
        return fixed / reps

    assert fixed_fraction(0.05) > fixed_fraction(0.0) > fixed_fraction(-0.05)


def test_mutation_formula():
    # wild type only, forward rate 0.01: 1% of copies become allele 1
    p = apply_mutation([0.0, 1.0], mu_forward=[0.01], mu_back=[0.0])
    assert math.isclose(p[0], 0.01) and math.isclose(p[1], 0.99)
    # allele 1 only, back rate 0.02: 2% of copies return to the wild type
    p = apply_mutation([1.0, 0.0], mu_forward=[0.0], mu_back=[0.02])
    assert math.isclose(p[0], 0.98) and math.isclose(p[1], 0.02)


def test_mutation_keeps_total_one():
    p = apply_mutation([0.2, 0.3, 0.5], mu_forward=[0.01, 0.002], mu_back=[0.001, 0.05])
    assert math.isclose(p.sum(), 1.0)