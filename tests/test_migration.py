import math

import numpy as np

from evosim.demography import load_demography, simulate_demography
from evosim.migration import apply_migration, apply_pulses


def pools(a, b):
    return {"A": np.array([a, 1 - a]), "B": np.array([b, 1 - b])}


def test_migration_formula():
    graph = load_demography("examples/migration.yaml")
    mixed = apply_migration(pools(1.0, 0.0), graph, time_ago=100)
    # rate 0.01 both ways: A loses 1% to B's allele, B gains 1% of A's
    assert math.isclose(mixed["A"][0], 0.99)
    assert math.isclose(mixed["B"][0], 0.01)


def test_pulse_formula():
    graph = load_demography("examples/migration.yaml")
    after = apply_pulses(pools(1.0, 0.0), graph, time_ago=20)
    assert math.isclose(after["B"][0], 0.3)   # (1 - 0.3) * 0 + 0.3 * 1
    assert after["A"][0] == 1.0               # the source does not change
    unchanged = apply_pulses(pools(1.0, 0.0), graph, time_ago=100)
    assert unchanged["B"][0] == 0.0           # no pulse at this time


def test_migration_keeps_populations_similar():
    graph = load_demography("examples/migration.yaml")
    times, freqs = simulate_demography(graph, p0=0.5, seed=1)
    today = times.index(0)
    assert abs(freqs["A"][today] - freqs["B"][today]) < 0.3