import math

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")

from evosim.alleles import Allele, introduce, load_alleles, simulate_alleles
from evosim.cli import main
from evosim.demography import load_demography


def test_load_example_alleles():
    alleles = load_alleles("examples/alleles.yaml")
    assert [a.name for a in alleles] == ["beneficial", "neutral", "deleterious"]
    assert alleles[0].s > 0 and alleles[1].s == 0 and alleles[2].s < 0


def test_introduce_keeps_total_one():
    pool = introduce(np.array([0.0, 0.0, 1.0]), index=1, frequency=0.1)
    assert math.isclose(pool[1], 0.1) and math.isclose(pool.sum(), 1.0)


def test_allele_appears_at_its_start_time_and_population():
    graph = load_demography("examples/split.yaml")
    alleles = [Allele(name="x", population="A", start_time=100, frequency=0.5)]
    times, freqs, names = simulate_alleles(graph, alleles, seed=1)
    before, after = times.index(101), times.index(99)
    assert freqs["A"][before, 0] == 0.0          # absent before it appears
    assert freqs["A"][after, 0] > 0.0            # present just after
    assert np.all(freqs["B"][:, 0][~np.isnan(freqs["B"][:, 0])] == 0.0)  # B has no migration


def test_allele_in_missing_population_is_an_error():
    graph = load_demography("examples/split.yaml")
    with pytest.raises(ValueError):
        simulate_alleles(graph, [Allele(name="x", population="A", start_time=250)])


def test_alleles_are_reproducible():
    graph = load_demography("examples/migration.yaml")
    alleles = load_alleles("examples/alleles.yaml")
    a = simulate_alleles(graph, alleles, seed=5)[1]["B"]
    b = simulate_alleles(graph, alleles, seed=5)[1]["B"]
    assert np.array_equal(a, b, equal_nan=True)


def test_cli_alleles(capsys, tmp_path):
    out = tmp_path / "alleles.png"
    main(["--demes", "examples/migration.yaml", "--alleles", "examples/alleles.yaml",
          "--seed", "1", "--out", str(out)])
    text = capsys.readouterr().out
    assert "with 3 allele(s)" in text
    assert out.exists()


def test_no_mutation_before_start_time():
    graph = load_demography("examples/constant.yaml")
    alleles = [Allele(name="x", population="pop", start_time=50, frequency=0.0, mu_forward=0.01)]
    times, freqs, names = simulate_alleles(graph, alleles, seed=1)
    assert np.all(freqs["pop"][: times.index(50), 0] == 0.0)   # absent before generation 50 ago
    assert freqs["pop"][-1, 0] > 0.0                            # mutation creates it afterwards