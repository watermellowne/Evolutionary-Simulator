import pytest

from evosim.demography import load_demography, size_at


def test_constant_size():
    graph = load_demography("examples/constant.yaml")
    pop = graph["pop"]
    assert size_at(pop, 0) == 1000
    assert size_at(pop, 5000) == 1000


def test_exponential_growth():
    graph = load_demography("examples/growth.yaml")
    pop = graph["pop"]
    assert size_at(pop, 150) == 100     # before growth starts
    assert size_at(pop, 100) == 100     # growth starts here
    assert size_at(pop, 0) == 2000      # today
    assert 100 < size_at(pop, 50) < 2000
    # sizes increase every generation towards the present
    sizes = [size_at(pop, t) for t in range(100, -1, -1)]
    assert sizes == sorted(sizes)


def test_time_outside_deme_raises():
    graph = load_demography("examples/constant.yaml")
    with pytest.raises(ValueError):
        size_at(graph["pop"], -1)