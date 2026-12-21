import pytest
import math
import matplotlib
matplotlib.use("Agg")

from evosim.cli import main

from evosim.demography import simulate_demography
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

##########

def test_split_children_start_from_ancestor():
    graph = load_demography("examples/split.yaml")
    times, freqs = simulate_demography(graph, p0=0.5, seed=1)
    assert times[0] == 300 and times[-1] == 0   # 200 + 100 generations burn-in
    # ancestral exists only at the start, A and B only after the split
    assert not math.isnan(freqs["ancestral"][0])
    assert math.isnan(freqs["ancestral"][-1])
    assert math.isnan(freqs["A"][0]) and not math.isnan(freqs["A"][-1])
    assert not math.isnan(freqs["B"][-1])


def test_merge_creates_new_deme():
    graph = load_demography("examples/merge.yaml")
    times, freqs = simulate_demography(graph, p0=0.5, seed=1)
    today = times.index(0)
    assert math.isnan(freqs["A"][today]) and math.isnan(freqs["B"][today])
    assert 0 <= freqs["C"][today] <= 1


def test_demography_is_reproducible():
    graph = load_demography("examples/merge.yaml")
    assert simulate_demography(graph, 0.5, seed=3) == simulate_demography(graph, 0.5, seed=3)


def test_start_time_and_burn_in():
    graph = load_demography("examples/constant.yaml")
    times, freqs = simulate_demography(graph, 0.5, seed=1)        # no events: burn-in only
    assert len(freqs["pop"]) == 101
    times, freqs = simulate_demography(graph, 0.5, start_time=500, seed=1)
    assert len(freqs["pop"]) == 501
def test_cli_runs_demes_file(capsys, tmp_path):
    out = tmp_path / "demes.png"
    main(["--demes", "examples/merge.yaml", "--seed", "2", "--out", str(out)])
    text = capsys.readouterr().out
    assert "C: frequency 0.520 today" in text
    assert out.exists()


def test_cli_still_needs_N_without_demes():
    with pytest.raises(SystemExit):
        main(["--replicates", "3"])