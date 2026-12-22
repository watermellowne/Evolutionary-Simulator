"""Multiple alleles: when and where each appears, with mutation and selection.

Frequencies in each population are a vector [allele 1, ..., allele k, wild type].
"""
import math
from dataclasses import dataclass

import numpy as np
import yaml

from evosim.core import next_generation
from evosim.demography import is_alive, oldest_event, size_at
from evosim.migration import apply_migration, apply_pulses
from evosim.mutation import apply_mutation
from evosim.selection import apply_selection


@dataclass
class Allele:
    name: str
    population: str            # deme the allele first appears in
    start_time: float          # when it appears, in generations ago (like demes)
    frequency: float = None    # frequency when it appears; None = one new copy, 1 / (2N)
    s: float = 0.0             # selection coefficient: > 0 beneficial, 0 neutral, < 0 deleterious
    mu_forward: float = 0.0    # mutation rate wild type -> this allele, per generation
    mu_back: float = 0.0       # mutation rate this allele -> wild type, per generation


def load_alleles(path):
    """Read the allele list from a YAML file (see examples/alleles.yaml)."""
    with open(path) as f:
        data = yaml.safe_load(f)
    alleles = [Allele(**a) for a in data["alleles"]]
    names = [a.name for a in alleles]
    if len(set(names)) != len(names) or "wild type" in names:
        raise ValueError("allele names must be unique and not 'wild type'")
    return alleles


def check_alleles(alleles, graph):
    """Each allele's population must exist in the demes file at its start time."""
    for a in alleles:
        if a.population not in [d.name for d in graph.demes]:
            raise ValueError(f"allele {a.name!r}: population {a.population!r} is not in the demes file")
        if not is_alive(graph[a.population], a.start_time):
            raise ValueError(f"allele {a.name!r}: population {a.population!r} "
                             f"does not exist {a.start_time} generations ago")


def introduce(pool, index, frequency):
    """Give allele `index` the frequency `frequency`; the other alleles shrink proportionally."""
    pool = pool * (1 - frequency)
    pool[index] += frequency
    return pool


def simulate_alleles(graph, alleles, start_time=None, burn_in=100, seed=None):
    """Simulate several alleles through a demes demography.

    Each generation (from time t+1 to time t, in generations ago):
      1. parents' gene pool (new populations mix their ancestors, as in demography.py)
      2. alleles whose start_time is t are introduced in their population
      3. pulses, then continuous migration
      4. mutation, then selection
      5. Wright-Fisher sampling with the population's size N(t)

    Returns (times, freqs, names): freqs[deme] is an array of shape
    (len(times), k + 1) with one column per allele and the wild type last
    (nan when the deme does not exist).
    """
    check_alleles(alleles, graph)
    names = [a.name for a in alleles] + ["wild type"]
    k = len(alleles)
    s = np.array([a.s for a in alleles] + [0.0])
    mu_forward = np.array([a.mu_forward for a in alleles])
    mu_back = np.array([a.mu_back for a in alleles])

    if start_time is None:
        oldest = max([oldest_event(graph) or 0] + [a.start_time for a in alleles])
        start_time = oldest + burn_in
    start_time = int(math.ceil(start_time))

    rng = np.random.default_rng(seed)
    only_wild_type = np.zeros(k + 1)
    only_wild_type[-1] = 1.0
    state = {d.name: only_wild_type.copy() for d in graph.demes if is_alive(d, start_time)}
    times = list(range(start_time, -1, -1))
    freqs = {d.name: np.full((len(times), k + 1), np.nan) for d in graph.demes}

    def record(row):
        for name, p in state.items():
            freqs[name][row] = p

    record(0)
    for row, t_new in enumerate(times[1:], start=1):
        # 1. parents' gene pools
        pools = {}
        for deme in graph.demes:
            if not is_alive(deme, t_new):
                continue
            if deme.name in state:
                pools[deme.name] = state[deme.name]
            else:
                pools[deme.name] = sum(prop * state[anc] for anc, prop in zip(deme.ancestors, deme.proportions))

        # 2. new alleles appear
        for i, a in enumerate(alleles):
            if t_new <= a.start_time < t_new + 1:
                N = size_at(graph[a.population], t_new)
                f = a.frequency if a.frequency is not None else 1 / (2 * N)
                pools[a.population] = introduce(pools[a.population], i, f)

        # 3. migration
        pools = apply_pulses(pools, graph, t_new)
        pools = apply_migration(pools, graph, t_new)

        # 4. mutation (only for alleles that have already appeared) and selection, 5. sampling
        appeared = np.array([a.start_time >= t_new for a in alleles])
        u = np.where(appeared, mu_forward, 0.0)
        state = {}
        for name, pool in pools.items():
            pool = apply_mutation(pool, u, mu_back)
            pool = apply_selection(pool, s)
            state[name] = next_generation(pool, size_at(graph[name], t_new), rng)
        record(row)

    return times, freqs, names


def plot_alleles(times, freqs, names, title="Allele frequencies", outfile=None):
    """One panel per population, one line per allele (the wild type is left out)."""
    import matplotlib.pyplot as plt

    demes_alive = [d for d, f in freqs.items() if not np.all(np.isnan(f))]
    fig, axes = plt.subplots(len(demes_alive), 1, figsize=(9, 2.2 * len(demes_alive) + 0.8),
                             sharex=True, squeeze=False)
    for ax, deme in zip(axes[:, 0], demes_alive):
        for i, allele in enumerate(names[:-1]):
            ax.plot(times, freqs[deme][:, i], label=allele, linewidth=1.2, color=f"C{i}")
        ax.set_ylim(-0.02, 1.02)
        ax.set_ylabel(f"{deme}\nfrequency")
    axes[0, 0].set_title(title)
    axes[0, 0].legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False)
    axes[-1, 0].invert_xaxis()
    axes[-1, 0].set_xlabel("Generations ago")
    fig.tight_layout()

    if outfile:
        fig.savefig(outfile, dpi=150)
        plt.close(fig)
    else:
        plt.show()
    return fig


def run_alleles_cli(args):
    """Command line: python -m evosim --demes FILE --alleles FILE [--seed ...]."""
    from evosim.demography import load_demography

    graph = load_demography(args.demes)
    alleles = load_alleles(args.alleles)
    times, freqs, names = simulate_alleles(graph, alleles, seed=args.seed)

    print(f"Simulated {len(times) - 1} generations of {args.demes} with {len(alleles)} allele(s)")
    for deme, f in freqs.items():
        alive = np.where(~np.isnan(f[:, 0]))[0]
        if len(alive) == 0:
            continue
        last = alive[-1]
        when = "today" if times[last] == 0 else f"{times[last]} generations ago (population ended)"
        values = ", ".join(f"{n} {f[last, i]:.3f}" for i, n in enumerate(names))
        print(f"{deme} ({when}): {values}")

    if not args.no_plot:
        plot_alleles(times, freqs, names, title=f"{args.demes} + {args.alleles}", outfile=args.out)
        if args.out:
            print(f"Plot saved to {args.out}")
