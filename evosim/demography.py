"""Demography read from a demes file: population sizes over time."""
import math

import demes


def load_demography(path):
    """Read and check a demes YAML file; return the graph with time in generations."""
    graph = demes.load(path)
    return graph.in_generations()


def epoch_at(deme, time_ago):
    """Return the epoch of `deme` that contains `time_ago`, or None if the deme does not exist then.

    demes measures time backwards ("generations ago"). An epoch covers
    end_time <= time_ago < start_time.
    """
    for epoch in deme.epochs:
        if epoch.end_time <= time_ago < epoch.start_time:
            return epoch
    return None


def size_at(deme, time_ago):
    """Population size (number of individuals) of `deme` at `time_ago` generations ago."""
    epoch = epoch_at(deme, time_ago)
    if epoch is None:
        raise ValueError(f"deme {deme.name!r} does not exist {time_ago} generations ago")

    if epoch.size_function == "constant" or epoch.start_size == epoch.end_size:
        size = epoch.start_size
    elif epoch.size_function == "exponential":
        duration = epoch.start_time - epoch.end_time
        r = math.log(epoch.end_size / epoch.start_size) / duration
        size = epoch.start_size * math.exp(r * (epoch.start_time - time_ago))
    else:
        raise ValueError(f"size function {epoch.size_function!r} is not supported")

    return max(1, round(size))
def is_alive(deme, time_ago):
    """True if the deme exists at `time_ago`."""
    return deme.end_time <= time_ago < deme.start_time


def oldest_event(graph):
    """The oldest finite time in the graph (a split, merge or size change), or None."""
    times = [d.start_time for d in graph.demes] + [e.end_time for d in graph.demes for e in d.epochs]
    times = [t for t in times if t != math.inf and t > 0]
    return max(times) if times else None


def simulate_demography(graph, p0, start_time=None, burn_in=100, seed=None):
    """Wright-Fisher drift through every population of a demes graph.

    Time runs forwards from `start_time` generations ago down to 0 (today).
    By default start_time = the oldest event in the file + `burn_in` generations,
    so the oldest population drifts for a while before anything happens.
    Returns (times, freqs): `times` is the list of generations ago, `freqs[name]`
    is a list with the allele frequency of that deme at each time (nan when the
    deme does not exist).
    """
    import numpy as np

    from evosim.core import next_generation
    from evosim.migration import apply_migration, apply_pulses

    if start_time is None:
        start_time = (oldest_event(graph) or 0) + burn_in
    start_time = int(math.ceil(start_time))

    rng = np.random.default_rng(seed)
    initial = np.array([p0, 1 - p0])

    # populations that exist at the start all begin with frequency p0
    state = {d.name: initial.copy() for d in graph.demes if is_alive(d, start_time)}
    times = list(range(start_time, -1, -1))
    freqs = {d.name: [] for d in graph.demes}

    def record():
        for d in graph.demes:
            freqs[d.name].append(state[d.name][0] if d.name in state else math.nan)

    record()
    for t_new in times[1:]:
        # 1. the parents' gene pool of every deme alive in the new generation
        pools = {}
        for deme in graph.demes:
            if not is_alive(deme, t_new):
                continue
            if deme.name in state:
                pools[deme.name] = state[deme.name]
            else:
                # a new deme (split or merge): its gene pool is a mix of its ancestors
                pools[deme.name] = sum(prop * state[anc] for anc, prop in zip(deme.ancestors, deme.proportions))

        # 2. migrants move between gene pools
        pools = apply_pulses(pools, graph, t_new)
        pools = apply_migration(pools, graph, t_new)

        # 3. Wright-Fisher sampling in each deme
        state = {name: next_generation(pool, size_at(graph[name], t_new), rng)
                 for name, pool in pools.items()}
        record()

    return times, freqs
def plot_demography(times, freqs, title="Allele frequency per population", outfile=None):
    """Plot the allele frequency of every population against time (generations ago).

    Each population is drawn only while it exists, so splits and merges show up
    as lines starting and stopping.
    """
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(9, 4.5))
    for name, f in freqs.items():
        ax.plot(times, f, label=name, linewidth=1.2)

    ax.invert_xaxis()  # the past on the left, today (0) on the right
    ax.set_xlabel("Generations ago")
    ax.set_ylabel("Allele frequency")
    ax.set_ylim(-0.02, 1.02)
    ax.set_title(title)
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False)
    fig.tight_layout()

    if outfile:
        fig.savefig(outfile, dpi=150)
        plt.close(fig)
    else:
        plt.show()
    return fig


def final_frequencies(times, freqs):
    """For every population: (generations ago when it was last alive, its last frequency)."""
    result = {}
    for name, f in freqs.items():
        alive = [(t, x) for t, x in zip(times, f) if not math.isnan(x)]
        if alive:
            result[name] = alive[-1]
    return result


def run_demes_cli(args):
    """Run a demes file from the command line (called by `python -m evosim --demes ...`)."""
    graph = load_demography(args.demes)
    times, freqs = simulate_demography(graph, p0=args.p0, seed=args.seed)

    print(f"Simulated {len(times) - 1} generations of {args.demes}")
    for name, (t, p) in final_frequencies(times, freqs).items():
        when = "today" if t == 0 else f"at {t} generations ago (population ended)"
        status = "fixed" if p == 1 else "lost" if p == 0 else "segregating"
        print(f"{name}: frequency {p:.3f} {when} - {status}")

    if not args.no_plot:
        plot_demography(times, freqs, title=f"{args.demes} (p0 = {args.p0})", outfile=args.out)
        if args.out:
            print(f"Plot saved to {args.out}")