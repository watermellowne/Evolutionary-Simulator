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