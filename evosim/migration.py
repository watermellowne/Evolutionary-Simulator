"""Migration between populations: continuous migration and one-off pulses.

Frequencies are mixed in the parents' gene pool, before Wright-Fisher sampling.
"""


def migration_active(migration, time_ago):
    """True if this continuous migration is happening at `time_ago`."""
    return migration.end_time <= time_ago < migration.start_time


def apply_migration(pools, graph, time_ago):
    """Continuous migration.

    For each destination deme d, with m_sd = fraction of d's parents that are
    migrants from source s this generation:
        p_d' = (1 - sum_s m_sd) * p_d + sum_s m_sd * p_s
    All demes use the frequencies from before migration (migration is simultaneous).
    """
    mixed = {name: pool.copy() for name, pool in pools.items()}
    for m in graph.migrations:
        if not migration_active(m, time_ago):
            continue
        if m.source in pools and m.dest in pools:
            mixed[m.dest] += m.rate * (pools[m.source] - pools[m.dest])
    return mixed


def apply_pulses(pools, graph, time_ago):
    """One-off pulses happening between `time_ago` and `time_ago + 1`.

    A pulse with proportions a_1..a_k from sources s_1..s_k into dest d:
        p_d' = (1 - sum_i a_i) * p_d + sum_i a_i * p_{s_i}
    """
    pools = dict(pools)
    for pulse in graph.pulses:
        if time_ago <= pulse.time < time_ago + 1 and pulse.dest in pools:
            new = (1 - sum(pulse.proportions)) * pools[pulse.dest]
            for source, a in zip(pulse.sources, pulse.proportions):
                new = new + a * pools[source]
            pools[pulse.dest] = new
    return pools