# evosim: an evolutionary simulator

`evosim` simulates how the frequency of an allele changes over generations because of
**genetic drift**, using the **Wright–Fisher model**. You choose the population size, the
starting allele frequency, how many generations to run and how many replicates to run.
The simulator plots the allele frequency in every generation and reports whether the
allele was **fixed** (reached frequency 1) or **lost** (reached frequency 0).

It can also simulate several populations whose sizes change over time, with splits,
merges and migration, read from a file in the standard
[demes format](https://popsim-consortium.github.io/demes-spec-docs/main/introduction.html)
(section 6).

---

## 1. Installation

You need **Python 3.9 or newer** and **git**.

### Windows (PowerShell)

```powershell
git clone <repository URL>
cd <repository folder>
py -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install numpy matplotlib demes pytest
```

If activation fails with *"running scripts is disabled on this system"*, run this once and
try again:

```powershell
Set-ExecutionPolicy -Scope CurrentUser RemoteSigned
```

### macOS / Linux

```bash
git clone <repository URL>
cd <repository folder>
python3 -m venv .venv
source .venv/bin/activate
pip install numpy matplotlib demes pytest
```

When the environment is active your prompt starts with `(.venv)`. Run every command below
from the repository folder with the environment active.

---

## 2. Quick start

```bash
python -m evosim --N 10 --generations 100 --replicates 5 --seed 42
```

Output:

```
Replicate 1: lost at generation 39
Replicate 2: lost at generation 13
Replicate 3: fixed at generation 23
Replicate 4: lost at generation 54
Replicate 5: lost at generation 55
Summary: 1 fixed, 4 lost, 0 segregating
```

A window then opens with the plot: one line per replicate, **blue** for replicates where
the allele was fixed, **red** where it was lost and **grey** where it is still segregating
(neither fixed nor lost) at the last generation. Close the window to finish.

Because `--seed 42` is set, you get exactly these numbers on any computer.

---

## 3. Options

| Option | Meaning | Default |
|---|---|---|
| `--N` | Population size: number of diploid individuals (2N gene copies). Required unless `--demes` is given | – |
| `--demes` | Run a demes file instead of a single population (section 6) | – |
| `--p0` | Initial allele frequency, between 0 and 1 | `0.5` |
| `--generations` | Maximum number of generations to simulate | `100` |
| `--replicates` | Number of independent runs | `1` |
| `--seed` | Random seed. The same seed always gives the same results | random |
| `--out` | Save the plot to this file (e.g. `drift.png`) instead of opening a window | – |
| `--no-plot` | Only print the results, do not draw the plot | off |

`python -m evosim --help` prints this list.

---

## 4. Worked examples: trying different values

### 4.1 Small vs large populations

Drift is strong in small populations and weak in large ones.

```bash
python -m evosim --N 10   --generations 200 --replicates 10 --seed 42
python -m evosim --N 1000 --generations 200 --replicates 10 --seed 42
```

With `N = 10`, almost every replicate is fixed or lost within a few dozen generations.
With `N = 1000`, the summary is `0 fixed, 0 lost, 10 segregating`: after 200 generations
the frequencies have only wandered a little away from 0.5. On average, fixation or loss
takes on the order of 4N generations, so large populations need far longer.

### 4.2 Changing the starting frequency

Under drift alone, the probability that an allele is eventually fixed equals its starting
frequency p0.

```bash
python -m evosim --N 50 --p0 0.1 --generations 500 --replicates 20 --seed 7
python -m evosim --N 50 --p0 0.9 --generations 500 --replicates 20 --seed 7
```

Results: with `p0 = 0.1` the summary is `1 fixed, 18 lost, 1 segregating`; with
`p0 = 0.9` it is `18 fixed, 2 lost, 0 segregating`. That is close to the expected 10% and
90% fixation. Increase `--replicates` (e.g. 500, with `--no-plot`) and the fraction fixed
gets closer to p0.

### 4.3 Checking reproducibility

Run the same command twice: the output is identical.

```bash
python -m evosim --N 30 --replicates 5 --seed 123 --no-plot
python -m evosim --N 30 --replicates 5 --seed 123 --no-plot
```

Remove `--seed` and every run is different.

### 4.4 Saving the plot

```bash
python -m evosim --N 50 --generations 200 --replicates 20 --seed 42 --out drift.png
```

The plot is written to `drift.png` in the current folder and no window opens.

### 4.5 Edge cases

```bash
python -m evosim --N 20 --p0 1.0 --replicates 3 --seed 1 --no-plot
python -m evosim --N 20 --p0 0.0 --replicates 3 --seed 1 --no-plot
```

The first reports every replicate as fixed at generation 0, the second as lost at
generation 0. A frequency outside 0–1 or `--N 0` stops with an error message.

### 4.6 Using evosim from Python

```python
from evosim.core import wright_fisher, summarize
from evosim.plotting import plot_trajectories

traj = wright_fisher(N=50, p0=0.5, generations=200, replicates=20, seed=42)
# traj has shape (replicates, generations + 1); row r = frequencies of replicate r

results, counts = summarize(traj)
print(results[0])   # ("fixed", g), ("lost", g) or ("segregating", None)
print(counts)       # {"fixed": ..., "lost": ..., "segregating": ...}

plot_trajectories(traj, title="N = 50", outfile="drift.png")
```

| Function | What it does |
|---|---|
| `next_generation(freqs, N, rng)` | One generation of sampling; returns the new frequency of every allele |
| `wright_fisher(N, p0, generations, replicates=1, seed=None)` | Runs the full simulation; returns all frequencies |
| `fixation_status(trajectory)` | `("fixed" / "lost" / "segregating", generation)` for one replicate |
| `summarize(trajectories)` | Status of every replicate plus the counts |
| `plot_trajectories(trajectories, title, outfile=None)` | Draws (or saves) the plot |

---

## 5. The model: Wright–Fisher sampling

The population has **N diploid individuals**, so **2N copies** of the gene. Generations do
not overlap: each new generation is made by drawing 2N gene copies at random, with
replacement, from the previous generation.

If the allele has frequency $p_t$ in generation $t$, the number of copies in the next
generation is binomially distributed:

$$X_{t+1} \sim \text{Binomial}(2N,\ p_t), \qquad p_{t+1} = \frac{X_{t+1}}{2N}$$

With $k$ alleles at frequencies $(p_1, \dots, p_k)$ the counts are multinomial, which is
what the code uses (with two alleles it is identical to the binomial):

$$(X_1, \dots, X_k) \sim \text{Multinomial}\big(2N;\ p_1, \dots, p_k\big), \qquad p_i' = \frac{X_i}{2N}$$

Properties that the examples in section 4 show:

- **No change on average:** $E[p_{t+1}] = p_t$. Drift has no direction.
- **Random change each generation:** $\text{Var}(p_{t+1}) = \dfrac{p_t(1-p_t)}{2N}$, so
  smaller populations drift faster.
- **Fixation and loss are permanent:** if $p_t = 0$ or $1$, every later generation has the
  same value.
- **Probability of fixation** of a neutral allele $= p_0$ (Kimura, 1962).

**Reproducibility:** all random draws come from one NumPy generator created with
`numpy.random.default_rng(seed)`, so a given seed always produces the same results.

---

## 6. Demography: simulating a demes file

Instead of one population of fixed size, `evosim` can simulate any demography written in the
standard [demes format](https://popsim-consortium.github.io/demes-spec-docs/main/introduction.html):
population sizes that change over time (constant and exponential epochs), several
populations, splits, merges, continuous migration and one-off migration pulses.

The demes file is read and checked with the official `demes` Python library (installed in
section 1).

### 6.1 Running a demes file

```bash
python -m evosim --demes examples/merge.yaml --seed 2
```

Output:

```
Simulated 400 generations of examples/merge.yaml
ancestral: frequency 0.489 at 300 generations ago (population ended) - segregating
A: frequency 0.278 at 50 generations ago (population ended) - segregating
B: frequency 0.887 at 50 generations ago (population ended) - segregating
C: frequency 0.520 today - segregating
```

For every population the simulator prints its allele frequency in the last generation in
which it existed, and whether the allele is fixed, lost or still segregating there. A plot
then opens with one line per population against time (generations ago, today = 0 on the
right). A population's line starts when it is created (by a split or merge) and stops when
it ends.

Options that work with `--demes`:

| Option | Meaning | Default |
|---|---|---|
| `--demes` | Path to the demes YAML file | – |
| `--p0` | Initial allele frequency in the population(s) that exist at the start | `0.5` |
| `--seed` | Random seed. The same seed always gives the same results | random |
| `--out` | Save the plot to this file instead of opening a window | – |
| `--no-plot` | Only print the results | off |

`--N` is not used with `--demes`: population sizes come from the file.

### 6.2 Example demes files

| File | What it describes |
|---|---|
| `examples/constant.yaml` | One population of constant size 1000 |
| `examples/growth.yaml` | A population of 100 that grows exponentially to 2000 over the last 100 generations |
| `examples/split.yaml` | An ancestral population splits into A (constant size) and B (growing) 200 generations ago |
| `examples/merge.yaml` | A and B split 300 generations ago, then merge 50 generations ago into C (60% A, 40% B) |
| `examples/migration.yaml` | A and B exchange 1% migrants per generation, plus a pulse of 30% from A into B 20 generations ago |

### 6.3 Worked examples

**Exponential growth.** Drift is strong while the population is small and slows down as it
grows:

```bash
python -m evosim --demes examples/growth.yaml --seed 1
```

**Split.** After the split, A and B drift independently and their frequencies move apart:

```bash
python -m evosim --demes examples/split.yaml --seed 1
```

**Merge.** C starts from a mix of A and B. With seed 2, A ends at 0.278 and B at 0.887, so C
starts near 0.6 × 0.278 + 0.4 × 0.887 ≈ 0.52:

```bash
python -m evosim --demes examples/merge.yaml --seed 2
```

**Migration.** Migration keeps the populations similar. With seed 1, A and B end at 0.448
and 0.391:

```bash
python -m evosim --demes examples/migration.yaml --seed 1
```

To see the effect of migration, copy `examples/migration.yaml`, delete the `migrations:`
and `pulses:` sections, and run both files with the same seed: without migration, A and B
drift much further apart.

**Writing your own file.** Any valid demes file works. The minimum is `time_units`, and
`demes` with a `name` and `epochs` for each population. See the
[demes tutorial](https://popsim-consortium.github.io/demes-spec-docs/main/tutorial.html).
Files written in years (`time_units: years` with a `generation_time`) are converted to
generations automatically.

### 6.4 Using it from Python

```python
from evosim.demography import load_demography, simulate_demography, plot_demography

graph = load_demography("examples/merge.yaml")
times, freqs = simulate_demography(graph, p0=0.5, seed=2)
# times: generations ago, from the start down to 0
# freqs["C"]: frequency of the allele in C at each time (nan when C does not exist)
plot_demography(times, freqs, outfile="merge.png")
```

| Function | What it does |
|---|---|
| `load_demography(path)` | Reads and checks a demes file; times are converted to generations |
| `size_at(deme, time_ago)` | Population size of a deme at a given time |
| `simulate_demography(graph, p0, start_time=None, burn_in=100, seed=None)` | Runs drift through the whole demography |
| `plot_demography(times, freqs, title, outfile=None)` | One line per population |
| `apply_migration(pools, graph, time_ago)` / `apply_pulses(...)` | Migration steps (in `evosim/migration.py`) |

### 6.5 Equations for demography and migration

**Time.** Demes counts time backwards (generations ago; 0 = today). The simulation starts
at `start_time` generations ago and steps forward one generation at a time to 0. By default
`start_time` = the oldest event in the file + 100 generations of *burn-in*, so the oldest
population drifts before anything happens. The populations that exist at the start begin
with frequency `p0`.

**Population size.** A deme's size at time $t$ comes from the epoch containing $t$
($\text{end\_time} \le t < \text{start\_time}$). In a constant epoch $N(t) = N_0$. In an
exponential epoch from size $N_0$ at $t_s$ (start time) to $N_1$ at $t_e$ (end time):

$$r = \frac{\ln(N_1 / N_0)}{t_s - t_e}, \qquad N(t) = N_0\, e^{\,r\,(t_s - t)}$$

$N(t)$ is rounded to a whole number of individuals (at least 1).

**Order of events in each generation** (from time $t+1$ to time $t$):

1. **Parents' gene pool** of every population alive at time $t$: its own frequencies from
   the previous generation. A newly created population takes its gene pool from its
   ancestors:
   - split (one ancestor): $p = p_{\text{ancestor}}$
   - merge or admixture (ancestors $1..k$ with proportions $a_1..a_k$, $\sum a_i = 1$):
     $p = \sum_i a_i\, p_i$
2. **Pulses** happening at time $t$: a proportion $a_i$ of destination $d$ is replaced by
   migrants from source $s_i$:
   $$p_d' = \Big(1 - \sum_i a_i\Big)\, p_d + \sum_i a_i\, p_{s_i}$$
3. **Continuous migration** active at time $t$. With $m_{sd}$ = the fraction of $d$'s
   parents that are migrants from $s$ in one generation:
   $$p_d' = \Big(1 - \sum_s m_{sd}\Big)\, p_d + \sum_s m_{sd}\, p_s$$
   All populations use the frequencies from before migration, so migration in both
   directions happens at the same time. A symmetric migration in the file is applied as two
   one-way migrations with the same rate.
4. **Wright–Fisher sampling** in each population with its size $N(t)$ (section 5): $X \sim \text{Multinomial}(2N(t);\ p')$, new frequency $= X / 2N(t)$.

All random draws come from one generator, `numpy.random.default_rng(seed)`, so a seed gives
the same result every time.

---

## 7. Running the tests

```bash
python -m pytest -q
```

All tests should pass. They check:

- **Wright–Fisher** (`test_core.py`, `test_plotting.py`, `test_cli.py`): the same seed gives
  the same results, frequencies stay between 0 and 1, fixed and lost alleles stay fixed and
  lost, fixation and loss are detected correctly, the plot is saved and the command-line
  tool prints the expected summary.
- **Demography** (`test_demography.py`, `test_migration.py`): constant and exponential
  sizes, split and merged populations appear and disappear at the right times, the
  migration and pulse formulas, migration keeps populations similar, reproducibility with a
  seed, and the `--demes` command-line option.

---

## 8. Project structure

```
evosim/
  __init__.py
  __main__.py      # lets you run: python -m evosim
  core.py          # Wright-Fisher sampling, replicates, fixation/loss
  plotting.py      # frequency plot (single population)
  cli.py           # command-line options
  demography.py    # demes files: sizes, splits, merges, simulation, plot
  migration.py     # continuous migration and pulses
examples/
  constant.yaml  growth.yaml  split.yaml  merge.yaml  migration.yaml
tests/
  test_core.py  test_plotting.py  test_cli.py  test_demography.py  test_migration.py
```

---

## References

Gower, G., Ragsdale, A. P., et al. (2022). Demes: a standard format for demographic models.
*Genetics*, 222(3), iyac131.

Kimura, M. (1962). On the probability of fixation of mutant genes in a population.
*Genetics*, 47(6), 713–719.
