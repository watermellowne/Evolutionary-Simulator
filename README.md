# evosim: an evolutionary simulator

`evosim` simulates how the frequency of an allele changes over generations because of
**genetic drift**, using the **Wright–Fisher model**. You choose the population size, the
starting allele frequency, how many generations to run and how many replicates to run.
The simulator plots the allele frequency in every generation and reports whether the
allele was **fixed** (reached frequency 1) or **lost** (reached frequency 0).

It can also simulate several populations whose sizes change over time, with splits,
merges and migration, read from a file in the standard
[demes format](https://popsim-consortium.github.io/demes-spec-docs/main/introduction.html)
(section 6), and follow several alleles at once with mutation and selection (section 7).

---

## 1. Installation

You need **Python 3.9 or newer** and **git**.

### Install the package with pip

```bash
pip install git+https://github.com/watermellowne/Evolutionary-Simulator
```

This installs `evosim` and everything it needs (numpy, matplotlib, demes, pyyaml) and creates
the `evosim` command, so `evosim --N 10 --seed 42` works from any folder. Use a virtual
environment (below) if you do not want to install into your system Python.

To run the worked examples and the tests you also need the repository itself (the
`examples/` and `tests/` folders), so the steps below clone it and install it from the
local copy.

### Windows (PowerShell)

```powershell
git clone <repository URL>
cd <repository folder>
py -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -e ".[test]"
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
pip install -e ".[test]"
```

`pip install -e ".[test]"` installs the package and its dependencies, plus pytest for the
tests. When the environment is active your prompt starts with `(.venv)`. Run every command
below from the repository folder with the environment active. `python -m evosim ...` and
`evosim ...` do the same thing.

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
| `--alleles` | Alleles file with start times, selection and mutation; needs `--demes` (section 7) | – |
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

## 7. Multiple alleles, mutation and selection

With an **alleles file** you can follow several alleles at once, each appearing at a
chosen time in a chosen population, with its own selection coefficient and mutation rates.
Alleles are simulated through a demes demography, so `--alleles` is always used together
with `--demes`. For a single population of fixed size, use `examples/constant.yaml`.

### 7.1 Running it

```bash
python -m evosim --demes examples/migration.yaml --alleles examples/alleles.yaml --seed 1
```

Output:

```
Simulated 600 generations of examples/migration.yaml with 3 allele(s)
ancestral (500 generations ago (population ended)): beneficial 0.000, neutral 0.000, deleterious 0.000, wild type 1.000
A (today): beneficial 0.997, neutral 0.000, deleterious 0.000, wild type 0.003
B (today): beneficial 0.940, neutral 0.000, deleterious 0.000, wild type 0.060
```

For every population the simulator prints the frequency of every allele, and of the wild
type, in the last generation in which the population existed. The plot has one panel per
population and one line per allele.

In this example the beneficial allele appears in A 400 generations ago, spreads into B
through migration and almost fixes in both. The neutral and deleterious alleles are lost.

### 7.2 The alleles file

`examples/alleles.yaml`:

```yaml
alleles:
  - name: beneficial
    population: A
    start_time: 400
    frequency: 0.05
    s: 0.02
  - name: neutral
    population: B
    start_time: 400
    frequency: 0.05
    s: 0.0
  - name: deleterious
    population: A
    start_time: 450
    frequency: 0.05
    s: -0.01
    mu_forward: 1.0e-4
    mu_back: 0.0
```

| Field | Meaning | Default |
|---|---|---|
| `name` | Name of the allele (must be unique) | required |
| `population` | Population (deme name in the demes file) where the allele first appears | required |
| `start_time` | When it appears, in generations ago (like times in demes files) | required |
| `frequency` | Its frequency in that population when it appears | one new copy, 1/(2N) |
| `s` | Selection coefficient: `> 0` beneficial, `0` neutral, `< 0` deleterious | `0` |
| `mu_forward` | Mutation rate wild type → this allele, per gene copy per generation | `0` |
| `mu_back` | Mutation rate this allele → wild type, per gene copy per generation | `0` |

Everything that is not one of the listed alleles is the **wild type** (fitness 1). The
simulator checks that each allele's population exists at its start time, and stops with an
error message if it does not.

### 7.3 Worked examples

**Selection on a single population.** Make a file `one_pop_alleles.yaml`:

```yaml
alleles:
  - {name: beneficial, population: pop, start_time: 50, frequency: 0.1, s: 0.05}
  - {name: neutral, population: pop, start_time: 50, frequency: 0.1, s: 0.0}
  - {name: deleterious, population: pop, start_time: 50, frequency: 0.1, s: -0.05}
```

and run it on the constant population of 1000:

```bash
python -m evosim --demes examples/constant.yaml --alleles one_pop_alleles.yaml --seed 1
```

All three alleles start at 10%, 50 generations ago. With seed 1 the last line is
`pop (today): beneficial 0.680, neutral 0.036, deleterious 0.001, wild type 0.283`. The
beneficial allele rises and the deleterious one almost disappears. The neutral one also
declines, because the beneficial allele raises the mean fitness $\bar w$, so the neutral
allele (like the wild type) loses ground relative to it. Try different seeds and `s` values.

**A new mutation.** Leave out `frequency` and the allele starts as a single new copy,
1/(2N). Most single copies are lost by drift, even beneficial ones: a new beneficial
mutation fixes with probability of only about 2s (Haldane, 1927).

**Recurrent mutation.** Set `mu_forward` and the allele keeps being created from the wild
type after its start time. With selection against it, it stays at a low frequency, around
`mu_forward / |s|` (mutation–selection balance).

### 7.4 Using it from Python

```python
from evosim.demography import load_demography
from evosim.alleles import Allele, load_alleles, simulate_alleles, plot_alleles

graph = load_demography("examples/migration.yaml")
alleles = load_alleles("examples/alleles.yaml")
# or: alleles = [Allele(name="x", population="A", start_time=400, frequency=0.05, s=0.02)]
times, freqs, names = simulate_alleles(graph, alleles, seed=1)
# freqs["A"] has one row per generation and one column per allele (wild type last)
plot_alleles(times, freqs, names, outfile="alleles.png")
```

| Function | What it does |
|---|---|
| `load_alleles(path)` | Reads an alleles YAML file |
| `simulate_alleles(graph, alleles, start_time=None, burn_in=100, seed=None)` | Runs all alleles through the demography |
| `plot_alleles(times, freqs, names, title, outfile=None)` | One panel per population, one line per allele |
| `apply_selection(freqs, s)` | Selection step (`evosim/selection.py`) |
| `apply_mutation(freqs, mu_forward, mu_back)` | Mutation step (`evosim/mutation.py`) |

### 7.5 Equations for alleles, mutation and selection

Frequencies in each population are a vector $(p_1, \dots, p_k, p_{wt})$: one entry per
allele and the wild type last. They always sum to 1.

**Order of events in each generation** (from time $t+1$ to time $t$):

1. **Parents' gene pool**, including splits and merges (section 6.5).
2. **New alleles.** If allele $i$ appears at time $t$ in population $d$ with frequency $f$
   (default $f = 1/2N$), every frequency in $d$ is scaled down and $f$ is added to allele $i$:
   $$p_j' = (1 - f)\,p_j \ \text{ for all } j, \qquad p_i' = (1 - f)\,p_i + f$$
3. **Pulses and migration** (section 6.5).
4. **Mutation.** With $u_i$ = rate wild type → allele $i$ and $v_i$ = rate allele $i$ →
   wild type, per gene copy per generation:
   $$p_i' = p_i\,(1 - v_i) + p_{wt}\,u_i, \qquad p_{wt}' = p_{wt}\Big(1 - \sum_i u_i\Big) + \sum_i p_i\,v_i$$
   Forward mutation to allele $i$ only happens once allele $i$ has appeared (after its
   `start_time`).
5. **Selection.** Each allele has fitness $w_i = 1 + s_i$ (the wild type has $w = 1$).
   Frequencies are weighted by fitness and normalised:
   $$p_i' = \frac{p_i\,w_i}{\bar w}, \qquad \bar w = \sum_j p_j\,w_j$$
   So, in the gene pool that the next generation is drawn from, a beneficial allele
   ($s > 0$) is over-represented, a neutral allele ($s = 0$) keeps its share apart from the
   change in $\bar w$, and a deleterious allele ($s < 0$) is under-represented. This is
   genic (haploid) selection: each gene copy's fitness counts on its own.
6. **Wright–Fisher sampling** with the population's size $N(t)$ (section 5):
   $X \sim \text{Multinomial}(2N(t);\ p')$, new frequencies $= X / 2N(t)$.

### 7.6 Choosing selection coefficients and mutation rates

- **Beneficial alleles:** strong positive selection in humans has $s$ of about 0.01–0.1.
  The best-known example, lactase persistence (the ability to digest milk as an adult), was
  estimated at $s \approx 0.014$–$0.15$ in people of northern European ancestry and
  $0.09$–$0.19$ in Scandinavians (Bersaglieri et al., 2004). The example file uses
  $s = 0.02$.
- **Deleterious alleles:** most new mutations that change a protein are deleterious, with
  $s$ ranging from about $-10^{-4}$ (nearly neutral) to below $-0.01$ (strongly
  deleterious) (Eyre-Walker & Keightley, 2007). The example file uses $s = -0.01$.
- **Neutral alleles:** $s = 0$. Under drift alone such an allele fixes with probability
  equal to its starting frequency (section 5).
- **Mutation rates:** the real human rate is about $2.5 \times 10^{-8}$ per site per
  generation (Nachman & Crowell, 2000). The example uses $10^{-4}$ so that the effect of
  mutation is visible within a few hundred generations.

A useful rule of thumb: selection beats drift when $|s|$ is much larger than $1/(2N)$.
Below that, the allele behaves almost like a neutral one.

---

## 8. Running the tests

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
- **Alleles** (`test_selection_mutation.py`, `test_alleles.py`): the selection and mutation
  formulas, beneficial > neutral > deleterious after selection, a beneficial allele fixes
  more often than a neutral one and a deleterious one less often, frequencies always sum to
  1, an allele appears only at its start time and in its population, no mutation before
  the start time, a wrong population gives an error, reproducibility with a seed, and the
  `--alleles` command-line option.

---

## 9. Project structure

```
evosim/
  __init__.py
  __main__.py      # lets you run: python -m evosim
  core.py          # Wright-Fisher sampling, replicates, fixation/loss
  plotting.py      # frequency plot (single population)
  cli.py           # command-line options
  demography.py    # demes files: sizes, splits, merges, simulation, plot
  migration.py     # continuous migration and pulses
  alleles.py       # several alleles: start time, population, simulation, plot
  mutation.py      # mutation to and from the wild type
  selection.py     # selection (fitness 1 + s)
examples/
  constant.yaml  growth.yaml  split.yaml  merge.yaml  migration.yaml   # demes files
  alleles.yaml                                                          # alleles file
tests/
  test_core.py  test_plotting.py  test_cli.py  test_demography.py  test_migration.py
  test_selection_mutation.py  test_alleles.py
pyproject.toml     # packaging: dependencies and the evosim command
```

---

## 10. Hardware-optimised code (AVX2)

### 10.1 What is optimised

When many replicates are simulated together, every generation applies **mutation and
selection** (section 7.5) to every replicate before sampling. This is pure arithmetic and is
the same for every replicate, so it can use the CPU's **SIMD** instructions: one instruction
works on several numbers at once.

`evosim/_simd.c` is a small C extension with two versions of this step:

- **scalar** (plain C): one replicate at a time.
- **AVX2** (x86 intrinsics such as `_mm256_mul_pd`, `_mm256_add_pd`, `_mm256_div_pd`): a
  256-bit register holds 4 doubles, so **4 replicates are processed per instruction**.

The frequencies are stored as a `(K, R)` array (alleles × replicates), so the 4 replicates
an AVX2 instruction needs are next to each other in memory.

### 10.2 Same results as the plain version

Both versions do **exactly the same floating-point operations in the same order** for every
replicate: sums are taken allele by allele, and no fused multiply-add is used (compiled with
`-ffp-contract=off` / `/fp:precise`). Addition, multiplication and division follow the IEEE
754 standard in both SSE/scalar and AVX2, so the results are **bit-for-bit identical**.
The pure NumPy version (`step_numpy` in `evosim/fast.py`) does the same operations too. The
random sampling is done by NumPy and is the same for every backend, so for the same seed all
backends give identical simulations. `tests/test_fast.py` checks this with `np.array_equal`.

### 10.3 Machines without AVX2

- The C extension is **optional**: if there is no C compiler, `pip install` still succeeds
  and `evosim.fast` uses the NumPy version.
- The AVX2 code is only **called** after checking at run time that the CPU and operating
  system support AVX2 (`cpuid` / `__builtin_cpu_supports`). Otherwise the scalar C code runs.
- On non-x86 machines (for example ARM) only the scalar C code is compiled.

`python -c "from evosim import fast; print(fast.available_backends())"` shows what your
machine can use, e.g. `['numpy', 'scalar', 'avx2']`.

### 10.4 Using it

```python
from evosim import fast

final = fast.simulate_batch(
    N=1000, p0=[0.1, 0.05, 0.85], s=[0.02, -0.01, 0.0],     # 2 alleles + wild type (last)
    generations=100, replicates=20000,
    mu_forward=[1e-4, 1e-4], mu_back=[0.0, 0.0], seed=1,
    backend="avx2",            # or "scalar" or "numpy"; default = fastest available
)
# final has shape (3, 20000): final frequencies of every allele in every replicate
print(final[0].mean())         # average final frequency of the beneficial allele
```

### 10.5 Benchmark

```bash
python benchmarks/benchmark.py
```

The benchmark runs the mutation + selection step on 4 alleles × 1,000,000 replicates with
every backend (best of 10 runs), then a whole simulation (20,000 replicates × 100
generations), and checks that all backends give identical results.

**Results** on our machine (best of 10 runs for the step, best of 3 for the whole simulation):

| Mutation + selection step (4 alleles × 1,000,000 replicates) | Time | Speed-up |
|---|---|---|
| NumPy (original Python version) | 115.53 ms | – |
| Plain C, one replicate at a time (non-optimised) | 16.32 ms | 7.1× vs NumPy |
| **AVX2, 4 replicates per instruction (optimised)** | **9.76 ms** | **1.7× vs plain C, 11.8× vs NumPy** |

| Whole simulation (20,000 replicates × 100 generations) | Time |
|---|---|
| NumPy | 0.439 s |
| Plain C | 0.368 s |
| AVX2 | 0.364 s (1.01× vs plain C) |

All backends gave **identical results** (`Identical results for every backend: True`).

**Hardware:** Intel64 Family 6 Model 158 Stepping 13 (GenuineIntel, 9th-generation Intel
Core, CPU_NAME_HERE), Windows 11, Python 3.12.10, NumPy 2.5.5, compiled with Microsoft
Visual C++.

**Interpretation.** For the step itself, AVX2 is 1.7× faster than the same algorithm in
plain C, and 11.8× faster than the original NumPy version. The AVX2 speed-up is below the
theoretical 4× because the step is limited by memory traffic (each value is loaded and
stored several times) and by the division, which is slow even in AVX2. For a whole
simulation the gain is small (1.01×), because most of the time is spent in the random
multinomial sampling, which NumPy does and which must stay the same for every backend so
that the results are identical.

---

## References

Bersaglieri, T., Sabeti, P. C., Patterson, N., et al. (2004). Genetic signatures of strong
recent positive selection at the lactase gene. *American Journal of Human Genetics*, 74(6),
1111–1120. https://doi.org/10.1086/421051

Eyre-Walker, A., & Keightley, P. D. (2007). The distribution of fitness effects of new
mutations. *Nature Reviews Genetics*, 8(8), 610–618. https://doi.org/10.1038/nrg2146

Gower, G., Ragsdale, A. P., et al. (2022). Demes: a standard format for demographic models.
*Genetics*, 222(3), iyac131.

Kimura, M. (1962). On the probability of fixation of mutant genes in a population.
*Genetics*, 47(6), 713–719.

Haldane, J. B. S. (1927). A mathematical theory of natural and artificial selection, part V:
selection and mutation. *Mathematical Proceedings of the Cambridge Philosophical Society*,
23(7), 838–844.

Nachman, M. W., & Crowell, S. L. (2000). Estimate of the mutation rate per nucleotide in
humans. *Genetics*, 156(1), 297–304.

