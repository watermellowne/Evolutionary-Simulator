# evosim: an evolutionary simulator

`evosim` simulates how the frequency of an allele changes over generations because of
**genetic drift**, using the **Wright–Fisher model**. You choose the population size, the
starting allele frequency, how many generations to run and how many replicates to run.
The simulator plots the allele frequency in every generation and reports whether the
allele was **fixed** (reached frequency 1) or **lost** (reached frequency 0).
---

## 1. Installation

You need **Python 3.9 or newer** and **git**.

### Windows (PowerShell)

```powershell
git clone <repository URL>
cd <repository folder>
py -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install numpy matplotlib pytest
```

### macOS / Linux

```bash
git clone <repository URL>
cd <repository folder>
python3 -m venv .venv
source .venv/bin/activate
pip install numpy matplotlib pytest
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

---

## 3. Options

| Option | Meaning | Default |
|---|---|---|
| `--N` | Population size: number of diploid individuals (2N gene copies). **Required.** | – |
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

---

## 5. Using evosim from Python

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

## 6. Running the tests

```bash
python -m pytest -q
```

All tests should pass. They check that the same seed gives the same results, that
frequencies stay between 0 and 1, that fixed and lost alleles stay fixed and lost, that
fixation and loss are detected correctly, that the plot is saved and that the command-line
tool prints the expected summary.

---

## 7. Project structure

```
evosim/
  __init__.py
  __main__.py    # lets you run: python -m evosim
  core.py        # Wright-Fisher sampling, replicates, fixation/loss
  plotting.py    # frequency plot
  cli.py         # command-line options
tests/
  test_core.py
  test_plotting.py
  test_cli.py
```