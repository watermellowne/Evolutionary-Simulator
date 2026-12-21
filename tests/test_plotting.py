import matplotlib
matplotlib.use("Agg")  # draw without opening a window

from evosim.core import wright_fisher
from evosim.plotting import plot_trajectories


def test_plot_is_saved(tmp_path):
    traj = wright_fisher(N=20, p0=0.5, generations=50, replicates=5, seed=1)
    out = tmp_path / "plot.png"
    plot_trajectories(traj, outfile=out)
    assert out.exists() and out.stat().st_size > 0