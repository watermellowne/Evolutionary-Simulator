"""Plots of allele frequency over generations."""
import matplotlib.pyplot as plt
import numpy as np

from evosim.core import summarize

COLORS = {"fixed": "tab:blue", "lost": "tab:red", "segregating": "tab:gray"}


def plot_trajectories(trajectories, title="Wright-Fisher drift", outfile=None):
    """Plot allele frequency vs generation, one line per replicate.

    Lines are coloured by outcome (fixed / lost / segregating).
    If outfile is given the figure is saved there, otherwise it is shown.
    """
    trajectories = np.asarray(trajectories)
    results, counts = summarize(trajectories)
    generations = np.arange(trajectories.shape[1])

    fig, ax = plt.subplots(figsize=(9, 4.5))
    for traj, (status, _) in zip(trajectories, results):
        ax.plot(generations, traj, color=COLORS[status], alpha=0.7, linewidth=1)

    # one legend entry per outcome, with how many replicates ended that way
    for status, color in COLORS.items():
        ax.plot([], [], color=color, label=f"{status} ({counts[status]})")
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False)

    ax.set_xlabel("Generation")
    ax.set_ylabel("Allele frequency")
    ax.set_ylim(-0.02, 1.02)
    ax.set_title(title)
    fig.tight_layout()

    if outfile:
        fig.savefig(outfile, dpi=150)
        plt.close(fig)
    else:
        plt.show()
    return fig