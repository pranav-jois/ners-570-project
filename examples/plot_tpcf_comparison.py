#!/usr/bin/env python3
"""Compare xi(r) of an md_sim run with the HOOMD-blue reference run.

    python3 plot_tpcf_comparison.py <md_sim run dir> <hoomd run dir>

Reads <run dir>/tpcf.txt of both runs (tpcf.py or md_tpcf wrote them) and
writes <md_sim run dir>/png/tpcf_comparison.png, four panels:
    top row     md_sim:  xi(r) for a few steps | xi at the hexagonal shell radii
    bottom row  HOOMD:   the same two panels
The rows share their axes, so the two codes can be read against each other.

The steps drawn in the xi(r) panels are picked from the md_sim run; the HOOMD
row uses the frames at the same steps (or the closest ones, its frames are
saved more often).

The HOOMD run starts at rho = 0.3 and compresses the box to rho = 0.55 over
steps 10000 to 30000 (hoomd/init.py), md_sim starts at rho = 0.55. Steps
before 30000 are therefore not a like-for-like comparison.

Only bins with r >= sigma are drawn (closer pairs are ruled out by the WCA
repulsion). sigma is read from <run dir>/params.txt; without it every bin is
drawn.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

NPLOT = 5  # frames to draw: the first, the last and some in between

# hexagonal lattice with nearest-neighbour distance LATTICE (in sigma): shell n
# is at r = LATTICE sqrt(n), n = i^2 + ij + j^2. SHELLS are the ones followed
# over time.
LATTICE = 1.1
SHELLS = [1, 3, 4, 7]

# fraction of the data range left empty at the top, for the legends
HEADROOM = 0.35

# large text: the figure is shrunk to the page width in a document
plt.rcParams.update(
    {
        "font.size": 14,
        "axes.labelsize": 15,
        "legend.fontsize": 12,
        "xtick.labelsize": 13,
        "ytick.labelsize": 13,
    }
)


def read_param(path, key):
    """Value of "key = value  # comment" in an md_sim parameter file."""
    for line in path.read_text().splitlines():
        text = line.split("#")[0]
        if "=" not in text:
            continue
        name, value = text.split("=", 1)
        if name.strip() == key:
            value_text = value.strip()
            return float(value_text)
    return None


def read_tpcf(path):
    """Bin centres, steps and xi[frame, bin] from a tpcf.txt."""
    header = path.read_text().splitlines()[0]
    centers_text = header.split("=")[1]
    centers = np.array(centers_text.split(), dtype=float)

    data = np.loadtxt(path, ndmin=2)
    steps = data[:, 0].astype(int)
    xis = data[:, 1:]
    return centers, steps, xis


def read_run(run):
    """Bin centres (r >= sigma only), steps and xi[frame, bin] of a run dir."""
    centers, steps, xis = read_tpcf(run / "tpcf.txt")

    params = run / "params.txt"
    sigma = None
    if params.exists():
        sigma = read_param(params, "sigma")
    if sigma is None:
        print(f"no sigma in {params}: drawing every bin", file=sys.stderr)
        return centers, steps, xis

    keep = centers >= sigma
    return centers[keep], steps, xis[:, keep]


def closest_frame(steps, step):
    """Index of the frame whose step is closest to the given step."""
    distance = np.abs(steps - step)
    return int(np.argmin(distance))


def draw_run(ax_r, ax_shell, run, name, plot_steps):
    """xi(r) at plot_steps on ax_r and xi at the shell radii on ax_shell."""
    centers, steps, xis = read_run(run)
    frames = []
    for step in plot_steps:
        frames.append(closest_frame(steps, step))
    last = frames[-1]

    for k in frames:
        label = f"step {steps[k]}"
        if k == last:
            ax_r.plot(centers, xis[k], "o-", linewidth=2.5, label=label)
        else:
            ax_r.plot(centers, xis[k], "-", alpha=0.45, label=label)

    # hexagonal lattice neighbour shells
    for n in [1, 3, 4, 7, 9, 12, 13]:
        r_shell = LATTICE * np.sqrt(n)
        ax_r.axvline(r_shell, color="gray", linestyle=":", linewidth=1)
        ax_r.text(
            r_shell,
            1.0,
            str(n),
            transform=ax_r.get_xaxis_transform(),
            ha="center",
            va="bottom",
            fontsize=10,
        )
    ax_r.set_ylabel(r"$\xi(r)$")
    ax_r.legend(loc="upper right", title=name)

    for n in SHELLS:
        r_shell = LATTICE * np.sqrt(n)
        xi_shell = np.zeros(len(steps))
        for k in range(len(steps)):
            xi_shell[k] = np.interp(r_shell, centers, xis[k])
        label = rf"n = {n} ($r$ = {r_shell:.2f} $\sigma$)"
        ax_shell.plot(steps, xi_shell, "o-", markersize=3, label=label)
    ax_shell.axhline(0.0, color="gray", linestyle=":", linewidth=1)
    ax_shell.set_ylabel(r"$\xi(r)$ at the shell radius")
    ax_shell.legend(loc="upper center", ncol=2, title=name)


md_run = Path(sys.argv[1])
hoomd_run = Path(sys.argv[2])

# the steps to draw come from the md_sim run
md_steps = read_run(md_run)[1]
picks = np.linspace(0, len(md_steps) - 1, NPLOT).astype(int)
picks = np.unique(picks)
plot_steps = md_steps[picks]

fig, axes = plt.subplots(
    2, 2, figsize=(12, 9), sharex="col", sharey="col", layout="constrained"
)
draw_run(axes[0, 0], axes[0, 1], md_run, "md_sim", plot_steps)
draw_run(axes[1, 0], axes[1, 1], hoomd_run, "HOOMD-blue", plot_steps)

axes[1, 0].set_xlabel(r"$r / \sigma$")
axes[1, 1].set_xlabel("step")
axes[1, 1].xaxis.set_major_locator(plt.MaxNLocator(5))

# the axes are shared inside a column: leave room at the top for the legends
for column in range(2):
    ax = axes[0, column]
    low, high = ax.get_ylim()
    ax.set_ylim(low, high + HEADROOM * (high - low))

png = md_run / "png" / "tpcf_comparison.png"
png.parent.mkdir(exist_ok=True)
fig.savefig(png, dpi=150)
print(f"wrote {png}")
