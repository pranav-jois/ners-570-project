#!/usr/bin/env python3
"""Plot xi(r) from the tpcf.txt that md_tpcf (or tpcf.py) wrote.

    python3 plot_tpcf.py <run dir>

Reads <run dir>/tpcf.txt and writes <run dir>/png/tpcf.png, two panels:
    xi(r) for a few frames, with the hexagonal shell radii marked
    xi at the radii of the hexagonal shells, against step

Only bins with r >= sigma are drawn: closer pairs are ruled out by the WCA
repulsion, so those bins are all -1. sigma is read from <run dir>/params.txt;
without it every bin is drawn.

tpcf.txt has one header line with the bin centres, then one line per frame:
    # step  xi at r = r_1 ... r_n
    step xi(r_1) ... xi(r_n)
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
    # the bin centres are the numbers after "=" in the header line
    header = path.read_text().splitlines()[0]
    centers_text = header.split("=")[1]
    centers = np.array(centers_text.split(), dtype=float)

    data = np.loadtxt(path, ndmin=2)
    steps = data[:, 0].astype(int)
    xis = data[:, 1:]
    return centers, steps, xis


run = Path(sys.argv[1])
txt = run / "tpcf.txt"
params = run / "params.txt"

rbin_centers, steps, xis = read_tpcf(txt)

sigma = None
if params.exists():
    sigma = read_param(params, "sigma")
if sigma is None:
    print(f"no sigma in {params}: drawing every bin", file=sys.stderr)
else:
    keep = rbin_centers >= sigma
    rbin_centers = rbin_centers[keep]
    xis = xis[:, keep]

frames = np.linspace(0, len(steps) - 1, NPLOT).astype(int)
frames = np.unique(frames)

fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), layout="constrained")
ax_r, ax_shell = axes

# left: xi(r) at a few steps
for k in frames:
    label = f"step {steps[k]}"
    if k == frames[-1]:
        # the final step is the one to read: thick line with markers
        ax_r.plot(rbin_centers, xis[k], "o-", linewidth=2.5, label=label)
    else:
        ax_r.plot(rbin_centers, xis[k], "-", alpha=0.45, label=label)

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
ax_r.set_xlabel(r"$r / \sigma$")
ax_r.set_ylabel(r"$\xi(r)$")
ax_r.set_ylim(top=6.0)  # headroom for the legend
ax_r.legend(loc="upper right")

# right: xi at the radius of each hexagonal shell, against step.
# np.interp reads xi(r_shell) between the two nearest bin centres, so a shell
# that sits on a bin edge (n = 4 at r = 2.2) does not depend on which side wins.
for n in SHELLS:
    r_shell = LATTICE * np.sqrt(n)
    xi_shell = np.zeros(len(steps))
    for k in range(len(steps)):
        xi_shell[k] = np.interp(r_shell, rbin_centers, xis[k])
    label = rf"n = {n} ($r$ = {r_shell:.2f} $\sigma$)"
    ax_shell.plot(steps, xi_shell, "o-", markersize=3, label=label)
ax_shell.axhline(0.0, color="gray", linestyle=":", linewidth=1)
ax_shell.set_xlabel("step")
ax_shell.set_ylabel(r"$\xi(r)$ at the shell radius")
ax_shell.xaxis.set_major_locator(plt.MaxNLocator(5))
ax_shell.set_ylim(top=5.8)  # headroom for the legend
ax_shell.legend(loc="upper center", ncol=2)

png = run / "png" / "tpcf.png"
png.parent.mkdir(exist_ok=True)
fig.savefig(png, dpi=150)
print(f"wrote {png}")
