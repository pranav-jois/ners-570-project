#!/usr/bin/env python3
"""Two-point correlation function xi(r) of every frame of an md_sim run.

    python3 tpcf.py <run dir>

Reads <run dir>/gsd/traj.gsd and writes
    <run dir>/tpcf.txt        one line per frame: step xi(r_1) ... xi(r_n)
    <run dir>/png/tpcf.png    xi(r) for a few frames

The box is periodic, so no randoms are needed: the expected number of
(ordered) pairs in a shell for an ideal gas is exact,
    RR = N (N - 1) * pi (r2^2 - r1^2) / (Lx Ly),
and xi = DD / RR - 1 (the same as g(r) - 1).
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from render_frame import Trajectory  # noqa: E402

RMIN = 1.0
RMAX = 6.0
NBINS = 19

run = Path(sys.argv[1])
traj = Trajectory(run / "gsd" / "traj.gsd")

rbins = np.logspace(np.log10(RMIN), np.log10(RMAX), NBINS + 1)
rbin_centers = 0.5 * (rbins[1:] + rbins[:-1])

steps = []
xis = []
for k in range(len(traj)):
    frame = traj.frame(k)
    N = frame.N
    Lx, Ly = frame.Lx, frame.Ly

    # box is [-L/2, L/2); cKDTree wants [0, L)
    pos = np.mod(frame.pos + [Lx / 2, Ly / 2], [Lx, Ly])
    pos[pos[:, 0] >= Lx, 0] = 0.0
    pos[pos[:, 1] >= Ly, 1] = 0.0

    tree = cKDTree(pos, boxsize=[Lx, Ly])
    DD = np.diff(tree.count_neighbors(tree, rbins))
    RR = N * (N - 1) * np.pi * np.diff(rbins**2) / (Lx * Ly)
    xi = DD / RR - 1.0

    steps.append(frame.step)
    xis.append(xi)
    print(f"step {frame.step}: xi(r_1) = {xi[0]:.3f}")

np.savetxt(run / "tpcf.txt", np.column_stack([steps, xis]),
           fmt=["%d"] + ["%.6f"] * NBINS,
           header="step  xi at r = " + " ".join(f"{r:.4f}" for r in rbin_centers))

# plot the first, last and a few frames in between
fig, ax = plt.subplots()
for k in np.unique(np.linspace(0, len(steps) - 1, 5).astype(int)):
    ax.plot(rbin_centers, xis[k], "o-", label=f"step {steps[k]}")

# hexagonal lattice neighbour shells: r = a sqrt(n), n = i^2 + ij + j^2
a = 1.1
for n in [1, 3, 4, 7, 9, 12, 13]:
    ax.axvline(a * np.sqrt(n), color="gray", linestyle=":", linewidth=1)
    ax.text(a * np.sqrt(n), 1.0, str(n), transform=ax.get_xaxis_transform(),
            ha="center", va="bottom", fontsize=8)
ax.set_xlabel(r"$r / \sigma$")
ax.set_ylabel(r"$\xi(r)$")
ax.legend()
(run / "png").mkdir(exist_ok=True)
fig.savefig(run / "png" / "tpcf.png", dpi=150)
print(f"wrote {run / 'tpcf.txt'} and {run / 'png' / 'tpcf.png'}")
