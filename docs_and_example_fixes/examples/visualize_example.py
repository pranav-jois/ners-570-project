#!/usr/bin/env python3
"""Example: use render_frame from Python (a script or a Jupyter notebook).

    python3 visualize_example.py runs/ci_example

The command-line tool is a thin wrapper around three things you can use
directly: Trajectory (open any format), Frame (positions + per-particle data
as numpy arrays) and render (draw a Frame to a PNG).
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from render_frame import Trajectory, render  # noqa: E402

run = Path(sys.argv[1] if len(sys.argv) > 1 else "runs/ci_example")

# Open a trajectory: .gsd, .lammpstrj or .xyz all work the same way
traj = Trajectory(run / "gsd" / "traj.gsd")
print(f"{len(traj)} frames at steps {traj.steps[0]} ... {traj.steps[-1]}")

# A frame by index (negative counts from the end) or by step
frame = traj.frame(-1)                          # or traj.frame(traj.index_of_step(5000))
print(f"step {frame.step}: N = {frame.N}, box {frame.Lx:.2f} x {frame.Ly:.2f}")
print("scalars:", ", ".join(frame.quantities()[0]))
print("vectors:", ", ".join(frame.quantities()[1]))

# The data are plain numpy arrays, e.g. for your own analysis
speed, _ = frame.scalar("speed")                # |v| per particle
fa = frame.vector("active_force")               # (N, 2)
print(f"mean speed {speed.mean():.3f}, |F_a| range "
      f"{np.hypot(*fa.T).min():.3f} .. {np.hypot(*fa.T).max():.3f}")

# Draw it: positions, shading and/or arrows
out = run / "png"
render(frame, out / "py_positions.png")
render(frame, out / "py_speed_velocity.png", color="speed", arrows="velocity")

# Your own per-particle values work too: add them to the frame first
frame.scalars["distance_from_center"] = np.hypot(*frame.pos.T)
render(frame, out / "py_custom.png", color="distance_from_center",
       title="custom quantity")
print(f"wrote images to {out}/")
