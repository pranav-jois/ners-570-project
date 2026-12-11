#!/usr/bin/env python3
"""Test for render_frame.py, run by CTest (test_render_frame).

Usage: test_render_frame.py <path to md_sim>

1. Runs a short md_sim simulation that writes xyz, gsd and lammps output.
2. Reads the same frames from all three files with render_frame's readers
   (its GSD reader is a separate, numpy-only implementation of the format, so
   this also checks the C++ GSD writer) and checks they agree, including
   |F_active| = Pe * D_r * gamma * sigma.
3. Renders images from every format with shading and arrows and checks they
   are written, greyscale and not blank.
4. Checks the error messages for things that cannot be plotted.
"""

import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import render_frame as rf  # noqa: E402

failures = 0


def check(ok, what):
    global failures
    if not ok:
        print(f"FAILED: {what}", file=sys.stderr)
        failures += 1


def tool(*args):
    return subprocess.run([sys.executable, str(HERE / "render_frame.py"),
                           *map(str, args)], capture_output=True, text=True)


def check_png(path, what):
    path = Path(path)
    check(path.is_file() and path.stat().st_size > 0, f"{what}: PNG written")
    if not path.is_file():
        return
    try:
        from PIL import Image
    except ImportError:
        return
    img = Image.open(path)
    check(img.mode == "L", f"{what}: PNG is single-channel greyscale")
    px = np.asarray(img)
    check(px.min() < 64 and px.max() > 192, f"{what}: image is not blank")


def main():
    md_sim = Path(sys.argv[1])
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / "params.txt").write_text(
            "N = 100\nrho = 0.85\nPe = 20\nD_r = 0.1\ngamma = 1\n"
            "sigma = 1\ndt = 1e-4\nnum_timesteps = 4\noutput_freq = 2\n")
        run = subprocess.run([str(md_sim), "params.txt"], cwd=tmp,
                             capture_output=True, text=True)
        check(run.returncode == 0, f"md_sim ran ({run.stderr.strip()})")
        if run.returncode != 0:
            return

        xyz = rf.Trajectory(tmp / "xyz/traj.xyz")
        gsd = rf.Trajectory(tmp / "gsd/traj.gsd")
        lmp = rf.Trajectory(tmp / "lammps/traj.lammpstrj")

        # ---- the three readers agree ------------------------------------
        for t in (xyz, gsd, lmp):
            check(t.steps == [0, 2, 4], f"{t.kind}: steps 0, 2, 4")
        for k in range(len(lmp)):
            fl, fg, fx = lmp.frame(k), gsd.frame(k), xyz.frame(k)
            # lammps rows are in array order with ids; xyz/gsd in tag order
            order = np.argsort(fl.scalars["id"])
            check(np.allclose(fg.pos, fl.pos[order], atol=1e-5),
                  f"frame {k}: gsd positions match lammps")
            check(np.allclose(fx.pos, fl.pos[order], atol=1e-8),
                  f"frame {k}: xyz positions match lammps")
            check(np.allclose([fg.Lx, fg.Ly], [fl.Lx, fl.Ly], rtol=1e-6) and
                  np.allclose([fx.Lx, fx.Ly], [fl.Lx, fl.Ly], rtol=1e-8),
                  f"frame {k}: box agrees")
            for name in ("active_force", "wca_force", "force", "velocity",
                         "momentum", "orientation"):
                check(np.allclose(fg.vector(name), fl.vector(name)[order],
                                  rtol=1e-5, atol=1e-6),
                      f"frame {k}: gsd {name} matches lammps")
            for name in ("wca_energy", "energy", "kinetic_energy", "virial"):
                check(np.allclose(fg.scalar(name)[0],
                                  fl.scalar(name)[0][order], rtol=1e-7,
                                  atol=1e-9),
                      f"frame {k}: gsd {name} matches lammps")
            fa = np.hypot(*fg.vector("active_force").T)
            check(np.allclose(fa, 20 * 0.1 * 1 * 1, rtol=1e-12),
                  f"frame {k}: |F_active| = Pe D_r gamma sigma = 2 (gsd)")

        # ---- rendering ---------------------------------------------------
        r = tool(tmp / "xyz/traj.xyz", "--frame", "0")
        check(r.returncode == 0, f"xyz positions render ({r.stderr})")
        check_png(tmp / "png/traj_xyz_step0.png", "xyz positions")

        r = tool(tmp / "gsd/traj.gsd", "--color", "speed", "--arrows",
                 "active_force")
        check(r.returncode == 0, f"gsd speed + arrows ({r.stderr})")
        check_png(tmp / "png/traj_gsd_step4_speed_arrows-active_force.png",
                  "gsd speed + active-force arrows")

        r = tool(tmp / "lammps/traj.lammpstrj", "--step", "2", "--color",
                 "wca_energy", "--arrows", "force", "--cmap", "gray")
        check(r.returncode == 0, f"lammps energy + arrows ({r.stderr})")
        check_png(tmp / "png/traj_lammpstrj_step2_wca_energy_arrows-force.png",
                  "lammps WCA energy + force arrows")

        r = tool(tmp / "gsd/traj.gsd", "--all", "--color", "theta",
                 "--arrows", "orientation", "--unit-arrows", "--out",
                 tmp / "movie/f_{frame:03d}.png", "--dpi", "60")
        check(r.returncode == 0, f"--all with --out template ({r.stderr})")
        for k in range(3):
            check_png(tmp / f"movie/f_{k:03d}.png", f"movie frame {k}")

        r = tool(tmp / "gsd/traj.gsd", "--list")
        check(r.returncode == 0 and "active_force" in r.stdout,
              "--list shows the quantities")

        # ---- errors ------------------------------------------------------
        r = tool(tmp / "xyz/traj.xyz", "--color", "speed")
        check(r.returncode == 1 and "positions only" in r.stderr,
              "xyz + --color: clear error")
        r = tool(tmp / "gsd/traj.gsd", "--arrows", "nonsense")
        check(r.returncode == 1 and "no vector 'nonsense'" in r.stderr,
              "unknown vector: clear error")
        r = tool(tmp / "gsd/traj.gsd", "--step", "3")
        check(r.returncode == 1 and "no frame at step 3" in r.stderr,
              "missing step: clear error")
        r = tool(tmp / "gsd/traj.gsd", "--all", "--out", tmp / "one.png")
        check(r.returncode == 1 and "{step}" in r.stderr,
              "several frames into one --out file: clear error")


if __name__ == "__main__":
    main()
    if failures == 0:
        print("All render_frame tests passed.")
    sys.exit(1 if failures else 0)
