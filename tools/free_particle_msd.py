#!/usr/bin/env python3
"""Free-particle MSD test: md_sim and HOOMD-blue against the exact result.

Non-interacting active Brownian particles (no WCA force, no translational
noise) swim at v0 = F_a / gamma while their direction diffuses with D_r, so
in 2D

    MSD(t) = 2 v0^2 / D_r^2 (D_r t - 1 + exp(-D_r t))

(ballistic (v0 t)^2 for t << 1/D_r, diffusive 4 (v0^2 / 2 D_r) t for
t >> 1/D_r). This script runs md_sim with epsilon = 0 and, with --hoomd,
hoomd/free_particle.py with the same parameters, reads both GSD files the
same way, unwraps the positions, averages |r(t0 + t) - r(t0)|^2 over
particles and time origins, and checks

  * each code against the exact MSD (relative error < --tol at lags of
    0.1 to 5 persistence times 1/D_r), and
  * with --hoomd, md_sim against HOOMD (relative difference < --tol-pair).

Usage:
    free_particle_msd.py <md_sim executable> [--hoomd] [--plot msd.png]
                         [--keep DIR] [--md-sim-gsd F] [--hoomd-gsd F]

Exit code 0 = pass, 1 = fail, 77 = --hoomd given but hoomd is not installed
(CTest reports that as skipped). --md-sim-gsd / --hoomd-gsd analyze existing
runs instead of running (they must use the parameters below).
"""
import argparse
import math
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from render_frame import Trajectory  # noqa: E402

SKIP = 77

# Test parameters, shared by both codes. Same swim speed as the MIPS run
# (F_a = 2) but D_r = 1, so 20 persistence times take 20000 steps.
PARAMS = dict(N=1024, rho=0.1, Pe=2.0, D_r=1.0, gamma=1.0, sigma=1.0,
              dt=0.001, steps=20000, output_freq=100, seed=1)
LAGS_TAU = [0.1, 0.2, 0.5, 1, 2, 3, 5]   # compared lags, in units of 1/D_r


def v0(p):
    """Swim speed F_a / gamma with F_a = Pe D_r gamma sigma."""
    return p["Pe"] * p["D_r"] * p["sigma"]


def msd_exact(t, p):
    x = p["D_r"] * np.asarray(t, dtype=float)
    return 2.0 * v0(p) ** 2 / p["D_r"] ** 2 * (x - 1.0 + np.exp(-x))


def md_sim_params_text(p, output_dir):
    return f"""# free active particles for tools/free_particle_msd.py
N = {p['N']}
rho = {p['rho']}
sigma = {p['sigma']}
epsilon = 0.0          # no WCA force: free particles
Pe = {p['Pe']}
D_r = {p['D_r']}
gamma = {p['gamma']}
mass = 1.0
dt = {p['dt']}
num_timesteps = {p['steps']}
seed = {p['seed']}
output_freq = {p['output_freq']}
print_freq = 0
output_dir = {output_dir}
output_name = free
output_formats = gsd
"""


def run_md_sim(exe, p, workdir):
    params = os.path.join(workdir, "free_particle.txt")
    with open(params, "w") as f:
        f.write(md_sim_params_text(p, workdir))
    subprocess.run([exe, params], check=True, cwd=workdir,
                   stdout=subprocess.DEVNULL)
    return os.path.join(workdir, "gsd", "free.gsd")


def run_hoomd(p, workdir):
    sys.path.insert(0, os.path.join(os.path.dirname(HERE), "hoomd"))
    from free_particle import run_free_particles
    out = os.path.join(workdir, "free_hoomd.gsd")
    return run_free_particles(out, N=p["N"], rho=p["rho"], Pe=p["Pe"],
                              D_r=p["D_r"], gamma=p["gamma"],
                              sigma=p["sigma"], dt=p["dt"], steps=p["steps"],
                              output_freq=p["output_freq"], seed=p["seed"])


def unwrapped_positions(path):
    """(steps, positions (frames, N, 2)) with periodic wraps undone.

    Between two frames a particle moves at most v0 * output_freq * dt
    (0.2 here), far less than half the box, so the minimum image of each
    frame-to-frame move is the true move."""
    traj = Trajectory(path)
    steps, frames = [], []
    for k in range(len(traj)):
        fr = traj.frame(k)
        steps.append(fr.step)
        frames.append((fr.pos.copy(), fr.Lx, fr.Ly))
    pos0, _, _ = frames[0]
    out = np.empty((len(frames),) + pos0.shape)
    out[0] = pos0
    for k in range(1, len(frames)):
        d = frames[k][0] - frames[k - 1][0]
        L = np.array([frames[k][1], frames[k][2]])
        d -= L * np.round(d / L)
        out[k] = out[k - 1] + d
    return np.array(steps), out


def msd_curve(pos, max_lag):
    """MSD for lags 1..max_lag (in frames), averaged over particles and over
    every time origin."""
    return np.array([np.mean(np.sum((pos[lag:] - pos[:-lag]) ** 2, axis=2))
                     for lag in range(1, max_lag + 1)])


def analyze(name, path, p):
    steps, pos = unwrapped_positions(path)
    expected = np.arange(0, p["steps"] + 1, p["output_freq"])
    if pos.shape[1] != p["N"] or not np.array_equal(steps, expected):
        raise SystemExit(f"{name}: {path} has {pos.shape[1]} particles and "
                         f"steps {steps[0]}..{steps[-1]} ({len(steps)} frames); "
                         f"expected {p['N']} particles and steps 0.."
                         f"{p['steps']} every {p['output_freq']}")
    frame_dt = p["output_freq"] * p["dt"]
    max_lag = int(round(max(LAGS_TAU) / p["D_r"] / frame_dt))
    t = frame_dt * np.arange(1, max_lag + 1)
    return t, msd_curve(pos, max_lag)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("md_sim", nargs="?", help="md_sim executable")
    ap.add_argument("--hoomd", action="store_true",
                    help="also run HOOMD-blue and compare it with md_sim")
    ap.add_argument("--md-sim-gsd", help="analyze this md_sim run instead")
    ap.add_argument("--hoomd-gsd", help="analyze this HOOMD run instead")
    ap.add_argument("--tol", type=float, default=0.06,
                    help="largest relative error vs the exact MSD (0.06)")
    ap.add_argument("--tol-pair", type=float, default=0.08,
                    help="largest relative md_sim-HOOMD difference (0.08)")
    ap.add_argument("--plot", help="save MSD vs t (log-log) to this PNG")
    ap.add_argument("--keep", help="run in this folder and keep the files")
    a = ap.parse_args()
    p = PARAMS
    use_hoomd = a.hoomd or a.hoomd_gsd

    if a.hoomd and not a.hoomd_gsd:
        try:
            import hoomd  # noqa: F401
        except ImportError:
            print("hoomd is not installed: skipping the HOOMD-blue comparison")
            return SKIP
    if not a.md_sim_gsd and not a.md_sim:
        ap.error("give the md_sim executable or --md-sim-gsd")

    tmp = None
    if a.keep:
        workdir = os.path.abspath(a.keep)
        os.makedirs(workdir, exist_ok=True)
    else:
        tmp = tempfile.TemporaryDirectory()
        workdir = tmp.name

    runs = {}
    runs["md_sim"] = a.md_sim_gsd or run_md_sim(os.path.abspath(a.md_sim),
                                                p, workdir)
    if use_hoomd:
        runs["HOOMD"] = a.hoomd_gsd or run_hoomd(p, workdir)

    curves = {name: analyze(name, path, p) for name, path in runs.items()}

    tau = 1.0 / p["D_r"]
    print(f"free active particles: N = {p['N']}, v0 = {v0(p):g}, "
          f"D_r = {p['D_r']:g}, {p['steps']} steps of {p['dt']:g}")
    names = list(curves)
    print("  t/tau_r     exact   " + "".join(f"{n:>10}   rel.err " for n in names)
          + ("  md_sim/HOOMD-1" if use_hoomd else ""))
    failures = 0
    for lt in LAGS_TAU:
        t = lt * tau
        exact = float(msd_exact(t, p))
        line = f"  {lt:7.2f} {exact:9.4f}  "
        vals = {}
        for n in names:
            ts, msd = curves[n]
            i = int(np.argmin(np.abs(ts - t)))
            vals[n] = msd[i]
            err = msd[i] / exact - 1.0
            failures += abs(err) >= a.tol
            line += f"{msd[i]:10.4f}  {err:+8.4f} "
        if use_hoomd:
            diff = vals["md_sim"] / vals["HOOMD"] - 1.0
            failures += abs(diff) >= a.tol_pair
            line += f"  {diff:+8.4f}"
        print(line)

    if a.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(4.5, 3.6))
        t_fine = np.logspace(math.log10(curves["md_sim"][0][0]),
                             math.log10(curves["md_sim"][0][-1]), 200)
        ax.loglog(t_fine, msd_exact(t_fine, p), "k-", lw=1, label="exact")
        ax.loglog(t_fine, (v0(p) * t_fine) ** 2, "k:", lw=0.8,
                  label=r"$(v_0 t)^2$")
        ax.loglog(t_fine, 2 * v0(p) ** 2 / p["D_r"] * t_fine, "k--", lw=0.8,
                  label=r"$4 D_\mathrm{eff} t$")
        # HOOMD as small filled squares under md_sim's larger open circles
        markers = {"HOOMD": ("s", "0.55", 4), "md_sim": ("o", "none", 7)}
        for n in sorted(curves, key=lambda n: n != "HOOMD"):
            ts, msd = curves[n]
            m, fc, ms = markers[n]
            sel = np.unique(np.round(np.logspace(0, math.log10(len(ts)), 18))
                            .astype(int)) - 1
            ax.loglog(ts[sel], msd[sel], m, mfc=fc, mec="k", ms=ms, label=n)
        ax.set_xlabel(r"$t$")
        ax.set_ylabel("MSD")
        ax.set_title(rf"free particles, $v_0 = {v0(p):g}$, $D_r = {p['D_r']:g}$",
                     fontsize=10)
        ax.legend(fontsize=8, frameon=False)
        fig.tight_layout()
        fig.savefig(a.plot, dpi=200)
        print(f"wrote {a.plot}")

    if tmp is not None:
        tmp.cleanup()
    if failures:
        print(f"FAILED: {failures} comparison(s) outside tolerance")
        return 1
    print("free-particle MSD test passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
