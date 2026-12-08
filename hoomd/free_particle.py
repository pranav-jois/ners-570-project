"""Free (non-interacting) active Brownian particles in HOOMD-blue.

The reference run for the free-particle MSD test: the same integrator, active
force and rotational diffusion as project.py, but no WCA pair force, so each
particle swims at v0 = F_a / gamma while its direction diffuses with D_r.
tools/free_particle_msd.py runs this and md_sim with the same parameters and
compares both mean squared displacements with the exact result.

Usage (needs hoomd; writes one GSD file):
    python free_particle.py free_particle.gsd [--N 1024] [--rho 0.1] [--Pe 2]
        [--D_r 1] [--gamma 1] [--dt 0.001] [--steps 20000] [--output_freq 100]
        [--seed 1]
"""
import argparse

import hoomd
import numpy as np


def run_free_particles(filename, N=1024, rho=0.1, Pe=2.0, D_r=1.0, gamma=1.0,
                       sigma=1.0, dt=0.001, steps=20000, output_freq=100,
                       seed=1):
    """Run N free active particles and write a frame every output_freq steps
    (step 0 included) to filename. Same start as md_sim: a square grid in a
    box of side sqrt(N / rho), uniformly random swimming directions."""
    L = (N / rho) ** 0.5
    K = int(np.ceil(N ** 0.5))
    spacing = L / K
    grid = (np.arange(K) + 0.5) * spacing - L / 2
    xy = np.array([(x, y) for y in grid for x in grid])[:N]

    rng = np.random.default_rng(seed)
    theta = rng.uniform(0.0, 2.0 * np.pi, N)

    snapshot = hoomd.Snapshot()
    if snapshot.communicator.rank == 0:
        snapshot.configuration.box = [L, L, 0, 0, 0, 0]   # Lz = 0: 2D
        snapshot.particles.N = N
        snapshot.particles.types = ["A"]
        snapshot.particles.typeid[:] = 0
        snapshot.particles.mass[:] = 1.0
        snapshot.particles.position[:] = np.column_stack(
            [xy, np.zeros(N)])
        # rotation by theta about z
        snapshot.particles.orientation[:] = np.column_stack(
            [np.cos(theta / 2), np.zeros(N), np.zeros(N), np.sin(theta / 2)])

    sim = hoomd.Simulation(device=hoomd.device.CPU(), seed=seed)
    sim.create_state_from_snapshot(snapshot)

    integrator = hoomd.md.Integrator(dt=dt, integrate_rotational_dof=False)
    everyone = hoomd.filter.All()

    # x += F dt / gamma, no translational noise (as md_sim)
    overdamped = hoomd.md.methods.OverdampedViscous(filter=everyone)
    overdamped.gamma.default = gamma
    overdamped.gamma_r.default = [gamma, gamma, gamma]
    integrator.methods.append(overdamped)

    # F_a = Pe D_r gamma sigma along each particle's body x axis
    active = hoomd.md.force.Active(filter=everyone)
    active.active_force["A"] = (Pe * D_r * gamma * sigma, 0, 0)
    active.active_torque["A"] = (0, 0, 0)
    integrator.forces.append(active)
    sim.operations.integrator = integrator

    # theta += sqrt(2 D_r dt) xi every step
    sim.operations += active.create_diffusion_updater(
        trigger=1, rotational_diffusion=D_r)

    gsd = hoomd.write.GSD(trigger=hoomd.trigger.Periodic(output_freq),
                          filename=filename, mode="wb",
                          dynamic=["property", "momentum"],
                          filter=everyone)
    sim.operations += gsd
    sim.run(steps, write_at_start=True)
    gsd.flush()
    return filename


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("filename")
    ap.add_argument("--N", type=int, default=1024)
    ap.add_argument("--rho", type=float, default=0.1)
    ap.add_argument("--Pe", type=float, default=2.0)
    ap.add_argument("--D_r", type=float, default=1.0)
    ap.add_argument("--gamma", type=float, default=1.0)
    ap.add_argument("--dt", type=float, default=0.001)
    ap.add_argument("--steps", type=int, default=20000)
    ap.add_argument("--output_freq", type=int, default=100)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    run_free_particles(a.filename, N=a.N, rho=a.rho, Pe=a.Pe, D_r=a.D_r,
                       gamma=a.gamma, dt=a.dt, steps=a.steps,
                       output_freq=a.output_freq, seed=a.seed)
    print(f"wrote {a.filename}")


if __name__ == "__main__":
    main()
