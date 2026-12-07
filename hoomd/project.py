import itertools
import argparse
import gsd.hoomd
import hoomd
import numpy as np
import signac
import os


def Run_implementation(job, communicator):
    ## Statepoints from init file
    print('\nStarting simulation.')
    print('job: ', job)
    print('statepoints:\n', job.sp, '\n')

    ## Statepoints
    rho_i = job.cached_statepoint["rho_i"] # particle area density
    rho_f = job.cached_statepoint["rho_f"]
    Pe =    job.cached_statepoint["Pe"] #2
    kT =    job.cached_statepoint["kT"]
    dt =    job.cached_statepoint["dt"]
    D_r =   job.cached_statepoint["D_r"]
    equiltime    = job.cached_statepoint["equiltime"]     # steps at rho_i
    compresstime = job.cached_statepoint["compresstime"]  # steps to reach rho_f
    runtime      = job.cached_statepoint["runtime"]       # last step
    output_freq  = job.cached_statepoint["output_freq"]   # GSD frame period
    seed =  1   # same as md_sim's examples/mips_rho055_fa2.txt


    ## Set up Simulation and frame
    m = 50
    N_particles = m**2
    K = np.ceil(N_particles ** (1 / 2))
    L = (N_particles / rho_i) ** (1 / 2)
    spacing = L / K
    x = np.linspace(-L / 2, L / 2, int(K), endpoint=False)

    position_2D = np.array(list(itertools.product(x, repeat=2))) + [
        spacing / 2,
        spacing / 2,
    ]
    position_3D = np.hstack([position_2D[:N_particles],
                             np.zeros((N_particles, 1))])

    frame = gsd.hoomd.Frame()
    frame.particles.N = N_particles
    frame.particles.position = position_3D[0:N_particles, :]
    frame.particles.typeid = [0] * N_particles
    frame.configuration.box = [
        L,
        L,
        0,
        0,
        0,
        0,
    ]
    frame.particles.types = ["A"]
    frame.particles.mass = [1] * N_particles
    frame.particles.orientation = [[1, 0, 0, 0]] * N_particles

    with gsd.hoomd.open(name=job.fn("lattice.gsd"), mode="w") as f:
        f.append(frame)


    ## Configure simulation to run of CPU
    cpu = hoomd.device.CPU()
    sim = hoomd.Simulation(device=cpu, seed=seed)
    state = sim.create_state_from_gsd(filename=job.fn("lattice.gsd"))

    print("Adding potentials to simulation.")

    ## Add Pair potentials between particles
    wca_sigma = 1
    wca_epsilon = 1

    cell = hoomd.md.nlist.Cell(buffer=0.4)
    wca = hoomd.md.pair.LJ(
        nlist=cell, default_r_cut=(2 ** (1 / 6)) * wca_sigma, default_r_on=0.0, mode="shift"
    )
    wca.params[("A", "A")] = {"sigma": wca_sigma, "epsilon": wca_epsilon}

    integrator = hoomd.md.Integrator(dt=dt, integrate_rotational_dof=False)
    sim.operations.integrator = integrator
    integrator.forces.append(wca)

    print("Adding OverdampedViscous simulation integrator.")

    ## Add OverdampedViscous integrator
    gamma = 1

    filter_all = hoomd.filter.All()
    overdamped = hoomd.md.methods.OverdampedViscous(filter=filter_all)
    overdamped.gamma.default = gamma
    overdamped.gamma_r.default = [gamma, gamma, gamma]

    integrator.methods.append(overdamped)

    print("Adding Active force.")
    activity = Pe * D_r * gamma / wca_sigma
    print("Active force: ", activity, ".")

    active = hoomd.md.force.Active(filter=filter_all)
    active.active_force["A"]  = (activity, 0, 0)
    active.active_torque["A"] = (0, 0, 0)

    integrator.forces.append(active)

    rotational_diffusion_updater = active.create_diffusion_updater(
        trigger=1, rotational_diffusion=D_r
    )
    sim.operations += rotational_diffusion_updater

    print("Running equilibration.")

    # Per-particle forces and energies, logged under the same names md_sim
    # uses (log/particles/wca_force, ...) so tools/render_frame.py and
    # examples/render_mips.sh draw the same pictures from both runs.
    logger = hoomd.logging.Logger(categories=["particle"])
    logger[("wca_force",)] = (wca, "forces", "particle")
    logger[("wca_energy",)] = (wca, "energies", "particle")
    logger[("active_force",)] = (active, "forces", "particle")

    # A frame every output_freq steps, step 0 included (as md_sim)
    gsd_oper = hoomd.write.GSD(
        trigger=hoomd.trigger.Periodic(output_freq),
        filename=job.fn("MIPS.gsd"),
        logger=logger,
        mode="wb",
        dynamic=["momentum", "property"],
        filter=filter_all,
    )

    sim.operations += gsd_oper

    sim.run(equiltime, write_at_start=True)
    gsd_oper.flush()

    print("Finished equilibrating simulation.")

    print("Compressing the box.")

    # Compress system to final density
    initial_box = sim.state.box
    initial_rho = sim.state.N_particles / (initial_box.Lx * initial_box.Ly)

    final_area = sim.state.N_particles / rho_f
    final_L = final_area ** (1 / 2)

    final_box = hoomd.Box.from_box(initial_box)  # make a copy of initial_box
    final_box.Lx = final_L
    final_box.Ly = final_L
    final_box.Lz = 0

    ramp = hoomd.variant.Ramp(A=0, B=1, t_start=sim.timestep, t_ramp=compresstime)

    interpolated_box = hoomd.variant.box.Interpolate(
        initial_box=initial_box, final_box=final_box, variant=ramp
    )

    box_resize = hoomd.update.BoxResize(
        trigger=hoomd.trigger.Periodic(10), box=interpolated_box, filter=filter_all
    )

    sim.operations.updaters.append(box_resize)

    ## Run simulation to final MIPS state
    print("Beginning the simulation run.")
    # Chunks of runtime // 10 steps, the last one cut short so the run ends
    # exactly at step runtime (the same last step as md_sim)
    while sim.timestep < runtime:
        sim.run(min(runtime // 10, runtime - sim.timestep))
        gsd_oper.flush()
        print('Simulation timestep: ', sim.timestep )
    print("Simulation run complete.")

    # Save final GSD file.
    snapshot = sim.state.get_snapshot()

    frame = gsd.hoomd.Frame()
    frame.particles.N = len(snapshot.particles.position)
    frame.particles.position = snapshot.particles.position
    frame.particles.orientation = snapshot.particles.orientation
    frame.particles.moment_inertia = snapshot.particles.moment_inertia
    frame.particles.mass = snapshot.particles.mass
    frame.particles.typeid = snapshot.particles.typeid
    frame.particles.types = snapshot.particles.types
    frame.configuration.box = snapshot.configuration.box

    with gsd.hoomd.open(name=job.fn('final_frame.gsd'), mode='w') as f:
        f.append(frame)
    print("Saving a final GSD file to check for MIPS.")



def Run(*jobs):
    # set by row; default 1 so the action also runs by hand:
    #   python project.py --action Run <job id>
    processes_per_directory = os.environ.get('ACTION_PROCESSES_PER_DIRECTORY', '1')
    communicator = hoomd.communicator.Communicator()
    Run_implementation(jobs[communicator.partition], communicator)



if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--action', required=True)
    parser.add_argument('directories', nargs='+')
    args = parser.parse_args()

    project = signac.get_project()
    jobs = [project.open_job(id=directory) for directory in args.directories]
    globals()[args.action](*jobs)
