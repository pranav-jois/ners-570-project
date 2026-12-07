#include "simulation.hpp"

#include <chrono>
#include <iomanip>
#include <ostream>
#include "forces.hpp"
#include "initialize.hpp"
#include "integrate.hpp"
#include "wca.hpp"

namespace md {

namespace {
WriterOptions writer_options(const SimParams& params) {
    WriterOptions o;
    o.output_dir = params.output_dir;
    o.name = params.output_name;
    o.formats = params.output_formats;
    o.mass = params.mass;
    o.diameter = params.sigma;
    o.dt = params.dt;
    return o;
}
}  // namespace

Simulation::Simulation(const SimParams& params)
    : params_(params),
      // square box of side L = sqrt(N / rho)
      box_(params.box_length(), params.box_length()),
      cells_(params.box_length(), params.box_length(),
             wca_cutoff(params.sigma)),
      writer_(writer_options(params)) {
    initialize(particles_, box_, params_);

    // initialize() seeds its own engine with params.seed; mix in a second
    // value so the noise stream is not a copy of the initial angle stream
    std::seed_seq seq{params_.seed, 1ul};
    rng_.seed(seq);
}

void Simulation::compute_forces() {
    cells_.build(particles_);
    forces_from_cell_list(particles_, box_, cells_,
                          params_.sigma, params_.epsilon);
    active_forces(particles_, params_.active_force());
    overdamped_velocities(particles_, params_.gamma);
}

void Simulation::write_frame(int step) {
    // e.g. writer_.write(particles_, box_, step, TrajFormat::gsd);
    for (const TrajFormat format : params_.output_formats) {
        writer_.write(particles_, box_, step, format);
    }
}

// Forces are always computed for the positions about to be written or
// integrated, so every frame on disk is self-consistent (forces, energies
// and velocities belong to the positions in the same frame).
void Simulation::run(std::ostream* log) {
    using clock = std::chrono::steady_clock;
    const auto start = clock::now();
    const int total = params_.num_timesteps;
    const int width = static_cast<int>(std::to_string(total).size());

    if (log) {
        params_.print(*log);
        *log << "Running " << total << " steps\n" << std::flush;
    }

    compute_forces();
    write_frame(0);  // write initial traj

    for (int step = 1; step <= params_.num_timesteps; step++) {
        // Euler-Maruyama step using the forces at the current positions
        // (fx_wca/fy_wca = WCA, fax/fay = active; vx/vy = their sum/gamma)
        evolve_particles(particles_, box_, params_, rng_);

        // forces at the new positions: used to write this step and to
        // integrate the next one
        compute_forces();

        // write traj periodically (specified in params)
        if (step % params_.output_freq == 0) {
            write_frame(step);
        }

        // progress line every print_freq steps (and at the last step)
        if (log && params_.print_freq > 0 &&
            (step % params_.print_freq == 0 || step == total)) {
            const double elapsed =
                std::chrono::duration<double>(clock::now() - start).count();
            *log << "step " << std::right << std::setw(width) << step << "/" << total
                 << "  (" << std::fixed << std::setprecision(1)
                 << std::setw(5) << 100.0 * step / total << "%)"
                 << "  t = " << std::setprecision(3) << step * params_.dt
                 << "  elapsed " << std::setprecision(1) << elapsed << " s"
                 << std::defaultfloat << std::endl;   // endl: flush now
        }
    }

    if (log) {
        const double elapsed =
            std::chrono::duration<double>(clock::now() - start).count();
        *log << "Done: " << total << " steps in " << std::fixed
             << std::setprecision(1) << elapsed << " s" << std::defaultfloat
             << std::endl;
    }
}

}  // namespace md
