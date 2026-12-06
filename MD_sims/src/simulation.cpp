#include "simulation.hpp"
#include "forces.hpp"
#include "initialize.hpp"
#include "integrate.hpp"
#include "wca.hpp"

namespace md {

Simulation::Simulation(const SimParams& params)
    : params_(params),
      // square box of side L = sqrt(N / rho)
      box_(params.box_length(), params.box_length()),
      cells_(params.box_length(), params.box_length(),
             wca_cutoff(params.sigma)),
      writer_(params.output_file) {
    initialize(particles_, box_, params_);
}

void Simulation::run() {
    writer_.write(particles_, box_, 0);  // write initial traj

    for (int step = 1; step <= params_.num_timesteps; step++) {
        cells_.build(particles_);
        forces_from_cell_list(particles_, box_, cells_,
                              params_.sigma, params_.epsilon);

        // function not implemented here yet
        evolve_particles(particles_, box_, params_);

        // write traj periodically (specified in params)
        if (step % params_.output_freq == 0) {
            writer_.write(particles_, box_, step);
        }
    }
}

}  // namespace md
