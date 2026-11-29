#include "simulation.hpp"
#include "initialize.hpp"
#include "forces.hpp"
#include "cell_list.hpp"
#include "integrate.hpp"


#include <vector>

namespace md {

Simulation::Simulation(const SimParams& params)
    : params_(params),
      box_(params.Lx, params.Ly),
      cells_(params.Lx, params.Ly, wca_cutoff(params.sigma)) {
    initialize(particles_, box_, params_);
}

void Simulation::run() {
    for (int i = 0; i < params_.num_timesteps; i++) {
        cells_.build(particles_);
        forces_from_cell_list(particles_, box_, cells_,
                              params_.sigma, params_.epsilon);

        // function not implemented here yet
        evolve_particles(particles_, params_);
    }
}

}  // namespace md
