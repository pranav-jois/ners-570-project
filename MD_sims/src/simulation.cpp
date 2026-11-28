#include "simulation.hpp"
#include "initialize.hpp"

#include <vector>

namespace md {

Simulation::Simulation(const SimParams& params) 
    : params_(params), 
      box_(params.Lx, params.Ly) {
    initialize(particles_, box_, params_);
}

void Simulation::run() {
    for (int i = 0; i < params_.num_timesteps; ++i) {
        // TODO: FILL IN BODY OF LOOP
    }
}

}  // namespace md