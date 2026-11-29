#pragma once

#include "particles.hpp"
#include "params.hpp"

namespace md {

void evolve_particles(ParticleData& particles, SimParams& params);

}
