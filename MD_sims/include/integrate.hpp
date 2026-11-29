#pragma once

#include "box.hpp"
#include "params.hpp"
#include "particles.hpp"

namespace md {

void evolve_particles(ParticleData& particles, const Box& box, 
                      const SimParams& params);

}  // namespace md
