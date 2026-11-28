#pragma once

#include <cstdint>
#include <string>

// header which has possible options to initialize a lattice
namespace md {
void initialize(ParticleData& particles, const Box& box, const SimParams& params);
}  // namespace md