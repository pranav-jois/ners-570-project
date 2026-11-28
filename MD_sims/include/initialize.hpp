#pragma once

#include <cstdint>
#include <string>

// header which has possible options to initialize particle systems. Not sure
// what is a good choice here :(
namespace md {
void initialize(ParticleData& particles, const Box& box, const SimParams& params);
}  // namespace md
