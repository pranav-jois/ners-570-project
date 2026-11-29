#pragma once

#include "box.hpp"
#include "cell_list.hpp"
#include "particles.hpp"


namespace md {

void forces_from_cell_list(ParticleData& particles, const Box& box,
                           const CellList& cells, double sigma,
                           double epsilon);

void forces_naive(ParticleData& particles, const Box& box,
                  double sigma, double epsilon);

}  // namespace md
