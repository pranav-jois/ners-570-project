#pragma once

#include "box.hpp"
#include "cell_list.hpp"
#include "particles.hpp"
#include "wca.hpp"


namespace md {

void forces_from_cell_list(ParticleData& particles, Box& box, CellList& cells,
                           double sigma, double epsilon);

void forces_naive(ParticleData& particles, Box& box,
                  double sigma, double epsilon);

}  // namespace md
