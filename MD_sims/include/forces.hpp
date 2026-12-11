#pragma once

#include "box.hpp"
#include "cell_list.hpp"
#include "particles.hpp"


namespace md {

// Both WCA routines fill particles.fx_wca/fy_wca (pair force), particles.energy
// (half of each pair energy) and particles.virial (half of each r_ij . F_ij).
void forces_from_cell_list(ParticleData& particles, const Box& box,
                           const CellList& cells, double sigma,
                           double epsilon);

void forces_naive(ParticleData& particles, const Box& box,
                  double sigma, double epsilon);

// Active (self-propulsion) force F_a * (cos theta, sin theta) into fax/fay.
void active_forces(ParticleData& particles, double active_force);

// Overdamped velocity v = (F_wca + F_active) / gamma into vx/vy. Uses the
// forces already stored, so call it after the two routines above.
void overdamped_velocities(ParticleData& particles, double gamma);

}  // namespace md
