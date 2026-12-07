#pragma once

#include "box.hpp"
#include "particles.hpp"

namespace md {

// Moment of inertia of a uniform disk of the given mass and diameter about
// the axis normal to the plane: I = m (d/2)^2 / 2 = m d^2 / 8.
inline double disk_moment_of_inertia(double mass, double diameter) {
    return mass * diameter * diameter / 8.0;
}

// Whole-system quantities for one frame. Computed from the per-particle
// arrays, so call after forces, active forces and velocities are filled in.
struct Thermo {
    double potential_energy = 0.0;  // sum of WCA energy
    double kinetic_energy = 0.0;    // sum of 1/2 m v^2
    double total_energy = 0.0;      // potential + kinetic
    double px = 0.0, py = 0.0;      // total linear momentum
    double net_wca_fx = 0.0;        // sum of WCA forces (Newton's 3rd law:
    double net_wca_fy = 0.0;        //   should be ~0)
    double net_fx = 0.0;            // sum of total (WCA + active) forces
    double net_fy = 0.0;
    double mean_active_force = 0.0; // mean |F_active| (should equal F_a)
    double polar_order = 0.0;       // |sum_i n_i| / N, 0 = isotropic, 1 = aligned
    double virial_pressure = 0.0;   // pair (WCA) pressure in 2D: W / (2 A)
};

Thermo compute_thermo(const ParticleData& particles, const Box& box,
                      double mass);

}  // namespace md
