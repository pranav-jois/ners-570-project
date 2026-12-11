#include "observables.hpp"

#include <cmath>

namespace md {

Thermo compute_thermo(const ParticleData& particles, const Box& box,
                      double mass) {
    Thermo t;
    double nx = 0.0, ny = 0.0, virial = 0.0;

    for (int i = 0; i < particles.N; i++) {
        const double v2 = particles.vx[i] * particles.vx[i] +
                          particles.vy[i] * particles.vy[i];
        t.potential_energy += particles.energy[i];
        t.kinetic_energy += 0.5 * mass * v2;
        t.px += mass * particles.vx[i];
        t.py += mass * particles.vy[i];
        t.net_wca_fx += particles.fx_wca[i];
        t.net_wca_fy += particles.fy_wca[i];
        t.net_fx += particles.fx_wca[i] + particles.fax[i];
        t.net_fy += particles.fy_wca[i] + particles.fay[i];
        t.mean_active_force += std::hypot(particles.fax[i], particles.fay[i]);
        nx += std::cos(particles.theta[i]);
        ny += std::sin(particles.theta[i]);
        virial += particles.virial[i];
    }

    t.total_energy = t.potential_energy + t.kinetic_energy;
    if (particles.N > 0) {
        t.mean_active_force /= particles.N;
        t.polar_order = std::hypot(nx, ny) / particles.N;
    }
    if (box.area() > 0.0) {
        t.virial_pressure = virial / (2.0 * box.area());
    }
    return t;
}

}  // namespace md
