#include <cmath>
#include <random>
#include <omp.h>

#include "integrate.hpp"

namespace md {

namespace {

// Euler-Maruyama position step:
void EM_evolve_pos(ParticleData& particles, const Box& box,
                   const SimParams& params) {

	const double dt_over_gamma = params.dt / params.gamma;

#pragma omp parallel for
    for (int i = 0; i < particles.N; i++) {

		particles.x[i] += dt_over_gamma * (particles.fx_wca[i] + particles.fax[i]);
        particles.y[i] += dt_over_gamma * (particles.fy_wca[i] + particles.fay[i]);
        box.wrap(particles.x[i], particles.y[i]);

	}

}

// Euler-Maruyama orientation step:
void EM_evolve_ori(ParticleData& particles, const SimParams& params,
                   std::mt19937_64& rng) {

	std::normal_distribution<double> zeta(0.0, 1.0);
    const double noise_amp = std::sqrt(2.0 * params.D_r * params.dt);

    // something about parallelizing this loop actually makes the code run slower
    // #pragma omp parallel for
    for (int i = 0; i < particles.N; i++) {
        particles.theta[i] += noise_amp * zeta(rng);
    }

}

}  // namespace

void evolve_particles(ParticleData& particles, const Box& box,
                      const SimParams& params, std::mt19937_64& rng) {

    EM_evolve_pos(particles, box, params);
    EM_evolve_ori(particles, params, rng);

}

}  // namespace md
