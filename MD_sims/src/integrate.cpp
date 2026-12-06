#include "integrate.hpp"

namespace md {

	// Euler-Maruyama scheme positions:
	void EM_evolve_pos(ParticleData& particles, const Box& box,
                      const SimParams& params) {
	}

	// Euler-Maruyama scheme orientations:
	void EM_evolve_ori(ParticleData& particles, const Box& box,
                      const SimParams& params) {

	}

	void evolve_particles(ParticleData& particles, const Box& box,
                      const SimParams& params) {
    
	EM_evolve_pos(particles, box, params);

	EM_evolve_ori(particles, box, params);
	
	//
	

	}

}  // namespace md
