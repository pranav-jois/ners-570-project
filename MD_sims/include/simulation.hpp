#pragma once

#include <vector>
#include "params.hpp"
#include "particles.hpp"
#include "box.hpp"
#include "wca.hpp"


namespace md {

class Simulation {

public: 
    explicit Simulation(const SimParams& params);
    void run();

    // Helper 'current state' functions
    const ParticleData& get_particles() const {
        return particles_;
    }
    const Box& get_box() const {
        return box_;
    }

private:
    SimParams params_;
    Box box_;
    ParticleData particles_;
};

}  // namespace md