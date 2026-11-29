#pragma once

#include "box.hpp"
#include "cell_list.hpp"
#include "params.hpp"
#include "particles.hpp"
#include "trajectory_writer.hpp"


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
    CellList cells_;
    TrajectoryWriter writer_;
};

}  // namespace md
