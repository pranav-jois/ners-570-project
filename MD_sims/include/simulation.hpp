#pragma once

#include <iosfwd>
#include <random>

#include "box.hpp"
#include "cell_list.hpp"
#include "params.hpp"
#include "particles.hpp"
#include "trajectory_writer.hpp"


namespace md {

class Simulation {

public:
    explicit Simulation(const SimParams& params);
    // Run every timestep. With a log stream: print the parameters first,
    // then "step <step>/<num_timesteps>" every print_freq steps.
    void run(std::ostream* log = nullptr);

    // Fill every per-particle force/energy/velocity array for the current
    // positions: cell list -> WCA -> active force -> overdamped velocity.
    void compute_forces();

    // Write the current state in every format listed in params.output_formats
    void write_frame(int step);

    // Helper 'current state' functions
    const ParticleData& get_particles() const {
        return particles_;
    }
    const Box& get_box() const {
        return box_;
    }
    const TrajectoryWriter& get_writer() const {
        return writer_;
    }

private:
    SimParams params_;
    Box box_;
    ParticleData particles_;
    CellList cells_;
    TrajectoryWriter writer_;
	std::mt19937_64 rng_;
};

}  // namespace md
