#pragma once

#include <fstream>
#include <string>
#include "particles.hpp"
#include "box.hpp"

namespace md {

class TrajectoryWriter {
public:
    explicit TrajectoryWriter(const std::string& filename);
    void write(const ParticleData& particles, const Box& box,
               int step);

private:
    std::ofstream out_;
};

}  // namespace md
