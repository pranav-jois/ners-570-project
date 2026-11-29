#pragma once

#include <fstream>
#include <string>
#include "particles.hpp"
#include "box.hpp"

namespace md {

class WriteTraj {
public:
    explicit WriteTraj(const std::string& filename);
    void write(const ParticleData& particles, const Box& box, int t);

private:
    std::ofstream out_;
};

}  // namespace md
