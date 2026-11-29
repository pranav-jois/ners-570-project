#pragma once

#include <cmath>
#include <stdexcept>
#include <vector>

#include "box.hpp"
#include "particles.hpp"


namespace md {

struct CellList {
    std::vector<int> indices;
    std::vector<int> pointers;

    // helpers which prevent reallocation after every step
    std::vector<int> particle_cell;
    std::vector<int> local_cell_index;

    int nx, ny;
    double Lx, Ly, cutoff;

    CellList(double Lx_, double Ly_, double cutoff_);
    void build(const ParticleData& particles);
};

}  // namespace md
