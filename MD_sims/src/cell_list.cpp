#include "cell_list.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace md {
    
CellList::CellList(double Lx_, double Ly_, double cutoff_) {
    Lx = Lx_;
    Ly = Ly_;
    cutoff = cutoff_;
    nx = static_cast<int>(std::floor(Lx_ / cutoff_));
    ny = static_cast<int>(std::floor(Ly_ / cutoff_));

    if (nx < 3 || ny < 3) {
        throw std::invalid_argument(
            "box too small for cell list: need at least 3 cells per side");
    }
}

// csr-style cell list build
void CellList::build(const ParticleData& particles) {
    const int n_cells = nx*ny;
    const double cells_per_x = nx/Lx;
    const double cells_per_y = ny/Ly;
    int cx, cy;

    indices.assign(particles.N, 0);
    pointers.assign(n_cells + 1, 0);
    particle_cell.assign(particles.N, 0);
    local_cell_index.assign(n_cells, 0);

    // first figure out cell each particle lives in
    for (int i = 0; i < particles.N; i++) {
        cx = static_cast<int>((particles.x[i] + 0.5*Lx) * cells_per_x);
        cy = static_cast<int>((particles.y[i] + 0.5*Ly) * cells_per_y);

        // roundoff can give nx (or ny) for a particle just below +L/2
        cx = std::min(cx, nx - 1);
        cy = std::min(cy, ny - 1);
        particle_cell[i] = cx + nx*cy;
        ++pointers[particle_cell[i]+1];
    }

    // make the pointers array a cumulative sum
    for (int i = 0; i < n_cells; i++) {
        pointers[i + 1] += pointers[i];
    }

    // fill in indices array
    for (int i = 0; i < particles.N; i++) {
        int cell = particle_cell[i];
        indices[pointers[cell] + local_cell_index[cell]] = i;
        ++local_cell_index[cell];
    }
}
}  // namespace md
