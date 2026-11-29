#include "trajectory_writer.hpp"

#include <stdexcept>

namespace md {

TrajectoryWriter::TrajectoryWriter(const std::string& filename)
    : out_(filename) {
    if (!out_) throw std::runtime_error("cannot open output file: " + filename);
}

void TrajectoryWriter::write(const ParticleData& particles, const Box& box,
                             int step) {
    out_ << "ITEM: TIMESTEP\n";
    out_ << step << '\n';
    out_ << "ITEM: NUMBER OF ATOMS\n";
    out_ << particles.N << '\n';
    out_ << "ITEM: BOX BOUNDS pp pp pp\n";
    out_ << -box.Lx / 2 << " " << box.Lx / 2 << "\n";
    out_ << -box.Ly / 2 << " " << box.Ly / 2 << "\n";
    out_ << "-0.5 0.5\n";
    out_ << "ITEM: ATOMS id type x y z\n";
    for (int i = 0; i < particles.N; i++) {
        out_ << particles.tag[i] << " 1 " << particles.x[i] << " " <<
        particles.y[i] << " " << "0.0\n";
    }

    // flush so a crashed or cancelled run still leaves complete frames
    out_.flush();
}

}  // namespace md
