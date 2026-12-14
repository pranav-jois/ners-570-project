#pragma once

#include <istream>
#include <vector>

#include "box.hpp"

namespace md
{

    // One frame of an XYZ trajectory as written by TrajectoryWriter.
    struct XyzFrame
    {
        int step = 0;
        Box box;
        std::vector<std::vector<double>> pos; // {x, y}, the layout pair_counts takes
    };

    // Reads the next frame from the stream into frame.
    //
    // Expects the layout TrajectoryWriter::write_xyz produces:
    //   N
    //   Lattice="Lx 0 0 0 Ly 0 0 0 1" ... Timestep=<step>
    //   A x y z        (N lines)
    //
    // Returns false at a clean end of file (nothing left to read). Throws
    // std::runtime_error on a malformed frame; frame is left unchanged then.
    bool read_xyz_frame(std::istream &in, XyzFrame &frame);
}
