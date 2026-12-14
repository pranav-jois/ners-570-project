#pragma once

#include <ostream>
#include <vector>

#include "box.hpp"

    namespace md
{

    double distance(const Box &box, double x1, double y1, double x2, double y2);

    std::vector<double> dist_bins(double r, size_t nbins);

    std::vector<int> pair_counts(const std::vector<std::vector<double>> &pos,
                                const std::vector<double> &rbins, const Box &box);

    // xi(r) = DD / RR - 1 per bin, from the counts of pair_counts.
    // RR = N (N - 1) pi (r2^2 - r1^2) / area is exact in a periodic box.
    // Requires N >= 2, otherwise RR is zero.
    std::vector<double> tpcf(const std::vector<int> &counts,
                             const std::vector<double> &rbins,
                             size_t N, const Box &box);

    // tpcf.txt, the format examples/tpcf.py writes: a header line with the
    // bin centres, then one line per frame, "step xi(r_1) ... xi(r_n)".
    //   # step  xi at r = 1.2000 1.5000 ...
    //   0 0.123456 -0.250000 ...
    // Write the header once, then one row per frame.
    void write_tpcf_header(std::ostream &out, const std::vector<double> &rbins);

    void write_tpcf_row(std::ostream &out, int step,
                        const std::vector<double> &xi);
}
