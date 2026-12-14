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

    void write_tpcf_header(std::ostream &out, const std::vector<double> &rbins);

    void write_tpcf_row(std::ostream &out, int step,
                        const std::vector<double> &xi);
}
