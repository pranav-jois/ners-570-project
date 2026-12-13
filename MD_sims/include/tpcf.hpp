#pragma once

#include <vector>

#include "box.hpp"

    namespace md
{

    double distance(const Box &box, double x1, double y1, double x2, double y2);

    std::vector<double> dist_bins(double r, size_t nbins);

    std::vector<int> tpcf_naive(const std::vector<std::vector<double>> &pos,
                                const std::vector<double> &rbins, const Box &box);
}
