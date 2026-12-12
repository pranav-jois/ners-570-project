#pragma once

#include <vector>

double distance(std::vector<double> &x, std::vector<double> &y);

double tpcf_naive(std::vector<std::vector<double>> &pos,
                  std::vector<double> &bins);