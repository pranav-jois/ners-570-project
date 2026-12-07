#include "traj_format.hpp"

#include <algorithm>
#include <sstream>
#include <stdexcept>

namespace md {

std::string format_name(TrajFormat format) {
    switch (format) {
        case TrajFormat::xyz:
            return "xyz";
        case TrajFormat::gsd:
            return "gsd";
        case TrajFormat::lammps:
            return "lammps";
    }
    throw std::invalid_argument("format_name: unknown TrajFormat");
}

TrajFormat parse_format(const std::string& name) {
    if (name == "xyz") return TrajFormat::xyz;
    if (name == "gsd") return TrajFormat::gsd;
    if (name == "lammps" || name == "lammpstrj") return TrajFormat::lammps;
    throw std::invalid_argument("unknown output format '" + name +
                                "' (expected xyz, gsd or lammps)");
}

std::vector<TrajFormat> parse_format_list(const std::string& list) {
    std::string spaced = list;
    std::replace(spaced.begin(), spaced.end(), ',', ' ');

    std::istringstream in(spaced);
    std::vector<TrajFormat> formats;
    std::string word;
    while (in >> word) {
        const TrajFormat f = parse_format(word);
        if (std::find(formats.begin(), formats.end(), f) != formats.end()) {
            throw std::invalid_argument("output format '" + word +
                                        "' is listed twice");
        }
        formats.push_back(f);
    }
    if (formats.empty()) {
        throw std::invalid_argument("no output formats given");
    }
    return formats;
}

}  // namespace md
