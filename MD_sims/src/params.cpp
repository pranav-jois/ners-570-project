#include "params.hpp"

#include <fstream>
#include <stdexcept>

namespace md {

namespace {

// helper function which removes leading/traling spaces/tabs
std::string trim(const std::string str) {
    const auto first = str.find_first_not_of(" \t\r");

    // Returns empty string if no non space/tab characters
    if (first == std::string::npos) {
        return "";
    }

    const auto last = str.find_last_not_of(" \t\r");

    return str.substr(first, last-first+1);
}
}  // namespace

SimParams SimParams::from_file(const std::string& path) {
    std::ifstream in(path);
    if (!in) {
        throw std::runtime_error("cannot open parameter file: " + path);
    }

    SimParams params;
    std::string line;
    int line_counter = 0;

    while (std::getline(in, line)) {
        ++line_counter;
        // path to current location in fine for runtime errors
        const std::string where = path + ":" + std::to_string(line_counter);

        const auto hash = line.find('#');
        if (hash != std::string::npos) {
            line.erase(hash);
        }

        if (trim(line).empty()) {
            continue;
        }

        const auto equals = line.find('=');

        if (equals == std::string::npos) {
            throw std::runtime_error(where + ": expected 'key = value'");
        }

        const std::string key = trim(line.substr(0, equals));
        const std::string val = trim(line.substr(equals+1));

        // parse file for acceptible keys
        try {
            if (key == "N") {
                params.N = std::stoi(val);
            } else if (key == "Lx") {
                params.Lx = std::stod(val);
            } else if (key == "Ly") {
                params.Ly = std::stod(val);
            } else if (key == "dt") {
                params.dt = std::stod(val);
            } else if (key == "num_timesteps") {
                params.num_timesteps = std::stoi(val);
            } else if (key == "sigma") {
                params.sigma = std::stod(val);
            } else if (key == "epsilon") {
                params.epsilon = std::stod(val);
            } else if (key == "Pe") {
                params.Pe = std::stod(val);
            } else if (key == "output_freq") {
                params.output_freq = std::stoi(val);
            } else if (key == "output_file") {
                params.output_file = val;
			} else if (key == "seed") {
                params.seed = std::stoul(val);
            } else {
                throw std::runtime_error(where + ": unknown key '" + key +
                                         "'");
            }
        } catch (const std::invalid_argument&) {
            throw std::runtime_error(where + ": '" + key +
                                     "' is not a number: '" + val + "'");
        } catch (const std::out_of_range&) {
            throw std::runtime_error(where + ": '" + key +
                                     "' is out of range: '" + val + "'");
        }
    }

    // reject values that are zero or negative
    if (params.N <= 0) {
        throw std::runtime_error(path + ": N must be positive, got " +
                                 std::to_string(params.N));
    }
    if (params.output_freq <= 0) {
        throw std::runtime_error(path +
                                 ": output_freq must be positive, got " +
                                 std::to_string(params.output_freq));
    }
    if (params.Lx <= 0) {
        throw std::runtime_error(path + ": Lx must be positive, got " +
                                 std::to_string(params.Lx));
    }
    if (params.Ly <= 0) {
        throw std::runtime_error(path + ": Ly must be positive, got " +
                                 std::to_string(params.Ly));
    }
    if (params.dt <= 0) {
        throw std::runtime_error(path + ": dt must be positive, got " +
                                 std::to_string(params.dt));
    }
    if (params.num_timesteps <= 0) {
        throw std::runtime_error(path +
                                 ": num_timesteps must be positive, got " +
                                 std::to_string(params.num_timesteps));
    }
    if (params.sigma <= 0) {
        throw std::runtime_error(path + ": sigma must be positive, got " +
                                 std::to_string(params.sigma));
    }
    if (params.epsilon < 0) {
        throw std::runtime_error(path + ": epsilon cannot be negative, got " +
                                 std::to_string(params.epsilon));
    }
	if (params.Pe < 0) {
        throw std::runtime_error(path + ": Pe cannot be negative, got " +
                                 std::to_string(params.Pe));
    }

    return params;
}

}  // namespace md
