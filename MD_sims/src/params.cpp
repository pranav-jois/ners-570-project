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

        // Parse file for acceptible keys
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
        } else {
            throw std::runtime_error(where + ": unknown key '" + key + "'");
        }
    }

    return params;
}   

} // namespace md
