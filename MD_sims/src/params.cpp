#include "params.hpp"

#include <fstream>
#include <iomanip>
#include <ostream>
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
            } else if (key == "rho") {
                params.rho = std::stod(val);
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
            } else if (key == "print_freq") {
                params.print_freq = std::stoi(val);
            } else if (key == "D_r") {
                params.D_r = std::stod(val);
            } else if (key == "gamma") {
                params.gamma = std::stod(val);
            } else if (key == "mass") {
                params.mass = std::stod(val);
            } else if (key == "output_dir") {
                params.output_dir = val;
            } else if (key == "output_name") {
                params.output_name = val;
            } else if (key == "output_formats") {
                try {
                    params.output_formats = parse_format_list(val);
                } catch (const std::invalid_argument& e) {
                    throw std::runtime_error(where + ": " + e.what());
                }
            } else if (key == "output_file") {
                throw std::runtime_error(
                    where + ": 'output_file' was replaced by 'output_name' "
                    "(file name without extension) and 'output_formats' "
                    "(any of: xyz gsd lammps)");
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
    if (params.print_freq < 0) {
        throw std::runtime_error(path +
                                 ": print_freq cannot be negative, got " +
                                 std::to_string(params.print_freq));
    }
    if (params.rho <= 0) {
        throw std::runtime_error(path + ": rho must be positive, got " +
                                 std::to_string(params.rho));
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
    if (params.D_r < 0) {
        throw std::runtime_error(path + ": D_r cannot be negative, got " +
                                 std::to_string(params.D_r));
    }
    if (params.gamma <= 0) {
        throw std::runtime_error(path + ": gamma must be positive, got " +
                                 std::to_string(params.gamma));
    }
    if (params.mass <= 0) {
        throw std::runtime_error(path + ": mass must be positive, got " +
                                 std::to_string(params.mass));
    }
    if (params.output_name.empty() ||
        params.output_name.find('/') != std::string::npos) {
        throw std::runtime_error(path + ": output_name must be a plain file "
                                 "name (no '/'), got '" +
                                 params.output_name + "'");
    }

    return params;
}

void SimParams::print(std::ostream& out) const {
    std::string formats;
    for (const TrajFormat f : output_formats) {
        formats += (formats.empty() ? "" : " ") + format_name(f);
    }
    const auto row = [&out](const char* key, const auto& value,
                            const char* note = "") {
        out << "  " << std::left << std::setw(15) << key << "= " << value
            << note << "\n" << std::right;
    };
    out << "Parameters\n";
    row("N", N);
    row("rho", rho);
    row("sigma", sigma);
    row("epsilon", epsilon);
    row("Pe", Pe);
    row("D_r", D_r);
    row("gamma", gamma);
    row("mass", mass);
    row("dt", dt);
    row("num_timesteps", num_timesteps);
    row("seed", seed);
    row("output_freq", output_freq);
    row("print_freq", print_freq);
    row("output_dir", output_dir);
    row("output_name", output_name);
    row("output_formats", formats);
    out << "Derived\n";
    row("box side L", box_length(), "   (sqrt(N / rho))");
    row("F_a", active_force(), "   (Pe * D_r * gamma * sigma)");
    row("total time", num_timesteps * dt, "   (num_timesteps * dt)");
    out << std::flush;
}

}  // namespace md
