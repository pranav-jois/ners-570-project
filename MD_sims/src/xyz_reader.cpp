#include <cstddef>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "xyz_reader.hpp"

namespace md {

    namespace {

        std::string quoted_value(const std::string &line, const std::string &key)
        {
            std::string start_text = key + "=\"";
            size_t start = line.find(start_text);
            if (start == std::string::npos) {
                throw std::runtime_error("xyz: comment line has no " + key +
                                         "=\"...\" field: " + line);
            }
            start += start_text.size();

            size_t end = line.find('"', start);
            if (end == std::string::npos) {
                throw std::runtime_error("xyz: unterminated " + key +
                                         " field: " + line);
            }
            return line.substr(start, end - start);
        }

        // Box from Lattice="Lx 0 0 0 Ly 0 0 0 1": Lx is entry 0, Ly is entry 4.
        Box parse_box(const std::string &comment)
        {
            std::string lattice = quoted_value(comment, "Lattice");
            std::istringstream in(lattice);

            std::vector<double> a(9);
            for (size_t k = 0; k < 9; k++) {
                in >> a[k];
            }
            if (in.fail()) {
                throw std::runtime_error("xyz: Lattice needs 9 numbers: " +
                                         lattice);
            }
            return Box(a[0], a[4]);
        }

        int parse_step(const std::string &comment)
        {
            std::string key = "Timestep=";
            size_t start = comment.find(key);
            if (start == std::string::npos) {
                throw std::runtime_error("xyz: comment line has no Timestep=: " +
                                         comment);
            }
            std::istringstream in(comment.substr(start + key.size()));

            int step = 0;
            in >> step;
            if (in.fail()) {
                throw std::runtime_error("xyz: bad Timestep value: " + comment);
            }
            return step;
        }
    }

    bool read_xyz_frame(std::istream &in, XyzFrame &frame)
    {
        std::string line;
        if (!std::getline(in, line)) {
            return false;
        }

        std::istringstream count_in(line);
        long n = 0;
        count_in >> n;
        if (count_in.fail() || n < 0) {
            throw std::runtime_error("xyz: expected the particle count, got: " +
                                     line);
        }
        size_t N = static_cast<size_t>(n);

        std::string comment;
        if (!std::getline(in, comment)) {
            throw std::runtime_error("xyz: file ends before the comment line");
        }
        Box box = parse_box(comment);
        int step = parse_step(comment);

        std::vector<std::vector<double>> pos(2, std::vector<double>(N));
        for (size_t i = 0; i < N; i++) {
            if (!std::getline(in, line)) {
                throw std::runtime_error("xyz: file ends after " +
                                         std::to_string(i) + " of " +
                                         std::to_string(N) + " particles");
            }
            std::istringstream atom(line);
            std::string species;
            double x = 0.0;
            double y = 0.0;
            double z = 0.0;
            atom >> species >> x >> y >> z;
            if (atom.fail()) {
                throw std::runtime_error("xyz: bad particle line " +
                                         std::to_string(i) + ": " + line);
            }
            pos[0][i] = x;
            pos[1][i] = y;
        }

        frame.step = step;
        frame.box = box;
        frame.pos = pos;
        return true;
    }
}
