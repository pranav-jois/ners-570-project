#pragma once

// Readers for the text trajectory formats, used by the tests. Each sets `ok`
// to false if the file does not follow its format.

#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace texttest {

// ---------------------------------------------------------------- LAMMPS
struct LammpsFrame {
    long step = 0;
    int n = 0;
    double xlo = 0, xhi = 0, ylo = 0, yhi = 0, zlo = 0, zhi = 0;
    std::vector<std::string> columns;
    // rows[i][column] for every atom line
    std::vector<std::map<std::string, double>> rows;
};

inline std::vector<LammpsFrame> read_lammps(const std::string& path,
                                            bool& ok) {
    std::ifstream in(path);
    std::vector<LammpsFrame> frames;
    std::string line;
    ok = static_cast<bool>(in);

    while (std::getline(in, line)) {
        LammpsFrame f;
        ok = ok && line == "ITEM: TIMESTEP";
        std::getline(in, line);
        f.step = std::stol(line);
        std::getline(in, line);
        ok = ok && line == "ITEM: NUMBER OF ATOMS";
        std::getline(in, line);
        f.n = std::stoi(line);
        std::getline(in, line);
        ok = ok && line == "ITEM: BOX BOUNDS pp pp pp";
        in >> f.xlo >> f.xhi >> f.ylo >> f.yhi >> f.zlo >> f.zhi;
        in.ignore();
        std::getline(in, line);
        const std::string prefix = "ITEM: ATOMS ";
        ok = ok && line.rfind(prefix, 0) == 0;
        std::istringstream cols(line.substr(prefix.size()));
        std::string c;
        while (cols >> c) f.columns.push_back(c);

        for (int i = 0; i < f.n; i++) {
            std::getline(in, line);
            std::istringstream vals(line);
            std::map<std::string, double> row;
            double v = 0;
            std::size_t k = 0;
            while (vals >> v) {
                if (k < f.columns.size()) row[f.columns[k]] = v;
                ++k;
            }
            ok = ok && k == f.columns.size();
            f.rows.push_back(row);
        }
        ok = ok && !in.fail();
        frames.push_back(f);
    }
    return frames;
}

// ---------------------------------------------------------------- XYZ
struct XyzFrame {
    int n = 0;
    std::string comment;
    std::vector<std::string> species;
    std::vector<double> x, y, z;
    bool four_columns = true;  // every atom line is exactly "S x y z"
};

inline std::vector<XyzFrame> read_xyz(const std::string& path, bool& ok) {
    std::ifstream in(path);
    std::vector<XyzFrame> frames;
    std::string line;
    ok = static_cast<bool>(in);

    while (std::getline(in, line)) {
        XyzFrame f;
        f.n = std::stoi(line);
        std::getline(in, f.comment);
        for (int i = 0; i < f.n; i++) {
            std::getline(in, line);
            std::istringstream s(line);
            std::string sp, extra;
            double x = 0, y = 0, z = 0;
            s >> sp >> x >> y >> z;
            ok = ok && !s.fail();
            if (s >> extra) f.four_columns = false;
            f.species.push_back(sp);
            f.x.push_back(x);
            f.y.push_back(y);
            f.z.push_back(z);
        }
        ok = ok && !in.fail();
        frames.push_back(f);
    }
    return frames;
}

// ---------------------------------------------------------------- thermo
// Rows of "name -> value" using the "# a b c" header line for the names.
inline std::vector<std::map<std::string, double>> read_thermo(
    const std::string& path, bool& ok) {
    std::ifstream in(path);
    std::vector<std::map<std::string, double>> rows;
    std::string line;
    std::vector<std::string> names;
    ok = static_cast<bool>(in) && static_cast<bool>(std::getline(in, line)) &&
         line.rfind("# ", 0) == 0;
    if (!ok) return rows;
    std::istringstream h(line.substr(2));
    std::string name;
    while (h >> name) names.push_back(name);

    while (std::getline(in, line)) {
        std::istringstream s(line);
        std::map<std::string, double> row;
        double v = 0;
        std::size_t k = 0;
        while (s >> v) {
            if (k < names.size()) row[names[k]] = v;
            ++k;
        }
        ok = ok && k == names.size();
        rows.push_back(row);
    }
    return rows;
}

}  // namespace texttest
