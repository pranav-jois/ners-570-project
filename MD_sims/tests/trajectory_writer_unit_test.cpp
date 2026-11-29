// Unit tests for md::TrajectoryWriter: frames are written in the LAMMPS dump
// format and can be read back. Returns non-zero on failure so CTest reports
// it.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "box.hpp"
#include "particles.hpp"
#include "trajectory_writer.hpp"

static int failures = 0;

static void check(bool ok, const std::string& what) {
    if (!ok) {
        std::cerr << "FAILED: " << what << "\n";
        ++failures;
    }
}

// The writer uses the default 6 significant digits.
static bool near(double a, double b) {
    return std::abs(a - b) <= 1e-5 * std::max(1.0, std::abs(b));
}

struct Frame {
    int step = 0;
    int n = 0;
    double xlo = 0, xhi = 0, ylo = 0, yhi = 0, zlo = 0, zhi = 0;
    std::vector<int> id, type;
    std::vector<double> x, y, z;
};

// Read a LAMMPS dump file. Sets `ok` to false if any line is not where the
// format says it should be.
static std::vector<Frame> read_frames(const std::string& path, bool& ok) {
    std::ifstream in(path);
    std::vector<Frame> frames;
    std::string line;
    ok = true;

    while (std::getline(in, line)) {
        Frame f;
        std::string bounds_line, atoms_line, n_line;
        ok = ok && line == "ITEM: TIMESTEP";
        in >> f.step;
        in.ignore();
        std::getline(in, n_line);
        ok = ok && n_line == "ITEM: NUMBER OF ATOMS";
        in >> f.n;
        in.ignore();
        std::getline(in, bounds_line);
        ok = ok && bounds_line == "ITEM: BOX BOUNDS pp pp pp";
        in >> f.xlo >> f.xhi >> f.ylo >> f.yhi >> f.zlo >> f.zhi;
        in.ignore();
        std::getline(in, atoms_line);
        ok = ok && atoms_line == "ITEM: ATOMS id type x y z";

        for (int i = 0; i < f.n; i++) {
            int id = 0, type = 0;
            double x = 0, y = 0, z = 0;
            in >> id >> type >> x >> y >> z;
            f.id.push_back(id);
            f.type.push_back(type);
            f.x.push_back(x);
            f.y.push_back(y);
            f.z.push_back(z);
        }
        in.ignore();
        ok = ok && !in.fail();
        frames.push_back(f);
    }
    return frames;
}

// Three particles whose tags are not in array order, to check that the
// written id is the tag rather than the array index.
static md::ParticleData three_particles() {
    md::ParticleData p;
    p.resize(3);
    p.x = {-32.15, 0.5, 33.7};
    p.y = {-9.99, 0.0, 5.5};
    p.tag = {7, 3, 5};
    return p;
}

static void test_one_frame() {
    const std::string path = "traj_test_one.lammpstrj";
    const md::Box box(67.42, 20.0);
    const md::ParticleData p = three_particles();
    {
        md::TrajectoryWriter writer(path);
        writer.write(p, box, 1000);
    }

    bool ok = false;
    const std::vector<Frame> frames = read_frames(path, ok);
    check(ok, "one frame: file follows the LAMMPS dump format");
    check(frames.size() == 1, "one frame: exactly one frame written");
    if (frames.size() != 1) {
        return;
    }

    const Frame& f = frames[0];
    check(f.step == 1000, "one frame: timestep is written");
    check(f.n == 3, "one frame: number of atoms is written");
    check(near(f.xlo, -33.71) && near(f.xhi, 33.71),
          "one frame: x bounds are -Lx/2 and Lx/2");
    check(near(f.ylo, -10.0) && near(f.yhi, 10.0),
          "one frame: y bounds are -Ly/2 and Ly/2");
    check(f.zlo < 0.0 && f.zhi > 0.0, "one frame: z bounds contain z = 0");

    for (int i = 0; i < 3 && i < static_cast<int>(f.id.size()); i++) {
        const std::string which = " (particle " + std::to_string(i) + ")";
        check(f.id[i] == p.tag[i], "one frame: id is the tag" + which);
        check(f.type[i] == 1, "one frame: type is 1" + which);
        check(near(f.x[i], p.x[i]) && near(f.y[i], p.y[i]),
              "one frame: position is written" + which);
        check(f.z[i] == 0.0, "one frame: z is 0" + which);
    }
    std::remove(path.c_str());
}

static void test_several_frames() {
    const std::string path = "traj_test_several.lammpstrj";
    const md::Box box(10.0, 10.0);
    md::ParticleData p = three_particles();
    p.x = {-4.0, 0.0, 4.0};
    p.y = {0.0, 0.0, 0.0};
    {
        md::TrajectoryWriter writer(path);
        writer.write(p, box, 0);
        p.x[1] = 1.5;
        writer.write(p, box, 5);
        p.x[1] = 3.0;
        writer.write(p, box, 10);
    }

    bool ok = false;
    const std::vector<Frame> frames = read_frames(path, ok);
    check(ok, "several frames: file follows the LAMMPS dump format");
    check(frames.size() == 3, "several frames: three frames written");
    if (frames.size() != 3) {
        return;
    }
    check(frames[0].step == 0 && frames[1].step == 5 && frames[2].step == 10,
          "several frames: timesteps 0, 5, 10 in order");
    check(near(frames[0].x[1], 0.0) && near(frames[1].x[1], 1.5) &&
              near(frames[2].x[1], 3.0),
          "several frames: each frame has the positions at that time");
    std::remove(path.c_str());
}

// Each frame must be on disk as soon as write() returns, so a run that
// crashes or is cancelled still leaves complete frames.
static void test_flush() {
    const std::string path = "traj_test_flush.lammpstrj";
    const md::Box box(10.0, 10.0);
    const md::ParticleData p = three_particles();

    md::TrajectoryWriter writer(path);
    writer.write(p, box, 0);

    bool ok = false;
    const std::vector<Frame> frames = read_frames(path, ok);
    check(ok && frames.size() == 1,
          "flush: frame is complete on disk while the writer is still open");
    std::remove(path.c_str());
}

// A new writer starts a fresh file instead of adding to an old one.
static void test_new_file_each_run() {
    const std::string path = "traj_test_rerun.lammpstrj";
    const md::Box box(10.0, 10.0);
    const md::ParticleData p = three_particles();
    {
        md::TrajectoryWriter first(path);
        first.write(p, box, 0);
        first.write(p, box, 1);
    }
    {
        md::TrajectoryWriter second(path);
        second.write(p, box, 0);
    }

    bool ok = false;
    const std::vector<Frame> frames = read_frames(path, ok);
    check(frames.size() == 1, "new run: old frames are replaced");
    std::remove(path.c_str());
}

static void test_zero_particles() {
    const std::string path = "traj_test_empty.lammpstrj";
    {
        md::TrajectoryWriter writer(path);
        writer.write(md::ParticleData(), md::Box(10.0, 10.0), 0);
    }

    bool ok = false;
    const std::vector<Frame> frames = read_frames(path, ok);
    check(ok && frames.size() == 1 && frames[0].n == 0,
          "zero particles: a valid frame with 0 atoms");
    std::remove(path.c_str());
}

static void test_bad_path() {
    bool threw = false;
    try {
        md::TrajectoryWriter writer("no_such_directory/traj.lammpstrj");
    } catch (const std::runtime_error&) {
        threw = true;
    }
    check(threw, "bad path: constructor throws");
}

int main() {
    test_one_frame();
    test_several_frames();
    test_flush();
    test_new_file_each_run();
    test_zero_particles();
    test_bad_path();

    if (failures == 0) std::cout << "All trajectory writer tests passed.\n";
    return failures == 0 ? 0 : 1;
}
