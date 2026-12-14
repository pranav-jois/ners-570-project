// Unit tests for md::TrajectoryWriter: each format lands in its own folder,
// follows its file format, and holds the values it was given. The GSD file is
// checked with the same validation rules the official gsd library applies.
// Returns non-zero on failure so CTest reports it.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "box.hpp"
#include "gsd_test_reader.hpp"
#include "observables.hpp"
#include "particles.hpp"
#include "text_test_readers.hpp"
#include "trajectory_writer.hpp"

namespace fs = std::filesystem;
using md::TrajFormat;

static int failures = 0;

static void check(bool ok, const std::string& what) {
    if (!ok) {
        std::cerr << "FAILED: " << what << "\n";
        ++failures;
    }
}

// text formats use 10 significant digits
static bool near(double a, double b, double rel = 1e-8) {
    return std::abs(a - b) <= rel * std::max(1.0, std::abs(b));
}

// GSD schema fields are float32
static bool near_f(double a, double b) { return near(a, b, 1e-6); }

static std::string fresh_dir(const std::string& name) {
    fs::remove_all(name);
    fs::create_directories(name);
    return name;
}

static md::WriterOptions options(const std::string& dir,
                                 std::vector<TrajFormat> formats = {
                                     TrajFormat::xyz, TrajFormat::gsd,
                                     TrajFormat::lammps}) {
    md::WriterOptions o;
    o.output_dir = dir;
    o.name = "traj";
    o.formats = formats;
    o.mass = 2.0;
    o.diameter = 1.5;
    o.dt = 0.01;
    return o;
}

// Three particles whose tags are not in array order, to check that the
// LAMMPS id is the tag and that xyz/gsd rows are in tag order. All the
// diagnostic arrays get distinct values so mix-ups show.
static md::ParticleData three_particles() {
    md::ParticleData p;
    p.resize(3);
    p.x = {-32.15, 0.5, 33.7};
    p.y = {-9.99, 0.0, 5.5};
    p.theta = {0.3, -2.0, 3.0};
    p.fx_wca = {1.0, -2.0, 1.0};
    p.fy_wca = {0.5, 0.25, -0.75};
    for (int i = 0; i < 3; i++) {
        p.fax[i] = 7.0 * std::cos(p.theta[i]);
        p.fay[i] = 7.0 * std::sin(p.theta[i]);
        p.vx[i] = (p.fx_wca[i] + p.fax[i]) / 3.0;
        p.vy[i] = (p.fy_wca[i] + p.fay[i]) / 3.0;
    }
    p.energy = {0.1, 0.2, 0.3};
    p.virial = {1.1, 1.2, 1.3};
    p.tag = {7, 3, 5};
    return p;
}

// array index of each row when sorted by tag: tags {7,3,5} -> {1, 2, 0}
static const int kTagOrder[3] = {1, 2, 0};

static void test_folders_and_paths() {
    const std::string dir = fresh_dir("writer_test_folders");
    {
        md::TrajectoryWriter w(options(dir));
        check(w.path(TrajFormat::xyz) == dir + "/xyz/traj.xyz",
              "paths: xyz file in xyz/");
        check(w.path(TrajFormat::gsd) == dir + "/gsd/traj.gsd",
              "paths: gsd file in gsd/");
        check(w.path(TrajFormat::lammps) == dir + "/lammps/traj.lammpstrj",
              "paths: lammps file in lammps/");
        check(w.thermo_path() == dir + "/lammps/traj.thermo",
              "paths: thermo file next to the lammps dump");
        for (TrajFormat f :
             {TrajFormat::xyz, TrajFormat::gsd, TrajFormat::lammps}) {
            check(fs::exists(w.path(f)),
                  "folders: file created for " + md::format_name(f));
        }
    }
    fs::remove_all(dir);

    // only the requested formats get a folder
    const std::string dir2 = fresh_dir("writer_test_only_xyz");
    {
        md::TrajectoryWriter w(options(dir2, {TrajFormat::xyz}));
        check(fs::exists(dir2 + "/xyz/traj.xyz"), "only xyz: xyz written");
        check(!fs::exists(dir2 + "/gsd") && !fs::exists(dir2 + "/lammps"),
              "only xyz: no gsd/ or lammps/ folder");
        bool threw = false;
        try {
            w.write(three_particles(), md::Box(70, 20), 0, TrajFormat::gsd);
        } catch (const std::logic_error&) {
            threw = true;
        }
        check(threw, "only xyz: writing a disabled format throws");
    }
    fs::remove_all(dir2);
}

static void test_xyz() {
    const std::string dir = fresh_dir("writer_test_xyz");
    const md::ParticleData p = three_particles();
    std::string path;
    {
        md::TrajectoryWriter w(options(dir, {TrajFormat::xyz}));
        path = w.path(TrajFormat::xyz);
        w.write(p, md::Box(67.42, 20.0), 1000, TrajFormat::xyz);
    }
    bool ok = false;
    const auto frames = texttest::read_xyz(path, ok);
    check(ok && frames.size() == 1, "xyz: one well-formed frame");
    if (frames.size() != 1) return;
    const auto& f = frames[0];
    check(f.n == 3, "xyz: atom count");
    check(f.four_columns, "xyz: only species and position on each line");
    check(f.comment.find("Timestep=1000") != std::string::npos,
          "xyz: comment line has the step");
    check(f.comment.find("Lattice=\"67.42 0 0 0 20 0 0 0 1\"") !=
              std::string::npos,
          "xyz: comment line has the box");
    for (int row = 0; row < 3; row++) {
        const int i = kTagOrder[row];
        check(f.species[row] == "A" && near(f.x[row], p.x[i]) &&
                  near(f.y[row], p.y[i]) && f.z[row] == 0.0,
              "xyz: row " + std::to_string(row) + " is particle with tag " +
                  std::to_string(p.tag[i]));
    }
    fs::remove_all(dir);
}

static void test_lammps() {
    const std::string dir = fresh_dir("writer_test_lammps");
    const md::ParticleData p = three_particles();
    const md::Box box(67.42, 20.0);
    const md::WriterOptions o = options(dir, {TrajFormat::lammps});
    std::string path, thermo;
    {
        md::TrajectoryWriter w(o);
        path = w.path(TrajFormat::lammps);
        thermo = w.thermo_path();
        w.write(p, box, 1000, TrajFormat::lammps);
    }

    bool ok = false;
    const auto frames = texttest::read_lammps(path, ok);
    check(ok && frames.size() == 1, "lammps: one well-formed frame");
    if (frames.size() != 1) return;
    const auto& f = frames[0];
    check(f.step == 1000 && f.n == 3, "lammps: step and atom count");
    check(near(f.xlo, -33.71) && near(f.xhi, 33.71) && near(f.ylo, -10.0) &&
              near(f.yhi, 10.0) && f.zlo < 0.0 && f.zhi > 0.0,
          "lammps: box bounds");

    const double inertia = o.mass * o.diameter * o.diameter / 8.0;
    for (int i = 0; i < 3; i++) {
        const auto& r = f.rows[i];
        const std::string w = " (particle " + std::to_string(i) + ")";
        const double ke =
            0.5 * o.mass * (p.vx[i] * p.vx[i] + p.vy[i] * p.vy[i]);
        check(r.at("id") == p.tag[i] && r.at("type") == 1, "lammps: id" + w);
        check(near(r.at("x"), p.x[i]) && near(r.at("y"), p.y[i]) &&
                  r.at("z") == 0.0,
              "lammps: position" + w);
        check(near(r.at("theta"), p.theta[i]) &&
                  near(r.at("mux"), std::cos(p.theta[i])) &&
                  near(r.at("muy"), std::sin(p.theta[i])),
              "lammps: orientation" + w);
        check(near(r.at("vx"), p.vx[i]) && near(r.at("vy"), p.vy[i]),
              "lammps: velocity" + w);
        check(near(r.at("px"), o.mass * p.vx[i]) &&
                  near(r.at("py"), o.mass * p.vy[i]),
              "lammps: momentum = m v" + w);
        check(near(r.at("f_wca_x"), p.fx_wca[i]) && near(r.at("f_wca_y"), p.fy_wca[i]),
              "lammps: WCA force" + w);
        check(near(r.at("f_act_x"), p.fax[i]) &&
                  near(r.at("f_act_y"), p.fay[i]) && near(r.at("f_act"), 7.0),
              "lammps: active force" + w);
        check(near(r.at("fx"), p.fx_wca[i] + p.fax[i]) &&
                  near(r.at("fy"), p.fy_wca[i] + p.fay[i]),
              "lammps: total force = WCA + active" + w);
        check(near(r.at("pe_wca"), p.energy[i]) && near(r.at("ke"), ke) &&
                  near(r.at("etot"), p.energy[i] + ke),
              "lammps: energies" + w);
        check(near(r.at("virial"), p.virial[i]), "lammps: virial" + w);
        check(near(r.at("mass"), o.mass) &&
                  near(r.at("diameter"), o.diameter) &&
                  near(r.at("inertia"), inertia),
              "lammps: mass, diameter, inertia = m d^2 / 8" + w);
    }

    const auto rows = texttest::read_thermo(thermo, ok);
    const md::Thermo t = md::compute_thermo(p, box, o.mass);
    check(ok && rows.size() == 1, "thermo: one well-formed row");
    if (rows.size() == 1) {
        const auto& r = rows[0];
        check(r.at("step") == 1000 && near(r.at("time"), 10.0),
              "thermo: step and time = step * dt");
        check(near(r.at("potential_energy"), 0.6) &&
                  near(r.at("kinetic_energy"), t.kinetic_energy) &&
                  near(r.at("total_energy"), 0.6 + t.kinetic_energy),
              "thermo: energies are sums over particles");
        check(near(r.at("mean_active_force"), 7.0),
              "thermo: mean active force");
        check(near(r.at("virial_pressure"), 3.6 / (2.0 * box.area())),
              "thermo: virial pressure = sum(virial) / (2 A)");
    }
    fs::remove_all(dir);
}

static void test_gsd() {
    const std::string dir = fresh_dir("writer_test_gsd");
    const md::ParticleData p = three_particles();
    const md::Box box(67.42, 20.0);
    const md::WriterOptions o = options(dir, {TrajFormat::gsd});
    std::string path;
    {
        md::TrajectoryWriter w(o);
        path = w.path(TrajFormat::gsd);
        w.write(p, box, 1000, TrajFormat::gsd);
    }

    try {
        const gsdtest::GsdReader g(path);
        check(g.nframes() == 1, "gsd: one frame");
        check(g.header().gsd_version == md::gsd_make_version(2, 0) &&
                  g.header().schema_version == md::gsd_make_version(1, 4),
              "gsd: file version 2.0, hoomd schema 1.4");

        check(g.read<std::uint64_t>(0, "configuration/step")[0] == 1000,
              "gsd: step");
        check(g.read<std::uint8_t>(0, "configuration/dimensions")[0] == 2,
              "gsd: 2 dimensions");
        const auto b = g.read<float>(0, "configuration/box");
        check(near_f(b[0], 67.42) && near_f(b[1], 20.0) && b[2] == 0.0f,
              "gsd: box");
        check(g.read<std::uint32_t>(0, "particles/N")[0] == 3, "gsd: N");
        const auto types = g.read<std::int8_t>(0, "particles/types");
        check(types.size() == 2 && types[0] == 'A' && types[1] == 0,
              "gsd: one type 'A'");

        std::uint64_t N = 0;
        std::uint32_t M = 0;
        const auto pos = g.read<float>(0, "particles/position", &N, &M);
        check(N == 3 && M == 3, "gsd: position is N x 3");
        const auto q = g.read<float>(0, "particles/orientation", &N, &M);
        check(N == 3 && M == 4, "gsd: orientation is N x 4");
        const auto vel = g.read<float>(0, "particles/velocity");
        const auto mass = g.read<float>(0, "particles/mass");
        const auto inertia = g.read<float>(0, "particles/moment_inertia");
        const auto tag = g.read<std::int32_t>(0, "log/particles/tag");
        const auto fa = g.read<double>(0, "log/particles/active_force");
        const auto fw = g.read<double>(0, "log/particles/wca_force");
        const auto ft = g.read<double>(0, "log/particles/force");
        const auto mom = g.read<double>(0, "log/particles/momentum");
        const auto e_wca = g.read<double>(0, "log/particles/wca_energy");
        const auto e_kin = g.read<double>(0, "log/particles/kinetic_energy");
        const auto e_tot = g.read<double>(0, "log/particles/energy");
        const auto vir = g.read<double>(0, "log/particles/virial");

        for (int row = 0; row < 3; row++) {
            const int i = kTagOrder[row];
            const std::string w = " (row " + std::to_string(row) + ")";
            const double ke =
                0.5 * o.mass * (p.vx[i] * p.vx[i] + p.vy[i] * p.vy[i]);
            check(tag[row] == p.tag[i], "gsd: rows in tag order" + w);
            check(near_f(pos[3 * row], p.x[i]) &&
                      near_f(pos[3 * row + 1], p.y[i]) && pos[3 * row + 2] == 0,
                  "gsd: position" + w);
            // q = (cos(theta/2), 0, 0, sin(theta/2)) -> angle 2 atan2(qz, qw)
            const double angle =
                2.0 * std::atan2(q[4 * row + 3], q[4 * row + 0]);
            check(std::abs(std::remainder(angle - p.theta[i], 2 * M_PI)) <
                          1e-6 &&
                      q[4 * row + 1] == 0 && q[4 * row + 2] == 0,
                  "gsd: orientation quaternion encodes theta" + w);
            check(near_f(vel[3 * row], p.vx[i]) &&
                      near_f(vel[3 * row + 1], p.vy[i]),
                  "gsd: velocity" + w);
            check(near_f(mass[row], o.mass) && inertia[3 * row] == 0 &&
                      inertia[3 * row + 1] == 0 &&
                      near_f(inertia[3 * row + 2],
                             o.mass * o.diameter * o.diameter / 8.0),
                  "gsd: mass and moment of inertia (z only)" + w);
            check(near(fa[3 * row], p.fax[i]) &&
                      near(fa[3 * row + 1], p.fay[i]),
                  "gsd: active force" + w);
            check(near(fw[3 * row], p.fx_wca[i]) && near(fw[3 * row + 1], p.fy_wca[i]),
                  "gsd: WCA force" + w);
            check(near(ft[3 * row], p.fx_wca[i] + p.fax[i]) &&
                      near(ft[3 * row + 1], p.fy_wca[i] + p.fay[i]),
                  "gsd: total force" + w);
            check(near(mom[3 * row], o.mass * p.vx[i]) &&
                      near(mom[3 * row + 1], o.mass * p.vy[i]),
                  "gsd: momentum" + w);
            check(near(e_wca[row], p.energy[i]) && near(e_kin[row], ke) &&
                      near(e_tot[row], p.energy[i] + ke),
                  "gsd: per-particle energies" + w);
            check(near(vir[row], p.virial[i]), "gsd: virial" + w);
        }

        const md::Thermo t = md::compute_thermo(p, box, o.mass);
        check(near(g.read<double>(0, "log/time")[0], 10.0), "gsd: log/time");
        check(near(g.read<double>(0, "log/total_energy")[0], t.total_energy),
              "gsd: log/total_energy");
        check(near(g.read<double>(0, "log/mean_active_force")[0], 7.0),
              "gsd: log/mean_active_force");
    } catch (const std::exception& e) {
        check(false, std::string("gsd: ") + e.what());
    }
    fs::remove_all(dir);
}

// Many frames: forces the GSD index to grow past its first allocation, and
// checks every format holds every frame in order.
static void test_many_frames() {
    const std::string dir = fresh_dir("writer_test_many");
    md::ParticleData p = three_particles();
    const md::Box box(70.0, 20.0);
    const int nframes = 50;
    std::string gsd_path, lmp_path, xyz_path;
    {
        md::TrajectoryWriter w(options(dir));
        gsd_path = w.path(TrajFormat::gsd);
        lmp_path = w.path(TrajFormat::lammps);
        xyz_path = w.path(TrajFormat::xyz);
        for (int k = 0; k < nframes; k++) {
            p.x[1] = 0.1 * k;
            for (TrajFormat f :
                 {TrajFormat::xyz, TrajFormat::gsd, TrajFormat::lammps}) {
                w.write(p, box, 10 * k, f);
            }
        }
    }

    try {
        const gsdtest::GsdReader g(gsd_path);
        check(g.header().index_allocated_entries > 256,
              "many frames: gsd index grew");
        check(g.nframes() == static_cast<std::uint64_t>(nframes),
              "many frames: gsd has every frame");
        bool steps_ok = true, pos_ok = true;
        for (int k = 0; k < nframes; k++) {
            steps_ok = steps_ok &&
                       g.read<std::uint64_t>(k, "configuration/step")[0] ==
                           static_cast<std::uint64_t>(10 * k);
            // particle index 1 has tag 3 -> row 0
            pos_ok = pos_ok &&
                     near_f(g.read<float>(k, "particles/position")[0], 0.1 * k);
        }
        check(steps_ok, "many frames: gsd steps in order");
        check(pos_ok, "many frames: gsd positions per frame");
    } catch (const std::exception& e) {
        check(false, std::string("many frames: gsd: ") + e.what());
    }

    bool ok = false;
    const auto lf = texttest::read_lammps(lmp_path, ok);
    check(ok && lf.size() == static_cast<std::size_t>(nframes) &&
              lf.back().step == 10 * (nframes - 1),
          "many frames: lammps has every frame");
    const auto xf = texttest::read_xyz(xyz_path, ok);
    check(ok && xf.size() == static_cast<std::size_t>(nframes),
          "many frames: xyz has every frame");
    fs::remove_all(dir);
}

// Each frame must be on disk as soon as write() returns, so a run that
// crashes or is cancelled still leaves complete frames.
static void test_flush() {
    const std::string dir = fresh_dir("writer_test_flush");
    const md::ParticleData p = three_particles();
    {
        md::TrajectoryWriter w(options(dir));
        for (TrajFormat f :
             {TrajFormat::xyz, TrajFormat::gsd, TrajFormat::lammps}) {
            w.write(p, md::Box(70, 20), 0, f);
        }

        bool ok = false;
        check(texttest::read_lammps(w.path(TrajFormat::lammps), ok).size() ==
                      1 &&
                  ok,
              "flush: lammps frame complete while the writer is open");
        check(texttest::read_xyz(w.path(TrajFormat::xyz), ok).size() == 1 && ok,
              "flush: xyz frame complete while the writer is open");
        try {
            check(gsdtest::GsdReader(w.path(TrajFormat::gsd)).nframes() == 1,
                  "flush: gsd frame readable while the writer is open");
        } catch (const std::exception& e) {
            check(false, std::string("flush: gsd: ") + e.what());
        }
    }
    // writer closed above: on NFS, removing a file that is still open leaves
    // a .nfsXXXX file behind and remove_all fails with "resource busy"
    fs::remove_all(dir);
}

// A new writer starts fresh files instead of adding to old ones.
static void test_new_file_each_run() {
    const std::string dir = fresh_dir("writer_test_rerun");
    const md::ParticleData p = three_particles();
    for (int run = 0; run < 2; run++) {
        md::TrajectoryWriter w(options(dir));
        const int n = run == 0 ? 2 : 1;
        for (int k = 0; k < n; k++) {
            for (TrajFormat f :
                 {TrajFormat::xyz, TrajFormat::gsd, TrajFormat::lammps}) {
                w.write(p, md::Box(70, 20), k, f);
            }
        }
    }
    bool ok = false;
    check(texttest::read_lammps(dir + "/lammps/traj.lammpstrj", ok).size() == 1,
          "new run: old lammps frames replaced");
    check(texttest::read_xyz(dir + "/xyz/traj.xyz", ok).size() == 1,
          "new run: old xyz frames replaced");
    check(gsdtest::GsdReader(dir + "/gsd/traj.gsd").nframes() == 1,
          "new run: old gsd frames replaced");
    fs::remove_all(dir);
}

static void test_zero_particles() {
    const std::string dir = fresh_dir("writer_test_empty");
    {
        md::TrajectoryWriter w(options(dir));
        for (TrajFormat f :
             {TrajFormat::xyz, TrajFormat::gsd, TrajFormat::lammps}) {
            w.write(md::ParticleData(), md::Box(10.0, 10.0), 0, f);
        }
    }
    bool ok = false;
    const auto lf = texttest::read_lammps(dir + "/lammps/traj.lammpstrj", ok);
    check(ok && lf.size() == 1 && lf[0].n == 0,
          "zero particles: valid lammps frame with 0 atoms");
    const auto xf = texttest::read_xyz(dir + "/xyz/traj.xyz", ok);
    check(ok && xf.size() == 1 && xf[0].n == 0,
          "zero particles: valid xyz frame with 0 atoms");
    try {
        const gsdtest::GsdReader g(dir + "/gsd/traj.gsd");
        check(g.nframes() == 1 && g.read<std::uint32_t>(0, "particles/N")[0] == 0,
              "zero particles: valid gsd frame with N = 0");
    } catch (const std::exception& e) {
        check(false, std::string("zero particles: gsd: ") + e.what());
    }
    fs::remove_all(dir);
}

static void test_bad_path() {
    bool threw = false;
    try {
        md::TrajectoryWriter w(options("no_such_directory"));
    } catch (const std::runtime_error&) {
        threw = true;
    }
    check(threw, "bad path: constructor throws for a missing output_dir");
}

int main() {
    test_folders_and_paths();
    test_xyz();
    test_lammps();
    test_gsd();
    test_many_frames();
    test_flush();
    test_new_file_each_run();
    test_zero_particles();
    test_bad_path();

    if (failures == 0) std::cout << "All trajectory writer tests passed.\n";
    return failures == 0 ? 0 : 1;
}
