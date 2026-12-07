#pragma once

#include <fstream>
#include <memory>
#include <string>
#include <vector>

#include "box.hpp"
#include "gsd_file.hpp"
#include "particles.hpp"
#include "traj_format.hpp"

namespace md {

struct WriterOptions {
    std::string output_dir = ".";   // must already exist
    std::string name = "traj";      // file name without extension
    std::vector<TrajFormat> formats = {TrajFormat::xyz, TrajFormat::gsd,
                                       TrajFormat::lammps};
    double mass = 1.0;              // particle mass (momentum, KE, inertia)
    double diameter = 1.0;          // particle diameter (sigma)
    double dt = 0.0;                // timestep, to write time = step * dt
};

// Writes trajectory frames in up to three formats, each in its own folder:
//
//   <output_dir>/xyz/<name>.xyz
//       extended XYZ: species and position only (+ box and step in the
//       comment line so OVITO/ASE pick up the periodic cell).
//
//   <output_dir>/gsd/<name>.gsd
//       HOOMD schema: position, orientation (quaternion about z), velocity,
//       mass, diameter, moment_inertia, plus per-particle log/particles/*
//       (momentum, force, wca_force, active_force, wca_energy,
//       kinetic_energy, energy, virial, theta) and whole-system log/*
//       (time, potential/kinetic/total energy, momentum, net forces, mean
//       active force, polar order, virial pressure).
//
//   <output_dir>/lammps/<name>.lammpstrj   per-particle columns (see header
//                                          line "ITEM: ATOMS ...")
//   <output_dir>/lammps/<name>.thermo      one row of whole-system values
//                                          per frame
//
// Sub-folders are created as needed; output_dir itself must exist. Only the
// formats listed in WriterOptions::formats are opened, and every file is
// flushed after each frame so an interrupted run still leaves full frames.
class TrajectoryWriter {
public:
    explicit TrajectoryWriter(const WriterOptions& options);

    void write(const ParticleData& particles, const Box& box, int step,
               TrajFormat format);

    // Path of the main trajectory file for `format`
    std::string path(TrajFormat format) const;
    // Path of the thermo file that accompanies the LAMMPS dump
    std::string thermo_path() const;

    bool enabled(TrajFormat format) const;

private:
    void write_xyz(const ParticleData& p, const Box& box, int step);
    void write_gsd(const ParticleData& p, const Box& box, int step);
    void write_lammps(const ParticleData& p, const Box& box, int step);

    WriterOptions opts_;
    std::ofstream xyz_;
    std::ofstream lammps_;
    std::ofstream thermo_;
    std::unique_ptr<GsdWriter> gsd_;
};

}  // namespace md
