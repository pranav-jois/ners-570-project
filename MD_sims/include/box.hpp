#pragma once

namespace md {

// Periodic 2D box spanning [-Lx/2, Lx/2) x [-Ly/2, Ly/2).
struct Box {
    double Lx = 0.0;
    double Ly = 0.0;

    Box() = default;
    Box(double Lx_, double Ly_) : Lx(Lx_), Ly(Ly_) {}

    double area() const {return Lx * Ly;}

    void wrap(double& x, double& y) const;
    void min_vector_pbc(double& dx, double& dy) const;
};

}  // namespace md
