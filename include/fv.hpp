// Finite-volume diffusion in planar or radial geometry, for solver verification.
//   s dT/dt = (1/r^m) d/dr ( r^m k dT/dr ),  m = 0 (slab) or 1 (cylinder)
// Fixed values are imposed at both boundaries.
#pragma once
#include <cmath>
#include <functional>
#include <stdexcept>
#include <vector>

namespace fv {
using Vec = std::vector<double>;

// Thomas algorithm; adequate here because the matrices are diagonally dominant.
inline Vec solve_tridiagonal(Vec a, Vec b, Vec c, Vec d) {
    const std::size_t n = b.size();
    for (std::size_t i = 1; i < n; ++i) {
        const double w = a[i] / b[i - 1];
        b[i] -= w * c[i - 1];
        d[i] -= w * d[i - 1];
    }
    d[n - 1] /= b[n - 1];
    for (std::size_t i = n - 1; i-- > 0;) d[i] = (d[i] - c[i] * d[i + 1]) / b[i];
    return d;
}

class Diffusion {
public:
    // k is sampled at cell centres. Align any jump in k with a cell face.
    Diffusion(double inner, double outer, int cells, int geometry, std::function<double(double)> k)
        : n_(cells), m_(geometry), r_(cells), volume_(cells), g_(cells + 1) {
        if (cells < 2 || outer <= inner) throw std::invalid_argument("invalid grid");
        if (m_ != 0 && m_ != 1) throw std::invalid_argument("geometry must be 0 or 1");
        if (m_ == 1 && inner <= 0) throw std::invalid_argument("radial grid needs inner > 0");
        const double h = (outer - inner) / cells;
        auto face = [&](int i) { return inner + i * h; };
        for (int i = 0; i < n_; ++i) {
            r_[i] = inner + (i + 0.5) * h;
            volume_[i] = m_ ? 0.5 * (face(i + 1) * face(i + 1) - face(i) * face(i)) : h;
        }
        // Resistances in series give the correct flux across a permeability jump.
        auto resistance = [&](double lo, double hi, double kk) {
            return (m_ ? std::log(hi / lo) : hi - lo) / kk;
        };
        for (int f = 0; f <= n_; ++f) {
            double R = 0;
            if (f > 0) R += resistance(r_[f - 1], face(f), k(r_[f - 1]));
            if (f < n_) R += resistance(face(f), r_[f], k(r_[f]));
            g_[f] = 1.0 / R;
        }
    }

    const Vec& centres() const { return r_; }

    Vec steady(double left, double right) const {
        Vec a(n_), b(n_), c(n_), d(n_);
        for (int i = 0; i < n_; ++i) {
            a[i] = i ? -g_[i] : 0;
            c[i] = i < n_ - 1 ? -g_[i + 1] : 0;
            b[i] = g_[i] + g_[i + 1];
        }
        d[0] = g_[0] * left;
        d[n_ - 1] += g_[n_] * right;
        return solve_tridiagonal(a, b, c, d);
    }

    // theta = 1: backward Euler; theta = 0.5: Crank-Nicolson.
    Vec step(const Vec& T, double dt, double theta, double left, double right, double s = 1) const {
        if (theta < 0.5 || theta > 1) throw std::invalid_argument("theta must lie in [0.5, 1]");
        Vec a(n_), b(n_), c(n_), d(n_);
        for (int i = 0; i < n_; ++i) {
            const double w = dt / (s * volume_[i]);
            const double Tl = i ? T[i - 1] : left, Tr = i < n_ - 1 ? T[i + 1] : right;
            a[i] = i ? -theta * w * g_[i] : 0;
            c[i] = i < n_ - 1 ? -theta * w * g_[i + 1] : 0;
            b[i] = 1 + theta * w * (g_[i] + g_[i + 1]);
            d[i] = T[i] + (1 - theta) * w * (g_[i + 1] * (Tr - T[i]) - g_[i] * (T[i] - Tl));
            if (i == 0) d[i] += theta * w * g_[0] * left;
            if (i == n_ - 1) d[i] += theta * w * g_[n_] * right;
        }
        return solve_tridiagonal(a, b, c, d);
    }

    // Flux in the +r direction through the boundaries (per 2*pi*height if radial).
    double flux_left(const Vec& T, double left) const { return g_[0] * (left - T[0]); }
    double flux_right(const Vec& T, double right) const { return g_[n_] * (T[n_ - 1] - right); }
    double content(const Vec& T, double s = 1) const {
        double sum = 0;
        for (int i = 0; i < n_; ++i) sum += s * volume_[i] * T[i];
        return sum;
    }

private:
    int n_, m_;
    Vec r_, volume_, g_;
};

// Steady radial flow with an altered zone (k1 for r < rs, k2 beyond): exact solution.
struct TwoZone {
    double rw, rs, re, k1, k2, pw, pe;
    double flux() const { return (pw - pe) / (std::log(rs / rw) / k1 + std::log(re / rs) / k2); }
    double operator()(double r) const {
        const double q = flux();
        return r < rs ? pw - q * std::log(r / rw) / k1 : pe + q * std::log(re / r) / k2;
    }
};

// Unit slab, T = 0 at both ends, initially T = 1: Fourier series.
inline double slab_series(double x, double t, int terms = 200) {
    const double pi = std::acos(-1.0);
    double sum = 0;
    for (int j = 0; j < terms; ++j) {
        const double n = 2 * j + 1;
        sum += 4 / (n * pi) * std::sin(n * pi * x) * std::exp(-n * n * pi * pi * t);
    }
    return sum;
}
}  // namespace fv
