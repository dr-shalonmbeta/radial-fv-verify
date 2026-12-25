#include <cstdio>
#include "../include/fv.hpp"
static int failures = 0;
static void check(bool ok, const char* name, double value) {
    std::printf("%s  %-46s %.4g\n", ok ? "PASS" : "FAIL", name, value);
    if (!ok) ++failures;
}
static double slab_error(int cells, int steps, double theta) {
    const double pi = std::acos(-1.0), end = 0.1;
    fv::Diffusion s(0, 1, cells, 0, [](double) { return 1.0; });
    fv::Vec T;
    for (double x : s.centres()) T.push_back(std::sin(pi * x));
    for (int i = 0; i < steps; ++i) T = s.step(T, end / steps, theta, 0, 0);
    double e = 0;
    for (int i = 0; i < cells; ++i)
        e = std::max(e, std::fabs(T[i] - std::sin(pi * s.centres()[i]) * std::exp(-pi * pi * end)));
    return e;
}
int main() {
    // Exact for piecewise-constant permeability, because resistances are integrated exactly.
    fv::TwoZone z{0.1, 1.0, 10.0, 0.2, 5.0, 100, 200};
    fv::Diffusion radial(z.rw, z.re, 990, 1, [&](double r) { return r < z.rs ? z.k1 : z.k2; });
    auto p = radial.steady(z.pw, z.pe);
    double e = 0;
    for (std::size_t i = 0; i < p.size(); ++i) e = std::max(e, std::fabs(p[i] - z(radial.centres()[i])));
    check(e < 1e-8, "two-zone steady radial flow: max error", e);
    double q = std::fabs(radial.flux_left(p, z.pw) / z.flux() - 1);
    check(q < 1e-9, "well flux relative error", q);
    double im = std::fabs(radial.flux_left(p, z.pw) - radial.flux_right(p, z.pe));
    check(im < 1e-8, "steady flux imbalance", im);

    double order = std::log2(slab_error(20, 20, 0.5) / slab_error(40, 40, 0.5));
    check(std::fabs(order - 2) < 0.1, "Crank-Nicolson order (space and time)", order);
    order = std::log2(slab_error(800, 20, 1) / slab_error(800, 40, 1));
    check(std::fabs(order - 1) < 0.1, "backward Euler order (time)", order);

    fv::Diffusion slab(0, 1, 200, 0, [](double) { return 1.0; });
    fv::Vec T(200, 1.0);
    const double dt = 1e-5;
    double lost = 0, start = slab.content(T);
    for (int i = 0; i < 5000; ++i) {
        T = slab.step(T, dt, 1, 0, 0);
        lost += dt * (slab.flux_right(T, 0) - slab.flux_left(T, 0));
    }
    double bal = std::fabs(start - slab.content(T) - lost);
    check(bal < 1e-10, "transient conservation defect", bal);
    e = 0;
    for (int i = 0; i < 200; ++i) e = std::max(e, std::fabs(T[i] - fv::slab_series(slab.centres()[i], 0.05)));
    check(e < 5e-4, "step cooling against Fourier series", e);

    bool threw = false;
    try { fv::Diffusion bad(0, 1, 10, 1, [](double) { return 1.0; }); } catch (const std::invalid_argument&) { threw = true; }
    check(threw, "radial grid touching the axis is rejected", threw);
    return failures ? 1 : 0;
}
