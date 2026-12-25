// How a low-permeability zone around a well changes its productivity.
#include <cstdio>
#include "../include/fv.hpp"
int main() {
    std::puts("k_skin/k   numerical q   analytical q   relative error");
    for (double ratio : {0.05, 0.1, 0.5, 1.0, 5.0}) {
        fv::TwoZone z{0.1, 1.0, 100.1, ratio, 1.0, 100, 200};
        fv::Diffusion s(z.rw, z.re, 2000, 1, [&](double r) { return r < z.rs ? z.k1 : z.k2; });
        auto p = s.steady(z.pw, z.pe);
        double q = s.flux_left(p, z.pw);
        std::printf("%8.2f   %11.5f   %12.5f   %.2e\n", ratio, q, z.flux(), std::fabs(q / z.flux() - 1));
    }
}
