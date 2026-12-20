// Free-space fields of real RWG functions in SI units, exp(+i omega t).
// This projects to points off the metal. The testing integrals on the metal
// itself need the separate singularity treatment of bends/rwg.cpp.
#include <cmath>
#include <complex>
#include <vector>

namespace {
using Z = std::complex<double>;
struct Point {
    double x[3], weight;
};
}

extern "C" void project(
    int faces, const double *xyz, const int *map, int edges, int np,
    const double *points, int nq, const double *quad, double k, double eta,
    Z *electric, Z *magnetic
) {
    const double four_pi = 4 * std::acos(-1.);
    const Z e_scale(0., -eta / (four_pi * k));
    const double h_scale = 0.5 / four_pi;
    std::vector<Point> src(nq);
    for (int t = 0; t < faces; ++t) {
        const double *v = xyz + 9*t;
        for (int j = 0; j < nq; ++j) {
            const double *b = quad + 4*j;
            for (int d = 0; d < 3; ++d)
                src[j].x[d] = b[0]*v[d] + b[1]*v[3+d] + b[2]*v[6+d];
            src[j].weight = b[3];
        }
        for (int p = 0; p < np; ++p) {
            const double *x = points + 3*p;
            // Integrate once per panel, shared by all three edge functions.
            // The three moments are <G>, <grad_x G>, and <(y-x) G>.
            Z g{}, grad[3]{}, first[3]{};
            for (const auto &q : src) {
                double d[3], r2 = 0;
                for (int l = 0; l < 3; ++l) {
                    d[l] = q.x[l] - x[l];
                    r2 += d[l]*d[l];
                }
                const double r = std::sqrt(r2), u = k*r;
                const Z w = (q.weight / r) * Z(std::cos(u), -std::sin(u));
                const Z s = (w / r2) * Z(1., u);
                g += w;
                for (int l = 0; l < 3; ++l) {
                    grad[l] += s * d[l];
                    first[l] += w * d[l];
                }
            }
            // Locally f(y) = sign*(y-v_i)/(2*area), div f = sign/area.
            // grad_x G is parallel to y-x, so grad_x G cross (y-v_i)
            // equals grad_x G cross (x-v_i) pointwise.
            for (int i = 0; i < 3; ++i) {
                int col = map[3*t+i];
                if (!col) continue;
                const double sign = col > 0 ? 1. : -1.;
                double a[3];
                for (int d = 0; d < 3; ++d) a[d] = x[d] - v[3*i+d];
                for (int d = 0; d < 3; ++d) {
                    size_t idx = size_t(3*p+d)*edges + std::abs(col)-1;
                    if (electric)
                        electric[idx] += sign*e_scale*(grad[d]+(0.5*k*k)*(first[d]+a[d]*g));
                    if (magnetic) {
                        int j = (d+1)%3, l = (d+2)%3;
                        magnetic[idx] += sign*h_scale*(grad[j]*a[l]-grad[l]*a[j]);
                    }
                }
            }
        }
    }
}
