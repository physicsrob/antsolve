// Disjoint supports in free space. All source factors include SI quadrature weights.
#include <cmath>
#include <complex>

using Z = std::complex<double>;

namespace {
constexpr int stride = 15;  // x, J0, J1, J2 (each xyz), div J0, div J1, div J2

inline double dot(const double *a, const double *b) {
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}
}

// Unrestricted local 3-by-3 blocks. Omit the common j eta/(4 pi k).
// Set motion to the derivative of the sheet coordinates or nullptr for Z.
extern "C" void react(double k, int ns, int qs, const double *s,
                      int nt, int qt, const double *t, const double *motion, Z *out) {
    for (int i = 0; i < ns; ++i) {
        for (int j = 0; j < nt; ++j) {
            Z sum[3][3] = {};
            for (int u = 0; u < qs; ++u) {
                const auto a = s + (i * qs + u) * stride;
                for (int v = 0; v < qt; ++v) {
                    const auto b = t + (j * qt + v) * stride;
                    double d[] = {b[0]-a[0], b[1]-a[1], b[2]-a[2]};
                    double r2 = dot(d, d);
                    double r = std::sqrt(r2);
                    Z g = Z(std::cos(k*r), -std::sin(k*r)) / r;
                    if (motion) g *= Z(-1, -k*r) * (dot(d, motion) / r2);
                    for (int p = 0; p < 3; ++p) {
                        for (int q = 0; q < 3; ++q) {
                            double jj = dot(a+3+3*p, b+3+3*q);
                            sum[p][q] += g * (k*k*jj - a[12+p]*b[12+q]);
                        }
                    }
                }
            }
            for (int p = 0; p < 3; ++p)
                for (int q = 0; q < 3; ++q)
                    out[(3*i+p)*(3*nt)+3*j+q] = sum[p][q];
        }
    }
}

// Independent dyadic projector, using currents only. No weak-form charge terms.
// Omit -j eta/(4 pi k) for E and 1/(4 pi) for H.
extern "C" void project(double k, int ns, int qs, const double *s,
                        int n, const double *obs, Z *e, Z *h) {
    for (int i = 0; i < n; ++i) {
        const auto x = obs + 3*i;
        for (int j = 0; j < ns; ++j) {
            Z E[3][3] = {}, H[3][3] = {};
            for (int u = 0; u < qs; ++u) {
                const auto a = s + (j * qs + u) * stride;
                double d[] = {x[0]-a[0], x[1]-a[1], x[2]-a[2]};
                double r2 = dot(d, d);
                double r = std::sqrt(r2);
                double z = k*r;
                Z g = Z(std::cos(z), -std::sin(z)) / (r*r2);
                Z direct = g * Z(z*z-1, -z);
                Z radial = g * Z(3-z*z, 3*z) / r2;
                Z curl = g * Z(1, z);
                for (int p = 0; p < 3; ++p) {
                    const auto J = a + 3 + 3*p;
                    if (e) {
                        Z c = radial * dot(J, d);
                        for (int m = 0; m < 3; ++m)
                            E[m][p] += direct*J[m] + c*d[m];
                    }
                    if (h) {
                        H[0][p] += curl * (J[1]*d[2] - J[2]*d[1]);
                        H[1][p] += curl * (J[2]*d[0] - J[0]*d[2]);
                        H[2][p] += curl * (J[0]*d[1] - J[1]*d[0]);
                    }
                }
            }
            for (int m = 0; m < 3; ++m) {
                for (int p = 0; p < 3; ++p) {
                    int index = (3*i+m)*(3*ns)+3*j+p;
                    if (e) e[index] = E[m][p];
                    if (h) h[index] = H[m][p];
                }
            }
        }
    }
}
