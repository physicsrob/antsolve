// Shared geometry and sparse panel lifts for swept circular conductors.
#pragma once
#include <stdexcept>
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <vector>

namespace {
using Z = std::complex<double>;
constexpr double pi = 3.14159265358979323846;
constexpr int max_order = 9;
constexpr int width = 2 * max_order + 3;  // allow one extra mode for the frame
constexpr int max_grid = 128;

struct Vec {
    double x, y, z;
    Vec operator+(Vec v) const { return {x + v.x, y + v.y, z + v.z}; }
    Vec operator-(Vec v) const { return {x - v.x, y - v.y, z - v.z}; }
    Vec operator*(double a) const { return {x * a, y * a, z * a}; }
    double dot(Vec v) const { return x * v.x + y * v.y + z * v.z; }
    Vec cross(Vec v) const { return {y*v.z - z*v.y, z*v.x - x*v.z, x*v.y - y*v.x}; }
    double norm2() const { return dot(*this); }
};
struct Frame {
    Vec p, t, e, f;
};
struct Panel {
    Frame start;
    double u, v, length, section;
    double bend() const { return std::hypot(u, v); }
    Vec normal() const { return start.e * u + start.f * v; }
    Frame at(double s) const {
        const auto &[p, t, e, f] = start;
        if (u == 0 && v == 0) return {p + t * s, t, e, f};
        double r = 1 / bend(), b = s / r;
        Vec n = normal() * r;
        double sine = std::sin(b), h = std::sin(0.5 * b);
        Vec dx = t * (r * sine) + n * (2 * r * h * h);
        return {p + dx, t * std::cos(b) + n * sine, e - dx * u, f - dx * v};
    }
};
Panel unpack(const double *x) {
    return {{{x[0], x[1], x[2]}, {x[3], x[4], x[5]},
             {x[6], x[7], x[8]}, {x[9], x[10], x[11]}},
            x[12], x[13], x[14], x[15]};
}
struct Quadrature {
    int n;
    const double *x, *w;
};
struct Fourier {
    double data[width];
    void set(int l, double c, double s) {
        data[0] = 1;
        data[1] = c;
        data[2] = s;
        for (int j = 3; j < l; j += 2) {
            data[j] = c * data[j-2] - s * data[j-1];
            data[j+1] = c * data[j-1] + s * data[j-2];
        }
    }
};

// Overlap moments of the endpoint functions, in normalized panel coordinates.
struct Weights {
    double w[4][4], dx, dy, dxy;
    Weights(double area, double x, double y, double ux=0, double uy=0) {
        double cov = ux*uy/12;
        w[2][2] = area;
        w[1][2] = area * x;
        w[0][2] = area * (1 - x);
        w[2][1] = area * y;
        w[2][0] = area * (1 - y);
        w[1][1] = area * (x * y + cov);
        w[0][1] = area * ((1 - x) * y - cov);
        w[1][0] = area * (x * (1 - y) - cov);
        w[0][0] = area * ((1 - x) * (1 - y) + cov);

        // Exact fourth moments for 4u(1-u) on this overlap. ux and uy
        // are the signed changes in local coordinates along the overlap.
        double bx = 4*(x*(1-x) - ux*ux/12), by = 4*(y*(1-y) - uy*uy/12);
        double sx = 1 - 2*x, sy = 1 - 2*y;
        w[3][2] = area*bx;
        w[3][1] = area*(bx*y + 4*sx*cov);
        w[3][0] = w[3][2] - w[3][1];
        w[2][3] = area*by;
        w[1][3] = area*(by*x + 4*sy*cov);
        w[0][3] = w[2][3] - w[1][3];
        w[3][3] = area*(bx*by + 16*(sx*sy + 0.8*cov)*cov);
        dx = area*sx;
        dy = area*sy;
        dxy = area*(sx*sy + 4*cov);
    }
};

using Angular = Z[width][width];

// V and D map the global trial functions to panel shapes. Keep only occupied
// entries on each panel. In particular, never materialize a panel-by-panel
// Gram matrix or multiply a dense N x N lift to project one interaction.
struct Triplets {
    int count;
    const int *rows, *cols;
    const double *values;
};
struct Entry {
    int row, col;
    double value;
};
using SparsePanel = std::vector<Entry>;
struct Projection {
    int unknowns, m;
    std::vector<SparsePanel> vector, scalar;
    int nv() const { return 3 * (2*m + 1) + 1; }
    int nd() const { return 2*m + 2; }

    Projection(int panels, int count, int mode, Triplets v, Triplets d)
        : unknowns(count), m(mode) {
        if (m < 0 || m > max_order || panels < 1 || count < 1)
            throw std::invalid_argument("invalid panel dimensions");
        auto assign = [&](auto &map, int stride, Triplets x) {
            if (x.count < 0) throw std::invalid_argument("invalid triplet count");
            map.resize(panels);
            for (int i = 0; i < x.count; ++i) {
                int row = x.rows[i], col = x.cols[i];
                double value = x.values[i];
                if (row < 0 || row / stride >= panels || col < 0 || col >= unknowns ||
                    !std::isfinite(value)) throw std::invalid_argument("invalid panel lift");
                if (value != 0) map[row / stride].push_back({row % stride, col, value});
            }
        };
        assign(vector, nv(), v);
        assign(scalar, nd(), d);
    }
};

inline void project_row(const Projection &source, int panel, const Z *vector,
                        const Z *scalar, Z *out) {
    for (auto x : source.vector[panel]) out[x.col] += x.value * vector[x.row];
    for (auto x : source.scalar[panel]) out[x.col] -= x.value * scalar[x.row];
}

// Add Vt^T A Vs - Dt^T B Ds. A and B are consecutive row-major blocks.
// Self assembly visits one triangle of panel pairs, and mirrors by reciprocity
// (no conjugation). Symmetrize the diagonal blocks without double counting.
inline void project(const Projection &target, int i, const Projection &source, int j,
                    const Z *block, Z *out, bool mirror=false) {
    const double scale = mirror && i == j ? 0.5 : 1.;
    const size_t n = source.unknowns;
    auto add = [&](const SparsePanel &a, const SparsePanel &b, const Z *values,
                   int stride, double sign) {
        for (auto x : a) {
            const Z *row = values + x.row * stride;
            const double factor = sign * x.value;
            for (auto y : b) {
                const Z z = (factor * y.value) * row[y.row];
                out[x.col * n + y.col] += z;
                if (mirror) out[y.col * n + x.col] += z;
            }
        }
    };
    add(target.vector[i], source.vector[j], block, source.nv(), scale);
    add(target.scalar[i], source.scalar[j], block + target.nv() * source.nv(),
        source.nd(), -scale);
}
} // namespace
