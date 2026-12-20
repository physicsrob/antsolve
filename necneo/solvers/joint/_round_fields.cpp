// Fields away from a swept open metal sheet. The source moments include
// its surface divergence, so the kernels need only first derivatives of G.
#include "_separated.hpp"
#include <limits>

namespace {
struct Trace {};
struct Unresolved {};

// Integrate one axial panel against one observation. The two local
// coefficient arrays already include all endpoint and charge constraints.
struct PanelField {
    const Panel &panel;
    const Vec x;
    const double a, k;
    const int modes, phase_nodes;
    const Quadrature q;
    const Z *v, *d;
    Z *field;
    int intervals = 0;

    void ring(const Frame &frame, double fraction, double weight) const {
        const Vec offset = x - frame.p;
        const double y = offset.dot(frame.e), z = offset.dot(frame.f);
        const double rho = std::hypot(y, z);
        const double distance = std::hypot(offset.dot(frame.t), rho - a);
        if (!(distance > 0)) throw Trace{};
        Z axial[width];
        for (int l = 0; l < modes; ++l)
            axial[l] = (1 - fraction) * v[l] + fraction * v[modes + l];
        axial[0] += 4 * fraction * (1 - fraction) * v[3 * modes];

        auto node = [&](const Fourier &f, double w) {
            const double c = f.data[1], s = f.data[2];
            const double h = 1 - a * (panel.u*c + panel.v*s);
            const Vec r = offset - frame.e*(a*c) - frame.f*(a*s);
            const Vec az = frame.f*c - frame.e*s;
            const double r2 = r.norm2(), length = std::sqrt(r2);
            if (!(length > 0)) throw Trace{};
            const double u = k*length, cs = std::cos(u), sn = std::sin(u);
            const double scale = weight*w/length;
            const Z green = Z(cs, -sn)*scale;
            // grad G = r * radial. Preserve Im(radial) when kR is small.
            const double u2 = u*u;
            const double im = u < .03
                ? u*u2*(1./3 - u2*(1./30 - u2*(1./840 - u2/45360)))
                : sn - u*cs;
            const Z radial = Z(-cs - u*sn, im)*(scale/r2);

            Z along{}, hoop{}, charge = (1-2*fraction)*d[modes];
            for (int l = 0; l < modes; ++l) {
                along += axial[l]*f.data[l];
                hoop += v[2*modes+l]*f.data[l];
                charge += d[l]*f.data[l];
            }
            along *= h;
            const Z jx = frame.t.x*along + az.x*hoop;
            const Z jy = frame.t.y*along + az.y*hoop;
            const Z jz = frame.t.z*along + az.z*hoop;
            // The scalar map gives div J / k. Accumulate 4 pi E / eta and 4 pi H.
            const Z electric = Z(0,-k)*green, scalar = Z(0,-1)*radial*charge;
            field[0] += electric*jx + scalar*r.x;
            field[1] += electric*jy + scalar*r.y;
            field[2] += electric*jz + scalar*r.z;
            field[3] += radial*(r.y*jz - r.z*jy);
            field[4] += radial*(r.z*jx - r.x*jz);
            field[5] += radial*(r.x*jy - r.y*jx);
        };

        // The closest complex angular singularity is at +/- i alpha
        // relative to the nearest azimuth. Far away use the periodic rule.
        const double alpha = rho > 0
            ? 2*std::asinh(distance/(2*std::sqrt(a*rho)))
            : std::numeric_limits<double>::infinity();
        const int m = modes/2;
        // Distance alone would underresolve the phase on a distant ring.
        // The gradient kernel can add one more harmonic to the far rule.
        const double count = std::max(double(phase_nodes), m + 3 + 37/alpha + 2*k*a);
        if (count <= max_ring_nodes) {
            const int n = static_cast<int>(std::ceil(count));
            const Fourier *grid = ring_grid(n);
            for (int i = 0; i < n; ++i) node(grid[i], 1./n);
            return;
        }

        // Close to the sheet, start with an interval of width alpha and
        // double it away from either side of the nearest point. Bound the
        // phase and current variation independently of that distance.
        const double center = std::atan2(z, y);
        const double step = 3./(m+2+k*a);
        for (double lo = 0; lo < pi;) {
            const double hi = std::min({pi, lo + step, lo > 0 ? 2*lo : alpha});
            if (!(hi > lo)) throw Unresolved{};
            for (int j = 0; j < q.n; ++j) {
                const double delta = lo + (hi-lo)*q.x[j];
                for (double phi : {center-delta, center+delta}) {
                    Fourier f;
                    f.set(modes, std::cos(phi), std::sin(phi));
                    node(f, q.w[j]*(hi-lo)/(2*pi));
                }
            }
            lo = hi;
        }
    }

    void interval(double lo, double hi, int depth = 0) {
        const double mid = .5*(lo+hi);
        const Frame frame = panel.at(mid);
        const Vec v = x-frame.p;
        const double distance = std::hypot(v.dot(frame.t),
            std::hypot(v.dot(frame.e), v.dot(frame.f))-a);
        const double scale = std::max({a, panel.length, std::sqrt(x.norm2()),
                                      std::sqrt(panel.start.p.norm2())});
        if (distance <= 64*std::numeric_limits<double>::epsilon()*scale) throw Trace{};
        // Every point on this strip moves by at most bound from its
        // midpoint ring, including the outside of a curved panel.
        const double turn = panel.bend()*(hi-lo);
        const double bound = .5*((hi-lo)+a*turn);
        if (bound > .45*distance || k*bound > 1.25 || turn > .8) {
            if (depth >= 60 || mid <= lo || mid >= hi) throw Unresolved{};
            interval(lo, mid, depth+1);
            interval(mid, hi, depth+1);
            return;
        }
        if (++intervals > 4096) throw Unresolved{};
        for (int i = 0; i < q.n; ++i) {
            const double s = lo + (hi-lo)*q.x[i];
            ring(panel.at(s), s/panel.length, (hi-lo)*q.w[i]);
        }
    }
};
} // namespace

extern "C" int round_exterior(std::size_t panels, const double *mesh, double a,
                              double k, int m, int phase_nodes, int n, const double *rule,
                              const Z *vectors, const Z *charges, std::size_t count,
                              const double *points, Z *output) noexcept {
    if (m < 0 || m > max_order || n < 1 || !(k*a <= 100)) return 2;
    const Quadrature q{n, rule, rule+n};
    const int modes = 2*m+1;
    try {
        for (std::size_t i = 0; i < panels; ++i) {
            const Panel panel = unpack(mesh+16*i);
            const Z *v = vectors+(3*modes+1)*i;
            const Z *d = charges+(modes+1)*i;
            for (std::size_t p = 0; p < count; ++p) {
                Vec x{points[3*p], points[3*p+1], points[3*p+2]};
                PanelField sum{panel, x, a, k, modes, phase_nodes, q, v, d, output+6*p};
                sum.interval(0, panel.length);
            }
        }
        return 0;
    } catch (const Trace &) {
        return 1;
    } catch (const Unresolved &) {
        return 2;
    } catch (...) {
        return 3;
    }
}
