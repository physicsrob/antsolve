// Axial and angular quadrature on swept circular panels, following
// experiments/bends/methods.md. Both radii follow the same centerline.
#pragma once
#include "_separated.hpp"

namespace {
struct TubeRule {
    int m, size, extended, boost;
    double a, k, test, source, spacing;  // a bounds both rings
    Quadrature q, fine;
    TubeRule(int order, double x, double y, double wave, Quadrature base, Quadrature high)
        : m(order), size(2*m + 1), extended(size + 2),
          boost(std::max(0, base.n - 8)), a(std::max(x,y)), k(wave), test(x), source(y),
          spacing(std::abs(x-y)), q(base), fine(high) {}

    // Resolve the ridge at angle difference zero with delta = h sinh(u).
    // Also bound phase variation on the last interval(s) at high m. The
    // returned angular measure already includes the normalization 1/(2 pi).
    template<class Step> void angles(double d, Step step) const {
        double h = d / a, upper = std::asinh(pi / h);
        if (!(upper > 0 && upper < 700))
            throw std::domain_error("unresolved angular separation");
        double du = upper / std::ceil(upper / 1.35);
        for (double end = upper; end > 0;) {
            double start = std::max(0., end - du);
            double delta = h * std::sinh(end);
            double span = fine.n / (m + 1 + k*a);
            if (delta - h * std::sinh(start) > span)
                start = std::asinh((delta - span) / h);
            if (!(start < end)) throw std::domain_error("angular precision limit");
            double length = end - start;
            for (int j = 0; j < fine.n; ++j) {
                double u = start + fine.x[j] * length;
                double angle = h * std::sinh(u);
                double weight = (h * length / (2*pi)) * std::cosh(u) * fine.w[j];
                double z = 2 * a * std::sin(angle/2);
                step(std::cos(angle), std::sin(angle), z*z, weight);
            }
            end = start;
        }
    }

    // On one straight axis the two-angle kernel is a convolution. Pass
    // squared chords on the larger ring to the scalar or wave kernel.
    template<class Scalar, class Kernel>
    void coaxial(double d, int modes, Scalar *g, Kernel green) const {
        auto sample = [&](double c, double chord2, double weight) {
            Scalar v = weight * green(chord2);
            g[0] += v;
            g[1] += c * v;
            double last = 1, now = c;
            for (int n = 2; n <= modes; ++n) {
                double next = 2*c*now - last;
                g[n] += next * v;
                last = now;
                now = next;
            }
        };
        if (d < 3*a) {
            double ridge = spacing ? std::hypot(d,spacing) : d;
            angles(ridge, [&](double c, double, double chord2, double weight) {
                sample(c, chord2, 2*weight);
            });
        } else {
            int n = std::max(extended, m + 3 + boost +
                int(std::ceil(16 / std::asinh(d/(2*a)) + 2*k*a)));
            if (n > max_ring_nodes) throw std::domain_error("ring sampling limit");
            const Fourier *grid = ring_grid(n);
            for (int i = 0; i < n; ++i) {
                double c = grid[i].data[1];
                sample(c, 2*a*a*(1-c), 1./n);
            }
        }
    }

    // The relative azimuth resolves the near-coincidence of the rings.
    // Integrate the other angle on a periodic grid, projecting into the
    // requested harmonics on both sides.
    template<class Scalar, class Kernel>
    void near(const Frame &x, const Frame &y, double d, double curvature,
              int l, Scalar (&g)[width][width], Kernel green) const {
        // The inner rim of a tight turn has longitudinal scale 1-a/R.
        // Increase the mean-angle rule to resolve this narrowing feature.
        int n = 24 + 2*m + 2*boost;
        if (curvature > 0) {
            double need = 2*m + 2 + (14 + q.n) / std::acosh(1/curvature);
            if (!(need <= max_ring_nodes)) throw std::domain_error("tight bend limit");
            n = std::max(n, int(std::ceil(need)));
        }
        const Fourier *grid = ring_grid(n);
        Vec delta = x.p - y.p;
        std::vector<std::array<Scalar,width>> inner(n);
        // The two panels share a transported frame at contact. Form the
        // difference before adding the small displacement around the ring.
        Vec de = (x.e-y.e)*test, df = (x.f-y.f)*test;
        if (spacing) {
            de = de + y.e*(test-source);
            df = df + y.f*(test-source);
        }
        // At the inside of a turn the distance between points with the
        // same azimuth shrinks by h = 1-a/R. Keep the smallest peak at
        // least half the width used in the relative-angle substitution.
        double ridge = d * std::min(1., 2*(1-curvature));
        if (spacing) ridge = std::hypot(ridge,spacing);
        angles(ridge, [&](double c, double s, double chord2, double weight) {
            double b = chord2/(2*a);
            if (spacing) b *= source/a;
            for (double sign : {-1., 1.}) {
                double sine = sign*s;
                Vec u = de + y.e*b - y.f*(source*sine);
                Vec v = df + y.f*b + y.e*(source*sine);
                for (int i = 0; i < n; ++i) {
                    double ct = grid[i].data[1], st = grid[i].data[2];
                    Fourier basis;
                    basis.set(l, c*ct - sine*st, c*st + sine*ct);
                    Scalar value = green(delta + u*ct + v*st, grid[i], basis)*(weight/n);
                    for (int j = 0; j < l; ++j) inner[i][j] += basis.data[j]*value;
                }
            }
        });
        for (int i = 0; i < n; ++i)
            for (int a = 0; a < l; ++a)
                for (int b = 0; b < l; ++b) g[a][b] += grid[i].data[a]*inner[i][b];
    }
};

// Integrate a pair of panels with the supplied straight and general ring
// interactions. Both the current and charge kernels use the same axial
// polynomials, parallel frames and graded near-contact coordinates.
template<class Interaction>
struct SweptPair : Interaction {
    using Interaction::r;
    using Interaction::p;
    using Interaction::q;
    double gap;  // intervening arclength from the end of q to the start of p
    bool straight;  // every panel between them, inclusive, is straight

    // Integrate a scalar separation on one side of zero. Sixth-power grading
    // resolves the log singularity. Subdivide large length/radius ratios.
    template<class Fn> void radial(double x, double y, double scale, bool singular, Fn fn) const {
        if (y <= x) return;
        // Resolve the logarithm also on intervals starting close to zero.
        if (singular && (x == 0. || (x < scale && y > 2.8*x))) {
            double edge = std::min(y, scale);
            double start = x == 0. ? 0. : std::pow(x/edge, 1./6);
            for (int i = 0; i < r.fine.n; ++i) {
                double t = start+(1-start)*r.fine.x[i];
                double jac = edge*t*t*t*t*t;
                fn(t*jac, 6*jac*r.fine.w[i]*(1-start));
            }
            x = edge;
        }
        while (x < y) {
            double h = std::min(y - x, 1.8*std::max(scale,x));
            if (r.k > 0) h = std::min(h, r.q.n/r.k);
            if (!(x+h > x)) throw std::domain_error("unresolved axial interval");
            for (int i = 0; i < r.q.n; ++i) fn(x+h*r.q.x[i], h*r.q.w[i]);
            x += h;
        }
    }

    // Same-axis conductors, parallel legs and individual circular sections.
    // At fixed z = d0 + s - sign*t the kernel is constant along the overlap.
    // Integrate both polynomial factors there exactly, including covariance.
    void convolution(bool arc) const {
        Frame x = p.start, y = q.start;
        const bool local = arc || straight;
        double sign = local || x.t.dot(y.t)>0 ? 1. : -1.;
        // Use arclength for contiguous pieces. Their origins can be many
        // metres from a millimetre-scale rim and need not subtract exactly.
        double d0 = local ? (&p == &q ? 0. : gap + q.length) : (x.p-y.p).dot(x.t);
        Vec offset = (x.p-y.p)-x.t*d0;
        // Between distinct layers the nearest axial feature has the
        // width of the radial gap, with no singularity at zero.
        double scale = local ? (r.spacing ? r.spacing : r.a)
                             : std::max(0., std::sqrt(offset.norm2()) - (r.test+r.source));
        double delta = sign*q.length;
        double ends[] = {d0, d0+p.length, d0-delta, d0+p.length-delta, 0.};
        std::sort(ends,ends+5);
        y.p = {};
        Panel section = q;
        section.start = y;
        for (int i = 0; i < 4; ++i) {
            double lo = ends[i], hi = ends[i+1];
            if (hi <= lo || hi <= d0 - std::max(0.,delta) ||
                lo >= d0+p.length - std::min(0.,delta)) continue;
            double dir = hi <= 0 ? -1. : 1.;
            radial(std::min(std::abs(lo),std::abs(hi)), std::max(std::abs(lo),std::abs(hi)),
                   scale, local && !r.spacing, [&](double v, double weight) {
                double z = dir*v, shift = z-d0;
                double left = std::max(0., shift+std::min(0.,delta));
                double right = std::min(p.length, shift+std::max(0.,delta));
                if (right <= left) return;
                double h = right-left, center = (left+right)/2;
                Weights w(weight*h,center/p.length,(center-shift)/delta,
                          h/p.length, h/delta);
                if (straight) {
                    this->coaxial(v,w);
                } else if (arc) {
                    this->general(section.at(z), y, w, true);
                } else {
                    x.p = offset + x.t*z;
                    this->general(x, y, w, false);
                }
            });
        }
    }

    // Different sections meeting at a common rim. A triangular Duffy split
    // and a cubic radial coordinate regularize the remaining x log(x).
    // Both coordinates are distances FROM the rim. This avoids subtracting
    // nearly identical points to evaluate the most singular samples.
    void corner(const Panel &a, const Panel &b, double ds, double dt) const {
        auto triangle = [&](double u, double w) {
            for (int j = 0; j < r.q.n; ++j) {
                double v = u*r.q.x[j];
                for (bool swap : {false,true}) {
                    double s = ds*(swap?v:u), t = dt*(swap?u:v);
                    Weights weights(w*r.q.w[j],s/p.length,1-t/q.length);
                    this->general(a.at(s), b.at(-t), weights, s+t <= 3.2*r.a);
                }
            }
        };
        if (r.spacing) {
            double span = ds+dt;
            radial(0., span, r.spacing, false, [&](double z, double w) {
                double u = z/span;
                triangle(u, w*u*ds*dt/span);
            });
        } else {
            for (int i = 0; i < r.fine.n; ++i) {
                double x = r.fine.x[i], u = x*x*x;
                triangle(u, 3*x*x*u*r.fine.w[i]*ds*dt);
            }
        }
    }

    // Nonparallel pieces. Bisect toward close endpoints, and compare remote
    // portions of the path against surface clearance, not just axis distance.
    void cross(const Panel &a, const Panel &b, double s0, double ds,
               double t0, double dt, int depth=0) const {
        if (depth > 96) throw std::domain_error("unresolved panel separation");
        Frame x = a.at(s0+ds/2), y = b.at(-t0-dt/2);
        Vec mid = x.p - y.p;
        double distance = std::sqrt(mid.norm2());
        if (gap + s0 + t0 + (ds+dt)/2 > 3.2*r.a) {
            double off = r.a * std::sqrt(x.t.cross(y.t).norm2());
            distance = std::max({distance-2*r.a,
                                 std::abs(mid.dot(x.t))-off,
                                 std::abs(mid.dot(y.t))-off});
        }
        if (ds+dt > 1.20*distance || (ds+dt)*r.k > r.q.n) {
            if (gap == 0 && s0 == 0 && t0 == 0 && ds+dt < 6*r.a &&
                std::max(ds,dt) < 4*std::min(ds,dt))
                return corner(a, b, ds, dt);
            if (ds >= dt) {
                cross(a, b, s0, ds/2, t0, dt, depth+1);
                cross(a, b, s0+ds/2, ds/2, t0, dt, depth+1);
            } else {
                cross(a, b, s0, ds, t0, dt/2, depth+1);
                cross(a, b, s0, ds, t0+dt/2, dt/2, depth+1);
            }
            return;
        }
        for (int i = 0; i < r.q.n; ++i) {
            double s = s0+ds*r.q.x[i];
            Frame test = a.at(s);
            for (int j = 0; j < r.q.n; ++j) {
                double t = t0+dt*r.q.x[j];
                double w = ds*dt*r.q.w[i]*r.q.w[j];
                this->general(test, b.at(-t), Weights(w,s/p.length,1-t/q.length),
                              gap+s+t <= 3.2*r.a);
            }
        }
    }
    void run() const {
        if (p.section == q.section && p.bend() != 0) return convolution(true);
        if (straight || (p.bend() == 0 && q.bend() == 0 &&
             std::min((p.start.t-q.start.t).norm2(), (p.start.t+q.start.t).norm2()) < 1e-26))
            return convolution(false);
        Panel a = p, b = q;
        a.start.p = {};
        if (gap == 0) {
            b.start = a.start;
        } else {
            b.start = q.at(q.length);
            b.start.p = b.start.p - p.start.p;
        }
        cross(a, b, 0, p.length, 0, q.length);
    }
};

template<class Step>
void swept_pairs(int n, const double *panels, double a, double k, Step step,
                 bool closed=false) {
    std::vector<Panel> mesh;
    for (int i = 0; i < n; ++i) {
        const Panel panel = unpack(panels + size_t(i)*16);
        if (!(panel.length > 0 && panel.length*k < 1024 && a*panel.bend() < 1))
            throw std::domain_error("invalid swept panel");
        mesh.push_back(panel);
    }
    // For a closed tube each pair has two possible intervening arcs.
    // Sum from the cut in both directions so a small gap across it never
    // involves subtracting two large path lengths. Include both panels
    // when testing whether the route lies on one straight axis.
    std::vector<double> prefix, suffix;
    int first_bend = n, last_bend = -1;
    if (closed) {
        prefix.resize(n+1);
        suffix.resize(n+1);
        for (int i = 0; i < n; ++i) {
            prefix[i+1] = prefix[i] + mesh[i].length;
            suffix[n-i-1] = suffix[n-i] + mesh[n-i-1].length;
            if (mesh[i].bend() != 0) {
                first_bend = std::min(first_bend, i);
                last_bend = i;
            }
        }
    }
    for (int i = 0; i < n; ++i) {
        bool straight = true;
        double gap = 0;
        for (int j = i; j >= 0; --j) {
            straight = straight && mesh[j].bend() == 0;
            // Preserve the exact overlap convolution within each section.
            // Otherwise orient the shorter gap from source to test, even
            // when it crosses the cut. A shared ring then has gap == 0.
            if (closed && mesh[i].section != mesh[j].section && suffix[i+1]+prefix[j] < gap)
                step(j, i, mesh[j], mesh[i], suffix[i+1]+prefix[j],
                     j < first_bend && i > last_bend);
            else
                step(i, j, mesh[i], mesh[j], gap, straight);
            if (j < i) gap += mesh[j].length;
        }
    }
}
}  // namespace
