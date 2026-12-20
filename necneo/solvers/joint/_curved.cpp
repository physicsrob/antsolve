// Swept circular panels. The axial and angular changes of variables follow
// experiments/bends/methods.md. Both joins and smooth turns retain the full
// mixed current space including the quadratic mean axial correction.
#include "_separated.hpp"
#include <new>

namespace {
struct TubeRule {
    int m, size, extended, boost;
    double a, k;
    Quadrature q, fine;
    TubeRule(int order, double radius, double wave, Quadrature base, Quadrature high)
        : m(order), size(2*m + 1), extended(size + 2),
          boost(std::max(0, base.n - 8)), a(radius), k(wave), q(base), fine(high) {}
    Z green(double d2) const {
        double d = std::sqrt(d2);
        if (!(d > 0)) throw std::domain_error("coincident surface points");
        return Z(std::cos(k*d), -std::sin(k*d)) * (1 / (4*pi*d));
    }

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
};

struct Pair {
    const TubeRule &r;
    const Panel &p, &q;
    Z *out;
    double gap;  // arclength between the panels along this one open path
    bool straight;  // every panel between them, inclusive, is straight
    // On one straight axis the two-angle kernel is a convolution.
    void coaxial(double d, const Weights &w) const {
        Z g[max_order+2] = {};
        auto sample = [&](double c, double chord2, double weight) {
            Z v = weight * r.green(d*d + chord2);
            g[0] += v;
            g[1] += c * v;
            double last = 1, now = c;
            for (int n = 2; n <= r.m+1; ++n) {
                double next = 2*c*now - last;
                g[n] += next * v;
                last = now;
                now = next;
            }
        };
        if (d < 3*r.a) {
            r.angles(d, [&](double c, double, double chord2, double weight) {
                sample(c, chord2, 2*weight);
            });
        } else {
            int n = std::max(r.extended, r.m + 3 + r.boost +
                int(std::ceil(16 / std::asinh(d/(2*r.a)) + 2*r.k*r.a)));
            if (n > max_ring_nodes) throw std::domain_error("ring sampling limit");
            const Fourier *grid = ring_grid(n);
            for (int i = 0; i < n; ++i) {
                double c = grid[i].data[1];
                sample(c, 2*r.a*r.a*(1-c), 1./n);
            }
        }
        add(0, 0, r.size, r.size, w, g[0], g[0], 0., 0., g[1], out);
        for (int i = 1; i < r.size; ++i) {
            int m = (i+1)/2;
            add(i, i, r.size, r.size, w, 0.5*g[m], 0.5*g[m], 0., 0., 0.25*(g[m-1]+g[m+1]), out);
        }
    }

    void near(const Frame &x, const Frame &y, double d, Angular &g) const {
        // The inner rim of a tight turn has longitudinal scale 1-a/R.
        // Increase the mean-angle rule to resolve this narrowing feature.
        int n = 24 + 2*r.m + 2*r.boost;
        double curvature = r.a * std::max(p.bend(), q.bend());
        if (curvature > 0) {
            double need = 2*r.m + 2 + (14 + r.q.n) / std::acosh(1/curvature);
            if (!(need <= max_ring_nodes)) throw std::domain_error("tight bend limit");
            n = std::max(n, int(std::ceil(need)));
        }
        int l = r.extended;
        const Fourier *grid = ring_grid(n);
        Vec delta = x.p - y.p;
        std::vector<std::array<Z,width>> inner(n);
        // The two panels share a transported frame at contact. Form the
        // difference before adding the small displacement around the ring.
        Vec de = (x.e-y.e)*r.a, df = (x.f-y.f)*r.a;
        // At the inside of a turn the distance between points with the
        // same azimuth shrinks by h = 1-a/R. Keep the smallest peak at
        // least half the width used in the relative-angle substitution.
        double ridge = d * std::min(1., 2*(1-curvature));
        r.angles(ridge, [&](double c, double s, double chord2, double weight) {
            double b = chord2/(2*r.a);
            for (double sign : {-1., 1.}) {
                double sine = sign*s;
                Vec u = de + y.e*b - y.f*(r.a*sine);
                Vec v = df + y.f*b + y.e*(r.a*sine);
                for (int i = 0; i < n; ++i) {
                    double ct = grid[i].data[1], st = grid[i].data[2];
                    Z value = r.green((delta + u*ct + v*st).norm2())*(weight/n);
                    Fourier basis;
                    basis.set(l, c*ct - sine*st, c*st + sine*ct);
                    for (int j = 0; j < l; ++j) inner[i][j] += basis.data[j]*value;
                }
            }
        });
        for (int i = 0; i < n; ++i)
            for (int a = 0; a < l; ++a)
                for (int b = 0; b < l; ++b) g[a][b] += grid[i].data[a]*inner[i][b];
    }
    void general(const Frame &x, const Frame &y, const Weights &w, bool local) const {
        Angular g = {};
        double d = std::sqrt((x.p-y.p).norm2());
        // A return leg a few radii away is disjoint. Its closest points can
        // be at unrelated azimuths, so never assume a shared frame there.
        if (local && d < 3.2*r.a) near(x, y, d, g);
        else separated<false>(x, y, r.a, r.a, r.m, r.m, r.k, r.q.n, &g);
        accumulate(g, x, y, r.a*p.u, r.a*p.v, r.a*q.u, r.a*q.v, r.size, r.size, w, out);
    }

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
            double h = std::min({y - x, 1.8*std::max(scale,x), r.q.n/r.k});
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
        double scale = local ? r.a : std::max(0., std::sqrt(offset.norm2()) - 2*r.a);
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
                   scale, local, [&](double v, double weight) {
                double z = dir*v, shift = z-d0;
                double left = std::max(0., shift+std::min(0.,delta));
                double right = std::min(p.length, shift+std::max(0.,delta));
                if (right <= left) return;
                double h = right-left, center = (left+right)/2;
                Weights w(weight*h,center/p.length,(center-shift)/delta,
                          h/p.length, h/delta);
                if (straight) {
                    coaxial(v,w);
                } else if (arc) {
                    general(section.at(z), y, w, true);
                } else {
                    x.p = offset + x.t*z;
                    general(x, y, w, false);
                }
            });
        }
    }

    // Different sections meeting at a common rim. A triangular Duffy split
    // and a cubic radial coordinate regularize the remaining x log(x).
    // Both coordinates are distances FROM the rim. This avoids subtracting
    // nearly identical points to evaluate the most singular samples.
    void corner(const Panel &a, const Panel &b, double ds, double dt) const {
        for (int i = 0; i < r.fine.n; ++i) {
            double x = r.fine.x[i], u = x*x*x;
            double w = 3*x*x*u*r.fine.w[i]*ds*dt;
            for (int j = 0; j < r.q.n; ++j) {
                double v = u*r.q.x[j];
                for (bool swap : {false,true}) {
                    double s = ds*(swap?v:u), t = dt*(swap?u:v);
                    general(a.at(s), b.at(-t), Weights(w*r.q.w[j],s/p.length,1-t/q.length),
                            s+t <= 3.2*r.a);
                }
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
                general(test, b.at(-t), Weights(w,s/p.length,1-t/q.length),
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
}  // namespace

extern "C" int tube_matrix(int n, const double *panels, double a, double k, int m,
                           int order, const double *gauss, const double *fine,
                           int unknowns, int nv, const int *rv, const int *cv, const double *vv,
                           int nd, const int *rd, const int *cd, const double *vd, Z *out) noexcept {
    try {
        if (order < 4 || order > 20 || !(a > 0 && k > 0)) return 3;
        Projection lift(n, unknowns, m, {nv,rv,cv,vv}, {nd,rd,cd,vd});
        const int high = order + 6;
        const TubeRule rule(m, a, k, {order,gauss,gauss+order}, {high,fine,fine+high});
        if (!(2*k*a < max_ring_nodes - 40)) return 2;
        std::vector<Panel> mesh;
        for (int i = 0; i < n; ++i) {
            const Panel panel = unpack(panels + size_t(i)*16);
            if (!(panel.length > 0 && panel.length*k < 1024 && a*panel.bend() < 1))
                return 2;
            mesh.push_back(panel);
        }
        std::vector<Z> block(lift.nv()*lift.nv() + lift.nd()*lift.nd());
        for (int i = 0; i < n; ++i) {
            bool straight = true;
            double gap = 0;
            for (int j = i; j >= 0; --j) {
                straight = straight && mesh[j].bend() == 0;
                std::fill(block.begin(), block.end(), Z{});
                Pair{rule,mesh[i],mesh[j],block.data(),gap,straight}.run();
                project(lift, i, lift, j, block.data(), out, true);
                if (j < i) gap += mesh[j].length;
            }
        }
        return 0;
    } catch (const std::bad_alloc &) {
        return 1;
    } catch (const std::domain_error &) {
        return 2;
    } catch (...) {
        return 3;
    }
}
