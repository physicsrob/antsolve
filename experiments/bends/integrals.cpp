// Pair integrals on a swept open tube. See methods.md for restrictions.
// Returns three vector shapes per panel (left, right, hoop) and one scalar
// shape (surface divergence), each in real Fourier modes. Include two extra
// shapes for the quadratic mean axial current and its linear derivative.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <vector>

namespace {
using Z = std::complex<double>;
constexpr double pi = 3.14159265358979323846;
constexpr int max_order = 7;
constexpr int width = 2 * max_order + 3;  // allow one extra mode for the frame
constexpr int max_grid = 128;

struct Vec {
    double x, y, z;
    Vec operator+(Vec v) const { return {x + v.x, y + v.y, z + v.z}; }
    Vec operator-(Vec v) const { return {x - v.x, y - v.y, z - v.z}; }
    Vec operator*(double a) const { return {x * a, y * a, z * a}; }
    double dot(Vec v) const { return x * v.x + y * v.y + z * v.z; }
    double norm2() const { return dot(*this); }
};
struct Frame {
    Vec p, t, e, f;
};
struct Panel {
    Frame start;
    double u, v, length, section;
    double bend() const { return std::sqrt(u * u + v * v); }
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
struct Rule {
    int m, size, extended, boost;
    double a, k;
    Quadrature q, fine;
    Fourier grid[max_grid + 1][max_grid];
    Rule(int order, double radius, double wave, Quadrature base, Quadrature high)
        : m(order), size(2*m + 1), extended(size + 2),
          boost(std::max(0, base.n - 8)), a(radius), k(wave), q(base), fine(high) {
        for (int n = 1; n <= max_grid; ++n) {
            for (int i = 0; i < n; ++i) {
                double x = 2 * pi * i / n;
                grid[n][i].set(extended, std::cos(x), std::sin(x));
            }
        }
    }
    Z green(double d2) const {
        double d = std::sqrt(d2);
        return Z(std::cos(k*d), -std::sin(k*d)) * (1 / (4*pi*d));
    }
    // Resolve the ridge at angle difference zero. Inputs are the signed
    // difference (sine and cosine), squared chord, and normalized weight.
    template<class Step> void angles(double d, Step step) const {
        double h = d / a, upper = std::asinh(pi / h);
        int pieces = std::max(1, int(std::ceil(upper / 1.35)));
        double du = upper / pieces;
        for (int i = 0; i < pieces; ++i) {
            for (int j = 0; j < fine.n; ++j) {
                double u = (i + fine.x[j]) * du;
                double delta = h * std::sinh(u);
                double weight = (h * du / (2*pi)) * std::cosh(u) * fine.w[j];
                double z = 2 * a * std::sin(delta/2);
                step(std::cos(delta), std::sin(delta), z*z, weight);
            }
        }
    }
};

struct Pair {
    const Rule &r;
    const Panel &p, &q;
    Z *out;
    void add(int i, int j, const Weights &w, Z scalar, Z tt, Z tw, Z wt, Z ww) const {
        int n = r.size, v = 3*n+1, s = n+1;
        Z *a = out+i*v+j, *b = out+v*v+i*s+j;
        for (int h = 0; h < 2; ++h) {
            a[h*n*v] += w.w[h][0] * tt;
            a[h*n*v+n] += w.w[h][1] * tt;
            a[h*n*v+2*n] += w.w[h][2] * tw;
            a[2*n*v+h*n] += w.w[2][h] * wt;
        }
        a[2*n*(v+1)] += w.w[2][2] * ww;
        *b += w.w[2][2] * scalar;
        if (!i) {
            a[3*n*v] += w.w[3][0] * tt;
            a[3*n*v+n] += w.w[3][1] * tt;
            a[3*n*v+2*n] += w.w[3][2] * tw;
            b[n*s] += w.dx * scalar;
        }
        if (!j) {
            a[3*n] += w.w[0][3] * tt;
            a[n*v+3*n] += w.w[1][3] * tt;
            a[2*n*v+3*n] += w.w[2][3] * wt;
            b[n] += w.dy * scalar;
        }
        if (!i && !j) {
            a[3*n*(v+1)] += w.w[3][3] * tt;
            b[n*(s+1)] += w.dxy * scalar;
        }
    }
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
            int n = r.m + 3 + r.boost + int(std::ceil(16 / std::asinh(d/(2*r.a))));
            for (int i = 0; i < n; ++i) {
                double c = r.grid[n][i].data[1];
                sample(c, 2*r.a*r.a*(1-c), 1./n);
            }
        }
        add(0, 0, w, g[0], g[0], 0., 0., g[1]);
        for (int i = 1; i < r.size; ++i) {
            int m = (i+1)/2;
            add(i, i, w, 0.5*g[m], 0.5*g[m], 0., 0., 0.25*(g[m-1]+g[m+1]));
        }
    }

    // Transform the scalar Green function first. Tangent and metric factors
    // are linear combinations of the three harmonics (1, cos, sin).
    void separated(const Frame &x, const Frame &y, double d, Angular &g) const {
        double ratio = d/r.a - 1;
        int n = std::max(r.size+2, r.m+2+r.boost+int(std::ceil(24/std::log(ratio))));
        n = std::min(n, max_grid);
        const Fourier *grid = r.grid[n];
        Vec delta = x.p - y.p, source[max_grid];
        for (int j = 0; j < n; ++j) {
            auto f = grid[j].data;
            source[j] = y.e*(r.a*f[1]) + y.f*(r.a*f[2]);
        }
        int l = r.extended;
        double scale = 1./(n*n);
        for (int i = 0; i < n; ++i) {
            auto f = grid[i].data;
            Vec point = delta + x.e*(r.a*f[1]) + x.f*(r.a*f[2]);
            Z inner[width] = {};
            for (int j = 0; j < n; ++j) {
                Z v = r.green((point-source[j]).norm2()) * scale;
                for (int b = 0; b < l; ++b) inner[b] += grid[j].data[b]*v;
            }
            for (int a = 0; a < l; ++a) {
                for (int b = 0; b < l; ++b) g[a][b] += f[a]*inner[b];
            }
        }
    }

    void near(const Frame &x, const Frame &y, double d, Angular &g) const {
        int n = 24 + 2*r.m + 2*r.boost;
        int l = r.extended;
        const Fourier *grid = r.grid[n];
        Vec delta = x.p - y.p;
        Z inner[max_grid][width] = {};
        // The two panels share a transported frame at contact. Form the
        // difference before adding the small displacement around the ring.
        Vec de = (x.e-y.e)*r.a, df = (x.f-y.f)*r.a;
        r.angles(d, [&](double c, double s, double chord2, double weight) {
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
    // For each mode f_i return the inner products against h f_i,
    // -sin(phi) f_i and cos(phi) f_i. The latter two give the hoop vector.
    static void lift(const Z *g, int i, double u, double v, Z &t, Z &e, Z &f) {
        if (i == 0) {
            e = -g[2];
            f = g[1];
        } else {
            int n = (i+1)/2;
            Z c0 = g[n == 1 ? 0 : 2*n-3];
            Z s0 = n == 1 ? Z{} : g[2*n-2];
            Z c2 = g[2*n+1], s2 = g[2*n+2];
            if (i%2) {
                e = 0.5*(s0-s2);
                f = 0.5*(c0+c2);
            } else {
                e = 0.5*(c2-c0);
                f = 0.5*(s0+s2);
            }
        }
        t = g[i] - u*f + v*e;
    }

    void general(const Frame &x, const Frame &y, const Weights &w) const {
        Angular g = {};
        double d = std::sqrt((x.p-y.p).norm2());
        if (d < 3.2*r.a) near(x, y, d, g);
        else separated(x, y, d, g);
        const double tt = x.t.dot(y.t), te = x.t.dot(y.e), tf = x.t.dot(y.f);
        const double et = x.e.dot(y.t), ee = x.e.dot(y.e), ef = x.e.dot(y.f);
        const double ft = x.f.dot(y.t), fe = x.f.dot(y.e), ff = x.f.dot(y.f);
        for (int j = 0; j < r.size; ++j) {
            Z t[width], e[width], f[width];
            for (int i = 0; i < r.extended; ++i)
                lift(g[i], j, r.a*q.u, r.a*q.v, t[i], e[i], f[i]);
            for (int i = 0; i < r.size; ++i) {
                Z a,b,c,h,l,m,s,z,yf;
                lift(t, i, r.a*p.u, r.a*p.v, a,b,c);
                lift(e, i, r.a*p.u, r.a*p.v, h,l,m);
                lift(f, i, r.a*p.u, r.a*p.v, s,z,yf);
                add(i, j, w, g[i][j], tt*a, te*h + tf*s, et*b + ft*c,
                    ee*l + fe*m + ef*z + ff*yf);
            }
        }
    }

    // Integrate a scalar separation on one side of zero. Quartic grading
    // resolves the log singularity. Subdivide large length/radius ratios.
    template<class Fn> void radial(double x, double y, double scale, bool singular, Fn fn) const {
        if (y <= x) return;
        // A probe may cover only a tiny part of one long trial panel.
        // Resolve the logarithm also on intervals starting close to zero.
        if (singular && (x == 0. || (x < scale && y > 2.8*x))) {
            double edge = std::min(y, scale);
            double start = x == 0. ? 0. : std::sqrt(std::sqrt(x/edge));
            for (int i = 0; i < r.fine.n; ++i) {
                double t = start+(1-start)*r.fine.x[i];
                fn(edge*t*t*t*t, 4*edge*t*t*t*r.fine.w[i]*(1-start));
            }
            x = edge;
        }
        while (x < y) {
            double h = std::min(y - x, 1.8*std::max(scale,x));
            for (int i = 0; i < r.q.n; ++i) fn(x+h*r.q.x[i], h*r.q.w[i]);
            x += h;
        }
    }

    // Parallel lines (either orientation), or one circular arc. At fixed
    // z=d0+s-sign*t the kernel is constant along the overlap of the panels.
    // Average both linear hats analytically, including their covariance.
    void convolution(bool arc) const {
        const Frame &x = p.start, &y = q.start;
        double sign = arc || x.t.dot(y.t)>0 ? 1. : -1.;
        double d0 = (x.p-y.p).dot(x.t);
        Vec offset = (x.p-y.p)-x.t*d0;
        double len = std::sqrt(offset.norm2());
        bool common = !arc && len < r.a*1e-9;
        if (arc) {
            double b = p.bend();
            d0 = std::atan2(-p.normal().dot(y.t)/b, x.t.dot(y.t))/b;
            // Choose the image closest to the middle of the overlap.
            double mid = (p.length-q.length)/2;
            d0 = std::remainder(d0+mid, 2*pi/b)-mid;
        }
        double delta = sign*q.length;
        double ends[] = {d0, d0+p.length, d0-delta, d0+p.length-delta, 0.};
        for (double &z : ends) if (std::abs(z) < 1e-13) z = 0.;
        std::sort(ends,ends+5);
        for (int i = 0; i < 4; ++i) {
            double lo = ends[i], hi = ends[i+1];
            if (hi-lo <= 1e-14) continue;
            double dir = hi <= 0 ? -1. : 1.;
            bool singular = common || arc;
            double scale = singular ? r.a : len;
            radial(std::min(std::abs(lo),std::abs(hi)), std::max(std::abs(lo),std::abs(hi)),
                   scale, singular, [&](double v, double weight) {
                double z = dir*v, shift = z-d0;
                double left = std::max(0., shift+std::min(0.,delta));
                double right = std::min(p.length, shift+std::max(0.,delta));
                if (right <= left) return;
                double h = right-left, center = (left+right)/2;
                Weights w(weight*h,center/p.length,(center-shift)/delta,
                          h/p.length, h/delta);
                if (common) {
                    coaxial(v,w);
                } else if (arc) {
                    // Avoid subtracting global positions at vanishing separation.
                    Panel local = q;
                    local.start.p = {};
                    general(local.at(z), local.start, w);
                } else {
                    Frame observation = x;
                    observation.p = y.p + offset + x.t*z;
                    general(observation, y, w);
                }
            });
        }
    }
    // Different sections meeting at a common rim. Max distance from the
    // rim scales both coordinates. A squared radial map handles x log x.
    void corner(double s0, double ds, double t0, double dt) const {
        for (int i = 0; i < r.fine.n; ++i) {
            double x = r.fine.x[i], u = x*x;
            double w = 2*x*u*r.fine.w[i]*std::abs(ds*dt);
            for (int j = 0; j < r.q.n; ++j) {
                double v = u*r.q.x[j];
                for (bool swap : {false,true}) {
                    double s = s0+ds*(swap?v:u), t = t0+dt*(swap?u:v);
                    general(p.at(s),q.at(t),Weights(w*r.q.w[j],s/p.length,t/q.length));
                }
            }
        }
    }

    // Disjoint panels use tensor Gauss with geometric subdivision where
    // the nearest endpoint is much closer than the panel length.
    void cross(double s0, double ds, double t0, double dt) const {
        Vec mid = p.at(s0+ds/2).p-q.at(t0+dt/2).p;
        double distance = std::sqrt(mid.norm2());
        if (ds+dt > 1.20*distance) {
            if (ds+dt < 6*r.a && std::max(ds,dt) < 4*std::min(ds,dt)) {
                for (double u : {0., 1.}) {
                    for (double v : {0., 1.}) {
                        double s = s0+u*ds, t = t0+v*dt;
                        if ((p.at(s).p-q.at(t).p).norm2() < 1e-24)
                            return corner(s, (1-2*u)*ds, t, (1-2*v)*dt);
                    }
                }
            }
            if (ds >= dt) {
                cross(s0, ds/2, t0, dt);
                cross(s0+ds/2, ds/2, t0, dt);
            } else {
                cross(s0, ds, t0, dt/2);
                cross(s0, ds, t0+dt/2, dt/2);
            }
            return;
        }
        for (int i = 0; i < r.q.n; ++i) {
            double s = s0+ds*r.q.x[i];
            Frame x = p.at(s);
            for (int j = 0; j < r.q.n; ++j) {
                double t = t0+dt*r.q.x[j];
                double w = ds*dt*r.q.w[i]*r.q.w[j];
                general(x, q.at(t), Weights(w,s/p.length,t/q.length));
            }
        }
    }
    void run() const {
        if (p.section == q.section && p.bend() != 0) convolution(true);
        else if (p.bend() == 0 && q.bend() == 0 &&
                 std::min((p.start.t-q.start.t).norm2(), (p.start.t+q.start.t).norm2()) < 1e-26)
            convolution(false);
        else cross(0, p.length, 0, q.length);
    }
};
}  // namespace

extern "C" int integrate(int n, const double *panels, double a, double k, int m,
                         int order, const double *gauss, int high, const double *fine,
                         int threads, Z *out) {
    if (m < 0 || m > max_order || order < 4 || order > 20 || high < order) return -1;
    std::vector<Panel> mesh;
    for (int i = 0; i < n; ++i) mesh.push_back(unpack(panels+16*i));
    const Rule rule(m, a, k, {order,gauss,gauss+order}, {high,fine,fine+high});
    int v = 3*rule.size+1, s = rule.size+1;
    int block = v*v + s*s;
    #pragma omp parallel for schedule(dynamic) num_threads(threads)
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            auto index = (static_cast<size_t>(i)*(i+1))/2 + j;
            Pair{rule,mesh[i],mesh[j],out+block*index}.run();
        }
    }
    return 0;
}

// Rows on the identical surface, with independent cuts along the wire.
// Section IDs identify the same smooth arcs in both panel lists.
extern "C" int rectangular(int rows, const double *tests, int n, const double *panels,
                           double a, double k, int m, int order, const double *gauss,
                           int high, const double *fine, int threads, Z *out) {
    if (m < 0 || m > max_order || order < 4 || order > 20 || high < order) return -1;
    std::vector<Panel> mesh;
    for (int i = 0; i < n; ++i) mesh.push_back(unpack(panels+16*i));
    const Rule rule(m, a, k, {order,gauss,gauss+order}, {high,fine,fine+high});
    int v = 3*rule.size+1, s = rule.size+1;
    int block = v*v + s*s;
    #pragma omp parallel for schedule(dynamic) num_threads(threads)
    for (int i = 0; i < rows; ++i) {
        Panel row = unpack(tests+16*i);
        for (int j = 0; j < n; ++j) {
            auto index = static_cast<size_t>(i)*n+j;
            Pair{rule,row,mesh[j],out+block*index}.run();
        }
    }
    return 0;
}
