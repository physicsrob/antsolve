// Real Green function moments of the two charge sheets. The measure is
// ds dphi/(2 pi), so only the separation changes with the outer radius.
#include "_swept.hpp"
#include <new>

namespace {
using Moments = double[width][width];

Vec normal(const Frame &x, const Fourier &f) {
    return x.e*f.data[1] + x.f*f.data[2];
}

template<bool derivative>
struct Charge {
    const TubeRule &r;
    const Panel &p, &q;
    double *out;

    // radial = d dot (d' wrt the outer radius), d = test - source.
    double green(double d2, double radial) const {
        if (!(d2 > 0)) throw std::domain_error("coincident shell points");
        double d = std::sqrt(d2);
        double value = 1 / (4*pi*d);
        if (r.k > 0) {
            // d[cos(kR)/R]/dR = -(cos(kR) + kR sin(kR))/R².
            double u = r.k*d;
            if constexpr (derivative) value *= std::cos(u) + u*std::sin(u);
            else value *= std::cos(u);
        }
        if constexpr (derivative) value *= -radial/d2;
        return value;
    }

    // Fourier modes are constant in s. The additional linear mean on
    // each panel requires the first and mixed moments of the overlap.
    void add(int i, int j, const Weights &w, double g) const {
        int n = r.size+1;
        out[i*n+j] += w.w[2][2]*g;
        if (!i) out[r.size*n+j] += w.dx*g;
        if (!j) out[i*n+r.size] += w.dy*g;
        if (!i && !j) out[r.size*n+r.size] += w.dxy*g;
    }

    void coaxial(double d, const Weights &w) const {
        // R² = d² + (test-source)² + 4 test source sin²(delta/2).
        double g[max_order+2] = {};
        double ratio = std::min(r.test,r.source)/r.a;
        double base = d*d + r.spacing*r.spacing;
        r.coaxial(d, r.m, g, [&](double chord2) {
            double z = chord2*ratio;
            return green(base + z, r.spacing ? r.spacing + z/(2*r.a) : z/r.a);
        });
        add(0, 0, w, g[0]);
        for (int i = 1; i < r.size; ++i) add(i, i, w, 0.5*g[(i+1)/2]);
    }

    // Disjoint rings can have unrelated azimuths at their closest points.
    // Use the same periodic grids as the free-space tube interactions.
    void separated(const Frame &x, const Frame &y, Moments &g) const {
        int nt = ring_nodes(x,y,r.test,r.source,r.m,r.k,r.q.n);
        int ns = ring_nodes(y,x,r.source,r.test,r.m,r.k,r.q.n);
        const Fourier *t = ring_grid(nt), *s = ring_grid(ns);
        Vec source[max_ring_nodes], motion[max_ring_nodes];
        for (int j = 0; j < ns; ++j) {
            Vec v = normal(y,s[j]);
            source[j] = v*r.source;
            if constexpr (derivative) motion[j] = r.source >= r.test ? v : Vec{};
        }
        Vec delta = x.p-y.p;
        double scale = 1./(nt*ns);
        for (int i = 0; i < nt; ++i) {
            Vec u = normal(x,t[i]);
            Vec point = delta + u*r.test;
            if (r.test < r.source) u = {};
            double inner[width] = {};
            for (int j = 0; j < ns; ++j) {
                Vec d = point-source[j];
                double radial = 0.;
                if constexpr (derivative) radial = d.dot(u-motion[j]);
                double value = scale*green(d.norm2(),radial);
                for (int b = 0; b < r.size; ++b) inner[b] += s[j].data[b]*value;
            }
            for (int a = 0; a < r.size; ++a)
                for (int b = 0; b < r.size; ++b) g[a][b] += t[i].data[a]*inner[b];
        }
    }

    void general(const Frame &x, const Frame &y, const Weights &w, bool local) const {
        Moments g = {};
        Vec delta = x.p-y.p;
        double distance = std::sqrt(delta.norm2());
        if (local && distance < 3.2*r.a) {
            auto kernel = [&](Vec d, const Fourier &t, const Fourier &s) {
                double radial = 0.;
                if constexpr (derivative) {
                    // On one sheet, form the normal difference from the
                    // small displacement already resolved by the angle rule.
                    if (r.test == r.source) radial = d.dot(d-delta)/r.a;
                    else if (r.test > r.source) radial = d.dot(normal(x,t));
                    else radial = -d.dot(normal(y,s));
                }
                return green(d.norm2(),radial);
            };
            r.near(x,y,distance,r.a*std::max(p.bend(),q.bend()),r.size,g,kernel);
        } else separated(x,y,g);
        for (int i = 0; i < r.size; ++i)
            for (int j = 0; j < r.size; ++j) add(i,j,w,g[i][j]);
    }
};

template<bool derivative>
void assemble(int n, const double *panels, double a, double b, int m, double k,
              Quadrature base, Quadrature fine, bool closed, double *out) {
    const int stride = 2*m+2;
    const size_t size = 2*size_t(n)*stride;
    swept_pairs(n, panels, b, k, [&](int i, int j, const Panel &p, const Panel &q,
                                     double gap, bool straight) {
        for (int x = 0; x < 2; ++x) for (int y = 0; y < 2; ++y) {
            if (derivative && !x && !y) continue;
            if (i == j && x > y) continue;
            TubeRule rule(m,x ? b : a,y ? b : a,k,base,fine);
            double block[width*width] = {};
            SweptPair<Charge<derivative>>{{rule,p,q,block},gap,straight}.run();
            size_t row = (x*n+i)*stride, col = (y*n+j)*stride;
            for (int u = 0; u < stride; ++u) for (int v = 0; v < stride; ++v) {
                double value = block[u*stride+v];
                if (row == col) value = 0.5*(value+block[v*stride+u]);
                out[(row+u)*size+col+v] = out[(col+v)*size+row+u] = value;
            }
        }
    }, closed);
}
}  // namespace

extern "C" int shell_gram(int n, const double *panels, double a, double b, int m, double k,
                          int order, const double *gauss, const double *fine,
                          int derivative, int closed, double *out) noexcept {
    try {
        if (!(n > 0 && a > 0 && b > a && m >= 0 && m <= max_order &&
              k >= 0 && order >= 4 && order <= 20)) return 3;
        if (!(2*k*b < max_ring_nodes - 40)) return 2;
        int high = order+6;
        auto fn = derivative ? assemble<true> : assemble<false>;
        fn(n, panels, a, b, m, k, {order,gauss,gauss+order}, {high,fine,fine+high}, closed, out);
        return 0;
    } catch (const std::bad_alloc &) {
        return 1;
    } catch (const std::domain_error &) {
        return 2;
    } catch (...) {
        return 3;
    }
}
