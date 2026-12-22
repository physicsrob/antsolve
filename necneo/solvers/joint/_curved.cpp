// Swept circular panels. The axial and angular changes of variables follow
// experiments/bends/methods.md. Both joins and smooth turns retain the full
// mixed current space including the quadratic mean axial correction.
#include "_swept.hpp"
#include <new>

namespace {
struct Pair {
    const TubeRule &r;
    const Panel &p, &q;
    Z *out;
    Z green(double d2) const {
        double d = std::sqrt(d2);
        if (!(d > 0)) throw std::domain_error("coincident surface points");
        return Z(std::cos(r.k*d), -std::sin(r.k*d)) * (1 / (4*pi*d));
    }

    // On one straight axis the two-angle kernel is a convolution.
    void coaxial(double d, const Weights &w) const {
        Z g[max_order+2] = {};
        r.coaxial(d, r.m+1, g, [&](double chord2) { return green(d*d + chord2); });
        add(0, 0, r.size, r.size, w, g[0], g[0], 0., 0., g[1], out);
        for (int i = 1; i < r.size; ++i) {
            int m = (i+1)/2;
            add(i, i, r.size, r.size, w, 0.5*g[m], 0.5*g[m], 0., 0., 0.25*(g[m-1]+g[m+1]), out);
        }
    }

    void general(const Frame &x, const Frame &y, const Weights &w, bool local) const {
        Angular g = {};
        double d = std::sqrt((x.p-y.p).norm2());
        // A return leg a few radii away is disjoint. Its closest points can
        // be at unrelated azimuths, so never assume a shared frame there.
        if (local && d < 3.2*r.a)
            r.near(x, y, d, r.a*std::max(p.bend(),q.bend()), r.extended, g,
                   [&](Vec u, const Fourier &, const Fourier &) { return green(u.norm2()); });
        else separated<false>(x, y, r.a, r.a, r.m, r.m, r.k, r.q.n, &g);
        accumulate(g, x, y, r.a*p.u, r.a*p.v, r.a*q.u, r.a*q.v, r.size, r.size, w, out);
    }
};
}  // namespace

extern "C" int tube_matrix(int n, const double *panels, double a, double k, int m,
                           int order, const double *gauss, const double *fine,
                           int unknowns, int nv, const int *rv, const int *cv, const double *vv,
                           int nd, const int *rd, const int *cd, const double *vd,
                           int closed, Z *out) noexcept {
    try {
        if (order < 4 || order > 20 || !(a > 0 && k > 0)) return 3;
        Projection lift(n, unknowns, m, {nv,rv,cv,vv}, {nd,rd,cd,vd});
        const int high = order + 6;
        const TubeRule rule(m, a, a, k, {order,gauss,gauss+order}, {high,fine,fine+high});
        if (!(2*k*a < max_ring_nodes - 40)) return 2;
        std::vector<Z> block(lift.nv()*lift.nv() + lift.nd()*lift.nd());
        swept_pairs(n, panels, a, k, [&](int i, int j, const Panel &p, const Panel &q,
                                         double gap, bool straight) {
            std::fill(block.begin(), block.end(), Z{});
            SweptPair<Pair>{{rule,p,q,block.data()},gap,straight}.run();
            project(lift, i, lift, j, block.data(), out, true);
        }, closed);
        return 0;
    } catch (const std::bad_alloc &) {
        return 1;
    } catch (const std::domain_error &) {
        return 2;
    } catch (...) {
        return 3;
    }
}
