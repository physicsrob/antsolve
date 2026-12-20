// Free-space reactions between disjoint surfaces, peak exp(+j omega t).
// Each triangle uses normalized area and fluxes in amperes. Translation
// differentiates only the kernel. The two current shapes move rigidly.
#include "_triangles.hpp"
#include <cstddef>
#include <new>

namespace {
struct Rule {
    int n;
    const double *points;
};

// All child coordinates are relative to the ORIGINAL triangle centroid.
// Bisection changes only the integration region, never the current basis.
struct Panel {
    V a, b, c, center;
    double radius;
    std::vector<Point> nodes;

    Panel(V a, V b, V c, double mass, Rule rule)
        : a(a), b(b), c(c), center((a+b+c)*(1./3)) {
        radius = std::max({(a-center).norm(),(b-center).norm(),(c-center).norm()});
        nodes.reserve(rule.n);
        for (int i=0; i<rule.n; ++i) {
            const double *w = rule.points + 4*i;
            nodes.push_back({a*w[0]+b*w[1]+c*w[2], mass*w[3]});
        }
    }

    template<class F>
    void split(double mass, Rule rule, F apply) const {
        V p=a, q=b, tip=c;
        double ab=(a-b).norm(), bc=(b-c).norm(), ca=(c-a).norm();
        // A rigid rotation must not change which equal-length edge is split.
        const double longest=std::max({ab,bc,ca})*(1.-1e-12);
        if (ab<longest) {
            if (bc>=longest) { p=b; q=c; tip=a; }
            else { p=c; q=a; tip=b; }
        }
        V mid = (p+q)*.5;
        apply(Panel(p,mid,tip,mass,rule));
        apply(Panel(mid,q,tip,mass,rule));
    }
};

V read(const double *p) { return {p[0],p[1],p[2]}; }

struct Face {
    V center;
    Panel full;
    const int *map;

    Face(const double *p, const int *map, Rule rule)
        : center((read(p)+read(p+3)+read(p+6))*(1./3)),
          full(read(p)-center,read(p+3)-center,read(p+6)-center,1,rule), map(map) {}
};

constexpr V axes[] = {{1,0,0},{0,1,0},{0,0,1}};

// With G = exp(-j k r)/r and d = x-y, grad G = h d,
// Hess G = h Id + q d d^T. Protect the small imaginary parts for kr << 1.
struct Radial {
    Z g, h, q;
    template<bool magnetic, bool derivative>
    void set(double k, double weight, double r2) {
        const double r=std::sqrt(r2), u=k*r, v=u*u;
        const double c=std::cos(u), s=std::sin(u), w=weight/r;
        g = {w*c, -w*s};
        if constexpr (magnetic || derivative) {
            const double im = u<0.03 ? u*v*(1./3-v*(1./30-v*(1./840-v/45360))) : s-u*c;
            h = Z(-c-u*s,im)*(w/r2);
        }
        if constexpr (magnetic && derivative) {
            const double im = u<0.03 ? u*v*v*(-1./15+v*(1./210-v/7560)) : (v-3)*s+3*u*c;
            q = Z((3-v)*c+3*u*s,im)*(w/(r2*r2));
        }
    }
};

struct Unresolved {};

struct Layout {
    size_t nt, ns;
    bool target_dielectric, source_dielectric;
};

template<bool magnetic, bool derivative>
struct Pair {
    const V dc;
    const double k;
    const Rule rule;
    ComplexIntegrals sums[derivative ? 3 : 1]{};
    Integrals re{}, im{};
    int leaves = 0;

    void evaluate(const Panel &t, const Panel &s, int depth=0, double mt=1, double ms=1) {
        // Control the variation of both 1/r and the phase. Check both
        // supports, including skinny tube facets and nearby sheet edges.
        const V delta = dc + (t.center-s.center);
        const double radius=std::max(t.radius,s.radius);
        if (radius>0.34*delta.norm() || k*radius>0.85) {
            if (depth>=40) throw Unresolved{};
            // A tie must not privilege the test side. Split both panels
            // so the quadrature is unchanged by reciprocal exchange.
            if (std::abs(t.radius-s.radius)<=1e-12*radius) {
                t.split(.5*mt,rule,[&](const Panel &a){
                    s.split(.5*ms,rule,[&](const Panel &b){
                        evaluate(a,b,depth+2,.5*mt,.5*ms);
                    });
                });
            } else if (t.radius>s.radius) {
                t.split(.5*mt,rule,[&](const Panel &a){ evaluate(a,s,depth+1,.5*mt,ms); });
            } else {
                s.split(.5*ms,rule,[&](const Panel &b){ evaluate(t,b,depth+1,mt,.5*ms); });
            }
            return;
        }
        if (++leaves>16384) throw Unresolved{};
        for (const auto &x:t.nodes) for (const auto &y:s.nodes) {
            const V d=dc+(x.offset-y.offset);
            Radial f;
            f.set<magnetic,derivative>(k,x.weight*y.weight,d.dot(d));
            if constexpr (!derivative) {
                if constexpr (magnetic) {
                    sums[0].add(x.offset,y.offset,d,f.g,f.h);
                } else {
                    sums[0].re.g.add(f.g.real(),x.offset,y.offset);
                    sums[0].im.g.add(f.g.imag(),x.offset,y.offset);
                }
            } else {
                if constexpr (magnetic) {
                    re.curl(f.h.real(),x.offset,d);
                    im.curl(f.h.imag(),x.offset,d);
                }
                const double component[] = {d.x,d.y,d.z};
                for (int l=0; l<3; ++l) {
                    const double u=component[l];
                    sums[l].re.g.add(f.h.real()*u,x.offset,y.offset);
                    sums[l].im.g.add(f.h.imag()*u,x.offset,y.offset);
                    if constexpr (magnetic) {
                        const V dr=axes[l]*f.h.real()+d*(f.q.real()*u);
                        const V di=axes[l]*f.h.imag()+d*(f.q.imag()*u);
                        sums[l].re.curl(1.,x.offset,dr);
                        sums[l].im.curl(1.,x.offset,di);
                    }
                }
            }
        }
    }

    void write(const Face &t, const Face &s, Layout layout, Z *out) const {
        const auto [nt,ns,target_dielectric,source_dielectric] = layout;
        const size_t rows = target_dielectric ? 2*nt : nt;
        const size_t cols = source_dielectric ? 2*ns : ns;
        const V x[] = {t.full.a,t.full.b,t.full.c};
        const V y[] = {s.full.a,s.full.b,s.full.c};
        for (int i=0; i<3; ++i) for (int j=0; j<3; ++j) {
            const int r=t.map[i], c=s.map[j];
            if (!r || !c) continue; // no current crossing an open boundary
            const double sign = (r<0)==(c<0) ? 1. : -1.;
            const size_t pos = size_t(std::abs(r)-1)*cols + (std::abs(c)-1);
            for (int l=0; l<(derivative?3:1); ++l) {
                Z *p = out+pos+size_t(l)*rows*cols;
                const auto &m=sums[l];
                const Z scalar(m.re.g.s,m.im.g.s);
                // The weak electric test uses the surface divergence on
                // both sides. Each signed half edge has unit total divergence.
                const Z electric = sign*Z(0,k)*(m.current(x[i],y[j])-scalar/(k*k));
                *p += electric;
                if constexpr (magnetic) {
                    Z curl=m.magnetic(x[i],y[j]-dc);
                    if constexpr (derivative) {
                        // magnetic() replaces y by x inside grad G cross y.
                        // Its free source vertex y[j]-dc also moves in this frame.
                        curl += .25*Z(axes[l].dot(re.moment-x[i].cross(re.grad)),
                                      axes[l].dot(im.moment-x[i].cross(im.grad)));
                    }
                    // Air duality for [J, M/eta] tested by [-E, -eta H].
                    // Reuse both moments for every block, also for slopes.
                    if (target_dielectric) p[nt*cols] -= sign*curl;
                    if (source_dielectric) {
                        p[ns] += sign*curl;
                        if (target_dielectric) p[nt*cols+ns] += electric;
                    }
                }
            }
        }
    }
};

template<bool magnetic, bool derivative>
void fill_reactions(const std::vector<Face> &targets, const std::vector<Face> &sources,
                    Layout layout, double k, V shift, Rule rule, Z *out) {
    for (const auto &t:targets) for (const auto &s:sources) {
        Pair<magnetic,derivative> pair{t.center-s.center+shift,k,rule};
        pair.evaluate(t.full,s.full);
        pair.write(t,s,layout,out);
    }
}
} // namespace

extern "C" int mutual(
    int ft, const double *xt, const int *mt, int nt,
    int fs, const double *xs, const int *ms, int ns,
    double k, const double *shift, int nq, const double *quad,
    int target_dielectric, int source_dielectric, int derivative, Z *out
) {
    try {
        const Rule rule{nq,quad};
        std::vector<Face> t,s;
        t.reserve(ft);
        s.reserve(fs);
        for(int i=0; i<ft; ++i) t.emplace_back(xt+9*size_t(i),mt+3*size_t(i),rule);
        for(int i=0; i<fs; ++i) s.emplace_back(xs+9*size_t(i),ms+3*size_t(i),rule);
        const Layout layout{size_t(nt),size_t(ns),bool(target_dielectric),bool(source_dielectric)};
        auto fn = (target_dielectric || source_dielectric)
            ? (derivative ? fill_reactions<true,true> : fill_reactions<true,false>)
            : (derivative ? fill_reactions<false,true> : fill_reactions<false,false>);
        fn(t,s,layout,k,read(shift),rule,out);
        return 0;
    } catch(const Unresolved &) {
        return 1;
    } catch(const std::bad_alloc &) {
        return 2;
    } catch(...) {
        return 3;
    }
}
