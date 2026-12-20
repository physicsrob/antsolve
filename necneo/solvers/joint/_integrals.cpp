// Galerkin interaction within a single surface, with optional electric
// and magnetic transmission currents. The half-edge signs in map refer
// to total crossing current rather than current density.
#include "_triangles.hpp"
#include <new>

namespace {
// Interior or exterior wave number k. The derivative mode integrates
// dG/d(epsilon_r) = -j k0^2 exp(-jkR)/(2k), including the same subtractions.
template<bool dielectric>
void pair_block(const Triangle &t, const Triangle &s, double k0, Z eps,
                bool derivative, double cutoff, Z *l, Z *m, Z *n) {
    V dc=t.center-s.center;
    Z k=k0*std::sqrt(eps), kk=k*k;
    double k02=k0*k0;
    bool close=dc.norm() < cutoff*(t.radius+s.radius);
    Integrals sing[3]{};
    bool flat=t.normal.cross(s.normal).norm()<1e-13 &&
              std::abs(dc.dot(s.normal))<1e-13*(s.radius+t.radius);
    if (close) {
        // The analytic source integral resolves the larger triangle.
        // For comparable radii we average both directions of testing.
        auto direct = [&](const Triangle &a, const Triangle &b, Integrals (&mom)[3]) {
            for (auto q : a.outer) static_source(a.center-b.center+q.offset,b,flat,q,mom);
        };
        if (s.radius >= 2*t.radius) {
            direct(t,s,sing);
        } else if (t.radius >= 2*s.radius) {
            direct(s,t,sing);
            for (auto &m : sing) {
                std::swap(m.g.x,m.g.y);
                m.moment = dc.cross(m.grad)-m.moment;
                m.grad = V{}-m.grad;
            }
        } else {
            direct(t,s,sing);
            Integrals back[3]{};
            if (&s==&t) std::copy(sing,sing+3,back);
            else direct(s,t,back);
            for(int i=0;i<3;++i) {
                auto &m=sing[i];
                auto &v=back[i];
                m.g.s=(m.g.s+v.g.s)*0.5;
                m.g.xy=(m.g.xy+v.g.xy)*0.5;
                m.g.x=(m.g.x+v.g.y)*0.5;
                m.g.y=(m.g.y+v.g.x)*0.5;
                m.moment=(m.moment+dc.cross(v.grad)-v.moment)*0.5;
                m.grad=(m.grad-v.grad)*0.5;
            }
        }
    }
    Z p[]={1.,-kk/2.,kk*kk/24.};
    Z dp[]={0.,-k02/2.,k02*kk/12.};
    ComplexIntegrals integrals{}, extra{};
    for(auto tx:t.smooth) for(auto sy:s.smooth) {
        V d=dc+tx.offset-sy.offset;
        double r=d.norm();
        Z z=Z(k.imag()*r,-k.real()*r), e=std::exp(z);
        Z g=Z(k.imag(),-k.real()), f=0.;
        Z dg=Z(0,-k02/2.)*e/k, df=0.;
        if(r>0) {
            g=e/r;
            f=(z-1.)*g/(r*r);
            if(derivative) df=-0.5*k02*g;
            if(close) {
                g-=1./r+r*(p[1]+r*r*p[2]);
                f-=(-1./(r*r)+p[1]+3.*r*r*p[2])/r;
                if(derivative) {
                    dg-=r*(dp[1]+r*r*dp[2]);
                    df-=(dp[1]+3.*r*r*dp[2])/r;
                }
            }
        }
        double w=tx.weight*sy.weight;
        integrals.add(tx.offset,sy.offset,d,w*g,w*f);
        if(derivative) extra.add(tx.offset,sy.offset,d,w*dg,w*df);
    }
    Z scalar(integrals.re.g.s,integrals.im.g.s), ds(extra.re.g.s,extra.im.g.s);
    if(close) for(int i=0;i<3;++i) {
        scalar+=p[i]*sing[i].g.s;
        if(derivative) ds+=dp[i]*sing[i].g.s;
    }
    for(int i=0; i<3; ++i) for(int j=0; j<3; ++j) {
        V a=t.vertex[i], b=s.vertex[j];
        Z value=integrals.current(a,b);
        Z dv=derivative ? extra.current(a,b) : Z{};
        Z curl=(derivative ? extra : integrals).magnetic(a,b-dc);
        if(close) for(int r=0;r<3;++r) {
            double part=sing[r].current(a,b);
            value+=p[r]*part;
            if(derivative) dv+=dp[r]*part;
            curl+=(derivative ? dp[r] : p[r])*sing[r].magnetic(a,b-dc);
        }
        int ix=3*i+j;
        // After scaling magnetic currents by eta0 and H rows by eta0,
        // the common factor for all four blocks is eta0/(4 pi).
        l[ix]=Z(0,k0)*(derivative ? dv+(scalar/eps-ds)/kk : value-scalar/kk);
        if (!dielectric) continue;
        n[ix]=Z(0,k0)*(derivative ? value+eps*dv-ds/k02 : eps*value-scalar/k02);
        m[ix]=flat ? Z{} : curl;
    }
}


// Half of the triangle pairs suffice. Transposition applies to each L,
// K, N block separately. Distinct test/source loop orders for a single
// triangle produce a tiny antisymmetric roundoff error; remove it too.
template<bool dielectric>
void assemble(const std::vector<Triangle>& mesh, const int* map, int ne,
              double k0, Z epsilon, double cutoff, bool derivative, Z* output) {
    const size_t width = size_t(ne)*(dielectric ? 2 : 1);
    for(size_t i=0;i<mesh.size();++i) for(size_t j=0;j<=i;++j) {
        Z l[9],m[9],n[9];
        pair_block<dielectric>(mesh[i],mesh[j],k0,epsilon,derivative,cutoff,l,m,n);
        for(int a=0;a<3;++a) for(int b=0;b<3;++b) {
            int x=map[3*i+a], y=map[3*j+b], q=3*a+b;
            if (!x || !y) continue; // free rim
            int row=std::abs(x)-1, col=std::abs(y)-1;
            double sign=(x<0)==(y<0) ? 1. : -1.;
            if (i==j) sign*=0.5;
            auto put = [&](int r,int c) {
                Z* at=output+size_t(r)*width+c;
                at[0]+=sign*l[q];
                if (dielectric) {
                    at[ne]+=sign*m[q];
                    at[width*ne]-=sign*m[q];
                    at[width*ne+ne]+=sign*n[q];
                }
            };
            put(row,col);
            put(col,row);
        }
    }
}
} // namespace

// Never propagate C++ exceptions through ctypes.
extern "C" int self_matrix(int nt, const double* xyz, int ne, const int* map,
                           double k0, double eps_re, double eps_im, double cutoff,
                           int count, const double* quad, int ns, const double* smooth,
                           int derivative, int dielectric, Z* output) noexcept {
    try {
        std::vector<Triangle> mesh;
        mesh.reserve(nt);
        for(int i=0;i<nt;++i)
            mesh.emplace_back(xyz+size_t(9)*i,count,quad,ns,smooth);
        if (dielectric)
            assemble<true>(mesh,map,ne,k0,{eps_re,eps_im},cutoff,derivative,output);
        else
            assemble<false>(mesh,map,ne,k0,1.,cutoff,false,output);
        return 0;
    } catch (const std::bad_alloc&) {
        return 1;
    } catch (...) {
        return 2;
    }
}
