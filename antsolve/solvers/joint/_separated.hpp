#pragma once

// Green function and translation slopes between disjoint circular rings.
// The axial and azimuthal current factors are applied after this transform.
#include "_curved.hpp"
#include "_radial.hpp"
#include <stdexcept>

namespace {
constexpr int max_ring_nodes = 384;

// Periodic nodes depend only on n. Round large n upward to limit the
// per-thread cache even on meshes with many different clearances.
const Fourier *ring_grid(int n) {
    static thread_local std::vector<Fourier> table[max_ring_nodes+1];
    auto &f=table[n];
    if (f.empty()) {
        f.resize(n);
        for (int i=0; i<n; ++i) {
            const double u=2*pi*i/n;
            f[i].set(width,std::cos(u),std::sin(u));
        }
    }
    return f.data();
}

// Far from a ring the phase still oscillates with k*a. The bound
// |J_l(ka)| <= (ka/2)^l / l! controls each aliased plane-wave mode.
int phase_cutoff(double ka) {
    if (!(ka>=0 && ka<=max_ring_nodes))
        throw std::domain_error("electrically large ring");
    double tail=1.;
    int l=0;
    while (tail>1e-16) tail*=ka/(2*++l);
    return l;
}

int ring_count(double alpha, double a, int m, double k, int order) {
    if (!(alpha>0)) throw std::domain_error("unresolved ring separation");
    double count=m+2+std::max((14.+order)/alpha+2*k*a,double(phase_cutoff(k*a)));
    if (!(count<=max_ring_nodes)) throw std::domain_error("ring sampling limit");
    int n=std::max(2*m+3,static_cast<int>(std::ceil(count)));
    return n<=32 ? n : ((n+7)/8)*8;
}

// With the source point fixed at cylindrical coordinates (rho,z) relative
// to the test ring, the nearest complex singularity has imaginary angle
// 2 asinh(sqrt((rho-a)^2+z^2)/(2 sqrt(a rho))). Bound this from below over
// the source ring, using a cylinder that contains it and an enclosing ball.
int ring_nodes(const Frame &x, const Frame &y, double a, double b,
               int m, double k, int order) {
    Vec d=x.p-y.p;
    double z=d.dot(x.t);
    double radial=std::sqrt((d-x.t*z).norm2());
    double sine=std::sqrt(x.t.cross(y.t).norm2());
    double off=std::max(0.,std::abs(z)-b*sine);
    double rho=std::clamp(std::hypot(a,off),radial-b,radial+b);
    double alpha=2*std::asinh(std::hypot(rho-a,off)/(2*std::sqrt(a*rho)));
    double inner=std::sqrt(d.norm2())-b;
    if (inner>a) alpha=std::max(alpha,std::log(inner/a));
    // A tube end facing the side of another can defeat both enclosures.
    // If the rule would exceed the node budget, project on the source
    // normal. For each source point its distance D to the test rim is
    // at least gap. Since rho <= a+D, alpha >= log(1+D/a).
    if (alpha*(max_ring_nodes-m-2-2*k*a)<14.+order) {
        double gap=std::abs(d.dot(y.t))-a*sine;
        if (gap>0.) alpha=std::max(alpha,std::log1p(gap/a));
    }
    return ring_count(alpha,a,m,k,order);
}

template<bool derivative>
void separated(const Frame &x, const Frame &y, double a, double b,
               int mt, int ms, double k, int order, Angular *g) {
    const int nt=ring_nodes(x,y,a,b,mt,k,order);
    const int ns=ring_nodes(y,x,b,a,ms,k,order);
    const auto *t=ring_grid(nt), *s=ring_grid(ns);
    const int lt=2*mt+3, ls=2*ms+3;
    const double scale=1./(4*pi*nt*ns);
    Vec source[max_ring_nodes];
    const Vec dc=x.p-y.p;
    for (int j=0; j<ns; ++j)
        source[j]=y.e*(b*s[j].data[1])+y.f*(b*s[j].data[2]);
    for (int i=0; i<nt; ++i) {
        Vec point=dc+x.e*(a*t[i].data[1])+x.f*(a*t[i].data[2]);
        Z inner[derivative?3:1][width]={};
        for (int j=0; j<ns; ++j) {
            Vec d=point-source[j];
            double r2=d.norm2();
            if (!(r2>0)) throw std::domain_error("coincident surface points");
            Radial field;
            field.set<false,derivative>(k,scale,r2);
            if constexpr (derivative) {
                for (int l=0; l<ls; ++l) {
                    Z f=s[j].data[l]*field.h;
                    inner[0][l]+=d.x*f;
                    inner[1][l]+=d.y*f;
                    inner[2][l]+=d.z*f;
                }
            } else {
                for (int l=0; l<ls; ++l) inner[0][l]+=s[j].data[l]*field.g;
            }
        }
        for (int p=0; p<(derivative?3:1); ++p)
            for (int j=0; j<lt; ++j)
                for (int l=0; l<ls; ++l) g[p][j][l]+=t[i].data[j]*inner[p][l];
    }
}

// For each mode f_i return the inner products against h f_i,
// -sin(phi) f_i and cos(phi) f_i. The latter two give the hoop vector.
inline void lift(const Z *g, int i, double u, double v, Z &t, Z &e, Z &f) {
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

inline void add(int i, int j, int n, int m, const Weights &w, Z scalar,
                Z axial, Z tw, Z wt, Z ww, Z *block) {
    const int v=3*m+1, s=m+1;
    Z *A=block+i*v+j, *B=block+(3*n+1)*v+i*s+j;
    for (int row=0; row<2; ++row) {
        A[row*n*v]+=w.w[row][0]*axial;
        A[row*n*v+m]+=w.w[row][1]*axial;
        A[row*n*v+2*m]+=w.w[row][2]*tw;
        A[2*n*v+row*m]+=w.w[2][row]*wt;
    }
    A[2*n*v+2*m]+=w.w[2][2]*ww;
    *B+=w.w[2][2]*scalar;
    if (!i) {
        A[3*n*v]+=w.w[3][0]*axial;
        A[3*n*v+m]+=w.w[3][1]*axial;
        A[3*n*v+2*m]+=w.w[3][2]*tw;
        B[n*s]+=w.dx*scalar;
    }
    if (!j) {
        A[3*m]+=w.w[0][3]*axial;
        A[n*v+3*m]+=w.w[1][3]*axial;
        A[2*n*v+3*m]+=w.w[2][3]*wt;
        B[m]+=w.dy*scalar;
    }
    if (!i && !j) {
        A[3*n*v+3*m]+=w.w[3][3]*axial;
        B[n*s+m]+=w.dxy*scalar;
    }
}

// From the Fourier moments of G or one derivative, form the tested
// current and charge blocks. n and m count the real harmonics including
// the mean. The last row and column hold the mean axial bubble.
inline void accumulate(const Angular &g, const Frame &x, const Frame &y,
                       double au, double av, double bu, double bv, int n,
                       int m, const Weights &w, Z *block) {
    const double tt=x.t.dot(y.t), te=x.t.dot(y.e), tf=x.t.dot(y.f);
    const double et=x.e.dot(y.t), ee=x.e.dot(y.e), ef=x.e.dot(y.f);
    const double ft=x.f.dot(y.t), fe=x.f.dot(y.e), ff=x.f.dot(y.f);
    for (int j=0; j<m; ++j) {
        Z t[width], e[width], f[width];
        for (int i=0; i<n+2; ++i)
            lift(g[i],j,bu,bv,t[i],e[i],f[i]);
        for (int i=0; i<n; ++i) {
            Z a,b,c,h,l,r,u,z,q;
            lift(t,i,au,av,a,b,c);
            lift(e,i,au,av,h,l,r);
            lift(f,i,au,av,u,z,q);
            Z axial=tt*a, tw=te*h+tf*u, wt=et*b+ft*c;
            Z ww=ee*l+fe*r+ef*z+ff*q;
            add(i,j,n,m,w,g[i][j],axial,tw,wt,ww,block);
        }
    }
}
} // namespace
