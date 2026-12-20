#pragma once

// Green function and translation slopes between disjoint circular rings.
// The axial and azimuthal current factors are applied after this transform.
#include "_curved.hpp"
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

// With the source point fixed at cylindrical coordinates (rho,z) relative
// to the test ring, the nearest complex singularity has imaginary angle
// 2 asinh(sqrt((rho-a)^2+z^2)/(2 sqrt(a rho))). Bound this from below over
// the source ring, using a cylinder that contains it and an enclosing ball.
int ring_nodes(const Frame &x, const Frame &y, double a, double b,
               int m, double k, int order) {
    Vec d=x.p-y.p;
    double z=d.dot(x.t);
    double radial=std::sqrt((d-x.t*z).norm2());
    double off=std::max(0.,std::abs(z)-b*std::sqrt(x.t.cross(y.t).norm2()));
    double rho=std::clamp(std::hypot(a,off),radial-b,radial+b);
    double alpha=2*std::asinh(std::hypot(rho-a,off)/(2*std::sqrt(a*rho)));
    double inner=std::sqrt(d.norm2())-b;
    if (inner>a) alpha=std::max(alpha,std::log(inner/a));
    if (!(alpha>0)) throw std::domain_error("unresolved ring separation");
    double count=m+2+(14.+order)/alpha+2*k*a;
    if (!(count<=max_ring_nodes)) throw std::domain_error("ring sampling limit");
    int n=std::max(2*m+3,static_cast<int>(std::ceil(count)));
    return n<=32 ? n : ((n+7)/8)*8;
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
            double r2=d.norm2(), r=std::sqrt(r2), u=k*r;
            if (!(r>0)) throw std::domain_error("coincident surface points");
            Z green=Z(std::cos(u),-std::sin(u))*(scale/r);
            if constexpr (derivative) {
                Z radial=green*Z(-1,-u)/r2;
                for (int l=0; l<ls; ++l) {
                    Z f=s[j].data[l]*radial;
                    inner[0][l]+=d.x*f;
                    inner[1][l]+=d.y*f;
                    inner[2][l]+=d.z*f;
                }
            } else {
                for (int l=0; l<ls; ++l) inner[0][l]+=s[j].data[l]*green;
            }
        }
        for (int p=0; p<(derivative?3:1); ++p)
            for (int j=0; j<lt; ++j)
                for (int l=0; l<ls; ++l) g[p][j][l]+=t[i].data[j]*inner[p][l];
    }
}
} // namespace
