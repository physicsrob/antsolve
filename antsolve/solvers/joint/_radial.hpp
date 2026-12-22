#pragma once

#include <cmath>
#include <complex>

namespace {
struct Rule {
    int n;
    const double *points;
};

// With G = exp(-j k r)/r and d = x-y, grad G = h d,
// Hess G = h Id + q d d^T. Protect the small imaginary parts for kr << 1.
struct Radial {
    using Z = std::complex<double>;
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
} // namespace
