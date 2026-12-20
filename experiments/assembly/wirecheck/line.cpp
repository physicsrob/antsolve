// Axial moments on a straight wire for the supplemental 7.1 MHz geometry.
// Integrate u=0..1 across a physical length l, x=a+l*u, R²=x²+r².
// The three slots are the integrals for interpolation at u=0,1/2,1.
#include <cmath>

namespace {
constexpr int terms = 24;
struct Triple {
    double a, b, c;
};

inline Triple local(double i0, double i1, double i2, double a, double il) {
    return {i0, (i1 - a*i0)*il, (i2 + a*(a*i0 - 2*i1))*il*il};
}

inline void add(Triple &s, const Triple &v, double coefficient) {
    s.a += coefficient*v.a;
    s.b += coefficient*v.b;
    s.c += coefficient*v.c;
}

inline void store(double *dst, const Triple &s) {
    constexpr double scale = 0.079577471545947667884; // 1/(4 pi)
    dst[0] = scale*(s.a - 3*s.b + 2*s.c);
    dst[2] = scale*4*(s.b - s.c);
    dst[4] = scale*(2*s.c - s.b);
}
}

extern "C" void straight(int ntheta, int nphi, double l, double k,
                         const double *start, const double *r2, const double *dy,
                         double *out) {
    const double il = 1/l;
    // c[i] multiplies R^(i-1), even terms real and odd terms imaginary.
    double c[terms+1] = {1};
    for (int i=1; i<=terms; ++i) c[i] = c[i-1] * ((i&1) ? -k/i : k/i);
    for (int t=0; t<ntheta; ++t) {
        const double a = start[t], b = a+l;
        for (int p=0; p<nphi; ++p) {
            const double rr = r2[p], y = dy[p];
            const double ra = std::sqrt(a*a+rr), rb = std::sqrt(b*b+rr);
            const double d = l*(a+b)/(ra+rb); // rb-ra
            double i0, step; // step = b/rb - a/ra
            if (a*b>0) {
                i0 = a>0 ? std::log1p((l+d)/(ra+a)) : std::log1p((l-d)/(rb-b));
                step = rr*l*(a+b)/(ra*rb*(b*ra+a*rb));
            } else {
                const double r = std::sqrt(rr);
                i0 = std::asinh(b/r)-std::asinh(a/r);
                step = b/rb-a/ra;
            }
            Triple value[2] = {local(i0,d,(b*rb-a*ra-rr*i0)/2,a,il), {}};
            Triple slope[2] = {local(-y*step/rr,-y*d/(ra*rb),y*(step-i0),a,il), {}};
            // d_h R^(i+1) = (i+1)*y*R^(i-1). Reuse each moment
            // below for the derivative of the term two orders higher.
            add(slope[0], value[0], -y*k*k/2);

            double prev[2] = {i0,l};
            double ua = 1, ub = 1;
            for (int i=1; i<=terms; ++i) {
                const int j = i&1;
                if (i>1) prev[j] = (b*ub - a*ua + (i-1)*rr*prev[j])/i;
                const double va = ua*ra, vb = ub*rb;
                const Triple f = i==1 ? Triple{l,l/2,l/3} :
                    local(prev[j], (vb*rb-va*ra)/(i+1),
                          (b*vb*rb-a*va*ra-rr*prev[j])/(i+2), a, il);
                add(value[j], f, c[i]);
                add(slope[j], f, -y*k*k*c[i]/(i+2));
                ua = va;
                ub = vb;
            }
            store(out, value[0]);
            store(out+1, value[1]);
            store(out+6, slope[0]);
            store(out+7, slope[1]);
            out += 12;
        }
    }
}
