#pragma once

// Piecewise linear triangle current moments, normalized by triangle area.
// Each signed edge coefficient carries one ampere across the edge.
#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>

namespace {
using Z = std::complex<double>;
struct V {
    double x,y,z;
    V operator+(V b) const { return {x+b.x, y+b.y, z+b.z}; }
    V operator-(V b) const { return {x-b.x, y-b.y, z-b.z}; }
    V operator*(double t) const { return {x*t,y*t,z*t}; }
    double dot(V b) const { return x*b.x+y*b.y+z*b.z; }
    V cross(V b) const { return {y*b.z-z*b.y, z*b.x-x*b.z, x*b.y-y*b.x}; }
    double norm() const { return std::sqrt(dot(*this)); }
};
struct Point {
    V offset;  // from centroid
    double weight;
};
struct Triangle {
    V center, normal, vertex[3], edge[3], outward[3];
    double length[3], radius, area;
    std::vector<Point> outer, smooth;
    Triangle(const double *p, int count, const double *quad,
             int n, const double *rule) {
        center = {};
        for (int j = 0; j < 3; ++j) {
            vertex[j] = {p[3*j], p[3*j+1], p[3*j+2]};
            center = center + vertex[j]*(1./3);
        }
        V cross = (vertex[1]-vertex[0]).cross(vertex[2]-vertex[0]);
        area = cross.norm()/2;
        normal = cross*(.5/area);
        radius = 0;
        for (V &v : vertex) {
            v = v-center;
            radius = std::max(radius, v.norm());
        }
        for (int i = 0; i < 3; ++i) {
            V e = vertex[(i+1)%3]-vertex[i];
            length[i] = e.norm();
            edge[i] = e*(1/length[i]);
            outward[i] = edge[i].cross(normal);
        }
        // Collapse toward the vertex opposite the shortest side. On a tie,
        // rotating the mesh can change which side is shortest by a few ulps.
        // Average the equivalent rules so rounding cannot select the nodes.
        const int first = int(std::min_element(length,length+3)-length);
        int sides[3] = {first};
        int ways = 1;
        for (int i = 0; i < 3; ++i) {
            if (i != first && length[i] <= length[first]*(1.+1.e-12))
                sides[ways++] = i;
        }
        auto sample = [&](int b, const double *x) -> Point {
            return {vertex[b]*x[0]+vertex[(b+1)%3]*x[1]+vertex[(b+2)%3]*x[2], x[3]};
        };
        outer.reserve(count*ways);
        for (int j = 0; j < ways; ++j) {
            for (int i = 0; i < count; ++i) {
                Point p = sample(sides[j],quad+4*i);
                p.weight /= ways;
                outer.push_back(p);
            }
        }
        // The smooth rule already includes all barycentric permutations.
        smooth.reserve(n);
        for (int i = 0; i < n; ++i) smooth.push_back(sample(first,rule+4*i));
    }
};

// S, X, Y, XY are normalized double moments of G, G x, G y, G x·y.
// x and y are vectors relative to the respective triangle centroids.
struct Moments {
    double s, xy;
    V x,y;
    void add(double weight, V a, V b) {
        s += weight;
        xy += weight*a.dot(b);
        x = x + a*weight;
        y = y + b*weight;
    }
};

struct Integrals {
    Moments g{};       // 1, x, y, x dot y against G
    V grad{}, moment{}; // gradient in test coordinate and x cross gradient

    void curl(double w, V x, V v) {
        grad = grad + v*w;
        moment = moment + x.cross(v)*w;
    }
    double current(V a, V b) const {
        return (g.xy - g.x.dot(b) - a.dot(g.y) + g.s*a.dot(b)) / 4;
    }
    double magnetic(V a, V b) const {
        // G' is parallel to x-y. Replace y-b with x-b in G' cross (y-b).
        // Both free vertices here are relative to the TEST centroid.
        return ((a-b).dot(moment) + b.cross(a).dot(grad)) / 4;
    }
};

struct ComplexIntegrals {
    Integrals re, im;
    void add(V x, V y, V d, Z scalar, Z radial) {
        re.g.add(scalar.real(), x, y);
        im.g.add(scalar.imag(), x, y);
        re.curl(radial.real(), x, d);
        im.curl(radial.imag(), x, d);
    }
    Z current(V a, V b) const {
        return {re.current(a,b), im.current(a,b)};
    }
    Z magnetic(V a, V b) const {
        return {re.magnetic(a,b), im.magnetic(a,b)};
    }
};

// Source-side analytic subtraction for 1/R, R and R^3. In-plane gradients
// are minus the edge-normal flux. Normal gradients follow from solid angle.
void static_source(V r, const Triangle &s, bool flat, Point q, Integrals (&out)[3]) {
    double z = flat ? 0 : r.dot(s.normal);
    V d[3];
    double dist[3];
    for (int i=0; i<3; ++i) {
        d[i] = s.vertex[i]-r;
        dist[i] = d[i].norm();
    }
    double a=0, b=0, c=0;
    V f{}, h{}, u{}, v{};
    for (int i=0; i<3; ++i) {
        V n = s.outward[i];
        double width = d[i].dot(n);
        double lo = d[i].dot(s.edge[i]), hi = lo+s.length[i];
        double p2=width*width+z*z;
        double e=0;
        if (p2>0) {
            double p=std::sqrt(p2);
            e=std::asinh(hi/p)-std::asinh(lo/p);
        }
        double x=dist[i], y=dist[(i+1)%3];
        double ax=lo*x, by=hi*y;
        double e1=(by-ax+p2*e)/2;
        ax*=x*x;
        by*=y*y;
        double e3=(by-ax+3*p2*e1)/4;
        double e5=(by*y*y-ax*x*x+5*p2*e3)/6;
        a+=width*e;
        b+=width*e1;
        c+=width*e3;
        f=f+n*e;
        h=h+n*e1;
        u=u+n*e3;
        v=v+n*e5;
    }
    double den=dist[0]*dist[1]*dist[2];
    for(int i=0;i<3;++i)
        den+=dist[i]*d[(i+1)%3].dot(d[(i+2)%3]);
    double angle=z==0 ? 0 : 2*std::atan2(2*s.area*z, den);
    a-=angle*z;
    b=(b+z*z*a)/3;
    c=(c+3*z*z*b)/5;
    double scalars[]={a,b,c};
    V vectors[]={h,u*(1./3),v*(1./5)};
    V grads[]={V{}-f-s.normal*angle, s.normal*(z*a)-h, s.normal*(3*z*b)-u};
    V p=r-s.normal*z;
    double w=q.weight/s.area;
    for(int i=0;i<3;++i) {
        auto& g=out[i].g;
        V m=vectors[i]+p*scalars[i];
        g.s+=w*scalars[i];
        g.x=g.x+q.offset*(w*scalars[i]);
        g.y=g.y+m*w;
        g.xy+=w*q.offset.dot(m);
        out[i].curl(w,q.offset,grads[i]);
    }
}


struct Remainder {
    Z scalar;  // residual of G after removing 1/R, R and R^3 terms
    Z radial;  // (1/R) d(scalar)/dR
};

// Stable for |kR| < 0.12, including R = 0. With a = -j k, the mth term
// of exp(aR)/R is a^m R^(m-1)/m!. Form the radial series first, without
// negative powers of R. Its first omitted term is below 2e-18 |k|^3.
// At fixed k0, k^2 = k0^2 epsilon, so d(k^m)/d(epsilon) = m k^m/(2 epsilon).
inline Remainder short_range(Z k, double r, Z epsilon = 1., Remainder* slope = nullptr) {
    const Z a(k.imag(), -k.real());
    Remainder g{a, 0.}, dg{a, 0.};
    Z term = a * a * a / 6.;
    for (int m = 3; m <= 12; ++m) {
        if (m != 4) {
            Z scalar = term * (r * r);
            Z radial = term * double(m - 1);
            g.scalar += scalar;
            g.radial += radial;
            if (slope) {
                dg.scalar += scalar * double(m);
                dg.radial += radial * double(m);
            }
        }
        term *= (a * r) / double(m + 1);
    }
    if (slope) {
        slope->scalar = dg.scalar / (2. * epsilon);
        slope->radial = dg.radial / (2. * epsilon);
    }
    return g;
}
} // namespace
