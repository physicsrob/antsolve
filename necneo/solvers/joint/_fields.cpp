// Off-surface potentials in free space. Only one spatial derivative of G is
// needed because the electric divergence has been integrated by parts.
#include "_triangles.hpp"

namespace {
struct CV {
    Z x,y,z;
    CV operator+(CV b) const { return {x+b.x, y+b.y, z+b.z}; }
    CV operator-(CV b) const { return {x-b.x, y-b.y, z-b.z}; }
    CV operator*(Z c) const { return {x*c,y*c,z*c}; }
    CV cross(CV b) const { return {y*b.z-z*b.y, z*b.x-x*b.z, x*b.y-y*b.x}; }
    void store(Z *p) const { p[0]=x; p[1]=y; p[2]=z; }
};

CV vec(V v) { return {v.x,v.y,v.z}; }

struct Density {
    // RWG current on one triangle, J(y) = (y*d-c)/(2*area).
    Z d{};
    CV c{};

    Density(const Triangle &s, const int *map, const Z *coeff) {
        for(int a=0;a<3;++a) {
            int label=map[a];
            if(label==0) continue;  // Open rim
            Z flux=coeff[std::abs(label)-1]*(label>0 ? 1. : -1.);
            d+=flux;
            c=c+vec(s.vertex[a])*flux;
        }
    }
};

struct Potential {
    Z scalar{};
    CV first{}, grad{};

    void add(const Integrals &a, double weight) {
        scalar+=a.g.s*weight;
        first=first+vec(a.g.y)*weight;
        grad=grad+vec(a.grad)*weight;
    }

    CV electric(const Density &j, double kk) const {
        return (first*j.d-j.c*scalar)*0.5 + grad*(j.d/kk);
    }

    CV curl(const Density &j, V r) const {
        // The gradient is parallel to r-y, so replacing y with r is exact.
        return grad.cross(vec(r)*j.d-j.c)*0.5;
    }
};


Potential source(const Triangle &s, V r, double k) {
    bool close=r.norm()<5.*s.radius;
    double kk=k*k, p1=-kk/2., p3=kk*kk/24.;
    Potential out;
    if(close) {
        Integrals sing[3]{};
        static_source(r,s,false,{{},1.},sing);
        out.add(sing[0],1.);
        out.add(sing[1],p1);
        out.add(sing[2],p3);
    }
    for(const auto &q:s.smooth) {
        V d=r-q.offset;
        double u=d.norm();
        Z a,b;
        if(close && k*u<0.12) {
            auto remainder = short_range(k,u);
            a = remainder.scalar;
            b = remainder.radial;
        } else {
            Z z{0.,-k*u};
            a=std::exp(z)/u;
            b=(z-1.)*a/(u*u);
            if(close) {
                a-=1./u+u*(p1+u*u*p3);
                b-=(-1./(u*u)+p1+3.*u*u*p3)/u;
            }
        }
        out.scalar+=q.weight*a;
        out.first=out.first+vec(q.offset)*(q.weight*a);
        out.grad=out.grad+vec(d)*(q.weight*b);
    }
    return out;
}

bool on_surface(const Triangle &s, V r) {
    double tol=1e-12*s.radius;
    if(std::abs(r.dot(s.normal))>tol) return false;
    for(int i=0;i<3;++i)
        if((r-s.vertex[i]).dot(s.outward[i])>tol) return false;
    return true;
}

double half_solid_angle(const Triangle &s, V r) {
    V a=s.vertex[0]-r, b=s.vertex[1]-r, c=s.vertex[2]-r;
    double x=a.norm(), y=b.norm(), z=c.norm();
    double den=x*y*z+z*a.dot(b)+x*b.dot(c)+y*c.dot(a);
    return std::atan2(2*s.area*r.dot(s.normal),den);
}
} // namespace

// Per point, return 4πE/η and 4πH. The caller supplies output storage and
// applies the normalization once after accumulating all bodies.
extern "C" int exterior(std::size_t nt, const double *xyz, std::size_t ne, const int *map,
                        double k, int ns, const double *rule, const Z *coeff,
                        std::size_t nobs, const double *obs, int check_inside,
                        Z *output) noexcept {
    try {
        std::vector<Triangle> tris;
        std::vector<Density> j,m;
        tris.reserve(nt);
        j.reserve(nt);
        m.reserve(nt);
        for(std::size_t i=0;i<nt;++i) {
            tris.emplace_back(xyz+9*i,0,nullptr,ns,rule);
            j.emplace_back(tris[i],map+3*i,coeff);
            m.emplace_back(tris[i],map+3*i,coeff+ne);
        }
        for(std::size_t p=0;p<nobs;++p) {
            V x{obs[3*p],obs[3*p+1],obs[3*p+2]};
            CV e{}, h{};
            double angle=0.;
            for(std::size_t a=0;a<nt;++a) {
                const Triangle &s=tris[a];
                V r=x-s.center;
                if(on_surface(s,r)) return 1;
                if(check_inside) angle+=half_solid_angle(s,r);
                Potential g=source(s,r,k);
                e=e-g.electric(j[a],k*k)*Z(0,k)-g.curl(m[a],r);
                h=h-g.electric(m[a],k*k)*Z(0,k)+g.curl(j[a],r);
            }
            // Half the signed solid angle totals ±2π inside and zero outside.
            if(std::abs(angle)>std::acos(-1.)) return 2;
            e.store(output+6*p);
            h.store(output+6*p+3);
        }
        return 0;
    } catch(...) {
        return 3;
    }
}
