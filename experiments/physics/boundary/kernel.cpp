// Tangential PMCHWT reactions. Reuse local RWG geometry and normalized moments.
// This experiment builds a private shared object and never links to the solver.
#include "../../bends/rwg.cpp"

namespace {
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

void closed_terms(const Triangle &t, const Triangle &s, Integrals (&out)[3]) {
    V dc = t.center-s.center;
    bool flat = t.normal.cross(s.normal).norm()<1e-13 &&
                std::abs(dc.dot(s.normal))<1e-13*(s.radius+t.radius);
    for (auto q : t.outer) {
        V r = dc+q.offset;
        static_source(r, s, flat, q, out);
    }
}

// Interior or exterior wave number k. The derivative mode integrates
// dG/d(epsilon_r) = -j k0^2 exp(-jkR)/(2k), including the same subtractions.
void pair_block(const Triangle &t, const Triangle &s, double k0, Z eps,
                bool derivative, double cutoff, Z *l, Z *m, Z *n) {
    V dc=t.center-s.center;
    Z k=k0*std::sqrt(eps), kk=k*k;
    double k02=k0*k0;
    bool close=dc.norm() < cutoff*(t.radius+s.radius);
    Integrals sing[3]{};
    if (close) closed_terms(t,s,sing);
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
    bool flat=t.normal.cross(s.normal).norm()<1e-13 &&
              std::abs(dc.dot(s.normal))<1e-13*(s.radius+t.radius);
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
        n[ix]=Z(0,k0)*(derivative ? value+eps*dv-ds/k02 : eps*value-scalar/k02);
        m[ix]=flat ? Z{} : curl;
    }
}
} // namespace

// Assemble both orders independently when requested, to test integration error.
extern "C" void dielectric(int nt, const double *xyz, int ne, const int *map,
                           double k0, double eps_re, double eps_im, double cutoff,
                           int count, const double *quad, int ns, const double *smooth,
                           int derivative, int both, Z *output) {
    std::vector<Triangle> tris;
    tris.reserve(nt);
    for (int i=0;i<nt;++i) tris.emplace_back(xyz+9*i,count,quad,ns,smooth);
    int width=2*ne;
    for(int i=0;i<nt;++i) for(int j=0;j<(both ? nt : i+1);++j) {
        Z l[9],m[9],n[9];
        pair_block(tris[i],tris[j],k0,{eps_re,eps_im},derivative,cutoff,l,m,n);
        for(int a=0;a<3;++a) for(int b=0;b<3;++b) {
            int x=map[3*i+a], y=map[3*j+b], q=3*a+b;
            int row=std::abs(x)-1, col=std::abs(y)-1;
            double sign=(x<0)==(y<0) ? 1. : -1.;
            auto put = [&](int r,int c) {
                Z* at=output+size_t(r)*width+c;
                at[0]+=sign*l[q];
                at[ne]+=sign*m[q];
                at[width*ne]-=sign*m[q];
                at[width*ne+ne]+=sign*n[q];
            };
            put(row,col);
            if(!both && i!=j) put(col,row);
        }
    }
}

namespace {
// Off-surface evaluation by scalar and vector potentials. Analytic source-side
// gradients avoid integrating a nearly singular 1/R^3 dyad in small air gaps.
struct CV {
    Z x, y, z;
    CV operator+(CV b) const { return {x+b.x, y+b.y, z+b.z}; }
    CV operator-(CV b) const { return {x-b.x, y-b.y, z-b.z}; }
    CV operator*(Z z0) const { return {x*z0, y*z0, z*z0}; }
    CV cross(CV b) const { return {y*b.z-z*b.y, z*b.x-x*b.z, x*b.y-y*b.x}; }
    void store(Z *p) const { p[0]=x; p[1]=y; p[2]=z; }
};

CV vec(V v) { return {v.x,v.y,v.z}; }

struct Density {
    // Surface divergence and constant term in J(y) = [d*y-c]/(2*area).
    Z d{};
    CV c{};

    void gather(const Triangle &s, const int *map, const Z *coeff) {
        for(int a=0;a<3;++a) {
            Z flux=coeff[std::abs(map[a])-1]*(map[a]>0 ? 1. : -1.);
            d+=flux;
            c=c+vec(s.vertex[a])*flux;
        }
    }
};

struct Potential {
    Z scalar{};
    CV first{}, grad{};

    void add(const Integrals &a, Z z) {
        scalar+=a.g.s*z;
        first=first+vec(a.g.y)*z;
        grad=grad+vec(a.grad)*z;
    }

    CV vector_term(Density j, Z kk) const {
        return (first*j.d-j.c*scalar)*0.5 + grad*(j.d/kk);
    }

    CV curl(Density j, V r) const {
        return grad.cross(vec(r)*j.d-j.c)*0.5;
    }
};

Potential source(const Triangle &s, V r, Z k, double cutoff) {
    bool close = r.norm() < cutoff*s.radius;
    Z kk=k*k, p1=-kk/2., p3=kk*kk/24.;
    Potential g;
    if(close) {
        Integrals sing[3]{};
        static_source(r,s,false,{{},1.},sing);
        g.add(sing[0],1.);
        g.add(sing[1],p1);
        g.add(sing[2],p3);
    }
    for(auto q:s.smooth) {
        V d=r-q.offset;
        double u=d.norm();
        Z z=Z(k.imag()*u,-k.real()*u), a=std::exp(z)/u;
        Z b=(z-1.)*a/(u*u);
        if(close) {
            a-=1./u+u*(p1+u*u*p3);
            b-=(-1./(u*u)+p1+3.*u*u*p3)/u;
        }
        g.scalar+=q.weight*a;
        g.first=g.first+vec(q.offset)*(q.weight*a);
        g.grad=g.grad+vec(d)*(q.weight*b);
    }
    return g;
}
} // namespace

extern "C" int fields(int nt, const double *xyz, int ne, const int *map,
                       double k0, double eps_re, double eps_im, double cutoff,
                       int ns, const double *rule, const Z *coeff, int nobs,
                       const double *obs, Z *output) {
    Z eps(eps_re,eps_im), k=k0*std::sqrt(eps), kk=k*k;
    std::vector<Triangle> tris;
    tris.reserve(nt);
    std::vector<Density> j(nt), m(nt);
    for(int i=0;i<nt;++i) {
        tris.emplace_back(xyz+9*i,0,nullptr,ns,rule);
        j[i].gather(tris[i],map+3*i,coeff);
        m[i].gather(tris[i],map+3*i,coeff+ne);
    }
    for(int p=0;p<nobs;++p) {
        V x{obs[3*p],obs[3*p+1],obs[3*p+2]};
        CV e{}, h{};
        for(int a=0;a<nt;++a) {
            const Triangle &s=tris[a];
            V r=x-s.center;
            double tol=1e-12*s.radius;
            if(std::abs(r.dot(s.normal))<=tol) {
                bool inside=true;
                for(int i=0;i<3;++i)
                    if((r-s.vertex[i]).dot(s.outward[i])>tol) inside=false;
                if(inside) return 1;
            }
            Potential g=source(s,r,k,cutoff);
            e=e-g.vector_term(j[a],kk)*Z(0,k0)-g.curl(m[a],r);
            h=h-g.vector_term(m[a],kk)*(Z(0,k0)*eps)+g.curl(j[a],r);
        }
        e.store(output+6*p);
        h.store(output+6*p+3);
    }
    return 0;
}
