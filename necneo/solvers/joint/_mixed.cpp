// Galerkin reactions of detached bodies with a swept circular source.
// Time convention exp(+i omega t). Output is row-major with one leading
// dimension per translation direction when slopes are requested.
#include "_separated.hpp"

namespace {
template<bool derivative>
struct TubePair {
    const Panel &p, &q;
    double a, b;
    int mt, ms;
    double k;
    int order;
    Quadrature rule;
    Z *block;
    int stride;
    int leaves=0;

    void sample(const Frame &x, const Frame &y, const Weights &w) const {
        Angular g[derivative?3:1]={};
        separated<derivative>(x,y,a,b,mt,ms,k,order,g);
        for (int c=0; c<(derivative?3:1); ++c)
            accumulate(g[c], x, y, a*p.u, a*p.v, b*q.u, b*q.v,
                       2*mt+1, 2*ms+1, w, block+c*stride);
    }

    // On parallel axes the kernel depends only on the signed axial
    // separation z=d0+s-sign*t. Integrate all axial polynomials exactly
    // along each overlap, including the product of two quadratic bubbles.
    void parallel() const {
        Frame x=p.start, y=q.start;
        Vec d=x.p-y.p;
        double d0=d.dot(x.t);
        Vec transverse=d-x.t*d0;
        y.p={};
        double gap=std::sqrt(transverse.norm2())-(a+b);
        double delta=x.t.dot(y.t)>0 ? q.length : -q.length;
        double ends[]={d0,d0+p.length,d0-delta,d0+p.length-delta,0.};
        std::sort(ends,ends+5);
        for (int i=0; i<4; ++i) {
            double lo=ends[i], hi=ends[i+1], mid=(lo+hi)*.5-d0;
            if (hi<=lo || mid+std::max(0.,delta)<=0 ||
                mid+std::min(0.,delta)>=p.length) continue;
            double sign=hi<=0 ? -1. : 1.;
            double u=std::min(std::abs(lo),std::abs(hi));
            double v=std::max(std::abs(lo),std::abs(hi));
            int steps=0;
            while (u<v) {
                // Resolve both a narrow gap and oscillations at high k.
                double step=std::min({v-u, 1.25*std::max(gap,u), 3/k});
                if (!(u+step>u) || ++steps>4096)
                    throw std::domain_error("unresolved parallel axes");
                for (int j=0; j<rule.n; ++j) {
                    double z=sign*(u+step*rule.x[j]), shift=z-d0;
                    double left=std::max(0.,shift+std::min(0.,delta));
                    double right=std::min(p.length,shift+std::max(0.,delta));
                    if (right<=left) continue;
                    double h=right-left, center=(left+right)*.5;
                    Weights w(step*rule.w[j]*h,center/p.length,(center-shift)/delta,
                              h/p.length,h/delta);
                    x.p=transverse+x.t*z;
                    sample(x,y,w);
                }
                u+=step;
            }
        }
    }

    // Bound the sweep of each physical point, accounting for the longer
    // path on the outside of a bend. Subdivide only unresolved directions.
    void general(double s, double ds, double t, double dt, int depth=0) {
        auto x=p.at(s+.5*ds), y=q.at(t+.5*dt);
        Vec d=x.p-y.p;
        double sine=std::sqrt(x.t.cross(y.t).norm2());
        double gap=std::max({std::sqrt(d.norm2())-a-b,
            std::abs(d.dot(x.t))-b*sine, std::abs(d.dot(y.t))-a*sine});
        double u=ds*(1+a*p.bend()), v=dt*(1+b*q.bend());
        if (depth>48 || leaves>32768)
            throw std::domain_error("unresolved tube pair");
        if (u+v>1.1*gap || k*(u+v)>3 || ds*p.bend()+dt*q.bend()>.85) {
            int nx=u>=v*(1.-1e-12)?2:1, ny=v>=u*(1.-1e-12)?2:1;
            for (int i=0; i<nx; ++i)
                for (int j=0; j<ny; ++j)
                    general(s+i*ds/nx,ds/nx,t+j*dt/ny,dt/ny,depth+1);
            return;
        }
        ++leaves;
        for (int i=0; i<rule.n; ++i) {
            double r=s+ds*rule.x[i];
            auto test=p.at(r);
            for (int j=0; j<rule.n; ++j) {
                double z=t+dt*rule.x[j];
                sample(test,q.at(z),Weights(rule.w[i]*rule.w[j]*ds*dt,
                                           r/p.length,z/q.length));
            }
        }
    }

    void integrate() {
        if (p.bend()==0 && q.bend()==0 && p.start.t.cross(q.start.t).norm2()<1e-26)
            parallel();
        else
            general(0,p.length,0,q.length);
    }
};

template<bool derivative>
void tubes(int nx, const double *x, const Projection &t, double a,
           int ny, const double *y, const Projection &s, double b,
           double k, Vec shift, int order, Quadrature rule, Z *out) {
    const int stride=t.nv()*s.nv()+t.nd()*s.nd();
    const size_t plane=size_t(t.unknowns)*s.unknowns;
    std::vector<Z> block(stride*(derivative?3:1));
    for (int i=0; i<nx; ++i) {
        Panel p=unpack(x+16*i);
        p.start.p=p.start.p+shift;
        for (int j=0; j<ny; ++j) {
            Panel q=unpack(y+16*j);
            std::fill(block.begin(),block.end(),Z{});
            TubePair<derivative>{p,q,a,b,t.m,s.m,k,order,rule,block.data(),stride}.integrate();
            for (int c=0; c<(derivative?3:1); ++c)
                project(t,i,s,j,block.data()+c*stride,out+c*plane);
        }
    }
}
} // namespace

extern "C" int mutual(
    int nx, const double *x, int nt, double a, int mt,
    int nv, const int *rv, const int *cv, const double *vv,
    int nd, const int *rd, const int *cd, const double *vd,
    int ny, const double *y, int ns, double b, int ms,
    int nw, const int *rw, const int *cw, const double *vw,
    int nc, const int *rc, const int *cc, const double *vc,
    double k, const double *offset, int order, int n, const double *gauss,
    int derivative, Z *out) {
    try {
        Projection source(ny,ns,ms,{nw,rw,cw,vw},{nc,rc,cc,vc});
        Vec shift{offset[0],offset[1],offset[2]};
        Quadrature rule{n,gauss,gauss+n};
        Projection target(nx,nt,mt,{nv,rv,cv,vv},{nd,rd,cd,vd});
        auto fn=derivative ? tubes<true> : tubes<false>;
        fn(nx,x,target,a,ny,y,source,b,k,shift,order,rule,out);
        return 0;
    } catch (const std::domain_error &) {
        return 1;
    } catch (const std::bad_alloc &) {
        return 2;
    } catch (...) {
        return 3;
    }
}
