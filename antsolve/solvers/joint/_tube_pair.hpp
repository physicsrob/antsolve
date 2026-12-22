// Adaptive axial quadrature for two panels on disjoint circular paths.
// The callback integrates the angular kernel for the supplied frames.
#pragma once
#include "_curved.hpp"

namespace {
struct TubePair {
    const Panel &p, &q;
    double a, b, k;
    Quadrature rule;
    int leaves=0;

    // On parallel axes the kernel depends only on the signed axial
    // separation z=d0+s-sign*t. Integrate all axial polynomials exactly
    // along each overlap, including the product of two quadratic bubbles.
    template<class Sample> void parallel(const Sample &sample) const {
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
                double step=std::min(v-u, 1.25*std::max(gap,u));
                if (k>0) step=std::min(step,3/k);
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
    template<class Sample>
    void general(const Sample &sample, double s, double ds, double t, double dt, int depth=0) {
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
                    general(sample,s+i*ds/nx,ds/nx,t+j*dt/ny,dt/ny,depth+1);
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

    template<class Sample> void integrate(const Sample &sample) {
        if (p.bend()==0 && q.bend()==0 && p.start.t.cross(q.start.t).norm2()<1e-26)
            parallel(sample);
        else
            general(sample,0,p.length,0,q.length);
    }
};
} // namespace
