// Reaction between annular end charges and a cylindrical side sheet.
// Average the cap azimuth first so that a common rim leaves only an
// integrable logarithm in the radial and axial coordinates.
#include "_cap.hpp"
#include "_cap_ring.hpp"
#include "_separated.hpp"

namespace {
struct Point {
    double z, rho, offset;  // source cylindrical coordinates and rho-s
    Vec radial, normal;    // cap meridian direction and source radial direction
};
using Moments = double[5][7];

struct CapSide {
    Frame rim;
    double a, b, s, k;
    int m, order;
    Quadrature q;
    bool local, derivative;
    size_t cols;
    double *out;

    int count() const { return derivative && !local ? 5 : 1; }

    cap::Ring average(double d2, double r, double rho) const {
        double p=r*rho;
        if (k*std::sqrt(d2+4*p)<=1) return cap::ring(d2,p,k);
        // At large electrical distance from this thin annulus the
        // periodic integrand is smooth. Include both sides of each chord.
        int n=1;
        if (p>0) n=ring_count(2*std::asinh(std::sqrt(d2/(4*p))),r,0,k,order);
        const auto *grid=ring_grid(n);
        cap::Ring sum{};
        for (int i=0; i<=n/2; ++i) {
            double chord=2*p*(1-grid[i].data[1]);
            double length=std::sqrt(d2+chord), phase=k*length;
            double weight=(i==0 || 2*i==n ? 1. : 2.)/(4*pi*n*length);
            double value=weight*std::cos(phase);
            double slope=-(value+weight*phase*std::sin(phase))/(d2+chord);
            sum.value+=value;
            sum.distance+=d2*slope;
            sum.scale+=chord*slope;
        }
        return sum;
    }

    // Subdivide towards both sets of profile poles and the nearest
    // point of the side sheet. The radial coordinate is dimensionless.
    void radial(const Point &x, Moments &mom, double lo=0., double h=1., int depth=0) const {
        const double span=b-a, mid=lo+h*.5;
        const bool outer=s==b;
        auto delta=[&](double t) {
            // For a detached sleeve the fixed metal lies at s<a.
            // Keep the gap and the small change in rho separate.
            if (local) return (outer ? span*(t-1.) : (a-s)+span*t)-x.offset;
            return a+span*t-x.rho;
        };
        if (depth>56) throw std::domain_error("unresolved annular radius");
        if (h>.85*std::min(mid+1./64,1-mid+1./20) ||
            h*span>std::hypot(x.z,delta(mid)) || k*h*span>3) {
            radial(x,mom,lo,h*.5,depth+1);
            radial(x,mom,lo+h*.5,h*.5,depth+1);
            return;
        }
        for (int i=0; i<q.n; ++i) {
            double t=lo+h*q.x[i], r=a+span*t, dr=delta(t);
            double d2=dr*dr+x.z*x.z;
            cap::Ring g=average(d2,r,x.rho);
            double field[5]={g.value};
            if (derivative) {
                double slope=g.distance/d2;
                double side=x.rho>0 ? g.scale/(2*x.rho) : 0.;
                if (local) {
                    // Differentiate d^2=(r-rho)^2+z^2 before dividing
                    // by it. At the outer rim both points move together.
                    double dz=outer ? x.normal.dot(rim.t) : 0.;
                    double du=outer ? x.normal.dot(x.radial) : 0.;
                    field[0]=slope*(dr*(t-du)+x.z*dz)+g.scale*t/(2*r)+side*du;
                } else {
                    Vec grad=rim.t*(slope*x.z)+x.radial*(side-slope*dr);
                    field[0]=-grad.x;
                    field[1]=-grad.y;
                    field[2]=-grad.z;
                    field[3]=t*(slope*dr+g.scale/(2*r));
                    field[4]=grad.dot(x.normal);
                }
            }
            double shape[7];
            cap::shapes(t,shape);
            for (int c=0; c<count(); ++c) {
                double v=h*q.w[i]*field[c];
                for (int j=0; j<7; ++j) mom[c][j]+=shape[j]*v;
            }
        }
    }

    void project(const Point &x, const double *f, double linear, double weight) const {
        Moments mom{};
        radial(x,mom);
        int n=2*m+1;
        for (int c=0; c<count(); ++c) {
            for (int j=0; j<7; ++j) {
                double *row=out+(c*14+j)*cols;
                double v=a*weight*mom[c][j];
                row[0]+=v;
                if (f) for (int i=1; i<n; ++i) row[i]+=f[i]*v;
                row[n]+=linear*v;
            }
        }
    }

    void sample(const Frame &y, double path, double linear, double weight,
                bool straight, double bend) const {
        if (straight) {
            // Coaxial annulus. The side azimuth integrates out exactly,
            // leaving just the constant and linear means.
            project({path,s,0.,rim.e,rim.e},nullptr,linear,weight);
            return;
        }
        int n;
        if (local && path<=3.2*b) {
            // Only the transported normal changes with the side azimuth.
            // Near a bend account for the narrow inner longitudinal scale.
            n=24+2*m+2*std::max(0,order-8);
            if (bend>0) {
                double need=2*m+2+(18+order)/std::acosh(1/(s*bend));
                if (!(need<=max_ring_nodes)) throw std::domain_error("tight cap bend");
                n=std::max(n,int(std::ceil(need)));
            }
        } else n=ring_nodes(y,rim,s,b,m,k,order);
        const auto *grid=ring_grid(n);
        Vec center=y.p-rim.t*y.p.dot(rim.t);
        for (int j=0; j<n; ++j) {
            const double *f=grid[j].data;
            Vec normal=y.e*f[1]+y.f*f[2];
            Vec v=y.p+normal*s;
            double z=v.dot(rim.t);
            Vec transverse=v-rim.t*z;
            double rho=std::sqrt(transverse.norm2());
            double offset=rho-s;
            if (local && std::abs(offset)<.5*s) {
                // Recover rho-s without subtracting nearly equal radii.
                double dz=s*normal.dot(rim.t);
                offset=(center.norm2()+2*s*center.dot(normal)-dz*dz)/(rho+s);
            }
            Vec radial=rho>0 ? transverse*(1/rho) : Vec{};
            project({z,rho,offset,radial,normal},f,linear,weight/n);
        }
    }

    void axial(const Panel &p, int dir, double gap, bool straight, double bend,
               double lo, double h, int depth=0) const {
        if (depth>56) throw std::domain_error("unresolved cap and side");
        double mid=lo+h*.5, split=h*.5;
        bool close=local && (straight || gap+mid<=3.2*b);
        double distance=gap+mid;
        if (!close) {
            auto y=p.at(dir*mid);
            double sine=std::sqrt(y.t.cross(rim.t).norm2());
            distance=std::max({std::sqrt(y.p.norm2())-b-s,
                std::abs(y.p.dot(rim.t))-s*sine,std::abs(y.p.dot(y.t))-b*sine});
        }
        bool corner=local && gap+lo==0;
        double edge=std::min(a,(b-a)/32);
        if (corner && h>edge) split=edge;
        if ((corner ? h>edge : h*(1+s*p.bend())>distance) ||
            h*p.bend()>.8 || h*k*(1+s*p.bend())>3) {
            axial(p,dir,gap,straight,bend,lo,split,depth+1);
            axial(p,dir,gap,straight,bend,lo+split,h-split,depth+1);
            return;
        }
        for (int i=0; i<q.n; ++i) {
            double u=q.x[i], weight=h*q.w[i];
            if (corner) {
                // Grade the remaining weak endpoint singularity.
                weight*=3*u*u;
                u=u*u*u;
            }
            double z=lo+h*u;
            sample(p.at(dir*z),gap+z,dir*(1-2*z/p.length),weight,straight,bend);
        }
    }
};

void assemble(int nt, const double *target, double a, double b,
              int ns, const double *source, double s, int m,
              Vec shift, double k, int order, Quadrature rule,
              bool local, bool derivative, int which, double *out) {
    const size_t cols=size_t(ns)*(2*m+2);
    for (int end=0; end<2; ++end) {
        // A cut inside a path uses one rim against each half path.
        if (which>=0 && end!=which) continue;
        Panel first=unpack(target+(end ? nt-1 : 0)*16);
        Frame rim=end ? first.at(first.length) : first.start;
        Vec origin=rim.p;
        rim.p={};
        int dir=local && end ? -1 : 1;
        Frame current=rim;
        double gap=0, bend=0;
        for (int i=0; i<ns; ++i) {
            int j=dir>0 ? i : ns-1-i;
            Panel p=unpack(source+j*16);
            if (!(p.length>0 && k*p.length<1024 && s*p.bend()<1))
                throw std::domain_error("invalid side panel");
            if (local) {
                // Propagate away from the exact shared rim in local
                // coordinates, including for very short graded panels.
                p.start=current;
                current=p.at(dir*p.length);
            } else p.start.p=p.start.p-origin-shift;
            bend=std::max(bend,p.bend());
            double *block=out+(which<0 ? end*7*cols : 0)+j*(2*m+2);
            CapSide pair{rim,a,b,s,k,m,order,rule,local,derivative,cols,block};
            pair.axial(p,dir,gap,local && bend==0,bend,0,p.length);
            gap+=p.length;
        }
    }
}
} // namespace

extern "C" int cap_side(int nt, const double *target, double a, double b,
                        int ns, const double *source, double s, int m,
                        const double *offset, double k, int order, const double *gauss,
                        int local, int derivative, int which, double *out) noexcept {
    try {
        if (!(nt>0 && ns>0 && a>0 && b>a && s>0 && k>=0 &&
              (which==-1 || (local && (which==0 || which==1))) &&
              m>=0 && m<=max_order && order>=4 && order<=20)) return 3;
        assemble(nt,target,a,b,ns,source,s,m,{offset[0],offset[1],offset[2]},k,
                 order,{order+4,gauss,gauss+order+4},local,derivative,which,out);
        return 0;
    } catch (const std::bad_alloc &) {
        return 1;
    } catch (const std::domain_error &) {
        return 2;
    } catch (...) {
        return 3;
    }
}
