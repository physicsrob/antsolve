// The end charge is axisymmetric, even when the two end planes are skew.
// Integrate the source angle first at each target point.
#include "_cap.hpp"
#include "_cap_ring.hpp"
#include "_separated.hpp"

namespace {
struct Annulus {
    Frame frame;
    double a, b;
};

struct Pair {
    Annulus x, y;
    Vec delta;
    double k;
    int order;
    Quadrature radial, angular;
    bool derivative, local;
    double *out;

    // Logarithmic nodes at each end resolve the nearest shape pole, at
    // distance 1/64, and the peak from a nearby ring if it is narrower.
    template<class F>
    void segment(double lo, double hi, double left, double right, const F &sample) const {
        if (hi <= lo) return;
        for (bool reverse : {false,true}) {
            double scale = std::min(1./64, reverse ? right : left);
            double span = std::log1p((hi-lo)/(2*scale));
            if (!(span > 0 && span < 100)) throw std::domain_error("cap radial resolution");
            int count = int(std::ceil(span/3.6));
            double step = span/count;
            for (int i=0; i<count; ++i)
                for (int j=0; j<radial.n; ++j) {
                    double u = scale*std::expm1(step*(i+radial.x[j]));
                    sample(reverse ? hi-u : lo+u, (scale+u)*step*radial.w[j]);
                }
        }
    }

    // When the target projects onto this annulus, split at its projection.
    // Changes of integration coordinates never change the physical velocity.
    template<class F>
    void radii(double t, double height, const F &sample) const {
        if (height >= 1.) return segment(0.,1.,1.,1.,sample);
        double cut = std::clamp(t,0.,1.);
        double scale = std::hypot(t-cut,height);
        segment(0.,cut,1.,scale,sample);
        segment(cut,1.,scale,1.,sample);
    }

    cap::Ring ring(double d2, double product) const {
        if (k*std::sqrt(d2+4*product) <= 1) return cap::ring(d2,product,k);
        // Beyond the near-ring series use periodic quadrature. The
        // imaginary angle of the closest singularity sets the grid size.
        double alpha = product > 0 ? 2*std::asinh(.5*std::sqrt(d2/product)) : INFINITY;
        int n = ring_count(alpha,y.b,0,k,order+8);
        const auto *grid = ring_grid(n);
        cap::Ring result{};
        for (int i=0; i<n; ++i) {
            double chord = 2*product*(1-grid[i].data[1]);
            double r2 = d2+chord, r = std::sqrt(r2), arg = k*r;
            double c = std::cos(arg), w = 1/(4*pi*n*r);
            result.value += w*c;
            if (derivative) {
                double h = -w*(c+arg*std::sin(arg))/r2;
                result.distance += h*d2;
                result.scale += h*chord;
            }
        }
        return result;
    }

    using Rows = double[5][7];

    void point(double t, Vec u, double weight, bool coaxial, Rows &rows) const {
        double dx = (x.b-x.a)*t, dy = y.b-y.a;
        Vec p = delta + u*(x.a+dx);
        double z = (coaxial ? delta : p).dot(y.frame.t);
        Vec lateral = p-y.frame.t*z;
        double rho = coaxial ? x.a+dx : std::sqrt(lateral.norm2());
        Vec radial_unit = rho > 0 ? lateral*(1/rho) : Vec{};
        double shift = coaxial ? (x.a-y.a)+dx : rho-y.a;
        radii(shift/dy,std::abs(z)/dy,[&](double v, double w) {
            double dr = shift-dy*v, s = y.a+dy*v, d2 = z*z + dr*dr;
            cap::Ring g = ring(d2,rho*s);
            double shape[7];
            cap::shapes(v,shape);
            auto add = [&](int plane, double value) {
                double scale = weight*w*value;
                for (int j=0; j<7; ++j) rows[plane][j] += scale*shape[j];
            };
            if (!derivative) return add(0,g.value);
            // The minimum squared distance is z²+(rho-s)². The second
            // ring argument rho*s supplies the remaining radial derivative.
            double h = g.distance/d2;
            if (local && coaxial) {
                add(0,h*dr*(t-v) + .5*g.scale*(t/rho+v/s));
                return;
            }
            double gr = rho > 0 ? h*dr+.5*g.scale/rho : 0.;
            double gs = -h*dr+.5*g.scale/s;
            Vec grad = y.frame.t*(h*z);
            if (!coaxial) grad = grad+radial_unit*gr;
            double b = t*(coaxial ? gr : grad.dot(u));
            if (local) return add(0,b+v*gs);
            add(0,grad.x);
            add(1,grad.y);
            add(2,grad.z);
            add(3,b);
            add(4,v*gs);
        });
    }

    Vec unit(double phi) const {
        return x.frame.e*std::cos(phi)+x.frame.f*std::sin(phi);
    }

    // A rotation about the source axis preserves its field. In axes turning
    // with the test point, its speed is bounded by transverse offset plus
    // the difference of angular velocities times radius. This avoids excess
    // subdivision on nearly coaxial rings.
    void angles(double t, double mid, double span, Rows &rows, int depth=0) const {
        double r = x.a+(x.b-x.a)*t;
        Vec p = delta+unit(mid)*r;
        double z = p.dot(y.frame.t);
        double rho = std::sqrt((p-y.frame.t*z).norm2());
        double gap = std::hypot(z,std::min(std::abs(rho-y.a),std::abs(rho-y.b)));
        if (depth>20) throw std::domain_error("cap angular resolution");
        Vec axis = y.frame.t;
        double sign = x.frame.t.dot(axis) > 0 ? 1. : -1.;
        double speed = std::sqrt(delta.cross(axis).norm2()) +
                       r*std::sqrt((x.frame.t-axis*sign).norm2());
        if (span*std::min(speed,r) > 1.2*gap || span > 0.5*pi) {
            angles(t,mid-span/4,span/2,rows,depth+1);
            angles(t,mid+span/4,span/2,rows,depth+1);
            return;
        }
        for (int j=0; j<angular.n; ++j) {
            double phi = mid+span*(angular.x[j]-.5);
            point(t,unit(phi),angular.w[j]*span/(2*pi),false,rows);
        }
    }

    void run() const {
        double z = delta.dot(y.frame.t);
        bool parallel = x.frame.t.cross(y.frame.t).norm2() < 1e-28;
        double lateral = std::sqrt((delta-y.frame.t*z).norm2());
        bool coaxial = parallel && lateral <= 1e-14*std::sqrt(delta.norm2());
        double distance = std::sqrt(delta.norm2());
        int n = 0;
        if (coaxial && z == 0) throw std::domain_error("coincident caps");
        if (!coaxial && distance > 1.5*(x.b+y.b)) {
            n = ring_count(std::log((distance-y.b)/x.b),x.b,0,k,order+8);
        }
        auto target = [&](double t, double w) {
            Rows rows{};
            if (coaxial) {
                point(t,x.frame.e,1.,true,rows);
            } else if (n) {
                for (int i=0; i<n; ++i) point(t,unit(2*pi*i/n),1./n,false,rows);
            } else {
                angles(t,pi,2*pi,rows);
            }
            double shape[7];
            cap::shapes(t,shape);
            int stride = local ? 7 : 14;
            for (int c=0; c<(derivative && !local ? 5 : 1); ++c)
                for (int i=0; i<7; ++i)
                    for (int j=0; j<7; ++j)
                        out[(c*stride+i)*stride+j] += x.a*y.a*w*shape[i]*rows[c][j];
        };
        double w = x.b-x.a;
        if (parallel && std::abs(z) < w) {
            // A target circle first or last crosses a projected source rim
            // at the difference or sum of its radius and the axis offset.
            double cuts[] = {0.,1.,std::abs(lateral-y.a),lateral+y.a,
                             std::abs(lateral-y.b),lateral+y.b};
            for (int i=2; i<6; ++i) cuts[i]=std::clamp((cuts[i]-x.a)/w,0.,1.);
            std::sort(cuts,cuts+6);
            double gap = std::hypot(z,std::max(0.,lateral-x.b-y.b))/w;
            for (int i=1; i<6; ++i) segment(cuts[i-1],cuts[i],gap,gap,target);
        } else if (!parallel && distance < x.b+y.b+w) {
            // An oblique source rim can approach an interior target circle.
            // Split at the radial projection of its nearest point to the
            // target plane. Either outside edge may instead be closest.
            Vec tx = x.frame.t, ty = y.frame.t;
            double height = delta.dot(tx), sine = std::sqrt(tx.cross(ty).norm2());
            double above = std::abs(height)-y.b*sine;
            double gap = std::max({distance-x.b-y.b,above,std::abs(z)-x.b*sine,1e-8*w})/w;
            double cut = 1.;
            if (above > 0 && above < w) {
                Vec u = (tx-ty*tx.dot(ty))*(std::copysign(y.b,height)/sine);
                Vec d = u-delta;
                double r = std::sqrt((d-tx*d.dot(tx)).norm2());
                cut = std::clamp((r-x.a)/w,0.,1.);
            }
            segment(0.,cut,gap,gap,target);
            segment(cut,1.,gap,gap,target);
        } else {
            segment(0.,1.,1.,1.,target);
        }
    }
};

Annulus end(const double *panels, double a, double b, int which) {
    Panel p = unpack(panels+which*16);
    return {which ? p.at(p.length) : p.start,a,b};
}
} // namespace

extern "C" int cap_pair(const double *x, double a, double b,
                        const double *y, double r, double s, const double *offset,
                        double k, int order, const double *radial, const double *angular,
                        int derivative, int local, double *out) noexcept {
    try {
        if (!(a>0 && b>a && r>0 && s>r && k>=0 && order>=4 && order<=20)) return 3;
        Vec shift{offset[0],offset[1],offset[2]};
        int m=order+12, n=order+4;
        for (int i=0; i<(local ? 1 : 2); ++i) {
            Annulus p=end(x,a,b,i);
            for (int j=local ? 1 : 0; j<2; ++j) {
                Annulus q=end(y,r,s,j);
                Vec d=p.frame.p-q.frame.p+shift;
                Pair{p,q,d,k,order,{m,radial,radial+m},{n,angular,angular+n},
                     bool(derivative),bool(local),out+(local ? 0 : i*98+j*7)}.run();
            }
        }
        return 0;
    } catch (const std::bad_alloc &) {
        return 1;
    } catch (const std::domain_error &) {
        return 2;
    } catch (...) {
        return 3;
    }
}
