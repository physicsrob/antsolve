// Horizontal plane-wave spectrum of the electric current basis. The
// reflected field, material coefficients and flux factors enter later.
#include "_separated.hpp"
#include <new>

namespace {
struct Polar {
    Z s, p;
    Polar operator+(Polar a) const { return {s+a.s, p+a.p}; }
    Polar operator*(Z z) const { return {s*z, p*z}; }
};

Vec point(const double *x) { return {x[0], x[1], x[2]}; }

struct Wave {
    Z mu;
    double u, dx, dy, horizontal, vertical, decay, cutoff;

    Wave(const double *w, double k)
        : mu(w[0], w[1]), u(w[2]), dx(w[3]), dy(w[4]), horizontal(k*u),
          vertical(-k*w[0]), decay(-k*w[1]), cutoff(54 + std::log1p(2*u)) {}

    double along(Vec p) const { return dx*p.x + dy*p.y; }
    Polar project(Vec p) const { return {dx*p.y - dy*p.x, -mu*along(p) - u*p.z}; }
    Z argument(Vec p) const { return {-decay*p.z, horizontal*along(p) + vertical*p.z}; }
    Z phase(Vec p, double drop=0) const {
        // A scaled periodic ring rule factors out the attenuation at
        // the lowest point. Horizontal and propagating phases are unchanged.
        Z z = argument(p);
        if (drop != 0) z.real(-decay*(p.z-drop));
        if (z.real() > 0) throw std::domain_error("growing wave at a source");
        return std::exp(z);
    }

    // The TM basis has norm <= 1+2u. A discarded panel therefore contributes
    // at most exp(-54) times the integral of the absolute trial current.
    bool negligible(double low) const { return decay*low > cutoff; }
};

// Exact integrals on 0<=t<=1 of exp(a+zt) against the left and right
// hats, the constant and the mean quadratic correction 4t(1-t).
struct Line {
    Z left, right, mean, bubble;
    Line(const Wave &w, Vec start, Vec step, double drop=0) {
        const Z z = w.argument(step);
        if (std::norm(z) < 4) {
            // A(x)=sinh(x)/x and C(x)=A'(x)/x at x=z/2. Both are even
            // entire functions and C(0)=1/3. Avoid endpoint cancellation.
            const Z x = z*0.5;
            Z term = 1., a = 1., c = 1./3;
            for (int n=1; n<=11; ++n) {
                term *= x*x / double(2*n*(2*n+1));
                a += term;
                c += term / double(2*n+3);
                if (std::norm(term) < 1e-34) break;
            }
            Z mid = w.phase(start + step*0.5, drop);
            mean = mid*a;
            left = (mid*0.5)*(a-x*c);
            right = (mid*0.5)*(a+x*c);
            bubble = (2.*mid)*c;
        } else {
            // Use actual endpoint heights even when Re(z) is very large.
            Z first = w.phase(start, drop), last = w.phase(start + step, drop);
            mean = (last-first)/z;
            left = (mean-first)/z;
            right = (last-mean)/z;
            bubble = 4.*(right-left)/z;
        }
    }
};

// Barycentric moments on the unit simplex. Differentiate the second
// divided difference of exp at the three vertex exponents. The outer
// denominator uses the largest exponent gap. Inner gaps may vanish.
void barycentric(const Wave &w, const Vec *vertices, Vec shift, Z *moment) {
    int first=0;
    double longest=-1;
    for (int i=0; i<3; ++i) {
        double length=std::norm(w.argument(vertices[(i+2)%3] - vertices[i]));
        if (length > longest) { longest=length; first=i; }
    }
    int i=first, j=(first+1)%3, l=(first+2)%3;
    Vec x=vertices[i], y=vertices[j], z=vertices[l];
    Z gap=w.argument(z-x);
    if (longest >= 1) {
        Line xy(w, x + shift, y-x), yz(w, y + shift, z-y);
        Z integral=(yz.mean-xy.mean)/gap;
        moment[i]=(integral-xy.left)/gap;
        moment[j]=(yz.left-xy.right)/gap;
        moment[l]=(yz.right-integral)/gap;
    } else {
        // For a=y-x and b=z-x in exponent space the moments, divided
        // by exp(x), sum (1,r+1,s+1)*a^r*b^s/(r+s+3)! over r,s >= 0.
        // Accumulate by total degree, with a bound independent of signs.
        Z a=w.argument(y-x), h=1., f=1., g=1., power=1.;
        Z u=1./6, v=u, t=u;
        double inv=1./6, limit=inv, radius=std::sqrt(longest);
        for (int n=1; n<=18; ++n) {
            power *= gap;
            h = a*h + power;
            f = h + a*f;
            g = h + gap*g;
            inv /= n+3;
            u += inv*h;
            v += inv*f;
            t += inv*g;
            limit *= radius/(n+3);
            if (limit*(n+1)*(n+1) < 1e-18) break;
        }
        Z phase=w.phase(x + shift);
        moment[i]=phase*u;
        moment[j]=phase*v;
        moment[l]=phase*t;
    }
}

void triangle(const Wave &w, const Vec *vertices, const int *labels, Vec shift, int n, Z *out) {
    Z moment[3];
    barycentric(w, vertices, shift, moment);
    for (int i=0; i<3; ++i) {
        int index=labels[i];
        if (index == 0) continue;
        if (index < -n || index > n) throw std::invalid_argument("invalid edge index");
        int j=(i+1)%3, l=(i+2)%3;
        // Unit-flux shape (r-vertex_i)/(2A) cancels the area Jacobian.
        Polar b = w.project(vertices[j]-vertices[i])*moment[j] +
                  w.project(vertices[l]-vertices[i])*moment[l];
        int col=std::abs(index)-1;
        double sign=index < 0 ? -1. : 1.;
        out[col] += sign*b.s;
        out[size_t(n)+col] += sign*b.p;
    }
}

// Angular Fourier moments of exp(p cos(phi)+q sin(phi)). Powers of the
// two complex directions are kept separate. No complex angle, square root
// or division by the transverse wave number is required.
void analytic_ring(Z p, Z q, int m, Z *g) {
    Z product=0.25*(p*p+q*q);
    Z cosine=1., sine=0.;
    for (int l=0; l<=m+1; ++l) {
        Z factor=1., term=1.;
        for (int j=1; j<=16; ++j) {
            term *= product / double(j*(j+l));
            factor += term;
            if (std::norm(term) < 1e-34) break;
        }
        if (l == 0) g[0]=factor;
        else {
            g[2*l-1]=factor*cosine;
            g[2*l]=factor*sine;
        }
        Z next=(p*cosine-q*sine)/double(2*l+2);
        sine=(p*sine+q*cosine)/double(2*l+2);
        cosine=next;
    }
}

// For a degree d Taylor polynomial of the ring exponential, a periodic
// rule with N>d+m+1 nodes integrates every needed Fourier coefficient.
// Including center attenuation bounds the Taylor remainder by rho^n/n!
// for n=d+1. The metric and hoop direction need one extra harmonic.
int periodic_count(double rho, int m, double u) {
    if (!(rho < max_ring_nodes)) throw std::domain_error("large ring phase");
    double tail=1., tolerance=1e-16/(1+2*u);
    for (int n=1; n+m+1<=max_ring_nodes; ++n) {
        tail *= rho/n;
        if (tail <= tolerance) return ((n+m+1+31)/32)*32;
    }
    throw std::domain_error("ring phase exceeds sampling limit");
}

struct Ring {
    double drop;
    Polar axial[width], hoop[width];

    void set(const Wave &w, const Frame &x, const Panel &panel, double a, int m, double rho) {
        const Z p=w.argument(x.e)*a, q=w.argument(x.f)*a;
        Z g[width]={};
        drop=0;
        if (rho <= 1.5) {
            analytic_ring(p,q,m,g);
        } else {
            // For a large argument direct integration avoids cancellation
            // in the series. Combine the physical height with the largest
            // radial exponential before taking either exponential.
            int count=periodic_count(rho,m,w.u);
            const Fourier *table=ring_grid(count);
            if (w.decay > 0) drop = a*std::hypot(x.e.z,x.f.z);
            for (int i=0; i<count; ++i) {
                const auto *f=table[i].data;
                Z z=p*f[1]+q*f[2];
                z.real(z.real()-w.decay*drop);
                Z sample=std::exp(z)/double(count);
                for (int j=0; j<2*m+3; ++j) g[j]+=f[j]*sample;
            }
        }
        const Polar tangent=w.project(x.t), e=w.project(x.e), f=w.project(x.f);
        for (int j=0; j<2*m+1; ++j) {
            Z h, minus_sin, cos;
            lift(g,j,a*panel.u,a*panel.v,h,minus_sin,cos);
            axial[j]=tangent*h;
            hoop[j]=e*minus_sin + f*cos;
        }
    }
};

struct Local {
    Polar v[3*width+1];

    void add(const Ring &b, int p, Z left, Z right, Z mean, Z bubble) {
        for (int j=0; j<p; ++j) {
            v[j]=v[j]+b.axial[j]*left;
            v[p+j]=v[p+j]+b.axial[j]*right;
            v[2*p+j]=v[2*p+j]+b.hoop[j]*mean;
        }
        v[3*p]=v[3*p]+b.axial[0]*bubble;
    }
    void write(const SparsePanel &entries, int n, Z *out) const {
        for (auto entry : entries) {
            out[entry.col] += entry.value*v[entry.row].s;
            out[size_t(n)+entry.col] += entry.value*v[entry.row].p;
        }
    }
};

void tube(const Wave &w, const std::vector<Panel> &panels, const double *height, double a,
          double k, Quadrature rule, const Projection &projection, Z *out) {
    int m=projection.m, p=2*m+1;
    double rate=k*std::max(1.,w.u), rho=rate*a;
    Ring straight;
    double cached=-1;
    for (size_t i=0; i<panels.size(); ++i) {
        if (w.negligible(height[i])) continue;
        const Panel &panel=panels[i];
        double length=panel.length;
        Local local{};
        if (panel.u==0 && panel.v==0) {
            if (cached!=panel.section) {
                straight.set(w,panel.start,panel,a,m,rho);
                cached=panel.section;
            }
            Line line(w,panel.start.p,panel.start.t*length,straight.drop);
            local.add(straight,p,length*line.left,length*line.right,
                      length*line.mean,length*line.bubble);
        } else {
            // Bound both the rotation and phase excursion across each
            // Gauss interval, including the longer outside edge of the bend.
            double turn=length*panel.bend();
            double steps=std::max(turn/0.6, rate*(length+a*turn)/2);
            if (!(steps <= 1024)) throw std::domain_error("arc phase exceeds sampling limit");
            int pieces=std::max(1, int(std::ceil(steps)));
            Ring curved;
            for (int part=0; part<pieces; ++part) {
                for (int l=0; l<rule.n; ++l) {
                    double t=(part+rule.x[l])/pieces;
                    Frame x=panel.at(t*length);
                    curved.set(w,x,panel,a,m,rho);
                    Z factor=w.phase(x.p,curved.drop)*(length*rule.w[l]/pieces);
                    local.add(curved,p,factor*(1-t),factor*t,factor,factor*(4*t*(1-t)));
                }
            }
        }
        local.write(projection.vector[i],projection.unknowns,out);
    }
}
// For real electric basis functions at opposite evanescent azimuths,
// changing d to -d conjugates the phase. TE also reverses and the TM
// polarization is conjugated. Check the actual pair, so isolated rays and
// arbitrary orderings retain the direct evaluation.
template<class Integrate>
void sweep(int count, int n, const double *waves, double k, Z *out, Integrate integrate) {
    const size_t size=n;
    for (int i=0; i<count; ++i) {
        Z *row=out+2*size*i;
        const double *w=waves+size_t(i)*5;
        if (i%2) {
            const double *v=w-5;
            if (w[0]==0 && v[0]==0 && w[1]==v[1] && w[2]==v[2] &&
                w[3]==-v[3] && w[4]==-v[4]) {
                const Z *prior=row-2*size;
                for (size_t j=0; j<size; ++j) {
                    row[j]=-std::conj(prior[j]);
                    row[size+j]=std::conj(prior[size+j]);
                }
                continue;
            }
        }
        integrate(Wave(w,k),row);
    }
}
} // namespace

extern "C" int tube_modes(int panels, const double *mesh, const double *height, double radius,
                          int m, int entries, const int *row, const int *col, const double *value,
                          int order, const double *gauss, int n, double k, const double *shift,
                          int count, const double *waves, Z *out) noexcept {
    try {
        Projection projection(panels,n,m,{entries,row,col,value},{0,nullptr,nullptr,nullptr});
        Quadrature rule{order,gauss,gauss+order};
        std::vector<Panel> list;
        list.reserve(panels);
        for (int i=0; i<panels; ++i) {
            Panel panel=unpack(mesh+size_t(i)*16);
            panel.start.p=panel.start.p+point(shift);
            list.push_back(panel);
        }
        sweep(count,n,waves,k,out,[&](const Wave &w,Z *target) {
            tube(w,list,height,radius,k,rule,projection,target);
        });
        return 0;
    } catch (const std::bad_alloc &) {
        return 1;
    } catch (const std::domain_error &) {
        return 2;
    } catch (...) {
        return 3;
    }
}

extern "C" int sheet_modes(int faces, const double *xyz, const int *labels, int n, double k,
                           const double *shift, int count, const double *waves, Z *out) noexcept {
    try {
        Vec offset=point(shift);
        sweep(count,n,waves,k,out,[&](const Wave &w,Z *target) {
            for (int j=0; j<faces; ++j) {
                const double *x=xyz+size_t(j)*9;
                double low=std::min({x[2],x[5],x[8]})+offset.z;
                if (w.negligible(low)) continue;
                Vec vertices[]={point(x),point(x+3),point(x+6)};
                triangle(w,vertices,labels+size_t(j)*3,offset,n,target);
            }
        });
        return 0;
    } catch (const std::domain_error &) {
        return 2;
    } catch (...) {
        return 3;
    }
}
