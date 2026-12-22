// Galerkin reactions of detached bodies with a swept circular source.
// Time convention exp(+i omega t). Output is row-major with one leading
// dimension per translation direction when slopes are requested.
#include "_separated.hpp"
#include "_tube_pair.hpp"
#include "_cap.hpp"

namespace {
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
            auto sample=[&](const Frame &x, const Frame &y, const Weights &w) {
                Angular g[derivative?3:1]={};
                separated<derivative>(x,y,a,b,t.m,s.m,k,order,g);
                for (int c=0; c<(derivative?3:1); ++c)
                    accumulate(g[c],x,y,a*p.u,a*p.v,b*q.u,b*q.v,
                               2*t.m+1,2*s.m+1,w,block.data()+c*stride);
            };
            TubePair{p,q,a,b,k,rule}.integrate(sample);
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

namespace {
Vec read_vec(const double *x) { return {x[0],x[1],x[2]}; }

// Keep every subdivision relative to its original centroid. The half-edge
// basis and its constant divergence always refer to the original triangle.
struct Face {
    Vec a,b,c,center;
    double radius;
    struct Node { Vec x; double w; };
    std::vector<Node> nodes;
    Face(Vec a, Vec b, Vec c, double mass, Rule rule)
        : a(a),b(b),c(c),center((a+b+c)*(1./3)),
          radius(std::sqrt(std::max({(a-center).norm2(),(b-center).norm2(),
                                     (c-center).norm2()}))) {
        nodes.reserve(rule.n);
        for (int i=0; i<rule.n; ++i) {
            const double *f=rule.points+4*i;
            nodes.push_back({a*f[0]+b*f[1]+c*f[2],mass*f[3]});
        }
    }
};

struct ComplexVector {
    Z x,y,z;
    void add(Vec v, Z w) { x+=v.x*w; y+=v.y*w; z+=v.z*w; }
    Z dot(Vec v) const { return x*v.x+y*v.y+z*v.z; }
};
constexpr Vec axes[]={{1,0,0},{0,1,0},{0,0,1}};

// Each azimuthal sample is tested against all three half edges together.
// Store moments of G, x G, grad G and grad G cross x or their derivatives.
struct Tested {
    Z g;
    ComplexVector electric,gradient,curl;
    template<bool magnetic, bool derivative>
    void add(Vec x, Vec d, const Radial &f, int l) {
        const double comp[]={d.x,d.y,d.z};
        Z scalar=derivative ? f.h*comp[l] : f.g;
        g+=scalar;
        electric.add(x,scalar);
        if constexpr (magnetic) {
            Z coefficient=derivative ? f.q*comp[l] : f.h;
            gradient.add(d,coefficient);
            curl.add(d.cross(x),coefficient);
            if constexpr (derivative) {
                gradient.add(axes[l],f.h);
                curl.add(axes[l].cross(x),f.h);
            }
        }
    }
    Z current(Vec edge, Vec j) const { return electric.dot(j)-g*edge.dot(j); }
    Z magnetic(Vec edge, Vec j) const { return curl.dot(j)-gradient.dot(edge.cross(j)); }
};

// Local axial left/right, hoop and mean bubble. Two scalar shapes suffice
// for the charge term because its angular coefficients are independent.
struct Row {
    Z v[3*width+1], d[width+1];
    template<bool scalar>
    void add(int n, const double *f, double u, Z axial, Z hoop, Z charge) {
        for (int i=0; i<n; ++i) {
            v[i]+=(1-u)*f[i]*axial;
            v[n+i]+=u*f[i]*axial;
            v[2*n+i]+=f[i]*hoop;
            if constexpr (scalar) d[i]+=f[i]*charge;
        }
        v[3*n]+=4*u*(1-u)*axial;
        if constexpr (scalar) d[n]+=(1-2*u)*charge;
    }
};

// Subdivision and angular resolution are shared by the wave reaction
// and the scalar charge moments. A nonzero inner radius selects the end
// annulus, sweeping in t=(r-inner)/(a-inner) in the fixed endpoint frame.
struct FaceRule {
    const Panel &p;
    double a;
    int m;
    double k;
    int order;
    Quadrature rule;
    Rule tri;
    double inner=0;
    int leaves=0;

    Frame frame(double s) const { return inner ? p.start : p.at(s); }
    double radius(double s) const { return inner ? inner+(a-inner)*s : a; }

    // The closest point on a ring lies in the same meridian as x.
    static double distance(Vec x, const Frame &ring, double a, double &rho) {
        Vec d=x-ring.p;
        double z=d.dot(ring.t);
        rho=std::sqrt((d-ring.t*z).norm2());
        return std::hypot(rho-a,z);
    }

    template<class Test>
    void sample(Test &test, const Face &face, double s, double weight) {
        Frame ring=frame(s);
        double rho, r=radius(s);
        double gap=distance(face.center,ring,r,rho)-face.radius;
        double alpha=2*std::asinh(gap/(2*std::sqrt(r*(rho+face.radius))));
        int n=ring_count(alpha,r,m,k,order);
        test.sample(face,ring,inner?s:s/p.length,weight,n);
    }

    template<class Test>
    void evaluate(Test &test, const Face &face, double s, double ds, int depth=0, double mass=1.) {
        if (depth>48 || leaves>32768)
            throw std::domain_error("unresolved face and tube pair");
        double rho, mid=s+.5*ds;
        double gap=distance(face.center,frame(mid),radius(mid),rho);
        double bend=inner ? 0. : p.bend();
        double u=ds*(inner ? a-inner : 1+a*bend);
        // Keep each radial interval shorter than the distance to either
        // nearest profile pole, at -1/64 and 1+1/20 in the t coordinate.
        bool grade=inner && ds>std::min(s+1./64,1.-s-ds+1./20);
        if (face.radius>.29*gap || u>.78*gap || k*face.radius>.75 ||
            k*u>2.5 || ds*bend>.85 || grade) {
            if (u>2.7*face.radius || ds*bend>.85 || grade) {
                evaluate(test,face,s,.5*ds,depth+1,mass);
                evaluate(test,face,s+.5*ds,.5*ds,depth+1,mass);
            } else {
                Vec x=face.a,y=face.b,z=face.c;
                double xy=(x-y).norm2(), yz=(y-z).norm2(), zx=(z-x).norm2();
                double longest=std::max({xy,yz,zx})*(1-1e-12);
                if (xy<longest) {
                    if (yz>=longest) { x=face.b; y=face.c; z=face.a; }
                    else { x=face.c; y=face.a; z=face.b; }
                }
                Vec mid=(x+y)*.5;
                evaluate(test,Face(x,mid,z,mass*.5,tri),s,ds,depth+1,mass*.5);
                evaluate(test,Face(mid,y,z,mass*.5,tri),s,ds,depth+1,mass*.5);
            }
            return;
        }
        ++leaves;
        for (int i=0; i<rule.n; ++i)
            sample(test,face,s+ds*rule.x[i],ds*rule.w[i]);
    }
};

template<bool magnetic, bool derivative>
struct FaceTube {
    const FaceRule &rule;
    static constexpr int count=derivative?3:1;
    static constexpr int parts=magnetic?2:1;
    const Vec *vertices;
    const int *labels;
    Row rows[count][parts][3]{};

    void sample(const Face &face, const Frame &ring, double u, double weight, int n) {
        const Panel &p=rule.p;
        double a=rule.a, k=rule.k;
        int m=rule.m;
        const auto *grid=ring_grid(n);
        for (int j=0; j<n; ++j) {
            const double *f=grid[j].data;
            Vec source=ring.p+ring.e*(a*f[1])+ring.f*(a*f[2]);
            Vec axial=ring.t*(1-a*(p.u*f[1]+p.v*f[2]));
            Vec hoop=ring.f*f[1]-ring.e*f[2];
            Tested sum[count]{};
            for (auto node:face.nodes) {
                Vec d=node.x-source;
                Radial field;
                field.set<magnetic,derivative>(k,weight*node.w/(4*pi*n),d.norm2());
                for (int l=0; l<count; ++l)
                    sum[l].template add<magnetic,derivative>(node.x,d,field,l);
            }
            for (int i=0; i<3; ++i) {
                if (!labels[i]) continue;
                Vec edge=vertices[i];
                const double sign=labels[i]>0 ? .5 : -.5;
                for (int l=0; l<count; ++l) {
                    const Tested &t=sum[l];
                    rows[l][0][i].template add<true>(
                        2*m+1,f,u,sign*t.current(edge,axial),
                        sign*t.current(edge,hoop),2*sign*t.g/k);
                    // -H tested on (x-edge)/2 uses
                    // j dot (grad G cross (x-edge))/2.
                    if constexpr (magnetic)
                        rows[l][1][i].template add<false>(
                            2*m+1,f,u,sign*t.magnetic(edge,axial),
                            sign*t.magnetic(edge,hoop),Z{});
                }
            }
        }
    }
};

// At fixed s (or t) and phi the source moves along the unit radial by
// db on the cylinder and t db on an annulus. Neither measure depends on b.
template<bool derivative>
struct FaceCharge {
    const FaceRule &rule;
    double *out;
    size_t plane;

    void sample(const Face &face, const Frame &ring, double u, double weight, int n) {
        const auto *grid=ring_grid(n);
        const int modes=2*rule.m+1;
        double shape[7];
        if (rule.inner) {
            cap::shapes(u,shape);
            weight*=rule.inner;
        }
        for (int j=0; j<n; ++j) {
            const double *f=grid[j].data;
            Vec normal=ring.e*f[1]+ring.f*f[2];
            Vec source=ring.p+normal*rule.radius(u);
            double value=0;
            Vec gradient{};
            for (auto node:face.nodes) {
                Vec d=node.x-source;
                double r2=d.norm2();
                if (!(r2>0)) throw std::domain_error("coincident shell and triangle points");
                double r=std::sqrt(r2), g=node.w/r;
                if (rule.k) {
                    double phase=rule.k*r;
                    double factor=std::cos(phase);
                    if constexpr (derivative) factor+=phase*std::sin(phase);
                    g*=factor;
                }
                if constexpr (derivative) gradient=gradient-d*(g/r2);
                else value+=g;
            }
            auto add=[&](int axis, double g) {
                double *dest=out+axis*plane;
                g*=weight/(4*pi*n);
                if (rule.inner) {
                    for (int l=0; l<7; ++l) dest[l]+=shape[l]*g;
                } else {
                    for (int l=0; l<modes; ++l) dest[l]+=f[l]*g;
                    dest[modes]+=(1-2*u)*g;
                }
            };
            if constexpr (derivative) {
                add(0,gradient.x);
                add(1,gradient.y);
                add(2,gradient.z);
                add(3,-gradient.dot(normal)*(rule.inner ? u : 1.));
            } else add(0,value);
        }
    }
};

template<class Step>
void face_panels(int nx, const double *x, int ny, const double *y, double b,
                 int m, double k, Vec shift, int order, Quadrature rule, Rule tri, Step step,
                 double inner=0.) {
    for (int i=0; i<nx; ++i) {
        const double *v=x+size_t(i)*9;
        Vec center=(read_vec(v)+read_vec(v+3)+read_vec(v+6))*(1./3);
        Vec a[]={read_vec(v)-center,read_vec(v+3)-center,read_vec(v+6)-center};
        Face face(a[0],a[1],a[2],1.,tri);
        for (int j=0; j<(inner?2:ny); ++j) {
            Panel p=unpack(y+16*(inner && j ? ny-1 : j));
            p.start.p=p.start.p-center-shift;
            if (inner && j) p.start=p.at(p.length);
            FaceRule pair{p,b,m,k,order,rule,tri,inner};
            step(i,j,a,face,pair);
        }
    }
}

template<bool magnetic, bool derivative>
void face_tubes(int nx, const double *x, const int *labels, size_t nt,
                int ny, const double *y, const Projection &source, double b,
                double k, Vec shift, int order, Quadrature rule, Rule tri, Z *out) {
    using Test=FaceTube<magnetic,derivative>;
    const size_t ns=source.unknowns;
    face_panels(nx,x,ny,y,b,source.m,k,shift,order,rule,tri,
        [&](int i, int j, const Vec *a, const Face &face, FaceRule &pair) {
            const int *edges=labels+size_t(i)*3;
            Test test{pair,a,edges};
            pair.evaluate(test,face,0,pair.p.length);
            for (int r=0; r<3; ++r) if (edges[r]) {
                size_t index=std::abs(edges[r])-1;
                for (int l=0; l<Test::count; ++l)
                    for (int part=0; part<Test::parts; ++part) {
                        const Row &row=test.rows[l][part][r];
                        Z *dest=out+((l*Test::parts+part)*nt+index)*ns;
                        project_row(source,j,row.v,row.d,dest);
                    }
            }
        });
}

template<bool derivative>
void face_charges(int nx, const double *x, int ny, const double *y, double b,
                  int m, double inner, double k, Vec shift, int order,
                  Quadrature rule, Rule tri, double *out) {
    const size_t stride=inner?7:2*m+2, cols=inner?14:ny*stride;
    face_panels(nx,x,ny,y,b,inner?0:m,k,shift,order,rule,tri,
        [&](int i, int j, const Vec *, const Face &face, FaceRule &pair) {
            FaceCharge<derivative> test{pair,out+i*cols+j*stride,nx*cols};
            pair.evaluate(test,face,0,inner?1.:pair.p.length);
        },inner);
}
} // namespace

extern "C" int faces(
    int nx, const double *x, const int *labels, int nt, int nq, const double *quad,
    int magnetic, int ny, const double *y, int ns, double b, int ms,
    int nw, const int *rw, const int *cw, const double *vw,
    int nc, const int *rc, const int *cc, const double *vc,
    double k, const double *offset, int order, int n, const double *gauss,
    int derivative, Z *out) {
    try {
        Projection source(ny,ns,ms,{nw,rw,cw,vw},{nc,rc,cc,vc});
        auto fn=magnetic
            ? (derivative ? face_tubes<true,true> : face_tubes<true,false>)
            : (derivative ? face_tubes<false,true> : face_tubes<false,false>);
        fn(nx,x,labels,nt,ny,y,source,b,k,read_vec(offset),order,
           {n,gauss,gauss+n},{nq,quad},out);
        return 0;
    } catch (const std::domain_error &) {
        return 1;
    } catch (const std::bad_alloc &) {
        return 2;
    } catch (...) {
        return 3;
    }
}

extern "C" int shell_face_gram(
    int nx, const double *x, int nq, const double *quad, int ny, const double *y,
    double b, int m, double inner, double k, const double *offset, int order,
    int n, const double *gauss, int derivative, double *out) {
    try {
        if (!(nx>0 && ny>0 && b>inner && inner>=0 && m>=0 && m<=max_order &&
              k>=0 && std::isfinite(k))) return 3;
        auto fn=derivative ? face_charges<true> : face_charges<false>;
        fn(nx,x,ny,y,b,m,inner,k,read_vec(offset),order,{n,gauss,gauss+n},{nq,quad},out);
        return 0;
    } catch (const std::domain_error &) {
        return 1;
    } catch (const std::bad_alloc &) {
        return 2;
    } catch (...) {
        return 3;
    }
}
