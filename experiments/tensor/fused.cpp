// Free-space fixed-rule comparison. Inputs are lengths in wavelengths and
// compressed rows of basis weights. One thread owns an entire observation row.
#include <cmath>
#include <complex>
#include <cstdint>
#include <algorithm>

using Z = std::complex<double>;
using Index = std::int64_t;
constexpr double pi = 3.14159265358979323846, k = 2*pi;
constexpr double eta = 376.7343091814982;

inline Z green(double r) {
    double kr = k*r;
    return Z{std::cos(kr),-std::sin(kr)}/r;
}

inline Z integrate(double left,double right,double radius,int count,const double* rule){
    Z sum = std::asinh(right/radius) - std::asinh(left/radius);
    double mid = std::clamp(0.,left,right);
    double edges[] = {left,mid,right};
    for(int side=0;side<2;++side) {
        double width = (edges[side+1]-edges[side])/2;
        if(width==0) continue;
        for(int i=0;i<count;++i){
            double t = edges[side]+width*(1+rule[2*i]);
            double r = std::sqrt(t*t+radius*radius);
            double s = std::sin(.5*k*r);
            sum += (width*rule[2*i+1]/r)*Z{-2*s*s,-std::sin(k*r)};
        }
    }
    return sum;
}

// Variable-width quadrature on the dimensionless integration interval.
// Keep the local relative test on the larger component of a complex value.
inline Z adaptive(double z,double radius,double h,bool diagonal) {
    const double end=diagonal ? 0 : h;
    const double span=h+end;
    auto integrand=[=](double x){
        const double r=std::sqrt(radius*radius+(x-z)*(x-z));
        double a=k*r;
        double real=std::cos(a)/r;
        if(diagonal){
            real = a<.2 ? k*a*(-.5+a*a*(1./24-a*a/720)) : real-1/r;
        }
        return Z{real,-std::sin(a)/r};
    };
    auto norm=[](Z a){return std::max(std::abs(a.real()),std::abs(a.imag()));};
    auto ok=[&](Z current,Z previous){
        return norm(current-previous)<=1e-4*norm(current);
    };
    double start=-h, step=span;
    Z sum=0.;
    int score=0;
    for(int iteration=0; iteration<256; ++iteration) {
        const double width=std::min(step,end-start);
        const Z ends=integrand(start)+integrand(start+width);
        const Z center=integrand(start+width*.5);
        Z simpson=(ends+4.*center)/6.;
        if(ok(simpson,(ends+2.*center)*.25)){
            score+=2;
            sum+=width*simpson;
        }else{
            const Z extra=integrand(start+width*.25)+integrand(start+width*.75);
            const Z fine=(ends+2.*center+4.*extra)/12.;
            const Z corrected=(16.*fine-simpson)/15.;
            if(!ok(corrected,fine) && step>span/65536){
                step*=.5;
                score=0;
                continue;
            }
            sum+=width*corrected;
            ++score;
        }
        start+=width;
        if(end-start<=span/655360)
            return diagonal ? 2.*(sum+std::asinh(h/radius)) : sum;
        if(score>=4 && step<span){step*=2;score=1;}
    }
    return {NAN,NAN};
}

struct Segment {
    double pos[3], dir[3], length, radius;
};
static_assert(sizeof(Segment)==8*sizeof(double));
struct Fields { Z uniform, sine, cosine; };

inline Fields pair(const Segment& obs,const Segment& src,int count,const double* rule){
    double d[3],z=0,axial=0,rho2=obs.radius*obs.radius,radial=0;
    for(int i=0;i<3;++i){
        d[i]=obs.pos[i]-src.pos[i];
        z+=d[i]*src.dir[i];
        axial+=obs.dir[i]*src.dir[i];
    }
    for(int i=0;i<3;++i){
        double normal=d[i]-z*src.dir[i];
        rho2+=normal*normal;
        radial+=obs.dir[i]*normal;
    }
    double rho=std::sqrt(rho2);
    radial/=rho;
    double radius2=z*z+rho2, h=.5*src.length;
    double s=std::sin(k*h), c=std::cos(k*h);
    if(radius2>=1.){
        double r=std::sqrt(radius2);
        Z along=(axial*z+radial*rho)*z*Z{1,-1/(k*r)};
        Z across=(radial*z-axial*rho)*rho*.5*Z{1,k*r-1/(k*r)};
        Z field=eta*green(r)*(along+across)/(k*radius2*r);
        return {field*src.length,0.,field*s/pi};
    }
    const Z integral=count==0 ? adaptive(z,rho,h,&src==&obs)
                              : integrate(-h-z,h-z,rho,count,rule);
    Z a=-axial*k*k*integral, b=0., w=0.;
    for(double sign:{-1.,1.}){
        double x=sign*h-z;
        double r=std::sqrt(x*x+rho2);
        Z g=green(r), gp=-g*Z{1.,k*r}/(r*r);
        Z derivative=g*(axial+radial*x/rho);
        Z value=-axial*x*gp-(radial/rho)*(g+x*x*gp);
        a+=sign*(radial*rho-axial*x)*gp;
        b+=sign*k*c*derivative+s*value;
        w+=sign*c*value-k*s*derivative;
    }
    constexpr Z scale{0,4.771341189};
    return {scale*a,scale*b,scale*w};
}

extern "C" void assemble(int n,int count,int threads,const double* rule,const Segment* geometry,
                          const Index* start,const Index* target,const double* weights,Z* matrix){
    #pragma omp parallel for schedule(static) num_threads(threads)
    for(int row=0;row<n;++row){
        auto out=matrix+row*n;
        std::fill_n(out,n,Z{});
        for(int j=0;j<n;++j){
            auto f=pair(geometry[row],geometry[j],count,rule);
            for(Index l=start[j];l<start[j+1];++l){
                auto w=weights+3*l;
                out[target[l]]+=w[0]*f.uniform+w[1]*f.sine+w[2]*f.cosine;
            }
        }
    }
}
