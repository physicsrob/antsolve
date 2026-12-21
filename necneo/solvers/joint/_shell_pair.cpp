// Real part of the scalar Green function between sheets on two disjoint paths.
#include "_separated.hpp"
#include "_tube_pair.hpp"

namespace {
// Multiplying a Fourier mode by a component of the unit normal needs one
// higher harmonic, already present for hoop currents. lift supplies the
// moments against -sin(phi) and cos(phi), in that order.
double normal(const Z *row, int i, double e, double f) {
    Z axial, minus_sine, cosine;
    lift(row,i,0.,0.,axial,minus_sine,cosine);
    return e*cosine.real()-f*minus_sine.real();
}

struct Block {
    int n, m;  // numbers of real harmonics excluding the linear means
    size_t cols, plane;
    double *out;

    void add(int c, int i, int j, const Weights &w, double value) const {
        double *v=out+c*plane;
        v[i*cols+j]+=w.w[2][2]*value;
        if (!i) v[n*cols+j]+=w.dx*value;
        if (!j) v[i*cols+m]+=w.dy*value;
        if (!i && !j) v[n*cols+m]+=w.dxy*value;
    }

    template<bool derivative>
    void accumulate(const Frame &x, const Frame &y, const Weights &w, const Angular *g) const {
        for (int c=0; c<(derivative?3:1); ++c) {
            const double xe[]={x.e.x,x.e.y,x.e.z}, xf[]={x.f.x,x.f.y,x.f.z};
            const double ye[]={y.e.x,y.e.y,y.e.z}, yf[]={y.f.x,y.f.y,y.f.z};
            for (int j=0; j<m; ++j) {
                Z col[width];
                if constexpr (derivative)
                    for (int i=0; i<n+2; ++i) col[i]=g[c][i][j];
                for (int i=0; i<n; ++i) {
                    add(c,i,j,w,g[c][i][j].real());
                    if constexpr (derivative) {
                        // d = x - y, so the source normal enters with a minus.
                        add(3,i,j,w,normal(col,i,xe[c],xf[c]));
                        add(4,i,j,w,-normal(g[c][i],j,ye[c],yf[c]));
                    }
                }
            }
        }
    }
};

template<bool derivative>
void assemble(int nx, const double *x, double a, int mt,
              int ny, const double *y, double b, int ms,
              Vec shift, double k, int order, Quadrature rule, double *out) {
    const int nt=2*mt+2, ns=2*ms+2;
    const size_t cols=size_t(ny)*ns, plane=nx*nt*cols;
    for (int i=0; i<nx; ++i) {
        Panel p=unpack(x+16*i);
        p.start.p=p.start.p+shift;
        for (int j=0; j<ny; ++j) {
            Panel q=unpack(y+16*j);
            Block block{nt-1,ns-1,cols,plane,out+i*nt*cols+j*ns};
            TubePair{p,q,a,b,k,rule}.integrate([&](const Frame &t, const Frame &s,
                                                    const Weights &w) {
                Angular g[derivative?3:1]={};
                separated<derivative>(t,s,a,b,mt,ms,k,order,g);
                block.accumulate<derivative>(t,s,w,g);
            });
        }
    }
}
} // namespace

extern "C" int shell_pair(int nx, const double *x, double a, int mt,
                          int ny, const double *y, double b, int ms,
                          const double *offset, double k, int order, const double *gauss,
                          int derivative, double *out) noexcept {
    try {
        if (!(nx>0 && ny>0 && a>0 && b>0 && mt>=0 && mt<=max_order &&
              ms>=0 && ms<=max_order && k>=0 && order>=4 && order<=20)) return 3;
        auto fn=derivative ? assemble<true> : assemble<false>;
        fn(nx,x,a,mt,ny,y,b,ms,{offset[0],offset[1],offset[2]},k,order,
           {order+2,gauss,gauss+order+2},out);
        return 0;
    } catch (const std::bad_alloc &) {
        return 1;
    } catch (const std::domain_error &) {
        return 2;
    } catch (...) {
        return 3;
    }
}
