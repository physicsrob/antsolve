// Research-only extraction of the static curl and a separate weak loop
// reaction. Share the actual quadrature and singular subtraction routines,
// leaving the installed assembly untouched.
#include "_integrals.cpp"

namespace {
V opposite_edge(const Triangle &t, int node) {
    return t.vertex[(node+2)%3]-t.vertex[(node+1)%3];
}

// Return the same normalized static gradient that would appear in the
// production rules at k=0. Only the non-touching rule needs another loop.
V smooth_static(const Triangle &t, const Triangle &s, V dc) {
    V g{};
    for (auto x : t.smooth) for (auto y : s.smooth) {
        V d=dc+x.offset-y.offset;
        double r=d.norm();
        g=g-d*(x.weight*y.weight/(r*r*r));
    }
    return g;
}

double hat(const Moments &g, V grad, bool receiver) {
    return g.s/3+grad.dot(receiver ? g.x : g.y);
}

Z moment(const Wave &wave, const Integrals *singular, const ComplexIntegrals &smooth,
         V grad, bool receiver) {
    Z sum(hat(smooth.re.g,grad,receiver),hat(smooth.im.g,grad,receiver));
    for (int r=0; r<3; ++r) sum+=wave.p[r]*hat(singular[r].g,grad,receiver);
    return sum;
}

void visit(const Triangle &t, const Triangle &s, const int *ix, const int *jx,
           const std::vector<Wave> &waves, size_t nv, double cutoff,
           double *static_block, Z *weak) {
    V dc=t.center-s.center;
    bool close=dc.norm()<cutoff*(t.radius+s.radius);
    bool flat=t.normal.cross(s.normal).norm()<4e-15 &&
              std::abs(dc.dot(s.normal))<4e-15*(t.radius+s.radius);
    if (flat) return;
    Integrals singular[3]{};
    if (close) singular_terms(t,s,dc,false,singular);
    V grad=close ? singular[0].grad : smooth_static(t,s,dc);
    V te[3],se[3];
    for (int i=0;i<3;++i) {
        te[i]=opposite_edge(t,i);
        se[i]=opposite_edge(s,i);
    }
    // Hat current times area is -opposite_edge/2. Each product
    // contributes also its transpose from the reverse triangle pair.
    for (int i=0;i<3;++i) for (int j=0;j<3;++j) {
        double entry=grad.dot(se[j].cross(te[i]))*.25;
        static_block[ix[i]*nv+jx[j]]+=entry;
        static_block[jx[j]*nv+ix[i]]+=entry;
    }
    for (const auto &wave : waves) {
        ComplexIntegrals smooth{},unused{};
        smooth_terms<true,false>(t,s,dc,wave,close,smooth,unused);
        Z a[3],b[3];
        for (int i=0;i<3;++i) {
            V tx=t.normal.cross(te[i])*(.5/t.area);
            V sy=s.normal.cross(se[i])*(.5/s.area);
            a[i]=t.area*moment(wave,singular,smooth,tx,true);
            b[i]=s.area*moment(wave,singular,smooth,sy,false);
        }
        // -k^2 integral of phi n.S[J]. Average the two directions only
        // after taking the appropriate first moment for each test hat.
        for (int i=0;i<3;++i) for (int j=0;j<3;++j) {
            Z entry=.25*wave.kk*(a[i]*t.normal.dot(se[j])+b[j]*s.normal.dot(te[i]));
            weak[ix[i]*nv+jx[j]]+=entry;
            weak[jx[j]*nv+ix[i]]+=entry;
        }
        weak+=nv*nv;
    }
}
} // namespace

extern "C" int loop_terms(int nt,const double *xyz,const int *triangles,int nv,
                          int nw,const double *params,double cutoff,
                          int nq,const double *quad,int ns,const double *smooth,
                          double *static_block,Z *weak) noexcept {
    try {
        if (nt<1 || nv<1 || nw<1) return 1;
        std::vector<Triangle> mesh;
        for (int i=0;i<nt;++i) {
            for (int j=0;j<3;++j) {
                int v=triangles[3*i+j];
                if (v<0 || v>=nv) return 1;
            }
            mesh.emplace_back(xyz+9*size_t(i),nq,quad,ns,smooth);
        }
        std::vector<Wave> waves;
        for (int i=0;i<nw;++i)
            waves.emplace_back(params[3*i],Z(params[3*i+1],params[3*i+2]));
        for (int i=0;i<nt;++i) for (int j=0;j<i;++j)
            visit(mesh[i],mesh[j],triangles+3*i,triangles+3*j,waves,nv,cutoff,static_block,weak);
    } catch (...) {
        return 2;
    }
    return 0;
}
