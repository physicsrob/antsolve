// Reuse the reference triangle integrals. Only test the fundamental sector.
// For every test, include all physical sectors and the odd PEC images.
#include "../../bends/rwg.cpp"

namespace {
// Recover the one-way rule from the reference block, which averages the
// extracted moments for similar sizes and otherwise prefers a large source.
void directional(const Triangle &a, const Triangle &b, double k, Z *z) {
    double weight = (b.radius >= 2*a.radius) ? 0 : (a.radius >= 2*b.radius ? 1 : .5);
    if (!weight || (a.center-b.center).norm() >= 2*(a.radius+b.radius)) return;
    auto u = real_part(a,b,k*k);
    auto v = real_part(b,a,k*k);
    for (int i=0; i<3; ++i)
        for (int j=0; j<3; ++j)
            z[i*3+j] += weight*(u.entry(a.vertex[i],b.vertex[j],k*k)
                                 -v.entry(b.vertex[j],a.vertex[i],k*k));
}
}

extern "C" void sector(int n, int copies, const double *xyz, int m, const int *map,
                       double k, int nq, const double *quad, int ns, const double *smooth,
                       int audit, Z *out) {
    std::vector<Triangle> test;
    for (int i=0; i<n; ++i) test.emplace_back(xyz+9*i,nq,quad,ns,smooth);
    for (int s=0; s<copies; ++s) {
        double sign = s < copies/2 ? 1 : -1;
        for (int j=0; j<n; ++j) {
            Triangle source(xyz+9*(s*n+j),nq,quad,ns,smooth);
            for (int i=(audit ? 0 : j); i<n; ++i) {
                Z z[9];
                block(test[i],source,k,2.,z);
                if (audit) directional(test[i],source,k,z);
                double w = (!audit && i==j) ? sign*.5 : sign;
                for (int a=0; a<3; ++a) {
                    int row = map[i*3+a];
                    if (!row) continue;
                    auto p = out+size_t(std::abs(row)-1)*m;
                    for (int b=0; b<3; ++b) {
                        int col = map[j*3+b];
                        if (col) p[std::abs(col)-1] +=
                            ((row>0)==(col>0) ? w : -w)*z[3*a+b];
                    }
                }
            }
        }
    }
}

namespace {
// Normalized scalar Green integral along an edge and over the source face.
// The same analytic source moments apply when the outer rule is on a line.
Z scalar(const Triangle &edge, const Triangle &source, double k) {
    V d = edge.center-source.center;
    bool close = d.norm() < 2*(edge.radius+source.radius);
    Z value = close ? real_part(edge,source,k*k).s : 0;
    for (auto x : edge.outer)
        for (auto y : source.smooth) {
            double r = (d+x.offset-y.offset).norm(), u = k*r;
            Z g(std::cos(u),-std::sin(u));
            if (close) g -= 1-u*u/2+u*u*u*u/24;
            value += (x.weight*y.weight/r)*g;
        }
    return value;
}
}

// Real work in a patch of faces. All bases entirely inside have zero tested
// voltage for the raised drive. Reintegrate only the halves cut by the contour,
// restoring the scalar boundary terms lost on integrating by parts.
extern "C" void contour(int n, int copies, const double *xyz, double k, int nq,
                        const double *quad, int ns, const double *smooth,
                        int ne, const double *line, int nr, const int *rows,
                        const Z *flow, Z *work) {
    for (int a=0; a<nr; ++a) {
        int row = rows[a], i = row/3, e = row%3;
        Triangle face(xyz+9*i,nq,quad,ns,smooth), edge=face;
        edge.outer.clear();
        for (int t=0; t<ne; ++t) {
            double u = line[2*t];
            V x = face.vertex[(e+1)%3]*(1-u)+face.vertex[(e+2)%3]*u;
            edge.outer.push_back({x,line[2*t+1]});
        }
        Z weak{}, boundary{};
        for (int s=0; s<copies; ++s)
            for (int j=0; j<n; ++j) {
                Triangle b(xyz+9*(s*n+j),nq,quad,ns,smooth);
                Z z[9];
                block(face,b,k,2.,z);
                Z g = scalar(edge,b,k);
                for (int f=0; f<3; ++f) {
                    Z current = flow[3*j+f]*(s < copies/2 ? 1. : -1.);
                    weak += z[3*e+f]*current;
                    boundary += g*current;
                }
            }
        work[0] += std::conj(flow[row])*weak;
        work[1] += std::conj(flow[row])*boundary;
    }
}
