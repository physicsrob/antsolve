// Principal value of -n x curl S, tested with signed edge currents.
// The half jump and the factor eta/(4 pi) are supplied in Python.
#include "../boundary/kernel.cpp"

namespace {
Z dot(V x, CV y) {
    return x.x * y.x + x.y * y.y + x.z * y.z;
}

void negative_curl(const Triangle &t, const Triangle &s, Z *m, double k, double cutoff) {
    V dc = t.center-s.center;
    bool near = dc.norm() < cutoff * (t.radius + s.radius);
    for (auto q : near ? t.outer : t.smooth) {
        V x = q.offset;
        V r = dc + x;
        // The gradient of G is parallel to x-y, so we can replace y-b
        // by x-b in grad G cross (y-b) before integrating in y.
        CV g = source(s, r, k, cutoff).grad;
        for (int b=0; b<3; ++b) {
            CV z = vec(t.normal).cross(g.cross(vec(r-s.vertex[b]))) * (-q.weight/4.);
            for (int a=0; a<3; ++a)
                m[3*a+b] += dot(x-t.vertex[a], z);
        }
    }
}
} // namespace

extern "C" void magnetic(int nt, const double *xyz, int ne, const int *map,
                         double k, double cutoff, int count, const double *quad,
                         int ns, const double *smooth, Z *output) {
    std::vector<Triangle> tris;
    tris.reserve(nt);
    for (int i=0;i<nt;++i) tris.emplace_back(xyz+9*i,count,quad,ns,smooth);
    for (int i=0;i<nt;++i) for (int j=0;j<nt;++j) {
        // Coplanar principal values vanish in this tangential trace.
        if (i==j) continue;
        Z m[9]{};
        negative_curl(tris[i], tris[j], m, k, cutoff);
        for (int a=0;a<3;++a) for (int b=0;b<3;++b) {
            int x=map[3*i+a], y=map[3*j+b];
            int row=std::abs(x)-1, col=std::abs(y)-1;
            double sign=(x<0)==(y<0) ? 1. : -1.;
            output[size_t(row)*ne+col] += sign*m[3*a+b];
        }
    }
}
