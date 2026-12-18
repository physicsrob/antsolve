// Independent planar triangle Galerkin calculation for three small fixtures.
// Each edge coefficient is the total current crossing the common edge.
// Here the test and source integrations use normalized area measures.
#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>

namespace {
using Z = std::complex<double>;
struct V {
    double x,y,z;
    V operator+(V b) const { return {x+b.x, y+b.y, z+b.z}; }
    V operator-(V b) const { return {x-b.x, y-b.y, z-b.z}; }
    V operator*(double t) const { return {x*t,y*t,z*t}; }
    double dot(V b) const { return x*b.x+y*b.y+z*b.z; }
    V cross(V b) const { return {y*b.z-z*b.y, z*b.x-x*b.z, x*b.y-y*b.x}; }
    double norm() const { return std::sqrt(dot(*this)); }
};
struct Point {
    V offset;  // from centroid
    double weight;
};
struct Triangle {
    V center, normal, vertex[3], edge[3], outward[3];
    double length[3], radius, area;
    std::vector<Point> outer, smooth;
    Triangle(const double *p, int count, const double *quad,
             int n, const double *rule) {
        center = {};
        for (int j = 0; j < 3; ++j) {
            vertex[j] = {p[3*j], p[3*j+1], p[3*j+2]};
            center = center + vertex[j]*(1./3);
        }
        V cross = (vertex[1]-vertex[0]).cross(vertex[2]-vertex[0]);
        area = cross.norm()/2;
        normal = cross*(.5/area);
        radius = 0;
        for (V &v : vertex) {
            v = v-center;
            radius = std::max(radius, v.norm());
        }
        for (int i = 0; i < 3; ++i) {
            V e = vertex[(i+1)%3]-vertex[i];
            length[i] = e.norm();
            edge[i] = e*(1/length[i]);
            outward[i] = edge[i].cross(normal);
        }
        // Collapse the square toward the vertex opposite the shortest side.
        int b = int(std::min_element(length,length+3)-length);
        auto sample = [&](const double *x) -> Point {
            return {vertex[b]*x[0]+vertex[(b+1)%3]*x[1]+vertex[(b+2)%3]*x[2], x[3]};
        };
        for (int i = 0; i < count; ++i) outer.push_back(sample(quad+4*i));
        for (int i = 0; i < n; ++i) smooth.push_back(sample(rule+4*i));
    }
};

// S, X, Y, XY are normalized double moments of G, G x, G y, G x·y.
// x and y are vectors relative to the respective triangle centroids.
struct Moments {
    double s, xy;
    V x,y;
    void add(double weight, V a, V b) {
        s += weight;
        xy += weight*a.dot(b);
        x = x + a*weight;
        y = y + b*weight;
    }
    double entry(V a, V b, double kk) const {
        return kk*(xy-x.dot(b)-a.dot(y)+s*a.dot(b))/4 - s;
    }
};

// Integrate (1/R - k^2 R/2 + k^4 R^3/24) and its first moment analytically
// on the source triangle. Edge integrals follow from planar divergence.
Moments real_part(const Triangle &test, const Triangle &source, double kk) {
    Moments result = {};
    V dc = test.center-source.center;
    for (auto sample : test.outer) {
        V r = dc+sample.offset;
        double z = r.dot(source.normal);
        V d[3];
        double distance[3];
        for (int j = 0; j < 3; ++j) {
            d[j] = source.vertex[j]-r;
            distance[j] = d[j].norm();
        }
        double minus = 0, first = 0, third = 0;
        V radial = {};
        for (int j = 0; j < 3; ++j) {
            double h = d[j].dot(source.outward[j]);
            double du = d[j].dot(source.edge[j]);
            double dv = du+source.length[j];
            double a = distance[j], b = distance[(j+1)%3];
            double p2 = z*z + h*h;
            // The projected point may be inside, outside or in the source plane.
            double e = 0;
            if (p2 > 0) {
                double p = std::sqrt(p2);
                e = std::asinh(dv/p) - std::asinh(du/p);
            }
            double ar = du*a, br = dv*b;
            double e1 = 0.5*(br-ar+p2*e);
            ar *= a*a;
            br *= b*b;
            double e3 = 0.25*(br-ar+3*p2*e1);
            double e5 = (br*b*b-ar*a*a+5*p2*e3)/6;
            minus += h*e;
            first += h*e1;
            third += h*e3;
            radial = radial + source.outward[j]*(e1-kk*e3/6+kk*kk*e5/120);
        }
        double den = distance[0]*distance[1]*distance[2];
        for (int j = 0; j < 3; ++j)
            den += distance[j]*d[(j+1)%3].dot(d[(j+2)%3]);
        double height = std::abs(z);
        double omega = 2*std::atan2(2*source.area*height, den);
        minus -= height*omega;
        first = (first+z*z*minus)/3;
        third = (third+3*z*z*first)/5;
        double scalar = minus-kk*first/2+kk*kk*third/24;
        V y = radial+(r-source.normal*z)*scalar;
        double w = sample.weight/source.area;
        result.s += w*scalar;
        result.x = result.x+sample.offset*(w*scalar);
        result.y = result.y+y*w;
        result.xy += w*sample.offset.dot(y);
    }
    return result;
}

void block(const Triangle &a, const Triangle &b, double k, double cutoff, Z *entries) {
    double kk = k*k;
    V d = a.center-b.center;
    bool close = d.norm() < cutoff*(a.radius+b.radius);
    Moments re = {}, im = {};
    if (close) {
        // When the sizes are very different, integrate the larger source
        // analytically. Otherwise average both directions of testing.
        if (b.radius >= 2*a.radius) {
            re = real_part(a,b,kk);
        } else if (a.radius >= 2*b.radius) {
            re = real_part(b,a,kk);
            std::swap(re.x,re.y);
        } else {
            Moments u = real_part(a,b,kk), v = real_part(b,a,kk);
            re.s = 0.5*(u.s+v.s);
            re.xy = 0.5*(u.xy+v.xy);
            re.x = (u.x+v.y)*0.5;
            re.y = (u.y+v.x)*0.5;
        }
    }
    for (auto x : a.smooth) {
        for (auto y : b.smooth) {
            double r = (d+x.offset-y.offset).norm();
            double kr = k*r, w = x.weight*y.weight;
            double real = 0, imag = -k;
            if (r > 0) {
                double h = std::cos(kr);
                if (close) h -= 1 - kr*kr/2 + kr*kr*kr*kr/24;
                real = h/r;
                imag = -std::sin(kr)/r;
            }
            re.add(w*real,x.offset,y.offset);
            im.add(w*imag,x.offset,y.offset);
        }
    }
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            entries[i*3+j] = Z(re.entry(a.vertex[i],b.vertex[j],kk),
                                im.entry(a.vertex[i],b.vertex[j],kk));
}
} // namespace

// The Python side assembles the row signs and adds the transpose.
extern "C" void fill(int n, const double *xyz, int unknowns, const int *map, double k,
                     double cutoff, int count, const double *quad, int ns,
                     const double *smooth, int threads, Z *output) {
    std::vector<Triangle> t;
    t.reserve(n);
    for (int i = 0; i < n; ++i) t.emplace_back(xyz+i*9,count,quad,ns,smooth);
    #pragma omp parallel for schedule(dynamic) num_threads(threads)
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            Z entries[9];
            block(t[i], t[j], k, cutoff, entries);
            for (int a = 0; a < 3; ++a) {
                if (map[i*3+a] == 0) continue;
                Z *row = output + static_cast<size_t>(i*3+a)*unknowns;
                for (int b = 0; b < 3; ++b) {
                    int col = map[3*j+b];
                    if (col == 0) continue;
                    row[std::abs(col)-1] += entries[3*a+b]*((col>0 ? 1. : -1.)*(i==j ? 0.5 : 1.));
                }
            }
        }
    }
}
