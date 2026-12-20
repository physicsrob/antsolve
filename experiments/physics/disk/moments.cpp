// Taylor coefficients of the coupled scalar and vector potentials on a
// unit disk. Both measures are averages on triangles, prior to edge signs.
#include <algorithm>
#include <cmath>

namespace {
struct Point {
    double x, y;
    Point operator+(Point b) const { return {x + b.x, y + b.y}; }
    Point operator-(Point b) const { return {x - b.x, y - b.y}; }
    Point operator*(double a) const { return {x * a, y * a}; }
    double dot(Point b) const { return x * b.x + y * b.y; }
    double norm() const { return std::sqrt(dot(*this)); }
};

struct Triangle {
    Point v[3], e[3], out[3], center;
    double len[3], radius = 0, area;
    int base = 0;

    Triangle(const double *xy) {
        for (int i = 0; i < 3; ++i) v[i] = {xy[2*i], xy[2*i+1]};
        center = (v[0] + v[1] + v[2]) * (1. / 3);
        Point a = v[1] - v[0], b = v[2] - v[0];
        double twice = a.x*b.y - b.x*a.y;
        area = std::abs(twice) / 2;
        for (int i = 0; i < 3; ++i) {
            Point edge = v[(i+1)%3] - v[i];
            len[i] = edge.norm();
            e[i] = edge * (1 / len[i]);
            out[i] = Point{e[i].y, -e[i].x} * (twice > 0 ? 1. : -1.);
            if (len[i] < len[base]) base = i;
            radius = std::max(radius, (v[i]-center).norm());
        }
    }
};

// R <= 2. With x = ka <= 0.6 the phase Taylor remainder for degree 18
// is bounded by 1.2^19/19! before division by separation.
constexpr int N = DISK_DEGREE;
struct Average {
    double s = 0, xy = 0;
    Point x{}, y{};
};

// Integrate the source analytically via each edge. For r on the test
// triangle, use planar divergence to recover S_p = integral R^(p-1) and
// U_p = integral (source-r) R^(p-1) from line integrals L_n = integral R^n.
void sample(const Triangle &a, const Triangle &b, const double *q, Average *avg) {
    Point r{};
    for (int i = 0; i < 3; ++i) r = r + a.v[(i+a.base)%3] * q[i];
    double s[N+1]{}, distance[3];
    Point u[N+1]{};
    for (int i = 0; i < 3; ++i) distance[i] = (b.v[i]-r).norm();
    for (int i = 0; i < 3; ++i) {
        Point origin = b.v[i]-r;
        double h = origin.dot(b.out[i]), t = origin.dot(b.e[i]);
        double left = t, right = t + b.len[i];
        double l[N+3];  // l[n+1] stores L_n
        l[0] = h == 0 ? 0 : std::asinh(right/std::abs(h)) - std::asinh(left/std::abs(h));
        l[1] = b.len[i];
        for (int p = 0; p <= N; ++p) {
            left *= distance[i];
            right *= distance[(i+1)%3];
            l[p+2] = (right-left+(p+1)*h*h*l[p]) / (p+2);
            s[p] += h * l[p];
            u[p] = u[p] + b.out[i] * l[p+2];
        }
    }
    Point x = r-a.center;
    for (int p = 0; p <= N; ++p) {
        double w = q[3] / ((p+1) * b.area);
        Point y = (u[p] + (r-b.center) * s[p]) * w;
        avg[p].s += w*s[p];
        avg[p].x = avg[p].x + x * (w*s[p]);
        avg[p].y = avg[p].y + y;
        avg[p].xy += x.dot(y);
    }
}
} // namespace

extern "C" void moments(int count, const double *tests, const double *sources,
                        int n, const double *near, int m, const double *far,
                        double cutoff, double *output) {
    int width = 3 * count;
    for (int i = 0; i < count; ++i) {
        Triangle a(tests + i*6);
        for (int j = 0; j < count; ++j) {
            Triangle b(sources + j*6);
            bool close = (a.center-b.center).norm() < cutoff * (a.radius+b.radius);
            Average avg[N+1]{};
            for (int t = 0; t < (close ? n : m); ++t)
                sample(a, b, (close ? near : far) + 4*t, avg);
            // (x^2 T_p - S_p) times (-jx)^p / p! contributes to
            // coefficients p and p+2. Keep these contributions separate
            // until here so large divergence terms cannot mask edge moments.
            for (int p = 0; p <= N; ++p) {
                const auto &v = avg[p];
                for (int r = 0; r < 3; ++r) {
                    Point u = a.v[r]-a.center;
                    for (int c = 0; c < 3; ++c) {
                        Point w = b.v[c]-b.center;
                        double t = (v.xy-u.dot(v.y)-w.dot(v.x)+v.s*u.dot(w))/4;
                        int index = ((p*width + 3*i+r)*width + 3*j+c);
                        output[index] -= v.s;
                        output[index + 2*width*width] -= (p+1)*(p+2)*t;
                    }
                }
            }
        }
    }
}
