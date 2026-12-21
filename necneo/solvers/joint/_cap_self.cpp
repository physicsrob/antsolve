// Two copies of the same dielectric end face. No metal edge current.
#include "_cap.hpp"
#include "_cap_ring.hpp"
#include <algorithm>

namespace {
struct Node {
    double z, t, weight, radius, shape[7];
};

void integrate(double a, double b, double k, int n, const double *x, bool derivative, double *out) {
    // Normalize lengths by b. In y=log[(t+alpha)/(1+beta-t)] both
    // endpoint profiles and the smaller radius are resolved uniformly.
    double h = (b-a)/b, inner = a/b;
    double alpha = std::min(1./64, inner/h), beta = 1./20;
    double width = std::log1p(1/alpha) + std::log1p(1/beta);
    double span = 1+alpha+beta;
    auto node = [&](double y) {
        Node p;
        p.z = alpha/(1+beta) * std::exp(y);
        p.t = alpha*std::expm1(y)/(1+p.z);
        p.weight = span*p.z/((1+p.z)*(1+p.z));
        p.radius = inner + h*p.t;
        cap::shapes(p.t, p.shape);
        return p;
    };

    // One triangle in the two y coordinates. The ring kernel is
    // logarithmic in the difference, which we take proportional to u^6.
    // Evaluate the gap directly even if the two rounded t values agree.
    const double *w = x+n;
    long double sum[7][7] = {};
    // As h -> 0, g.distance tends to -1/(4 pi^2). Its constant part
    // integrates to zero against every shape except the first. Remove it
    // before division by h, restoring its exact mean only in entry (0,0).
    constexpr double pi = 3.14159265358979323846;
    constexpr double leading = -1/(4*pi*pi);
    if (derivative) sum[0][0] = leading/h;
    for (int i = 0; i < n; ++i) {
        double u = x[i], cube = u*u*u, delta = width*cube*cube;
        double remaining = width-delta;
        double jac = w[i]*6*width*cube*u*u*remaining;
        double step = span*std::expm1(delta);
        for (int j = 0; j < n; ++j) {
            double y = remaining*x[j];
            Node p = node(y), q = node(y+delta);
            double gap = h*step*p.z/((1+p.z)*(1+q.z));
            auto g = cap::ring(gap*gap, p.radius*q.radius, k*b);
            // In physical units d=(b-a)|t-t'| and P=rr'. Both points
            // move under the derivative. The measure contributes a^2.
            double value = g.value;
            if (derivative)
                value = (g.distance-leading)/h + 0.5*g.scale*(p.t/p.radius + q.t/q.radius);
            double weight = jac*w[j]*p.weight*q.weight*value;
            for (int r = 0; r < 7; ++r)
                for (int s = 0; s <= r; ++s)
                    sum[r][s] += weight*(p.shape[r]*q.shape[s] + p.shape[s]*q.shape[r]);
        }
    }
    double scale = inner*(derivative ? inner : a);
    for (int r = 0; r < 7; ++r)
        for (int s = 0; s <= r; ++s)
            out[7*r+s] = out[7*s+r] = scale*sum[r][s];
}
} // namespace

extern "C" int cap_self(double a, double b, double k, int n, const double *rule,
                        int derivative, double *out) noexcept {
    if (!(a > 0 && b > a && k >= 0 && k*b <= 0.5 && n > 0 && n <= 320 && rule && out))
        return 1;
    try {
        integrate(a, b, k, n, rule, derivative, out);
        return 0;
    } catch (...) {
        return 2;
    }
}
