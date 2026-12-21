// Galerkin interactions within a single surface, optionally with both
// electric and magnetic equivalent currents. All areas are normalized.
#include "_triangles.hpp"
#include <new>

namespace {
struct Wave {
    double k0;
    Z eps, k, kk, p[3], dp[3], dk;

    Wave(double k0, Z eps)
        : k0(k0), eps(eps), k(k0 * std::sqrt(eps)), kk(k0 * k0 * eps),
          p{1., -kk/2., kk*kk/24.}, dp{0., -k0*k0/2., k0*k0*kk/12.},
          dk(Z(0., -k0*k0/2.) / k) {}
};

// Convert reversed pairs to test-first coordinates. Reversing the Green
// gradient changes its sign. Its moment also changes origin. The difference
// vector x-y is parallel to grad(G), so (x-y) cross grad(G) is zero.
void reverse(Integrals &m, V dc) {
    std::swap(m.g.x, m.g.y);
    m.moment = dc.cross(m.grad) - m.moment;
    m.grad = V{} - m.grad;
}

void singular_terms(const Triangle &t, const Triangle &s, V dc, bool flat,
                    Integrals (&terms)[3]) {
    auto direct = [&](const Triangle &a, const Triangle &b, Integrals (&m)[3]) {
        const V d = a.center - b.center;
        for (auto q : a.outer) static_source(d + q.offset, b, flat, q, m);
    };

    // Integrate the larger triangle analytically. For comparable radii
    // average the orientations to avoid dependence on triangle numbering.
    if (s.radius >= 2*t.radius) {
        direct(t, s, terms);
    } else if (t.radius >= 2*s.radius) {
        direct(s, t, terms);
        for (auto &m : terms) reverse(m, dc);
    } else {
        direct(t, s, terms);
        Integrals back[3]{};
        if (&s == &t) std::copy(terms, terms + 3, back);
        else direct(s, t, back);
        for (int i = 0; i < 3; ++i) {
            auto &m = terms[i];
            auto &v = back[i];
            reverse(v, dc);
            m.g.s = (m.g.s + v.g.s)*0.5;
            m.g.xy = (m.g.xy + v.g.xy)*0.5;
            m.g.x = (m.g.x + v.g.x)*0.5;
            m.g.y = (m.g.y + v.g.y)*0.5;
            m.moment = (m.moment + v.moment)*0.5;
            m.grad = (m.grad + v.grad)*0.5;
        }
    }
}

// The two analytic subtractions G and dG/d(epsilon) must be consistent.
// The latter has no 1/R singularity but still contains odd powers of R.
template<bool dielectric, bool derivative, bool loops = false>
void smooth_terms(const Triangle &t, const Triangle &s, V dc, const Wave &wave,
                  bool close, ComplexIntegrals &value, ComplexIntegrals &slope,
                  V* static_gradient = nullptr) {
    const double scale = std::abs(wave.k);
    const Z a(wave.k.imag(), -wave.k.real());
    for (auto x : t.smooth) for (auto y : s.smooth) {
        V d = dc + x.offset - y.offset;
        double r = d.norm(), w = x.weight*y.weight;
        if constexpr (loops) {
            if (!close) *static_gradient = *static_gradient - d*(w/(r*r*r));
        }
        Remainder g{}, dg{};
        if (close && scale*r < 0.12) {
            g = short_range(wave.k, r, wave.eps, derivative ? &dg : nullptr);
        } else {
            Z z = a*r;
            Z e = dielectric ? std::exp(z) : Z(std::cos(z.imag()), std::sin(z.imag()));
            g.scalar = e/r;
            if (dielectric) g.radial = (z-1.)*g.scalar/(r*r);
            if (derivative) {
                dg.scalar = wave.dk*e;
                dg.radial = (-0.5*wave.k0*wave.k0)*g.scalar;
            }
            if (close) {
                g.scalar -= 1./r + r*(wave.p[1]+r*r*wave.p[2]);
                if (dielectric) g.radial -= (-1./(r*r)+wave.p[1]+3.*r*r*wave.p[2])/r;
                if (derivative) {
                    dg.scalar -= r*(wave.dp[1]+r*r*wave.dp[2]);
                    dg.radial -= (wave.dp[1]+3.*r*r*wave.dp[2])/r;
                }
            }
        }
        value.add(x.offset, y.offset, d, w*g.scalar, w*g.radial);
        if (derivative) slope.add(x.offset, y.offset, d, w*dg.scalar, w*dg.radial);
    }
}

template<bool dielectric, bool derivative, bool loops>
void pair_block(const Triangle &t, const Triangle &s, const Wave &wave,
                double cutoff, Z *l, Z *m, Z *n, V &static_gradient) {
    V dc = t.center - s.center;
    bool close = dc.norm() < cutoff*(t.radius+s.radius);
    bool flat = t.normal.cross(s.normal).norm() < 4e-15 &&
                std::abs(dc.dot(s.normal)) < 4e-15*(s.radius+t.radius);
    Integrals singular[3]{};
    if (close) singular_terms(t, s, dc, flat, singular);
    ComplexIntegrals value{}, slope{};
    smooth_terms<dielectric, derivative, loops>(
        t, s, dc, wave, close, value, slope, &static_gradient);
    if constexpr (loops) {
        if (close) static_gradient = singular[0].grad;
        if (flat) static_gradient = V{};
    }
    Z scalar(value.re.g.s, value.im.g.s), ds(slope.re.g.s, slope.im.g.s);
    if (close) for (int i = 0; i < 3; ++i) {
        scalar += wave.p[i]*singular[i].g.s;
        if (derivative) ds += wave.dp[i]*singular[i].g.s;
    }
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) {
        V a = t.vertex[i], b = s.vertex[j];
        Z v = value.current(a, b);
        Z dv = derivative ? slope.current(a, b) : Z{};
        Z curl = (derivative ? slope : value).magnetic(a, b-dc);
        if (close) for (int r = 0; r < 3; ++r) {
            double part = singular[r].current(a, b);
            v += wave.p[r]*part;
            if (derivative) dv += wave.dp[r]*part;
            curl += (derivative ? wave.dp[r] : wave.p[r])*singular[r].magnetic(a, b-dc);
        }

        // The common factor ETA/(4 pi) is applied in Python. L contains
        // the vector and charge contributions, N = epsilon * L. The
        // principal value curl is identically zero on coplanar panels.
        int ix = 3*i+j;
        Z jk(0, wave.k0);
        // Differentiate the charge term in N analytically. Forming
        // L + eps*L' would subtract two large terms at low frequency.
        double kk0 = wave.k0*wave.k0;
        if (derivative) {
            l[ix] = jk*(dv + (scalar/wave.eps - ds)/wave.kk);
            n[ix] = jk*(v + wave.eps*dv - ds/kk0);
        } else {
            l[ix] = jk*(v - scalar/wave.kk);
            if (dielectric) n[ix] = jk*(wave.eps*v - scalar/kk0);
        }
        if (dielectric) m[ix] = flat ? Z{} : curl;
    }
}

// A vertex hat generates n cross grad(hat). Multiplying by triangle
// area gives minus half the opposite cyclic edge vector. Only the
// zeroth gradient moment contributes to the two constant currents.
struct LoopMoments {
    size_t vertices;
    const int *faces;
    double *block;

    void add(const Triangle &t, const Triangle &s, size_t i, size_t j, V grad) const {
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) {
            const V x = t.vertex[(a+2)%3] - t.vertex[(a+1)%3];
            const V y = s.vertex[(b+2)%3] - s.vertex[(b+1)%3];
            const double entry = grad.dot(y.cross(x))*0.25;
            const size_t row = faces[3*i+a], col = faces[3*j+b];
            block[row*vertices + col] += entry;
            block[col*vertices + row] += entry;
        }
    }
};

// Transposition applies to each L, K, N block separately. Skip free
// edges and symmetrize the diagonal pairs to roundoff.
template<bool dielectric, bool derivative = false, bool loops = false>
void assemble(const std::vector<Triangle>& mesh, const int* map, int ne,
              const Wave &wave, double cutoff, Z* output, LoopMoments moments = {}) {
    const size_t width = size_t(ne)*(dielectric ? 2 : 1);
    for (size_t i = 0; i < mesh.size(); ++i) for (size_t j = 0; j <= i; ++j) {
        Z l[9], m[9], n[9];
        V gradient{};
        pair_block<dielectric, derivative, loops>(
            mesh[i], mesh[j], wave, cutoff, l, m, n, gradient);
        if constexpr (loops) {
            if (i != j) moments.add(mesh[i], mesh[j], i, j, gradient);
        }
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) {
            int x = map[3*i+a], y = map[3*j+b], q = 3*a+b;
            if (!x || !y) continue;
            int row = std::abs(x)-1, col = std::abs(y)-1;
            double sign = (x < 0) == (y < 0) ? 1. : -1.;
            if (i == j) sign *= 0.5;
            auto put = [&](int r, int c) {
                Z* at = output + size_t(r)*width + c;
                at[0] += sign*l[q];
                if (dielectric) {
                    at[ne] += sign*m[q];
                    at[width*ne] -= sign*m[q];
                    at[width*ne+ne] += sign*n[q];
                }
            };
            put(row, col);
            put(col, row);
        }
    }
}
} // namespace

// Never propagate C++ exceptions through ctypes.
extern "C" int self_matrix(int nt, const double* xyz, int ne, const int* map,
                           double k0, double eps_re, double eps_im, double cutoff,
                           int count, const double* quad, int ns, const double* smooth,
                           int derivative, int dielectric, Z* output, int vertices,
                           const int* faces, double* static_block) noexcept {
    try {
        std::vector<Triangle> mesh;
        mesh.reserve(nt);
        for (int i = 0; i < nt; ++i)
            mesh.emplace_back(xyz+size_t(9)*i, count, quad, ns, smooth);
        Wave wave(k0, {eps_re, eps_im});
        if (!dielectric) assemble<false>(mesh, map, ne, wave, cutoff, output);
        else if (derivative) assemble<true, true>(mesh, map, ne, wave, cutoff, output);
        else if (vertices) {
            for (size_t i = 0; i < 3*size_t(nt); ++i)
                if (faces[i] < 0 || faces[i] >= vertices) return 2;
            assemble<true, false, true>(mesh, map, ne, wave, cutoff, output,
                                        {size_t(vertices), faces, static_block});
        } else assemble<true>(mesh, map, ne, wave, cutoff, output);
        return 0;
    } catch (const std::bad_alloc&) {
        return 1;
    } catch (...) {
        return 2;
    }
}
