// A mirror projection of Antsolve's PEC matrix. The input contains a fundamental
// sector followed by its copies in the same local vertex order. Both the
// trial and test coefficients describe outward triangle flux, so reflection
// needs no change in their sign.
#include "../../../antsolve/solvers/joint/_integrals.cpp"

extern "C" int sector(int nt, int copies, const double *xyz, int ne, const int *map,
                      double k, int count, const double *quad,
                      int ns, const double *smooth, Z *out) noexcept {
    try {
        std::vector<Triangle> target;
        target.reserve(nt);
        for (int i = 0; i < nt; ++i)
            target.emplace_back(xyz + 9*i, count, quad, ns, smooth);
        Wave wave(k, 1.);
        for (int image = 0; image < copies; ++image) {
            for (int j = 0; j < nt; ++j) {
                Triangle source(xyz + 9*(image*nt + j), count, quad, ns, smooth);
                for (int i = j; i < nt; ++i) {
                    // The inverse of each image is also present. Exchange of
                    // i and j therefore transposes the sum over all images.
                    Z z[9];
                    V unused{};
                    pair_block<false, false, false>(
                        target[i], source, wave, 2., z, nullptr, nullptr, unused);
                    for (int a = 0; a < 3; ++a) {
                        int row = map[3*i+a];
                        if (!row) continue;
                        auto p = out + size_t(std::abs(row)-1)*ne;
                        for (int b = 0; b < 3; ++b) {
                            int col = map[3*j+b];
                            if (!col) continue;
                            const double sign = (row>0)==(col>0) ? 1. : -1.;
                            p[std::abs(col)-1] += (i == j ? .5 : 1.) * sign * z[3*a+b];
                        }
                    }
                }
            }
        }
        return 0;
    } catch (const std::bad_alloc&) {
        return 1;
    } catch (...) {
        return 2;
    }
}
