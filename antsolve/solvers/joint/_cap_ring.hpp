// Azimuthal average of the real scalar Green function near a circular ring.
#pragma once
#include <cmath>
#include <stdexcept>

namespace cap {

struct Ring {
    double value;     // mean of cos(kR)/(4 pi R)
    double distance;  // d times partial derivative w.r.t. minimum distance d
    double scale;     // 2 P times partial derivative w.r.t. radius product P
};

// R^2 = d^2 + 4 P sin^2(phi/2), Q = maximum R. Require 0 <= k Q <= 1.
inline Ring ring(double d2, double product, double k) {
    constexpr double pi = 3.14159265358979323846;
    double Q2 = d2 + 4*product, Q = std::sqrt(Q2), w = k*Q;
    if (!(d2 > 0 && product >= 0 && w >= 0 && w <= 1))
        throw std::domain_error("cap ring separation or phase limit");

    // Complete elliptic integrals K(m), E(m) by the arithmetic-geometric
    // mean. Compute m and 1-m separately, retaining the smaller of the two.
    double m = 4*product/Q2, q2 = d2/Q2;
    double a = 1, b = std::sqrt(d2)/Q;
    double loss = m/2;  // 1-E/K
    for (int j = 0; j < 32 && a-b > 2e-16*a; ++j) {
        double c = (a-b)/2, next = (a+b)/2;
        loss += std::ldexp(c*c, j);
        b = std::sqrt(a*b);
        a = next;
    }
    double factor = 1/(4*pi*Q*a);  // K/(2 pi^2 Q)

    // J_n = mean[(R/Q)^(2n-1)] / mean[Q/R]. The n=0 distance
    // derivative uses q^2 J_{-1} = J_1. Track L_n=J_n-q^2 J_{n-1}
    // directly so the scale derivative remains accurate as P -> 0.
    double prev = 1, now = 1-loss, lateral = m-loss;
    double value = 1, distance = -now, scale = -loss;
    double coeff = 1;
    for (int n = 1; n <= 10 && w > 0; ++n) {
        int p = 2*n-1;
        coeff *= -w*w / (2*n*p);
        value += coeff*now;
        distance += p*coeff*q2*prev;
        scale += p*coeff*lateral;
        // Integrated derivative of sin(phi) (R/Q)^p around the ring.
        lateral = (m*now + p*lateral)/(p+2);
        prev = now;
        now = q2*now + lateral;
    }
    return {factor*value, factor*distance, factor*scale};
}

} // namespace cap
