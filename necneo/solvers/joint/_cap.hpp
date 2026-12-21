#pragma once

namespace cap {

// Charge profiles in t=(r-a)/(b-a), integrated against a dt dphi/(2 pi).
// The last six are derivatives of t(1-t)/(1+c*t-min(0,c))^2.
inline void shapes(double t, double *out) {
    constexpr double poles[] = {0, 2, -3, 12, 64, -20};
    *out++ = 1;
    for (double c : poles) {
        double h = 1 + (c >= 0 ? c*t : -c*(1-t));
        *out++ = ((1-2*t)*h - 2*c*t*(1-t))/(h*h*h);
    }
}

} // namespace cap
