// Evaluate the row polynomials on a common grid with fixed-point arithmetic.
#pragma once
#include "fixed.h"

namespace fx {
constexpr I pi0 = 226375608064910088LL;  // floor(pi S)
constexpr I chi0 = 1422359894497287770LL;  // floor(2 pi^2 S)
constexpr I B = I(1) << 60;  // coefficient and FFT denominator

struct Z {
    I re, im;
};

// S times exp(2 pi i v/S), for -1/8 <= v/S < 7/8.
inline Z circle(I v) {
    int q = int((v + S / 8) / (S / 4));
    I x = times(2 * pi0, v - q * (S / 4)), z = times(x, x);
    I c = S, s = S;
    for (int k = 20; k >= 2; k -= 2) {
        c = S - times(z, c) / ((k - 1) * k);
        s = S - times(z, s) / (k * (k + 1));
    }

    s = times(s, x);
    switch (q & 3) {
    case 0:
        return {c, s};
    case 1:
        return {-s, c};
    case 2:
        return {-c, -s};
    default: return {s, -c};
    }
}

// |a+ib| <= max(|a|,|b|)+(5/12)min(|a|,|b|).
inline I mag(Z a) {
    I x = std::abs(a.re), y = std::abs(a.im);
    return std::max(x, y) + I((5 * W(std::min(x, y)) + 11) / 12);
}

struct FFT {
    int n;
    std::vector<Z> root;
    std::vector<int> rev;
    explicit FFT(int n) : n(n), root(n), rev(n) {
        require(n == 256 || n == 512);
        for (int k = 0; k < n; k++) rev[k] = (rev[k / 2] >> 1) + ((k & 1) * n / 2);
        for (int h = 1; h < n; h *= 2) for (int j = 0; j < h; j++)
            root[h + j] = circle(j * (S / (2 * h)));
    }

    void row(Z* v) const {
        for (int k = 0; k < n; k++) if (k < rev[k]) std::swap(v[k], v[rev[k]]);
        for (int h = 1; h < n; h *= 2) for (int t = 0; t < n; t += 2 * h) {
            Z* u = v + t;
            for (int j = 0; j < h; j++) {
                Z a = u[j], b = u[j + h], r = root[h + j];
                I x = I((W(b.re) * r.re - W(b.im) * r.im) / S);
                I y = I((W(b.im) * r.re + W(b.re) * r.im) / S);
                u[j] = {a.re + x, a.im + y};
                u[j + h] = {a.re - x, a.im - y};
            }
        }
    }

    // Positive exponent. Transposing the output only permutes the samples.
    void plane(Z* v) const {
        for (int i = 0; i < n; i++) row(v + n * i);
        for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++)
            std::swap(v[n * i + j], v[n * j + i]);
        for (int i = 0; i < n; i++) row(v + n * i);
    }
};
}
