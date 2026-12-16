// Integer arithmetic with a common binary scale and one-sided ceilings.
#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace fx {
using I = std::int64_t;
using U = std::uint64_t;
using W = __int128_t;
using UW = __uint128_t;
inline void require(bool ok) {
    if (!ok) throw std::runtime_error("certificate check failed");
}

constexpr I S = I(1) << 56;  // fixed-point denominator
inline I times(I a, I b) {
    return I((W(a) * b) / S);
}

// 0 <= x/S <= 40. Compute S exp(-x/S).
inline I decay(I x) {
    require(0 <= x && x <= 40 * S);
    I z = x / 64, r = S;
    for (int k = 20; k >= 1; --k) r = S - times(z, r) / k;
    for (int k = 0; k < 6; k++) r = times(r, r);
    return r;
}

// Signed ceiling for a positive denominator, used only for small quotients.
inline I up(W a, W b) {
    return I(a / b) + (a % b > 0);
}
}
