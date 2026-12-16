#pragma once
#include "fixed.h"
// Two-dimensional integer transforms. The modulus need not be certified
// prime: w^(N/2) == -1 and N is a power of two invertible modulo P.
namespace ntt {
using namespace fx;
constexpr int N = 8192, NN = N * N;
constexpr U P = 4179340454199820289ULL;  // 29 * 2^57 + 1
constexpr U w = 2851580052554115727ULL;
constexpr U invNN = P - (P - 1) / NN;
static_assert(P < (U(1) << 62) && (P - 1) % NN == 0);
inline U encode(I a) {
    return a < 0 ? P - U(-a) : U(a);
}

inline I decode(U x) {
    if (x >= P) x -= P;
    return x > P / 2 ? -I(P - x) : I(x);
}

inline U product(U a, U b) {
    return U((UW(a) * b) % P);
}

inline U trim(U a) {
    return a >= 2 * P ? a - 2 * P : a;
}

// Precomputing floor(2^64 a / P) gives a one-sided reduction
// of ax to [0,2P) for every unsigned 64-bit x.
struct Multiplier {
    U a, q;
    void set(U v) {
        a = v;
        q = U((UW(v) << 64) / P);
    }

    U apply(U x) const {
        U k = U((UW(q) * x) >> 64);
        return a * x - k * P;  // unsigned wrap is intentional
    }
};

struct Plan {
    std::vector<Multiplier> Wt;
    std::vector<int> rev;
    explicit Plan(bool inverse) : Wt(N), rev(N) {
        std::vector<U> powers(N + 1);
        powers[0] = 1;
        for (int i = 1; i <= N; i++) powers[i] = product(powers[i - 1], w);
        require(powers[N / 2] == P - 1 && powers[N] == 1 && product(NN, invNN) == 1);
        for (int k = 0; k < N; k++) rev[k] = (rev[k / 2] >> 1) + ((k & 1) * N / 2);
        for (int h = 1; h < N; h *= 2) for (int j = 0; j < h; j++) {
            int k = j * (N / (2 * h));
            Wt[h + j].set(powers[inverse ? N - k : k]);
        }
    }

    void row(U* v) const {
        for (int i = 0; i < N; i++) if (i < rev[i]) std::swap(v[i], v[rev[i]]);
        for (int h = 1; h < N; h *= 2) for (int j = 0; j < N; j += 2 * h) {
            U* r = v + j;
            for (int k = 0; k < h; k++) {
                U a = r[k], b = Wt[h + k].apply(r[h + k]);
                r[k] = trim(a + b);
                r[k + h] = trim(a + 2 * P - b);
            }
        }
    }

    // The transform is unnormalized and transposed. The two transpositions
    // cancel on inversion. The factor 1/N^2 is placed in the kernels.
    void plane(U* v, int workers) const {
        #pragma omp parallel for num_threads(workers) schedule(static)
        for (int i = 0; i < N; i++) row(v + i * N);
        constexpr int block = 32;
        #pragma omp parallel for num_threads(workers) schedule(dynamic,1)
        for (int r = 0; r < N; r += block) for (int c = r; c < N; c += block)
            for (int i = r; i < r + block; i++) for (int j = std::max(c, i + 1); j < c + block; j++)
                std::swap(v[N * i + j], v[N * j + i]);
        #pragma omp parallel for num_threads(workers) schedule(static)
        for (int i = 0; i < N; i++) row(v + i * N);
    }
};
}
