// Finite verification for the near part of the heat flow.
#include "ntt.h"
#include <iomanip>
#include <chrono>
#include <string>

using namespace std;
using namespace fx;
using ntt::N;
using ntt::NN;

namespace {
constexpr int P = 6765, Q = 43174, T = 192, R = 6 * T, L = 44, J = 64;
constexpr int parts = 8, tile = (Q + parts - 1) / parts, width = tile + 2 * L;
constexpr int scale = 1000000, constant = 370000;
constexpr int side = Q / 2, pad = R + L;
static_assert(width + 2 * R <= N);
using Clock = chrono::steady_clock;
using Wide = __int128_t;

constexpr int mod(int x) {
    return (x % N + N) % N;
}

int coord(int i) {
    int v = int((I(i) * P) % Q);
    return 2 * ((v + Q) % Q) + 1 - Q;
}

int index_of(int x) {
    return abs(x) / 2;
}

struct Counts {
    int8_t lo, hi;
};

vector<Counts> table;
// The mesh has coordinates (odd integer)/(2Q), with an uncertainty
// of 12/10^6 in each coordinate. For fixed first coordinate, membership
// of each integer offset is monotone in the absolute second coordinate.
void geometry(int workers) {
    table.resize(side * side);
    constexpr I H = I(1) << 40;
    constexpr I rr = 14349402264900LL;
    // reduce the fraction 12/10^6 = 3/250000
    constexpr I grid = 2 * I(Q) * 250000;
    constexpr Wide den = Wide(grid) * grid;
    constexpr I e = 6 * Q;
    #pragma omp parallel for num_threads(workers)
    for (int i = 0; i < side; i++) {
        vector<int> diff(side + 1);
        for (int upper = 0; upper <= 1; upper++) {
            fill(diff.begin(), diff.end(), 0);
            auto dist2 = [upper](int j, int offset)->Wide {
                I a = abs((2 * I(j) + 1) * 250000 + grid * offset);
                a = upper ? max(I(0), a - e) : a + e;
                return Wide(a) * a;
            };
            for (int a = -4; a <= 4; a++) for (int b = -4; b <= 4; b++) {
                Wide x2 = dist2(i, a);
                auto inside = [&](int j) {
                    return (x2 + dist2(j, b)) * H <= (rr + upper) * den;
                };
                int lo = 0, hi = side;
                if (b >= 0) {
                    while (lo < hi) {
                        int m = (lo + hi) / 2;
                        if (inside(m)) lo = m + 1;
                        else hi = m;
                    }
                    ++diff[0];
                    --diff[lo];
                } else {
                    while (lo < hi) {
                        int m = (lo + hi) / 2;
                        if (inside(m)) hi = m;
                        else lo = m + 1;
                    }
                    ++diff[lo];
                    --diff[side];
                }
            }
            int v = -41;
            for (int j = 0; j < side; j++) {
                v += diff[j];
                auto& c = table[i * side + j];
                require(-5 <= v && v <= 5);
                if (upper) {
                    c.hi = v;
                    require(c.hi >= c.lo);
                }
                else c.lo = v;
            }
        }
    }
}

// Even number of subintervals for the composite Simpson rule.
constexpr I unit = I(1) << 43;
constexpr I simpson = 3822774092815105LL;  // floor(2^56/(6*pi))
I kernel(int i, int j) {
    int d = max(abs(2 * i + 1), 2 * abs(j) - 1);
    int n = 2;
    while (W(n) * n * n * n * d * d * d * d * d < 64000000000000LL) n *= 2;
    require(n <= 4096);
    W sum = 0;
    I x = I(i) * n + n / 2;
    for (int k = 0; k <= n; k++) {
        I y = I(j) * n - n / 2 + k;
        I a = x * x + y * y;
        I exponent = I((W(a) * S) / (2LL * T * T * n * n));
        I v = I((W(x) * n * fx::decay(exponent)) / a);
        sum += W(v) * ((k == 0 || k == n) ? 1 : (k & 1 ? 4 : 2));
    }

    return I((sum * simpson) / ((W(S) * S / unit) * n));
}

constexpr int K = 2 * J + 1;

struct Mark {
    int x, y;
};

struct Check {
    int workers;
    ntt::Plan forward{false}, inverse{true};
    vector<U> k0, k1, f, g, a, b;
    vector<int> w[4], tmp[4], dp, dp1;
    int bonus[4][K * K];
    explicit Check(int workers) : workers(workers), k0(NN), k1(NN), f(NN), g(NN), a(NN), b(NN),
        dp(width * width), dp1(width * width) {
        for (int d = 0; d < 4; d++) {
            w[d].resize(width * width);
            tmp[d].resize(width * width);
        }
        #pragma omp parallel for num_threads(workers)
        for (int i = -R; i <= R; i++) for (int j = -R; j <= R; j++) {
            I h = kernel(i, j);
            require(abs(h) <= unit);
            int r = mod(-i) * N + mod(-j);
            k0[r] = ntt::encode(h);
            k1[r] = U(abs(h));
            if (abs(i) <= J && abs(j) <= J) {
                int x = int(up(-W(h) * scale, unit)), y = int(up(W(h) * scale, unit));
                bonus[0][(J - i) * K + (J - j)] = x;
                bonus[1][(J - i) * K + (J - j)] = y;
                bonus[2][(J - j) * K + (J - i)] = x;
                bonus[3][(J - j) * K + (J - i)] = y;
            }
        }
        W norm = 0;
        for (auto h : k1) norm += h;
        require(norm < 1024 * unit);
        #pragma omp parallel for num_threads(workers)
        for (int i = 0; i < NN; i++) {
            k0[i] = ntt::product(k0[i], ntt::invNN);
            k1[i] = ntt::product(k1[i], ntt::invNN);
        }
        forward.plane(k0.data(), workers);
        forward.plane(k1.data(), workers);
    }

    void convolutions(int x, int y) {
        int X[N], Y[N];
        for (int i = 0; i < N; i++) {
            X[i] = index_of(coord(x + i - pad));
            Y[i] = index_of(coord(y + i - pad));
        }
        #pragma omp parallel for num_threads(workers)
        for (int i = 0; i < N; i++) {
            auto ptr = table.data() + X[i] * side;
            for (int j = 0; j < N; j++) {
                auto c = ptr[Y[j]];
                f[i * N + j] = ntt::encode(c.lo + c.hi);
                g[i * N + j] = U(c.hi - c.lo);
            }
        }
        forward.plane(f.data(), workers);
        forward.plane(g.data(), workers);
        for (int axis = 0; axis <= 1; axis++) {
            constexpr int block = 32;
            #pragma omp parallel for num_threads(workers) schedule(static)
            for (int p = 0; p < N; p += block) for (int q = 0; q < N; q += block) {
                for (int i = p; i < p + block; i++) for (int j = q; j < q + block; j++) {
                    int r = i * N + j, s = axis ? j * N + i : r;
                    a[r] = ntt::product(f[r], k0[s]);
                    b[r] = ntt::product(g[r], k1[s]);
                }
            }
            inverse.plane(a.data(), workers);
            inverse.plane(b.data(), workers);
            #pragma omp parallel for num_threads(workers)
            for (int i = 0; i < width; i++) for (int j = 0; j < width; j++) {
                int v = i * width + j, r = (i + R) * N + (j + R);
                I mid = ntt::decode(a[r]), rad = ntt::decode(b[r]);
                require(rad >= 0 && abs(mid) + rad < 24 * unit);
                w[2 * axis][v] = int(up(W(mid + rad) * scale, 2 * unit)) + constant;
                w[2 * axis + 1][v] = int(up(W(-mid + rad) * scale, 2 * unit)) - constant;
            }
        }
    }

    void closed_square(int x, int y) {
        vector<Mark> marks[3];
        auto line = [](int p) {
            return abs((p + 20 * Q) % (2 * Q) - Q) * 1000000LL <= 2LL * Q * 108;
        };
        for (int i = -J; i < width + J; i++) {
            int u = coord(x + i - L);
            for (int j = -J; j < width + J; j++) {
                int v = coord(y + j - L);
                if (line(5 * u + 4 * v)) marks[0].push_back({i, j});
                if (line(5 * v - 4 * u)) marks[1].push_back({i, j});
                if ((Q - min(abs(u), abs(v))) * 1000000LL <= 2LL * Q * 12) marks[2].push_back({i, j});
            }
        }
        for (auto& family : marks) {
            #pragma omp parallel for num_threads(workers)
            for (int d = 0; d < 4; d++) {
                auto& o = tmp[d];
                fill(o.begin(), o.end(), 2500);
                for (auto m : family) {
                    int lo = max(0, m.y - J), hi = min(width, m.y + J + 1);
                    for (int i = max(0, m.x - J); i <= min(width - 1, m.x + J); i++) {
                        int k = (i - m.x + J) * K + lo - m.y + J;
                        for (int j = lo; j < hi; j++, k++) {
                            auto& a = o[i * width + j];
                            a = max(a, bonus[d][k]);
                        }
                    }
                }
                for (int i = 0; i < width * width; i++) w[d][i] += o[i];
            }
        }
    }

    int paths() {
        fill(dp.begin(), dp.end(), 0);
        for (int r = 1; r <= L; r++) {
            #pragma omp parallel for num_threads(workers) schedule(static)
            for (int i = r; i < width - r; i++) for (int j = r; j < width - r; j++) {
                int a = width * i + j;
                dp1[a] = max(max(w[0][a] + dp[a + 1], w[1][a - 1] + dp[a - 1]),
                    max(w[3][a] + dp[a + width], w[2][a - width] + dp[a - width]));
            }
            dp1.swap(dp);
        }
        int best = 0;
        for (int i = L; i < width - L; i++) for (int j = L; j < width - L; j++)
            best = max(best, dp[i * width + j]);
        return best;
    }
};
}

int main(int argc, char** argv) {
    int a = argc > 1 ? stoi(argv[1]) : 0, b = argc > 2 ? stoi(argv[2]) : parts * parts;
    int workers = argc > 3 ? stoi(argv[3]) : 4;
    require(0 <= a && a < b && b <= parts * parts && workers >= 1);
    auto start = Clock::now();
    auto now = [&]() {
        return chrono::duration<double>(Clock::now() - start).count();
    };

    cout << fixed << setprecision(3);
    geometry(workers);
    cout << "mesh " << now() << endl;
    Check C(workers);
    cout << "kernels " << now() << endl;
    int all = 0;
    for (int t = a; t < b; t++) {
        int x = (t / parts) * tile, y = (t % parts) * tile;
        C.convolutions(x, y);
        auto tm = now();
        C.closed_square(x, y);
        auto te = now();
        int m = C.paths();
        all = max(all, m);
        cout << "tile " << t << " max " << m << " per step " << setprecision(8) << double(m) / (scale * L)
            << setprecision(3) << " times " << tm << ' ' << te << ' ' << now() << endl;
    }

    cout << "range " << a << ' ' << b << " max " << all << endl;
    require(all <= 1258000 * L);
    cout << ((a == 0 && b == parts * parts) ? "NEAR PASS" : "RANGE PASS") << endl;
}
