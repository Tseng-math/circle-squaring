// Integer verification of the 14 finite dyadic heat integrals.
#include "fixed_fft.h"
#include <chrono>
#include <iomanip>
#include <string>
#include <omp.h>

using namespace std;
using namespace fx;

namespace {
using Time = chrono::steady_clock;
constexpr W den = W(1) << 92;
constexpr W num = (W(42061561) << 64) + W(9590152638306911157ULL);
constexpr I Hs[] = {
    251738, 634340, 1598437, 4027810, 8931511, 22505998, 56711561, 129912889,
    300079970, 756154143, 1633190608, 3600959645LL, 8065644189LL, 15243112342LL
};

constexpr I rootR = 136958267366505842LL;  // floor(sqrt(R) S)
constexpr I R61 = 8330033107755285525LL;  // floor(R * 2^61)

struct V {
    I k, p;
    int a, b;
    I u, spatial, temporal;
};

// Enumerate one-dimensional modes in a unimodular basis.
vector<V> modes(I A, I H, int n) {
    I q = 6, p = 1, r = 13, s = 2;
    while (W(r) * r < W(A) * H) {
        I u = q + r, v = p + s;
        q = r;
        p = s;
        r = u;
        s = v;
    }

    require(abs(q * s - r * p) == 1);
    auto small = [&](I x, I y) {
        require(0 < x && x < 1000000000LL && x < 256 * A);
        W d = W(x) * num - W(y) * den;
        if (d < 0) d = -d;
        require(d + x < (W(1) << 96) && (d + x) * H < 255 * den);
    };

    small(q, p);
    small(r, s);
    vector<V> out;
    for (int a = -511; a <= 511; a++) for (int b = -511; b <= 511; b++) {
        I k = a * q + b * r, m = a * p + b * s;
        if (k < 0 || k > H) continue;
        require(m >= -20000000000LL && m <= 20000000000LL);
        W diff = W(m) * den - W(k) * num;
        if (diff > den / A || diff < -(den / A)) continue;
        I u = I((diff * A) / (den / S)), x = I(W(k) * S / H);
        if (400 * (W(x) * x + W(u) * u) > 361 * W(S) * S) continue;
        require((k == 0 && m == 0) || 3 * k >= A);
        require(abs(a) * 2 < n && abs(b) * 2 < n);
        out.push_back({k, m, a, b, u, times(chi0, times(x, x)), times(chi0, times(u, u))});
    }

    sort(out.begin(), out.end(), [](V a, V b) { return a.k < b.k; });
    require(!out.empty() && out[0].k == 0 && out.size() < 25000);
    for (size_t i = 1; i < out.size(); i++) require(out[i - 1].k < out[i].k);
    return out;
}

struct Moments {
    I a, b, c;
};

constexpr int grid = 1024, points = 40 * grid;
vector<Moments> table(points + 1);
void prepare(int workers) {
    const int intervals = 2048;
    #pragma omp parallel for num_threads(workers) schedule(static)
    for (int j = 0; j <= points; j++) {
        W a = 0, b = 0, c = 0;
        I p = j * (S / grid);
        for (int k = 0; k <= intervals; k++) {
            I x = S + k * (S / intervals);
            I e = fx::decay(times(p, times(x, x) - S) / 4);
            e = times(e, e);
            e = times(e, e);
            I w = e * ((k == 0 || k == intervals) ? 1 : (k & 1 ? 4 : 2));
            a += w;
            b += times(w, x);
            c += times(times(w, x), x);
        }
        table[j] = {I(a / (3 * intervals)), I(b / (3 * intervals)), I(c / (3 * intervals))};
    }
}

inline Moments integrals(I x) {
    int j = int(x / (S / grid));
    require(j >= 0 && j < points);
    auto a = table[j], b = table[j + 1];
    I r = (x % (S / grid)) * grid;
    return {a.a + times(b.a - a.a, r), a.b + times(b.b - a.b, r), a.c + times(b.c - a.c, r)};
}

// Integer square root with postcondition. Inputs lie in (0,2^127).
inline U isqrt128(UW v) {
    require(v > 0 && v < (UW(1) << 127));
    int bits = (v >> 64) ? 128 - __builtin_clzll(U(v >> 64)) : 64 - __builtin_clzll(U(v));
    UW x = UW(1) << ((bits + 1) / 2);
    for (;;) {
        UW y = (x + v / x) / 2;
        if (y >= x) break;
        x = y;
    }

    require(x + 1 < (UW(1) << 64) && x * x <= v && v < (x + 1) * (x + 1));
    return U(x);
}

inline Z coefficient(V x, V y, I A, I H) {
    if (!x.k && !y.k) return {};
    UW d2 = UW(x.k) * x.k + UW(y.k) * y.k;
    U r = isqrt128(d2 << 58);
    U rs = isqrt128(UW(r) << 29);
    I f = I(((UW(r) * R61) >> 34) & (S - 1)) - S / 8;
    Z cs = circle(f);
    I p = x.temporal + y.temporal;
    I a = x.spatial + y.spatial;
    auto t = integrals(p);
    I e = fx::decay(a + p);
    I d = times(cs.re, t.a - times(x.temporal, t.c));
    I g = times(cs.im, times(x.u, t.b));
    I D = times(rootR, times(e, d)), G = times(rootR, times(e, g));
    require(abs(D) < 12 * S && abs(G) < 5 * S);
    W re = (W(D) * A * 126 * (W(1) << 33)) / (50 * W(H) * rs);
    W im = (W(G) * A * 2 * (W(1) << 33)) / W(r);
    im = im * (W(1) << 29) / rs;
    require(-B < re && re < B && -B < im && im < B);
    return {I(re), I(im)};
}

struct Screen {
    vector<Z> tmp;
    vector<I> acc;
    W interpolation = 0, mass = 0;
    explicit Screen(int n) : tmp(n * n), acc(n * n) {}
};

constexpr I scale = 1000000000;
I terms = 0, rows = 0;
I block(int id, int workers) {
    const I A = I(192) << id, H = Hs[id];
    const int n = (id < 4 ? 256 : 512);
    require(A >= 192 && A <= 1572864 && H <= 16000000000LL);
    require(W(A) * A * A * A * 250 * 250 * 250 > W(H) * H * H);
    auto v = modes(A, H, n);
    I count = I(v.size()) * 2 - 1;
    terms += count * count - 1;
    rows += count;
    FFT plan(n);
    vector<Screen> scratch;
    for (int i = 0; i < workers; i++) scratch.emplace_back(n);
    #pragma omp parallel for num_threads(workers) schedule(static)
    for (int h = 0; h < int(v.size()); h++) {
        auto& s = scratch[omp_get_thread_num()];
        auto* tmp = s.tmp.data();
        fill(tmp, tmp + n * n, Z{});
        W inter = 0, sum = 0;
        for (auto u : v) {
            Z z = coefficient(v[h], u, A, H);
            int i = (u.a + n) % n, j = (u.b + n) % n;
            tmp[i * n + j] = z;
            if (u.k) tmp[((n - i) % n) * n + (n - j) % n] = z;
            W r = W(mag(z)) * (u.k ? 2 : 1);
            sum += r;
            inter += r * (u.a * u.a + u.b * u.b);
        }
        require(sum < B);
        plan.plane(tmp);
        int m = v[h].k ? 2 : 1;
        for (int i = 0; i < n * n; i++) {
            I z = mag(tmp[i]);
            require(z < 2 * B && s.acc[i] < 2 * B);
            s.acc[i] += m * z;
        }
        s.interpolation += m * inter;
        s.mass += m * sum;
    }

    W err = 0, mass = 0;
    for (auto& s : scratch) {
        err += s.interpolation;
        mass += s.mass;
    }

    require(mass < B);
    W mx = 0;
    for (int j = 0; j < n * n; j++) {
        W a = 0;
        for (auto& s : scratch) a += s.acc[j];
        mx = max(mx, a);
    }

    I mean = up(W(2861) * A * scale, 100 * W(H));  // 1.26 * 2 pi R < 28.61
    I sample = up(mx * scale, B);
    I interpolation = up(err * 5 * scale, W(B) * n * n);  // pi^2/2 < 5
    I bound = mean + sample + interpolation;
    cout << "block " << id << " A " << A << " rows " << v.size() << " mesh " << n
        << " mean " << mean << " mass " << up(mass * scale, B) << " sample " << sample
        << " interpolation " << interpolation << " bound " << bound << endl;
    return bound;
}
}

int main(int argc, char** argv) {
    int a = argc > 1 ? stoi(argv[1]) : 0, b = argc > 2 ? stoi(argv[2]) : 14;
    int workers = argc > 3 ? stoi(argv[3]) : 4;
    require(a >= 0 && a < b && b <= 14 && workers >= 1 && workers <= 8);
    auto start = Time::now();
    prepare(workers);
    I ans = 0;
    cout << "Bounds use units of 1/1000000000" << endl;
    for (int i = a; i < b; i++) {
        ans += block(i, workers);
        cout << "total " << ans << " elapsed " << fixed << setprecision(2)
            << chrono::duration<double>(Time::now() - start).count() << endl;
    }

    cout << "terms " << terms << " rows_with_signs " << rows << endl;
    if (a == 0 && b == 14) {
        require(terms < 5000000000LL && rows < 220000 && ans < 430000000);
        cout << "FAR FINITE PASS" << endl;
    }
}
