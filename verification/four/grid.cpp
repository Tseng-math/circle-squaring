// Uniform discrepancy bounds for two Gaussian-integer lattices at each scale.
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <algorithm>
#include <cstdlib>
#include <vector>

using namespace std;
using I = int64_t;
using Z = complex<I>;
using T = __int128;
constexpr Z D(-100, -79), Q(-123, -42), V(587, 552), J(0, 1);
constexpr I L = 649273;
void check(bool x) {
    if (!x) abort();
}

I floorq(I x, I q) {
    return x / q - (x % q < 0);
}

I ceilq(I x, I q) {
    return -floorq(-x, q);
}

I root(I x) {
    if (!x) return 0;
    I r = I(sqrt(double(x)));
    while (T(r) * r > x) --r;
    while (T(r + 1) * (r + 1) <= x) ++r;
    return r;
}

struct Counts {
    int n;
    vector<I> diff;
    void add(I Y, I l, I r, int sign) {
        if (l > r) return;
        I a = floorq(l, n), b = floorq(r + 1, n);
        I* p = diff.data() + ((Y % n + n) % n) * n;
        p[0] += int(b - a) * sign;
        p[l - a * n] += sign;
        p[r + 1 - b * n] -= sign;
    }

    void layer(Z m, int mode) {
        I k = norm(m);
        Z d = m * D * I(n), q = m * Q * I(n), a = m * V;
        T r2 = T(L) * n * n * k * 100000000 / (mode > 0 ? 314159265 : 314159266);
        check(r2 > 0 && r2 < (T(1) << 61));
        I r = root(I(r2)) + (mode > 0 ? 143 : -142);
        // Since sqrt(2)*100<142, this encloses the disk for a whole cell.
        for (I y = ceilq(d.imag() - r, 100); y <= floorq(d.imag() + r, 100); y++) {
            I t = 100 * y - d.imag(), x = root(r * r - t * t);
            add(y, ceilq(d.real() - x, 100), floorq(d.real() + x, 100), 1);
        }

        // For an upper discrepancy bound, shrink the square, and conversely.
        I h = L * n * k / 2 - mode * (100 * (abs(a.real()) + abs(a.imag())) + 1);
        I span = 600 * n * (root(k) + 1);
        for (I y = ceilq(q.imag() - span, 100); y <= floorq(q.imag() + span, 100); y++) {
            I l = -(I(1) << 48), r = I(1) << 48;
            for (Z b : {a, a * J}) {
                I x = b.real(), v = (100 * y - q.imag()) * b.imag();
                if (x < 0) x = -x, v = -v;
                if (x == 0) {
                    if (abs(v) > h) l = 1, r = 0;
                    continue;
                }
                l = max(l, ceilq(q.real() * x - v - h, 100 * x));
                r = min(r, floorq(q.real() * x - v + h, 100 * x));
            }
            add(y, l, r, -1);
        }
    }

    int eval(Z m, int side, int mode) {
        n = side;
        diff.assign(n * n, 0);
        for (int l = 0; l < 4; l++) {
            layer(m, mode);
            m *= J;
        }
        int top = -1000000000;
        for (int y = 0; y < n; y++) {
            I v = 0;
            for (int x = 0; x < n; x++) {
                v += diff[y * n + x];
                check(-1000000000 < v && v < 1000000000);
                top = max(top, int(v) * mode);
            }
        }
        return top * mode;
    }
};

int main() {
    check(norm(V) == L);
    constexpr int grids[] = {1024, 512, 256, 128, 48, 24, 12, 6};
    int counts[8][2][2];
    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < 32; i++) {
        int k = i / 4, j = i % 4 / 2, r = i % 2;
        Z m = 1;
        for (int t = 0; t < k + 7; t++) m *= j ? Z(-1, -2) : Z(2, 1);
        counts[k][j][r] = Counts().eval(m, grids[k], 2 * r - 1);
    }

    puts("k    grid   min(b^k) max(b^k)   min(a^k) max(a^k)");
    for (int i = 0; i < 8; i++) {
        printf("%2d   %4d", i + 7, grids[i]);
        for (auto& r : counts[i]) printf(" %9d %8d ", r[0], r[1]);
        puts("");
    }
}
