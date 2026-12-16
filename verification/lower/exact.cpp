// Three plane isometries, including orientation-reversing ones.
// The index pair (mask,case) parametrizes the two relative orientation bits
// and the corner assignment. The unreflected case uses mask 0.
// The geometric tests and outward rounding are specified in Appendix A.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <omp.h>

using namespace std;
using I = int64_t;
using Big = __int128;
constexpr I S = I(1) << 26, H = S / 2, RL = S * 56418958 / 100000000, RU = S * 56418959 / 100000000 + 1;
constexpr I N = I(1) << 14, B = I(1) << 14;
constexpr I sq(I x) {
    return x * x;
}

inline void check(bool b) {
    if (!b) {
        fprintf(stderr, "CHECK FAILED\n");
        abort();
    }
}

inline I up(I x) {
    return (x + S - 1) / S;
}  // nonnegative x

I root(I x) {
    // Squaring certifies the upper bound independently of the initial estimate.
    I y = I(sqrt(double(x)));
    check(0 <= y && y < 30 * S);
    while (sq(y) < x) ++y;
    return y;
}

struct P {
    I x, y;
    P operator+(P p) const {
        return {x + p.x, y + p.y};
    }

    P operator-(P p) const {
        return {x - p.x, y - p.y};
    }

    P operator*(P p) const {
        return {(x * p.x - y * p.y) / S, (x * p.y + y * p.x) / S};
    }

    P conj() const {
        return {x, -y};
    }

    I dot(P b) const {
        return x * b.x + y * b.y;
    }

    I norm2() const {
        return x * x + y * y;
    }

    I inf() const {
        return max(abs(x), abs(y));
    }
};

// Each component differs from S*exp(i*t/S) by <2, for |t|<=4*S.
P unit(I t) {
    check(abs(t) <= 4 * S);
    constexpr I K = I(1) << 48;
    I a = K, c = K, s = 0;
    for (int n = 1; n <= 24; n++) {
        a = I(Big(a) * t / (S * n));
        (n & 1 ? s : c) += (n & 2 ? -a : a);
    }

    return {c / (K / S), s / (K / S)};
}

struct Probe {
    P x;
    bool d;
};

vector<P> circle, square;
vector<Probe> probes;
void init() {
    check(Big(sq(RL)) * 314159266 < Big(sq(S)) * 100000000);
    check(Big(sq(RU)) * 314159265 > Big(sq(S)) * 100000000);
    check(RU < S * 565 / 1000 && sq(RU) - sq(H) < sq(S * 262 / 1000));
    for (int j = 0; j < 4096; j++) {
        I a = 0;
        for (int i = j, u = H; i; i >>= 1, u /= 2) if (i & 1) a += u;
        auto polarPoint = [](I rad, I turn) {
            P e = unit((turn - H) * 62831853 / 10000000);
            return P{e.x * rad / S, e.y * rad / S};
        };
        P z = polarPoint(RL - 6, (a + H) % S);
        circle.push_back(z);
        probes.push_back({z, true});
        if (j % 4 == 0) {
            I b = 4 * a - H;  // j divisible by four, so a lies in [0,S/4).
            for (P v : array<P, 4>{P{-H, b}, P{H, b}, P{b, -H}, P{b, H}}) {
                square.push_back(v);
                probes.push_back({v, false});
            }
        }
        if (j >= 16) for (int k = 1; k <= 3; k++) {
            I b = ((j * 3 + k) * 618033989LL % 1000000000) * S / 1000000000;
            I c = ((j * 3 + k) * 414213562LL % 1000000000) * S / 1000000000;
            probes.push_back({{b - H, c - H}, false});
            probes.push_back({polarPoint((RL - 8) * root(b * S) / S, c), true});
        }
    }

    for (auto p : probes) check(p.d ? p.x.norm2() <= sq(RL) : p.x.inf() <= H);
}

struct Box {
    int mask;
    I x[8], h[8];
    bool both;
    // Centers (x0,x1),(-x2,-x3),(x4,-x5). Angles 0,x6,x7.
    static Box initial(bool both, int mask) {
        Box b{};
        b.both = both;
        b.mask = mask;
        I l[] = {0, 2380, -650, -650, -650, -650, -31420, -31420};
        I u[] = {650, 7620, 10650, 10650, 10650, 10650, 31420, 31420};
        if (both) {
            u[2] = 650;
            l[3] = 2380;
            u[3] = 7620;
            l[4] = l[5] = -12800;
            u[4] = u[5] = 12800;
        }
        for (int i = 0; i < 8; i++) b.set(i, l[i] * S / 10000 - 1, u[i] * S / 10000 + 1);
        return b;
    }

    void set(int i, I a, I b) {
        check(a <= b);
        x[i] = (a + b) / 2;
        h[i] = max(b - x[i], x[i] - a);
    }

    I width(int i) const {
        return i < 6 ? h[i] : (h[i] + 1) / 2;
    }

    int choose() const {
        int k = 0;
        for (int i = 1; i < 8; i++) if (width(i) > width(k)) k = i;
        return k;
    }

    Box split() {
        int i = choose();
        check(h[i] > 1);
        Box left = *this;
        left.set(i, x[i] - h[i], x[i]);
        set(i, x[i], x[i] + h[i]);
        return left;
    }
};

struct Limits {
    I l[8], u[8];
    Limits() {
        for (int i = 0; i < 8; i++) {
            l[i] = -B;
            u[i] = B;
        }
    }

    bool empty() const {
        for (int i = 0; i < 8; i++) if (l[i] > u[i]) return true;
        return false;
    }

    void trim(Box& b) const {
        for (int i = 0; i < 8; i++) if ((u[i] - l[i]) * 5 < 9 * B)
            b.set(i, b.x[i] + l[i] * b.h[i] / B - 1, b.x[i] + u[i] * b.h[i] / B + 1);
    }
};

// Row means c + sum d_i p_i + (x*u + y*v)/N > 0.
// (u,v) is a freely chosen root shift, |p_i|<=1 are the box parameters.
struct Row {
    I x, y, c, d[8];
};

struct LP {
    Row rows[23];
    int n = 0;
    I h;
    Limits& out;
    LP(I s, Limits& b) : h(s), out(b) {}
    bool add(P axis, I c, P normal, const P* L) {
        if (n >= 18) return false;
        Row& a = rows[n];
        a.x = axis.x / (S / N);
        a.y = axis.y / (S / N);
        a.c = c - 12 - (2 * h + N - 1) / N;
        I norm = 0;
        for (int i = 0; i < 8; i++) {
            a.d[i] = normal.dot(L[i]) / S;
            norm += abs(a.d[i]);
        }
        if (abs(a.x) > 2 * N || abs(a.y) > 2 * N || abs(a.c) + norm > 8 * S) return false;
        I m = (abs(a.x) + abs(a.y)) * h;
        if ((a.c - norm) * N > m) return true;  // redundant inequality
        if ((a.c + norm) * N <= -m) return false;  // the proposed tree is insufficient
        n++;
        return true;
    }

    static I det(const Row& a, const Row& b) {
        return a.x * b.y - a.y * b.x;
    }

    // Return true only for a certified exclusion.
    bool reject() {
        if (n >= 18) return false;
        for (int j = 0; j < 2; j++) for (I s : {-1, 1}) {
            Row& v = rows[n++];
            v = {j == 0 ? N * s : 0, j == 1 ? N * s : 0, h, {}};
        }
        I m[8] = {};
        bool first = true;
        // For a nonnegative cancellation test c+d.p, nonpositivity
        // is necessary for the parameters in one branch of a disjunction.
        auto stop = [&](const Row& a, const Row& b, const Row& c, I x, I y, I z) {
            I v = a.c * x + b.c * y + c.c * z, dd[8], size = 0;
            if (v <= 0) return true;  // no further restriction from this witness
            for (int i = 0; i < 8; i++) {
                dd[i] = a.d[i] * x + b.d[i] * y + c.d[i] * z;
                size += abs(dd[i]);
            }
            if (v > size) return false;  // no such parameters
            bool any = false;
            for (int i = 0; i < 8; i++) {
                I u = abs(dd[i]);
                if (size - v >= 2 * u) m[i] = 0;
                else {
                    I w = 2 * B - I((Big(size - v) * B + u - 1) / u);
                    if (dd[i] < 0) w = -w;
                    if (first) m[i] = w;
                    else if (w * m[i] <= 0) m[i] = 0;
                    else if (abs(w) < abs(m[i])) m[i] = w;
                    if (abs(m[i]) > B / 6) any = true;
                }
            }
            first = false;
            return !any;
        };
        for (int i = 0; i < n; i++) {
            const Row& a = rows[i];
            if (!a.x && !a.y) {
                if (stop(a, a, a, 1, 0, 0)) return false;
                continue;
            }
            for (int j = i + 1; j < n; j++) {
                const Row& b = rows[j];
                I ab = det(a, b);
                if (ab == 0) {
                    if (a.x * b.x + a.y * b.y < 0 && stop(a, b, b, max(abs(b.x), abs(b.y)), max(abs(a.x), abs(a.y)), 0))
                        return false;
                    continue;
                }
                for (int k = j + 1; k < n; k++) {
                    const Row& c = rows[k];
                    I bc = det(b, c), ca = det(c, a);
                    if ((ab > 0 && bc > 0 && ca > 0) || (ab < 0 && bc < 0 && ca < 0))
                        if (stop(a, b, c, abs(bc), abs(ca), abs(ab))) return false;
                }
            }
        }
        if (first) return true;
        for (int i = 0; i < 8; i++) {
            if (m[i] > 0) out.u[i] = min(out.u[i], B - m[i]);
            if (m[i] < 0) out.l[i] = max(out.l[i], -B - m[i]);
        }
        return out.empty();
    }
};

// v + U*q + sum L_i*p_i with an error ball of radius er.
// v and L_i are scaled by S. U is a complex multiplier scaled by S.
struct State {
    P v, U, L[8];
    I er;
    bool parity;
    // U*q changes to U*conj(q) when parity is set.
    void reflect() {
        v = v.conj();
        U = U.conj();
        parity = !parity;
        for (auto& d : L) d = d.conj();
    }

    I scale() const {
        I a = 0;
        for (int i = 0; i < 6; i += 2) a += root(max((L[i] + L[i + 1]).norm2(), (L[i] - L[i + 1]).norm2()));
        return a + root(L[6].norm2()) + root(L[7].norm2());
    }

    bool turn(P z, int i, I da, I Hroot) {
        if (abs(da) > S) return false;
        I len = root(v.norm2()), l = scale();
        if (len > 6 * S || l > 8 * S || er > 6 * S || U.norm2() > sq(2 * S)) return false;
        I a = abs(da);
        er += up(a * (l + Hroot)) + up(up(a * a) * len / 2 + 1) + 128;
        v = v * z;
        U = U * z;
        for (P& d : L) d = d * z;
        L[i + 5] = L[i + 5] + P{-da * v.y / S, da * v.x / S};
        return er < 6 * S;
    }

    void shift(int i, P t, P h, I sign) {
        v = v + P{t.x * sign, t.y * sign};
        L[2 * i].x += (i == 1 ? -sign : sign) * h.x;
        L[2 * i + 1].y += (i ? -sign : sign) * h.y;
    }

    bool condition(bool disk, bool inside, LP& lp) const {
        if (v.inf() > 6 * S || er > 6 * S) return false;
        I width = scale() + (3 * lp.h + 1) / 2 + er;
        if (width > 8 * S) return false;
        auto add = [&](P normal, I c) {
            P axis = U.conj() * normal;
            return lp.add(parity ? axis.conj() : axis, c, normal, L);
        };
        if (disk) {
            I d2 = v.norm2();
            if (inside && width < RL && d2 < sq(RL - width)) return true;
            if (!inside && d2 > sq(RU + width)) return true;
            I len = root(d2);
            if (inside) return add({-v.x, -v.y}, (sq(RL) - d2 - sq(width)) / (2 * S) - up(len * er));
            return add(v, (d2 - sq(RU)) / (2 * S) - up(len * er));
        }
        if (inside) {
            if (v.inf() + width < H) return true;
            for (I s : {1, -1})
                if (!add({s * S, 0}, H + s * v.x - er) || !add({0, s * S}, H + s * v.y - er)) return false;
            return true;
        }
        if (v.inf() > H + width) return true;
        P a = abs(v.x) > abs(v.y) ? P{v.x > 0 ? S : -S, 0} : P{0, v.y > 0 ? S : -S};
        return add(a, v.inf() - H - er);
    }
};

struct Check {
    P t[3], u[3], w[3];
    I ha[3];
    bool flip[3];
    P signMap(int i, P x) const {
        return flip[i] ? x.conj() : x;
    }

    void setup(const Box& b) {
        auto x = b.x, h = b.h;
        flip[0] = false;
        flip[1] = (b.mask & 1) != 0;
        flip[2] = (b.mask & 2) != 0;
        t[0] = {x[0], x[1]};
        t[1] = {-x[2], -x[3]};
        t[2] = {x[4], -x[5]};
        for (int i = 0; i < 3; i++) {
            w[i] = {h[i * 2], h[i * 2 + 1]};
            ha[i] = i ? h[5 + i] : 0;
            u[i] = i ? unit(x[5 + i]) : P{S, 0};
            check(t[i].inf() < 2 * S && w[i].inf() < 2 * S && ha[i] < 4 * S);
        }
    }

    bool trim(Box& b, int steps, int n) {
        for (int step = 0; step < steps; step++) {
            setup(b);
            I l[8], g[8];
            for (int i = 0; i < 8; i++) {
                l[i] = b.x[i] - b.h[i];
                g[i] = b.x[i] + b.h[i];
            }
            auto minimum = [&](int j, P p) {
                return P{max(I(0), abs(p.x - t[j].x) - w[j].x),
                    max(I(0), abs(p.y - t[j].y) - w[j].y)};
            };
            auto constrain = [&](int i, P p) {
                P f = minimum(i, p);
                if (f.norm2() > sq(RU)) return false;
                I v = root(sq(RU) - sq(f.y)), z = root(sq(RU) - sq(f.x));
                int k = 2 * i;
                if (i == 1) p.x = -p.x;
                if (i != 0) p.y = -p.y;
                l[k] = max(l[k], p.x - v);
                g[k] = min(g[k], p.x + v);
                l[k + 1] = max(l[k + 1], p.y - z);
                g[k + 1] = min(g[k + 1], p.y + z);
                return true;
            };
            if (!constrain(0, {-H, H}) || !constrain(0, {H, H}) ||
                !constrain(1, {-H, -H}) || !constrain(b.both ? 1 : 2, {H, -H})) return false;
            if (b.both) {
                l[0] = max({l[0], l[2], -g[2]});
                l[2] = max(l[2], -g[0]);
                g[2] = min(g[2], g[0]);
            }
            for (int k = 4; k < min(n, 36); k++) {
                P p = square[k];
                int m = -1;
                for (int i = 0; i < 3; i++) if (minimum(i, p).norm2() <= sq(RU)) {
                    if (m >= 0) {
                        m = 3;
                        break;
                    }
                    m = i;
                }
                if (m < 0 || (m != 3 && !constrain(m, p))) return false;
            }
            I pad[3], band[3];
            for (int i = 0; i < 3; i++) {
                I a = ha[i];
                pad[i] = up(up(a * a) * RU / 2 + 1) + 24;
                band[i] = up(a * RU) + 8;
            }
            for (int k = 0; k < n; k++) {
                P p = circle[k], s{};
                int m = -1;
                for (int i = 0; i < 3; i++) {
                    P v = u[i] * signMap(i, p), z = v + t[i];
                    if (abs(z.x) > H + w[i].x + min(band[i], up(ha[i] * abs(v.y)) + pad[i]) ||
                        abs(z.y) > H + w[i].y + min(band[i], up(ha[i] * abs(v.x)) + pad[i])) continue;
                    if (m != -1) {
                        m = 3;
                        break;
                    }
                    m = i;
                    s = v;
                }
                if (m < 0) return false;
                if (m == 3) continue;
                auto side = [&](int j, I a, I slope, bool neg) {
                    if (neg) {
                        a = -a;
                        slope = -slope;
                    }
                    I h = min(band[m], up(abs(slope) * ha[m]) + pad[m]) + H;
                    l[j] = max(l[j], -a - h);
                    g[j] = min(g[j], -a + h);
                    if (m && abs(slope) > 256) {
                        I q = -a - b.x[j], d = H + b.h[j] + pad[m];
                        if (slope < 0) {
                            q = -q;
                            slope = -slope;
                        }
                        l[m + 5] = max(l[m + 5], b.x[m + 5] + (q - d) * S / slope - 1);
                        g[m + 5] = min(g[m + 5], b.x[m + 5] + (q + d) * S / slope + 1);
                    }
                };
                side(m * 2, s.x, -s.y, m == 1);
                side(m * 2 + 1, s.y, s.x, m != 0);
            }
            bool reduced = false;
            for (int i = 0; i < 8; i++) {
                if (l[i] > g[i]) return false;
                if ((g[i] - l[i]) * 20 < 37 * b.h[i]) {
                    reduced = true;
                    b.set(i, l[i], g[i]);
                }
            }
            if (!reduced) return true;
        }
        setup(b);
        return true;
    }

    // Numerical choice of a proof tree. Only replayed trees may reject.
    template <bool D> P go(P x, int i) const {
        if constexpr (D) return u[i] * signMap(i, x) + t[i];
        else return signMap(i, u[i].conj() * (x - t[i]));
    }

    template <bool D> static bool in(P x) {
        return D ? x.norm2() <= sq(RU) : x.inf() <= H;
    }

    static constexpr int maxDepth = 5;
    static constexpr int maxRecords = 3 * ((1 << (maxDepth + 1)) - 1);

    struct Tree {
        int seq[maxRecords], n;
    };

    template <bool D> bool build(P p, int par, int dep, Tree& tr) const {
        for (int i = 0; i < 3; i++) if (i != par) {
            P y = go<D>(p, i);
            if (!in<!D>(y)) {
                tr.seq[tr.n++] = -1;
                continue;
            }
            if (!dep) return false;
            bool found = false;
            int n = tr.n;
            for (int l = 1; l <= 2; l++) {
                int j = (i + l) % 3;
                P z = go<!D>(y, j);
                if (in<D>(z)) {
                    tr.n = n;
                    tr.seq[tr.n++] = j;
                    if (build<D>(z, j, dep - 1, tr)) {
                        found = true;
                        break;
                    }
                }
            }
            if (!found) return false;
        }
        return true;
    }

    template <bool D> bool apply(State& s, int i, I Hroot, bool required, LP& lp) const {
        if constexpr (D) {
            if (flip[i]) s.reflect();
            if (i && !s.turn(u[i], i, ha[i], Hroot)) return false;
            s.shift(i, t[i], w[i], 1);
        } else {
            s.shift(i, t[i], w[i], -1);
        }

        // For an inverse step, disk membership uses the norm before rotation.
        if (required && !s.condition(!D, true, lp)) return false;
        if constexpr (!D) {
            if (i && !s.turn(u[i].conj(), i, -ha[i], Hroot)) return false;
            if (flip[i]) s.reflect();
        }
        return true;
    }

    template <bool D> bool make(const State& s, int par, const int*& ptr, LP& lp) const {
        I Hroot = (3 * lp.h + 1) / 2;
        for (int i = 0; i < 3; i++) if (i != par) {
            int j = *ptr++;
            State y = s;
            if (j < 0) {
                if constexpr (D) {
                    if (flip[i]) y.reflect();
                    if (i && !y.turn(u[i], i, ha[i], Hroot)) return false;
                    y.shift(i, t[i], w[i], 1);
                } else y.shift(i, t[i], w[i], -1);
                if (!y.condition(!D, false, lp)) return false;
            } else {
                if (!apply<D>(y, i, Hroot, false, lp) || !apply<!D>(y, j, Hroot, true, lp)) return false;
                if (!make<D>(y, j, ptr, lp)) return false;
            }
        }
        return true;
    }

    int largest = 0;
    bool tryRoot(Probe q, int dep, I h, Limits& out) {
        check(0 <= dep && dep <= maxDepth);
        Tree tr;
        tr.n = 0;
        if (!(q.d ? build<true>(q.x, -1, dep, tr) : build<false>(q.x, -1, dep, tr))) return false;
        // A tree with v source nodes has 3+2(v-1) branch records.
        // Equal orientations allow the stronger bound v <= 22.
        if (!flip[1] && !flip[2] && tr.n > 45) return false;
        LP lp(h, out);
        State s{q.x, {S, 0}, {}, 0, false};
        if (!s.condition(q.d, true, lp)) return false;
        const int* it = tr.seq;
        if (!(q.d ? make<true>(s, -1, it, lp) : make<false>(s, -1, it, lp))) return false;
        check(it == tr.seq + tr.n);
        // Record the size before any row of this tree can narrow the box.
        check(tr.n >= 3 && tr.n <= maxRecords && (tr.n & 1));
        largest = max(largest, (tr.n - 1) / 2);
        return lp.reject();
    }

    int status(Box& b, int d) {
        if (!trim(b, 2, d < 18 ? 16 : d < 24 ? 32 : d < 32 ? 64 : 96)) return 1;
        int n = d < 12 ? 0 : d < 19 ? 60 : d < 24 ? 110 : d < 31 ? 190 :
                d < 36 ? 290 : d < 41 ? 440 : d < 45 ? 850 :
                d < 50 ? 1800 : d < 58 ? 5000 : 24000;
        int dep = d < 27 ? 1 : d < 36 ? 2 : d < 43 ? 3 : d < 52 ? 4 : maxDepth;
        I h = min(85 * S / 1000, 166 * b.width(b.choose()) / 100);
        Limits bounds;
        for (int k = 0; k < n; k++) {
            if (tryRoot(probes[k], dep, h, bounds)) return 4;
            if (d >= 46 && tryRoot(probes[k], 2, h, bounds)) return 4;
        }
        if (d >= 60) {
            for (int k = 0; k < n; k++) {
                if (tryRoot(probes[k], 3, h / 2, bounds)) return 4;
                if (tryRoot(probes[k], 4, min(85 * S / 1000, 4 * h), bounds)) return 4;
            }
        }
        bounds.trim(b);
        return 7;
    }
};

constexpr int splitLevel = 13, depthLimit = 104;

struct Count {
    I visits = 0, geometry = 0, tree = 0, open = 0;
    int deepest = 0, largest = 0;
    void add(const Count& z) {
        visits += z.visits;
        geometry += z.geometry;
        tree += z.tree;
        open += z.open;
        deepest = max(deepest, z.deepest);
        largest = max(largest, z.largest);
    }
};

void walk(Box b, int d, Count& n, vector<Box>* jobs) {
    if (jobs && d == splitLevel) {
        jobs->push_back(b);
        return;
    }

    ++n.visits;
    Check c;
    int a = c.status(b, d);
    n.deepest = max(n.deepest, d);
    n.largest = max(n.largest, c.largest);
    if (a == 1) {
        n.geometry++;
        return;
    }

    if (a == 4) {
        n.tree++;
        return;
    }

    if (d >= depthLimit || b.h[b.choose()] <= 1) {
        if (!n.open) {
            #pragma omp critical
            {
                fprintf(stderr, "Unresolved box: %d %d %d", b.mask, int(b.both), d);
                for (I x : b.x) fprintf(stderr, " %ld", long(x));
                for (I h : b.h) fprintf(stderr, " %ld", long(h));
                fprintf(stderr, "\n");
            }
        }
        n.open++;
        if (n.open >= 8) {
            fflush(stderr);
            exit(8);
        }
        return;
    }

    auto left = b.split();
    walk(left, d + 1, n, jobs);
    walk(b, d + 1, n, jobs);
}

int main(int argc, char** argv) {
    init();
    check(probes.size() >= 24000);
    double t0 = omp_get_wtime();
    int start = argc >= 2 ? atoi(argv[1]) : 0, end = argc >= 3 ? atoi(argv[2]) : 4;
    check(0 <= start && start < end && end <= 4);
    for (int mask = start; mask < end; mask++) {
        vector<Box> jobs;
        Count n[2];
        int targets[2] = {};
        for (int k = 0; k < 2; k++) {
            auto prev = jobs.size();
            walk(Box::initial(k, mask), 0, n[k], &jobs);
            targets[k] = int(jobs.size() - prev);
        }
        unsigned long long seed = 7293529;
        for (size_t i = jobs.size(); i > 1; --i) {
            seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
            swap(jobs[i - 1], jobs[(seed >> 16) % i]);
        }
        printf("Mask %d: %d + %d subtrees.\n", mask, targets[0], targets[1]);
        fflush(stdout);
        int done[2] = {};
        #pragma omp parallel for schedule(dynamic,1)
        for (size_t i = 0; i < jobs.size(); i++) {
            int k = jobs[i].both;
            Count m;
            walk(jobs[i], splitLevel, m, nullptr);
            #pragma omp critical
            {
                ++done[k];
                n[k].add(m);
                int total = done[0] + done[1];
                if (total % 200 == 0) {
                    printf("  %d done, %ld visits, depth %d, open %ld, %.1fs\n", total, long(n[0].visits + n[1].visits),
                        max(n[0].deepest, n[1].deepest), long(n[0].open + n[1].open), omp_get_wtime() - t0);
                    fflush(stdout);
                }
            }
        }
        for (int k = 0; k < 2; k++) {
            auto& c = n[k];
            printf("Mask %d case %d: visits %ld, geometric exclusions %ld, tree exclusions %ld, "
                   "unresolved %ld, depth %d, maximum nodes %d, time %.1fs\n",
                mask, k, long(c.visits), long(c.geometry), long(c.tree), long(c.open),
                c.deepest, c.largest, omp_get_wtime() - t0);
            check(c.largest > 0 && c.largest <= (mask == 0 ? 22 : 94));
            fflush(stdout);
            check(!c.open && c.visits == 2 * (c.geometry + c.tree) - 1 && done[k] == targets[k]);
        }
    }

    printf("PASS: masks [%d,%d), both corner cases.\n", start, end);
    return 0;
}
