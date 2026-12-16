// Enumerate the geometric membership tests and cover each phase tile.
#pragma once
#ifdef NDEBUG
#error Assertions are required.
#endif
#include <bits/stdc++.h>

using namespace std;
using I = int64_t;
using Z = complex<I>;
using T = __int128;
constexpr Z D(-100, -79), Q(-123, -42), V(587, 552), L(-4, -3), w(-19, -18),
            J(0, 1), E[4] = {1, J, -1, Z(0, -1)}, alpha(-1, -2), gb(2, 1);
constexpr I A = 649273, U = 10000000, B = U * U;
using Key = uint64_t;
constexpr Key prime = 57827452023ULL;
inline I mx(Z z) {
    return max(abs(z.real()), abs(z.imag()));
}

struct Rule {
    I mass;
    unordered_map<Key, int> idx;
    vector<I> u;
    Rule() {
        ifstream g("profile.txt");
        int n;
        g >> mass >> n;
        assert(g && mass == 538863540 && n == 531);
        for (int i = 0; i < n; i++) {
            Key k;
            I v;
            g >> k >> v;
            assert(g && v >= 0 && v <= U && !idx.count(k));
            idx[k] = int(u.size());
            u.push_back(v);
        }
    }
};

struct Pt {
    Z p;
    Z o;  // scaled centre, scaled complex derivative
    bool d;
    bool operator==(const Pt& q) const {
        return p == q.p && d == q.d && o == q.o;
    }
};

struct Hash {
    size_t operator()(const Pt& x) const {
        Key s = uint64_t(x.p.real()) * 1125899906842739ULL
              + uint64_t(x.p.imag()) * 16566791923859745253ULL
              + uint64_t(x.o.real()) * 1282475387312549ULL
              + uint64_t(x.o.imag()) * 4354685564936845355ULL + x.d;
        return s ^ (s >> 24);
    }
};

struct Eval {
    I n, e;
    Z z;
    const Rule& r;

    unordered_map<Pt, int, Hash> unk;
    unordered_map<Pt, int, Hash> cache;
    vector<Pt> pts;
    vector<int> val;

    // Branch only on membership tests unresolved by the enclosure.
    bool contains(Pt x) {
        Z p = x.p;
        if (x.d) {
            Z s = p - D * (n / 100);
            auto sq = [&](I dx) {
                I a = max(I(0), abs(s.real()) + dx), b = max(I(0), abs(s.imag()) + dx);
                return (T(a) * a + T(b) * b) * 10000;
            };
            T rhs = T(A) * n * n * 100000000;
            if (sq(e) * 314159266 <= rhs) return true;
            if (sq(-e) * 314159265 > rhs) return false;
        } else {
            I t = mx((p - Q * (n / 100)) * conj(V)), h = A * n / 200;
            if (t + 1139 * e <= h) return true;
            if (t - 1139 * e > h) return false;
        }
        auto [it, added] = unk.try_emplace(x, int(pts.size()));
        if (added) {
            pts.push_back(x);
            val.push_back(-1);
        }
        int k = it->second;
        if (val[k] < 0) {
            throw k;
        }
        return val[k];
    }

    Pt shift(Pt x, int m) {
        bool d = x.d;
        x.d = !d;
        switch (m) {
        case 0: break;
        case 1:
            x.p += Z(d ? n : -n, 0);
            break;
        case 2:
            x.p *= d ? -J : J;
            x.o *= d ? -J : J;
            break;
        case 3:
            x.p = d ? (x.p * L + n * w) / I(5) : (x.p * conj(L) - Z(26, 3) * n) / I(5);
            x.o = (d ? L : conj(L)) * x.o / I(5);
        }
        return x;
    }

    int active(Pt x, int depth, int ex = -1) {
        int m = 0;
        for (int i = 0; i < 4; i++) if (i != ex) {
            Pt y = shift(x, i);
            if (!contains(y)) continue;
            bool ok = true;
            if (depth) for (int j = 0; j < 4; j++) if (j != i) {
                Pt z = shift(y, j);
                if (contains(z) && !active(z, depth - 1, j)) {
                    ok = false;
                    break;
                }
            }
            if (ok) {
                m |= 1 << i;
                if (ex >= 0) break;
            }
        }
        return m;
    }

    int mask(Pt x) {
        auto it = cache.find(x);
        if (it != cache.end()) return it->second;
        int m = active(x, 2);
        if (__builtin_popcount(m) > 1) for (int i = 0; i < 4; i++) if (m >> i & 1) {
            if (active(shift(x, i), 2) == (1 << i)) {
                m = 1 << i;
                break;
            }
        }
        if (!dep) cache.emplace(x, m);
        return m;
    }

    // Negative terminal: -2-id-1024*scoreCode. Terminal -1 means absent.
    struct Gate {
        int bit, l, r;
    };

    struct Vtx {
        Pt pt;
        int group, ell, code;
        array<int, 4> adj;
    };

    vector<Vtx> vs;
    vector<Gate> gates;
    int dep = 0;
    set<Key> missing;
    int ans(Pt x) {
        if (!contains(x)) return -1;
        int m = mask(x), s = __builtin_popcount(m);
        Key k = x.d + 1;
        if (s < 2) k = m == 8 ? 0 : 1;
        else for (int i = 0; i < 4; i++) {
            Key q = 0;
            if (m >> i & 1) {
                int t = mask(shift(x, i));
                s += __builtin_popcount(t);
                q = (!x.d) + 1;
                for (int j = 0; j < 4; j++) if (j != i) q = q * prime + ((t >> j) & 1) + 8916;
            }
            k = k * prime + q + 8916;
        }
        auto it = r.idx.find(k);
        if (it == r.idx.end()) missing.insert(k);
        int id = (it == r.idx.end() ? int(r.u.size()) : it->second);
        return -2 - id - 1024 * (m == 15 && s >= 18 ? s - 17 : 0);
    }

    int inspect(Pt x) {
        try {
            return ans(x);
        }
        catch (int k) {
            dep++;
            val[k] = 0;
            int a = inspect(x);
            val[k] = 1;
            int b = inspect(x);
            val[k] = -1;
            dep--;
            if (a == b) return a;
            gates.push_back({k, a, b});
            return int(gates.size()) - 1;
        }
    }

    struct Bit {
        Pt test;
    };

    vector<Bit> bits;

    Z ph[10];
    int N, ax, ay;
    void prepare() {
        vector<int> where(pts.size(), -1);
        for (auto& g : gates) {
            if (where[g.bit] < 0) {
                where[g.bit] = bits.size();
                bits.push_back({pts[g.bit]});
            }
            g.bit = where[g.bit];
        }
    }

    Eval(const Rule& rr, int dim, int a, int b) : r(rr), N(dim), ax(a), ay(b) {
        // Scaled centre n*p. The derivative of p with respect to z is o/390625.
        assert(dim == 64);
        n = I(2) * dim * 39062500;
        e = 24707000;
        z = Z(2 * a + 1, 2 * b + 1) * I(39062500);
        unordered_map<Pt, int, Hash> right;
        cache.reserve(10000);
        right.reserve(3500);
        for (int level = 0; level < 2; level++) {
            Z d = level ? gb : alpha;
            for (int ell = 0; ell < 4; ell++) for (int i = -18; i <= 18; i++) for (int j = -18; j <= 18; j++) {
                Z l = E[ell], p = l * (z + n * Z(i, j)) * conj(d) / I(5);
                int g = level * 5 + int(((Z(i, j) * conj(d)).real() % 5 + 5) % 5);
                ph[g] = p * conj(l);
                ph[g] = Z((ph[g].real() % n + n) % n, (ph[g].imag() % n + n) % n);
                for (bool disc : {false, true}) {
                    Pt x{p, l * conj(d) * I(78125), disc};
                    auto c = inspect(x);
                    if (c == -1) continue;
                    int k = vs.size();
                    if (!disc) assert(right.emplace(x, k).second);

                    vs.push_back({x, g, ell, c, {-1, -1, -1, -1}});
                }
            }
        }
        for (auto& v : vs) if (v.pt.d) for (int i = 0; i < 4 - (v.group >= 5); i++) {
            auto it = right.find(shift(v.pt, i));
            if (it != right.end()) {
                auto& y = vs[it->second];
                assert(!y.pt.d && y.ell == (v.ell + (i == 2 ? 3 : 0)) % 4);
                assert(i == 3 ? v.group < 5 && y.group >= 5 : y.group == v.group);
                v.adj[i] = it->second;
            }
        }
        prepare();
    }

    // local subbox coordinates 0..2^20, centre displacement (2*w+span-Dim)/(2*N*Dim)
    static constexpr int Side = 1 << 20;
    int status(Pt x, int a, int b, int span) {
        // o/(5*78125) is the derivative. n=2*N*39062500
        Z u = Z(2 * a + span - Side, 2 * b + span - Side) * x.o * I(100);
        Z p = x.p + u / I(Side);
        I er = (I(24707000) * span + Side - 1) / Side + 1;
        // round outward; account for one possible unit of division
        if (x.d) {
            Z s = p - D * (n / 100);
            auto sq = [&](I dx) {
                I a = max(I(0), abs(s.real()) + dx), b = max(I(0), abs(s.imag()) + dx);
                return (T(a) * a + T(b) * b) * 10000;
            };
            T rhs = T(A) * n * n * 100000000;
            if (sq(er) * 314159266 <= rhs) return 1;
            if (sq(-er) * 314159265 > rhs) return 0;
        } else {
            I t = mx((p - Q * (n / 100)) * conj(V)), h = A * n / 200;
            if (t + 1139 * er <= h) return 1;
            if (t - 1139 * er > h) return 0;
        }
        return -1;
    }

    using Word = array<uint64_t, 4>;

    struct Box {
        int x, y, size;
    };

    struct Region {
        int x0, y0, x1, y1, cnt;
    };

    map<Word, Region> regions;

    bool abort = false;
    void split(int a, int b, int span, const vector<int>& active, Word now) {
        vector<int> open;
        for (int t : active) {
            int k = status(bits[t].test, a, b, span);
            if (k < 0) open.push_back(t);
            else if (k) now[t >> 6] |= Key(1) << (t & 63);
        }
        if (open.size() > 1 && span > 1) {
            int h = span / 2;
            for (int x : {a, a + h}) for (int y : {b, b + h}) split(x, y, h, open, now);
        } else {
            if (open.size() > 12) {
                abort = true;
                return;
            }
            for (int j = 0; j < (1 << open.size()); j++) {
                auto key = now;
                for (int k = 0; k < int(open.size()); k++) if (j >> k & 1) {
                    int t = open[k];
                    key[t >> 6] |= Key(1) << (t & 63);
                }

                auto [i, newly] = regions.try_emplace(key, Region{a, b, a + span, b + span, 0});
                auto& o = i->second;
                o.cnt++;
                o.x0 = min(o.x0, a);
                o.y0 = min(o.y0, b);
                o.x1 = max(o.x1, a + span);
                o.y1 = max(o.y1, b + span);
            }
        }
    }

    void build() {
        if (bits.size() > 256) {
            abort = true;
            return;
        }
        vector<int> a(bits.size());
        iota(a.begin(), a.end(), 0);
        split(0, 0, Side, a, {});
    }
};
