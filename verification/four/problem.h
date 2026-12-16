// Read the finite networks and enclose the independent phase variables.
#pragma once
#include "geom.h"
using Box = Eval::Region;
using Word = Eval::Word;
constexpr int Side = Eval::Side;

struct Region {
    Word key;
    Box box;
};

struct Tile {
    int N, ax, ay;
    I n;
    Z ph[10];
    vector<Eval::Vtx> vs;
    vector<Eval::Gate> gates;
    vector<Region> regions;
    FILE* f;
    template <class W> void get(W& v) {
        assert(fread(&v, sizeof(W), 1, f) == 1);
    }

    template <class W> void span(vector<W>& x) {
        int k;
        get(k);
        assert(k >= 0 && k < 50000);
        x.resize(k);
        assert(fread(x.data(), sizeof(W), k, f) == size_t(k));
    }

    vector<int> order[10];
    Tile(int id, string folder = "expanded") {
        f = fopen((folder + "/" + to_string(id) + ".bin").c_str(), "rb");
        assert(f);
        get(N);
        get(ax);
        get(ay);
        get(n);
        get(ph);
        span(vs);
        span(gates);
        span(regions);
        fclose(f);
        assert(N == 64 && ax == id / 32 && ay == id % 32 && n == 5000000000LL && !regions.empty());
        for (int i = 0; i < int(vs.size()); i++) order[vs[i].group].push_back(i);
        for (auto& q : order) sort(q.begin(), q.end(), [&](int i, int j) {
                auto& x = vs[i]; auto& y = vs[j];
                return make_tuple(x.ell, x.pt.d, x.pt.p.real(), x.pt.p.imag())
                     < make_tuple(y.ell, y.pt.d, y.pt.p.real(), y.pt.p.imag());
        });
    }

    int getid(int k, const Word& key) const {
        int c = vs[k].code;
        while (c >= 0) {
            const auto& g = gates[c];
            c = ((key[g.bit / 64] >> (g.bit % 64)) & 1) ? g.r : g.l;
        }
        return c == -1 ? -1 : -2 - c;
    }
};

struct Table {

    struct Term {
        int n;
        vector<short> v[2];
    };

    Term t[2][7];
    Table() {
        for (int i = 0; i < 24; i++) {
            FILE* f = fopen(("pretab/" + to_string(i)).c_str(), "rb");
            assert(f);
            int sz;
            assert(fread(&sz, 4, 1, f) == 1 && sz > 0 && sz <= 4096);
            auto& z = t[i / 2 % 2][i / 4 + 1];
            z.n = sz;
            auto& v = z.v[i % 2];
            v.resize(sz * sz);
            assert(fread(v.data(), 2, v.size(), f) == v.size());
            fclose(f);
        }
    }

    static I floorT(T a, T b) {
        return I(a / b - (a % b < 0));
    }

    pair<I, I> range(const Tile& tile, int j, Box b, int steps = 6) const {
        // n = 2*N*39062500, t moves by (2x-Side + i(2y-Side))/(2*N*Side*d)
        int dir = (j >= 5);
        Z d = dir ? gb : alpha, coef = dir ? alpha : gb;
        Z q = 1;
        I den = 1;
        I lo = 0, hi = 0;
        // Offset numerators when denominator n*Side.
        Z u[4];
        int k = 0;
        for (int x : {b.x0, b.x1}) for (int y : {b.y0, b.y1})
            u[k++] = tile.ph[j] * I(Side) + Z(2 * x - Side, 2 * y - Side) * conj(d) * I(7812500);
        for (int a = 1; a <= steps; a++) {
            q *= coef;
            den *= 5;
            auto& data = t[dir][a];
            I m = data.n;
            I x0 = LLONG_MAX, y0 = x0, x1 = LLONG_MIN, y1 = x1;
            for (Z p : u) {
                Z w = q * p;
                x0 = min(x0, w.real());
                x1 = max(x1, w.real());
                y0 = min(y0, w.imag());
                y1 = max(y1, w.imag());
            }
            I n = tile.n * Side;
            int x = int(floorT(T(x0) * m, n)), r = int(floorT(T(x1) * m, n)),
                y = int(floorT(T(y0) * m, n)), s = int(floorT(T(y1) * m, n));
            int l = INT_MAX, h = INT_MIN;
            for (int j = y; j <= s; j++) {
                int pos = (j & int(m - 1)) * m;
                for (int i = x; i <= r; i++) {
                    int at = pos + (i & int(m - 1));
                    l = min(l, int(data.v[0][at]));
                    h = max(h, int(data.v[1][at]));
                }
            }
            lo += l * (U / den);
            hi += h * (U / den);
        }
        assert(steps == 6);
        I tail = 120000;
        return {lo - tail, hi + tail};
    }
};

struct Bounds {
    I low[10], high[10];
    void init(const Table& t, const Tile& tile, Box b, int steps = 6) {
        for (int r = 0; r < 10; r++) tie(low[r], high[r]) = t.range(tile, r, b, steps);
    }
};
