// Intersect the support guarantees from all configurations on each cell.
#include "robust.h"

struct Sup : Transport {
    using Transport::Transport;
    int comp[Max], state[Max], order[Max], cnt, sz;
    void dfs(int i) {
        if (state[i]) return;
        state[i] = 1;
        auto& m = node[i];
        for (int j = 0; j < m.n; j++) if (b[m.nb[j]] && (p[i].src || flow[i][j] > 0)) dfs(m.nb[j]);
        order[sz++] = i;
    }

    void assign(int i) {
        if (comp[i] != -1) return;
        comp[i] = cnt;
        auto& m = node[i];
        for (int j = 0; j < m.n; j++) if (b[m.nb[j]] && (!p[i].src || flow[i][j] > 0)) assign(m.nb[j]);
    }

    bool test(const Table& tab, Box z, bool init) {
        Bounds h;
        h.init(tab, t, z);
        ranges(h);
        if (!make(-1)) return 0;
        memcpy(demand, b, n * sizeof(I));
        if (!balance(init)) return 0;
        assert(validcenter());
        memset(state, 0, sizeof(int) * n);
        memset(comp, -1, sizeof(int) * n);
        sz = cnt = 0;
        for (int i = 0; i < n; i++) if (b[i]) dfs(i);
        for (int i = sz - 1; i >= 0; i--) if (comp[order[i]] == -1) assign(order[i]), cnt++;
        int root = comp[active.at(0)];
        assert(root >= 0);
        for (int i : active) assert(abs(b[i]) > 0 && abs(b[i]) < ONE && comp[i] == root);
        for (int i : left) {
            auto& v = t.vs[i];
            if (mx(v.pt.p) * 100 <= 55 * t.n) assert(comp[i] == root);
            int missing = 0;
            for (int j = 0; j < 4; j++) {
                int u = v.adj[j];
                if (u >= 0 && (comp[i] < 0 || comp[i] != comp[u])) missing |= 1 << j;
            }
            unavailable[i] |= missing;
        }
        return true;
    }

    unsigned char unavailable[Max] = {};
};

constexpr int Mx = 400, Sz = 16 * Mx;

struct Raster {
    unsigned char cell[Sz][Sz] = {};
    void mark(Z p, I n, int l, int bits) {
        if (!bits) return;
        // |p/n - x|_infty <= 0.0046875 < 0.0048
        constexpr I den = 10000, margin = 48;
        int x0 = ((p.real() + 8 * n - margin * (n / den)) * Mx) / n, x1 = ((p.real() + 8 * n + margin * (n / den)) * Mx) / n;
        int y0 = ((p.imag() + 8 * n - margin * (n / den)) * Mx) / n, y1 = ((p.imag() + 8 * n + margin * (n / den)) * Mx) / n;
        assert(x0 >= 0 && y0 >= 0 && x1 < Sz && y1 < Sz);
        for (int x = x0; x <= x1; x++) for (int y = y0; y <= y1; y++) cell[x][y] |= bits << (4 * l);
    }
} raster;

int main() {
    Rule r;
    Table t;
    int visits = 0, done = 0;
    #pragma omp parallel for schedule(dynamic)
    for (int k = 0; k < 1024; k++) {
        Tile a(k);
        auto x = make_unique<Sup>(a, r);
        bool init = true;
        for (int i = 0; i < int(a.regions.size()); i++) {
            auto& [w, z] = a.regions[i];
            x->init(w);
            init = !x->test(t, z, init);
            assert(!init);
        }
        #pragma omp critical
        {
            for (int i : x->left) raster.mark(a.vs[i].pt.p, a.n, a.vs[i].group / 5, x->unavailable[i]);
            visits += a.regions.size();
            if ((++done) % 50 == 1) cerr << done << " " << visits << endl;
        }
    }

    assert(visits == 679616 && done == 1024);
    assert(fwrite(&raster, 1, sizeof(raster), stdout) == sizeof(raster));
    cerr << "PASS raster " << done << " " << visits << endl;
}
