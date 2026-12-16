// Verify the central connections and prune the remaining external ports.
#include <bits/stdc++.h>

using namespace std;
using I = long long;
constexpr int R = 100, W = 16 * R, P = W * W, M = 400, K = 16 * M;
unsigned char raster[K][K], safe[P * 2], could[P * 2], in[P * 2], center[2 * P], inside[2 * P], ma[2 * P], mb[2 * P];
int uf[P * 2], sz[P * 2];
int root(int x) {
    return uf[x] == x ? x : uf[x] = root(uf[x]);
}

void join(int x, int y) {
    x = root(x);
    y = root(y);
    if (x == y) return;
    if (sz[x] < sz[y]) swap(x, y);
    sz[x] += sz[y];
    uf[y] = x;
}

int X(int id) {
    return 2 * ((id % P) / W) - W + 1;
}

int Y(int id) {
    return 2 * (id % W) - W + 1;
}

int idx(int s, int x, int y) {
    return x < 0 || x >= W || y < 0 || y >= W ? -1 : s * P + x * W + y;
}

int exact(int s, int x, int y) {
    return idx(s, (x + W - 1) / 2, (y + W - 1) / 2);
}

int calc(int id, int j) {
    int s = id / P, x = X(id), y = Y(id);
    if (!j) return id + (s ? -P : P);
    if (j == 1) return exact(!s, x + (s ? -2 * R : 2 * R), y);
    return s ? exact(0, -y, x) : exact(1, y, -x);
}

int fdiv(int a, int b) {
    return a / b - (a % b < 0);
}

template <class F> bool each(int id, F f, bool all) {
    int s = id / P, x = X(id), y = Y(id);
    int a = -4 * x + (s ? -3 : 3) * y - (s ? 26 : 19) * 2 * R, b = (s ? 3 : -3) * x - 4 * y - (s ? 3 : 18) * 2 * R;
    int xl = fdiv(a + W * 5 - 8, 10), xr = fdiv(a + W * 5 + 8, 10), yl = fdiv(b + W * 5 - 8, 10), yr = fdiv(b + W * 5 + 8, 10);
    for (int i = xl; i <= xr; i++) for (int j = yl; j <= yr; j++) {
        int u = idx(!s, i, j);
        if ((u >= 0 && f(u)) != all) return !all;
    }

    return all;
}

bool inside0(int u, int sign) {
    int s = u / P;
    I x = X(u) * 100, y = Y(u) * 100;
    if (!s) {
        x = max(0LL, abs(x + 2 * R * 100) + sign * 101);
        y = max(0LL, abs(y + 2 * R * 79) + sign * 101);
        return (__int128)(x * x + y * y) * (sign > 0 ? 314159266 : 314159265) < I(649273) * 4 * R * R * 100000000;
    }

    x += 2 * R * 123;
    y += 2 * R * 42;
    return max(abs(587 * x + 552 * y), abs(587 * y - 552 * x)) + sign * 101 * 1139 < 649273 * R;
}

int phase(int id) {
    return ((id % P / W) % R) * R + id % R;
}

int ctr(int id) {
    return idx(0, (id % P / W + R / 2) % R + 8 * R - R / 2, (id % W + R / 2) % R + 8 * R - R / 2);
}

int rot(int id) {
    return exact(0, -Y(id), X(id));
}

int main() {
    assert(fread(raster, 1, sizeof raster, stdin) == sizeof raster);
    for (int id = 0; id < 2 * P; id++) {
        uf[id] = id;
        sz[id] = 1;
        in[id] = inside0(id, -1);
        inside[id] = inside0(id, 1);
    }

    for (int id = 0; id < P; id++) if (inside[id]) {
        int poss = 15;
        for (int a = (id / W) * (M / R); a < (id / W + 1) * (M / R); a++)
            for (int b = (id % W) * (M / R); b < (id % W + 1) * (M / R); b++) {
                int m = raster[a][b];
                poss &= ~(((m >> 4) & m) | (m & 8));
            }
        for (int j = 0; j < 3; j++) if (poss >> j & 1) {
            int y = calc(id, j);
            if (y >= 0 && inside[y]) join(id, y);
        }
        if ((poss & 8) && each(id, [](int v) { return inside[v]; }, true)) safe[id] = 8;
    }

    int err = 0;
    for (int i = 0; i < P; i++) if (i == ctr(i)) {
        if (root(i) != root(rot(i))) err++;
        center[root(i)] = 1;
    }

    cout << "rot " << err << endl;
    for (int i = 0; i < 2 * P; i++) ma[i] = center[root(i)];
    for (int i = 0; i < P; i++) if (safe[i] && ma[i] && each(i, [](int v) { return ma[v]; }, true)) could[i] = 1;
    int move[3][R * R] = {};
    // Count forward links and pairs of nearby sources for the inverse moves.
    for (int i = 0; i < P; i++) if (could[i]) move[0][phase(i)]++;
    for (int v = P; v < P* 2; v++) if (ma[v]) {
        for (int k = 1; k <= 2; k++) if (each(v, [&](int u) {
            int t = exact(0, X(u) + 2 * R * (k == 1), Y(u) + 2 * R * (k == 2));
            return could[u] && t >= 0 && could[t];
        }, true)) move[k][phase(v)]++;
    }

    for (auto& row : move) cout << "min " << *min_element(row, row + R * R) << " zeros " << count(row, row + R * R, 0) << endl;
    for (int r = 0; r < 8; r++) {
        int cnt = 0;
        for (int v = 0; v < 2 * P; v++) if (inside[v] && !ma[v]) {
            if (v < P ? (safe[v] && each(v, [](int t) { return ma[t]; }, true))
                      : each(v, [](int t) { return ma[t] && safe[t]; }, true))
                center[root(v)] = 1, cnt++;
        }
        cout << "add " << r << " " << cnt << endl;
        for (int v = 0; v < 2 * P; v++) ma[v] = center[root(v)];
        if (!cnt) break;
    }

    for (int id = 0; id < 2 * P; id++) if (in[id] && !ma[id]) {
        for (int j = 0; j < 3; j++) {
            int v = calc(id, j);
            if (v >= 0 && in[v] && !ma[v]) join(id, v);
        }
    }

    vector<int> c(2 * P);
    for (int i = 0; i < 2 * P; i++) mb[i] = in[i] && !ma[i];
    for (int k = 0; k < 40; k++) {
        fill(c.begin(), c.end(), 0);
        vector<int> active;
        for (int i = 0; i < 2 * P; i++) if (mb[i] && each(i, [](int v) { return mb[v]; }, false))
            c[root(i)]++, active.push_back(i);
        memset(mb, 0, sizeof mb);
        int m = 0;
        for (int i : active) if (c[root(i)] >= 2) mb[i] = 1, m++;
        cout << k << " " << active.size() << " " << m << endl;
        if (!m) break;
    }
}
