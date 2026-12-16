// Check the local transportation plans and the components of their positive support.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <queue>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace std;
using Int = int64_t;
using Wide = __int128_t;
using Mask = __uint128_t;
void check(bool p) {
    if (!p) throw runtime_error("certificate check failed");
}

constexpr Int H = Int(1) << 40;
constexpr Int rho = 1271795783761LL - H;  // rho_i * H in [rho,rho+1]
constexpr Int rr = 14349402264900LL;  // R^2 * H in [rr,rr+1]
constexpr Int D = 18000000;  // denominator of each table entry
constexpr Int scaled = 3 * D;  // denominator after interpolation
using Pair = pair<int, int>;
constexpr Pair step[5] = {{0, 0}, {-1, 0}, {0, -1}, {1, 0}, {0, 1}};
Mask bit(int i, int j) {
    check(0 <= i && i <= 10 && 0 <= j && j <= 10);
    return Mask(1) << (11 * i + j);
}

int first(Mask a) {
    check(a != 0);
    return uint64_t(a) ? __builtin_ctzll(a) : 64 + __builtin_ctzll(a >> 64);
}

vector<int> members(Mask a) {
    vector<int> v;
    for (; a; a &= a - 1) v.push_back(first(a));
    return v;
}

Pair translation(Mask a) {
    int x = 11, y = 11;
    for (; a; a &= a - 1) {
        int n = first(a);
        x = min(x, n / 11);
        y = min(y, n % 11);
    }

    return {2 - x, 2 - y};
}

Mask shift(Mask a, Pair d) {
    Mask b = 0;
    for (; a; a &= a - 1) {
        int n = first(a);
        b |= bit(n / 11 + d.first, n % 11 + d.second);
    }

    return b;
}

using Cell = array<Mask, 2>;
using Local = array<Cell, 5>;
set<Local> configurations;
Int leaves = 0;

struct Interval {
    Int lo, hi;
};

Interval add(Interval u, Interval v) {
    return {u.lo + v.lo, u.hi + v.hi};
}

Interval mul(int n, Interval v) {
    return n >= 0 ? Interval{n * v.lo, n * v.hi} : Interval{n * v.hi, n * v.lo};
}

Wide sq(Int n) {
    return Wide(n) * n;
}

Wide near2(Interval v) {
    return sq(max({Int(0), v.lo, -v.hi}));
}

Wide far2(Interval v) {
    return max(sq(v.lo), sq(v.hi));
}

struct Test {
    int layer, projection;
    Mask point;
    int odd;
};

struct Region {
    Mask disk[5] {};
    int proj[5][2] {};
    void emit() {
        Local L{};
        Pair d = translation(disk[0]);
        for (int s = 0; s < 5; ++s) {
            L[s][0] = shift(disk[s], d);
            for (int i = -5; i <= 5; ++i) for (int j = -5; j <= 5; ++j) {
                int u = proj[s][0] + 2 * (5 * i + 4 * j);
                int v = proj[s][1] + 2 * (-4 * i + 5 * j);
                if (abs(u) <= 41 && abs(v) <= 41) L[s][1] |= bit(i + 5 + d.first, j + 5 + d.second);
            }
        }
        configurations.insert(L);
    }

    void branch(const vector<Test>& rem, int n) {
        if (n == 0) {
            emit();
            return;
        }
        auto [s, j, point, k] = rem[n - 1];
        if (j < 0) {
            branch(rem, n - 1);
            disk[s] |= point;
            branch(rem, n - 1);
            disk[s] ^= point;
        } else for (int a = -1; a <= 1; ++a) {
            proj[s][j] = k + a;
            branch(rem, n - 1);
        }
    }
};

// Certify a cover of [0,1]^2. Ambiguous membership decisions may be
// overcounted. Thresholds shared by opposite square edges are kept together.
void cover(Int x, Int y, Int h, int depth, const vector<pair<int, int>>& tests, Region z) {
    Interval X[5], Y[5], alpha{rho, rho + 1};
    vector<Test> rem;
    bool split = false;
    for (int s = 0; s < 5; s++) {
        X[s] = add({x, x + h}, mul(step[s].first, alpha));
        Y[s] = add({y, y + h}, mul(step[s].second, alpha));
        Interval proj[2] = {add(mul(5, X[s]), mul(4, Y[s])), add(mul(-4, X[s]), mul(5, Y[s]))};
        for (int j = 0; j < 2; j++) {
            auto [a, b] = proj[j];
            // k+1/2 is the smallest half integer >= a/H.
            int k = int((a + 100 * H + H / 2 - 1) / H) - 100;
            check((2 * k - 1) * H < 2 * a && 2 * a <= (2 * k + 1) * H);
            if (2 * b < (2 * k + 1) * H) z.proj[s][j] = 2 * k;
            else if (2 * b >= (2 * k + 3) * H) split = true;
            else rem.push_back({s, j, 0, 2 * k + 1});
        }
    }

    vector<pair<int, int>> undecided;
    for (auto [s, n] : tests) {
        int i = n / 11 - 5, j = n % 11 - 5;
        auto u = add(X[s], {i * H, i * H}), v = add(Y[s], {j * H, j * H});
        if (far2(u) + far2(v) < Wide(rr) * H) z.disk[s] |= bit(i + 5, j + 5);
        else if (near2(u) + near2(v) <= Wide(rr + 1) * H) {
            rem.push_back({s, -1, bit(i + 5, j + 5), 0});
            undecided.emplace_back(s, n);
        }
    }

    if (!split && (rem.size() <= 1 || depth == 19)) {
        ++leaves;
        z.branch(rem, int(rem.size()));
        return;
    }

    check(depth < 19);
    for (Int i : {x, x + h / 2}) for (Int j : {y, y + h / 2}) cover(i, j, h / 2, depth + 1, undecided, z);
}

using Key = pair<int, array<Mask, 4>>;
using Table = map<Key, vector<array<Int, 2>>>;
Table cert;
Mask decode(const string& s) {
    Mask x = 0;
    check(s.size() <= 31);
    for (char a : s) {
        check(('0' <= a && a <= '9') || ('a' <= a && a <= 'f'));
        x = 16 * x + (a <= '9' ? a - '0' : a - 'a' + 10);
    }

    check((x >> 121) == 0);
    return x;
}

void read_table(const char* path) {
    ifstream in(path);
    int k;
    while (in >> k) {
        check(k == 0 || k == 1);
        Key key;
        key.first = k;
        for (Mask& x : key.second) {
            string s;
            in >> s;
            x = decode(s);
        }
        int n;
        in >> n;
        check(bool(in) && 0 < n && n <= 64);
        vector<array<Int, 2>> a(n);
        Int sums[2] = {};
        for (auto& row : a) for (int j = 0; j < 2; j++) {
            in >> row[j];
            check(bool(in) && 0 <= row[j] && row[j] <= D);
            sums[j] += row[j];
        }
        check(sums[0] == 103 * (D / 20) && sums[1] == 163 * (D / 20));
        check(cert.emplace(key, move(a)).second);
    }

    check(in.eof());
}

// A residual bipartite transport problem. Internal moves are 0, (1,0), (0,1).

#include <numeric>
using Port = pair<Key, int>;  // directed key and source bit after normalization
map<Port, int> exceptional;  // bit 0 for source, bit 1 for target
map<Key, int> flexible_count;
map<pair<int, int>, int> small_histogram;
int min_main = 100;

struct Transport {
    mutable int parent[242];
    int root(int i) const {
        return parent[i] == i ? i : parent[i] = root(parent[i]);
    }

    void merge(int i, int j) const {
        parent[root(i)] = root(j);
    }

    int N = 0, source = 0, sink;
    vector<int> left, right;
    vector<pair<int, int>> edges;
    Transport(Cell c) : left(members(c[0])), right(members(c[1])) {
        iota(parent, parent + 242, 0);
        sink = 1 + int(left.size() + right.size());
        N = sink + 1;
        check(N <= 100);
        for (int i = 0; i < int(left.size()); i++) for (int j = 0; j < int(right.size()); j++) {
            int a = left[i], b = right[j], dx = b / 11 - a / 11, dy = b % 11 - a % 11;
            if (dx >= 0 && dy >= 0 && dx + dy <= 1) edges.emplace_back(i + 1, j + 1 + int(left.size()));
        }
    }

    void verify(Int supply[2][121]) const {
        // Find an integral transport by shortest augmenting paths.
        Int cap[100][100];
        int count[100] = {}, adj[100][100];
        auto add_edge = [&](int i, int j, Int x) {
            check(0 <= x && x <= scaled);
            adj[i][count[i]++] = j;
            adj[j][count[j]++] = i;
            cap[i][j] = x;
            cap[j][i] = 0;
        };
        Int a = 0, b = 0;
        int s = 0;
        for (int j : left) {
            add_edge(source, ++s, supply[0][j]);
            a += supply[0][j];
        }
        for (int j : right) {
            add_edge(++s, sink, supply[1][j]);
            b += supply[1][j];
        }
        check(a == b);
        for (auto [i, j] : edges) add_edge(i, j, scaled);
        while (a > 0) {
            int pred[100], queue[100], end = 1;
            fill(pred, pred + N, -1);
            queue[0] = source;
            pred[source] = source;
            for (int it = 0; it < end && pred[sink] < 0; it++) {
                int v = queue[it];
                for (int k = 0; k < count[v]; k++) {
                    int j = adj[v][k];
                    if (pred[j] < 0 && cap[v][j] > 0) {
                        pred[j] = v;
                        queue[end++] = j;
                    }
                }
            }
            check(pred[sink] >= 0);
            Int inc = scaled;
            for (int i = sink; i != source; i = pred[i]) inc = min(inc, cap[pred[i]][i]);
            check(inc > 0);
            for (int i = sink; i != source; i = pred[i]) {
                cap[pred[i]][i] -= inc;
                cap[i][pred[i]] += inc;
            }
            a -= inc;
        }

        // Reverse residual capacity equals the weight of the internal edge.
        for (auto [i, j] : edges) if (cap[j][i] > 0)
            merge(left.at(i - 1), 121 + right.at(j - 1 - int(left.size())));
    }
};

Int cases = 0;
set<Key> used;
void verify_local(const Local& L) {
    Transport t(L[0]);

    struct Term {
        int pos;
        Int u, v;
        Key key;
        int source_bit;
    };

    vector<Term> payments[4];
    for (int i = 0; i < 4; i++) {
        int ax = i % 2;
        Cell A = L[i < 2 ? 0 : i + 1], B = L[i < 2 ? i + 1 : 0];
        Pair s = translation(A[0]);
        Key key = {ax, {shift(A[0], s), shift(A[1], s), shift(B[0], s), shift(B[1], s)}};
        const auto& v = cert.at(key);
        used.insert(key);
        int n = 0;
        for (int j : members(A[0])) {
            int x = j / 11 - (ax == 0), y = j % 11 - (ax == 1);
            if (x < 0 || y < 0 || !(B[1] & bit(x, y))) continue;
            auto [a, b] = v.at(n++);
            payments[i].push_back({i < 2 ? j : 11 * x + y, a, b, key, j + 11 * s.first + s.second});
        }
        check(n == int(v.size()));
    }

    // F_i = -3/2 + m_i, 0<=m_i<=3.  At each vertex at most one m_i
    // is away from an endpoint. Its value is necessarily integral.
    int diff = int(t.left.size()) - int(t.right.size()), nv = 0;
    for (int k = 0; k < 256; k++) {
        int m[4] = {k & 3, (k >> 2) & 3, (k >> 4) & 3, (k >> 6) & 3}, interior = 0;
        for (int a : m) interior += a == 1 || a == 2;
        if (interior > 1 || m[0] + m[1] - m[2] - m[3] != diff) continue;
        Int supply[2][121];
        for (auto& row : supply) fill(row, row + 121, scaled);
        for (int i = 0; i < 4; i++) for (auto const & [j, u, v, key_, bit_] : payments[i])
            supply[i / 2][j] -= (3 - m[i]) * u + m[i] * v;
        t.verify(supply);
        nv++;
        cases++;
    }

    check(nv > 0);
    map<int, int> sizes, external;
    for (int b : t.left) ++sizes[t.root(b)];
    for (int b : t.right) ++sizes[t.root(121 + b)];
    int core = -1;
    for (auto [c, n] : sizes) if (n >= 67) {
        check(core < 0);
        core = c;
    }

    check(core >= 0);
    min_main = min(min_main, sizes.at(core));
    for (int i = 0; i < 4; ++i) {
        int side = i / 2, count = 0;
        check(!payments[i].empty());
        const Key& key = payments[i].front().key;
        for (const auto& p : payments[i]) {
            check(key == p.key);
            if ((p.u == 0 && p.v == 0) || (p.u == D && p.v == D)) continue;
            ++count;
            int c = t.root(121 * side + p.pos);
            ++external[c];
            if (c != core) exceptional[{key, p.source_bit}] |= 1 << side;
        }
        auto [it, inserted] = flexible_count.emplace(key, count);
        check(inserted || it->second == count);
    }

    for (auto [c, n] : sizes) if (c != core) {
        int h = external[c];
        check((n == 1 && (h == 0 || h == 2)) || (n == 2 && h == 0) ||
            (n == 3 && (h == 2 || h == 3)));
        ++small_histogram[{n, h}];
    }
}

int main(int argc, char** argv) {
    check(argc == 2);
    read_table(argv[1]);
    vector<pair<int, int>> all;
    for (int i = 0; i < 5; i++) for (int j = 0; j < 121; j++) all.emplace_back(i, j);
    cover(0, 0, H, 0, all, Region{});
    cout << "cover leaves = " << leaves << ", patterns = " << configurations.size() << endl;
    for (const auto& x : configurations) verify_local(x);

    check(used.size() == cert.size() && flexible_count.size() == cert.size());
    check(configurations.size() == 17564 && cases == 151290 && cert.size() == 5636);
    for (auto const & [port, side_mask] : exceptional) {
        check(side_mask == 1 || side_mask == 2);
        --flexible_count.at(port.first);
    }

    int min_direct = 100;
    for (auto const & [key, d] : flexible_count) min_direct = min(d, min_direct);
    check(min_direct == 21 && min_main == 67 && exceptional.size() == 6008);
    check(leaves == 869092);
    check(small_histogram == map<pair<int, int>, int>{
            {
        {
            1, 0
        }, 62298
    }, {{1, 2}, 19488}, {{2, 0}, 28751}, {{3, 2}, 874}, {{3, 3}, 315}});
    cout << "Minimum main size = " << min_main << endl;
    cout << "Minimum guaranteed main-to-main ports = " << min_direct << endl;
    cout << "One-sided exceptions = " << exceptional.size() << ", two-sided = 0" << endl;
    for (auto const & [nh, c] : small_histogram)
        cout << "Small component (vertices, flexible incidences) = ("
        << nh.first << "," << nh.second << ") count " << c << endl;
    cout << "SUPPORT PASS" << endl;

    cout << "edge types = " << used.size() << ", exact network tests = " << cases << "\nLOCAL PASS\n";
}
