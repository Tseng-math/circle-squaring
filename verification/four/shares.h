// Compute the phase shares and the ten affine right-hand sides.
#pragma once
#include "problem.h"
constexpr I V0 = 4 * U, ONE = U * V0;
constexpr int Max = 6000;

struct Node {
    int nb[4], rev[4], n = 0;
};

struct Params {
    int id, g, score, s;
    bool src;
};

struct Shares {
    const Tile& t;
    const Rule& rule;
    int n, nd, ne;
    Node node[Max];
    Params p[Max];
    array<Key, 10> sig;
    // The last three mixing steps are David Stafford's Mix13.
    void signatures() {
        for (int r = 0; r < 10; r++) {
            Key h = 0;
            for (int i : t.order[r]) if (p[i].id >= 0) {
                Key x = (Key(1 + p[i].id) + 1024 * Key(p[i].s > 0)) * 0x9e3779b97f4a7c15ULL;
                x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
                x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
                h += x ^ (x >> 31);
            }
            sig[r] = h;
        }
    }

    map<pair<Key, int>, I> changes;
    I fixed[Max];
    int vk[Max];
    void correct() {
        signatures();
        for (int g = 0; g < 10; g++) {
            int cnt[4] = {}, idx[4] = {};
            for (int i : t.order[g]) if (p[i].s) cnt[t.vs[i].ell]++;
            for (int j : cnt) assert(j < 100);
            for (int i : t.order[g]) if (p[i].id >= 0) {
                int l = t.vs[i].ell;
                vk[i] = p[i].s ? 1000 + (cnt[l] * 100 + cnt[(l + 1) % 4]) * 100 + (idx[l]++) : p[i].id;
            }
        }
        for (int i = 0; i < n; i++) {
            auto& u = p[i];
            if (u.id < 0) continue;
            I amount = 0;
            auto it = changes.find({sig[u.g], vk[i]});
            if (it != changes.end()) amount = it->second;
            fixed[i] = rule.u[u.id] + amount;
            base[u.g] -= amount;
            assert(fixed[i] >= 0 && fixed[i] <= U);
        }
    }

    I b[Max], delta[Max], flow[Max][4], base[10] = {}, dis[10] = {}, sd[10] = {};
    vector<int> left, right, active;
    I lows[10], highs[10], center[10];
    int level[Max], q[Max], used[Max], testnum = 0;
    Shares(const Tile& c, const Rule& r) : t(c), rule(r) {
        ifstream pp("adjustments.txt");
        Key hh;
        int id;
        I inc;
        assert(pp);
        while (pp >> hh >> id >> inc) {
            assert(abs(inc) < 2000000);
            changes[{hh, id}] = inc;
        }
        assert(pp.eof());
        n = t.vs.size();
        assert(n < Max);
        nd = ne = 0;
        for (int i = 0; i < n; i++) {
            auto& v = t.vs[i];
            p[i].src = v.pt.d;
            p[i].g = v.group;
            if (v.pt.d) {
                left.push_back(i);
                nd++;
                for (int j : v.adj) if (j >= 0) {
                    int a = node[i].n++, b = node[j].n++;
                    assert(a < 4 && b < 4);
                    node[i].nb[a] = j;
                    node[i].rev[a] = b;
                    node[j].nb[b] = i;
                    node[j].rev[b] = a;
                    ne++;
                }
            } else right.push_back(i);
        }
    }

    void init(const Word& k) {
        active.clear();
        for (int g = 0; g < 10; g++) {
            base[g] = -rule.mass;
            dis[g] = sd[g] = 0;
            int cnt = 0;
            I sums[4] = {};
            for (int i : t.order[g]) {
                auto& u = p[i];
                int a = t.getid(i, k);
                u.s = 0;
                if (a < 0) {
                    u.id = -1;
                    continue;
                }
                int idx = u.id = a % 1024;
                assert(idx < int(rule.u.size()));
                dis[g] += u.src ? U : -U;
                base[g] += U / 2 - rule.u[idx];
                if (a >= 1024) {
                    int s = (a >> 10) + 17;
                    u.score = s * s * s * s;
                    sums[t.vs[i].ell] += u.score;
                    sd[g] += u.score;
                    active.push_back(i);
                    cnt++;
                }
            }
            assert(sd[g] > 0);
            I offsets[4] = {0, sums[0], sums[0] + sums[1], sums[0] + sums[1] + sums[2]};
            I acc = 0;
            for (int j = int(active.size()) - cnt; j < int(active.size()); j++) {
                auto& u = p[active[j]];
                for (I o : offsets) {
                    I prev = acc - o + sd[g];
                    u.s += int(((prev + u.score) * U) / sd[g] - (prev * U) / sd[g]);
                }
                acc += u.score;
            }
            assert(acc == sd[g]);
            I total = 0;
            for (int i : t.order[g]) {
                assert(p[i].s >= 0);
                total += p[i].s;
            }
            assert(total == V0);
        }
        correct();
        for (int i = 0; i < n; i++) {
            auto& u = p[i];
            if (u.id < 0) {
                b[i] = 0;
                continue;
            }
            b[i] = (u.src ? 1 : -1) * (u.src == (u.g < 5) ? ONE - fixed[i] * V0 : fixed[i] * V0);
        }
    }

    void ranges(const Bounds& h) {
        for (int i = 0; i < 10; i++) {
            lows[i] = h.low[i];
            highs[i] = h.high[i];
            center[i] = (lows[i] + highs[i]) / 2;
        }
    }

    bool make(int mask) {
        I s[2] = {}, v[10], x[10];
        testnum++;
        for (int i = 0; i < 10; i++) {
            v[i] = (mask == -1 ? center[i] : (mask >> i & 1 ? highs[i] : lows[i]));
            s[i / 5] += v[i] + dis[i];
        }
        for (int i = 0; i < 10; i++) {
            assert(abs(v[i]) <= 20 * U && abs(dis[i]) <= 30 * U && abs(base[i]) < 1000 * U);
            I d = v[i] - s[1 - i / 5] / 5;
            assert(s[1 - i / 5] % 5 == 0 && d % 2 == 0);
            x[i] = (i < 5 ? -base[i] : base[i]) + d / 2;
        }
        for (int i : active) {
            auto& u = p[i];
            I raw = fixed[i] * V0;
            b[i] = (u.src ? 1 : -1) * (u.src == (u.g < 5) ? ONE - raw : raw) + u.s * x[u.g];
            if ((u.src ? b[i] : -b[i]) < 0 || (u.src ? b[i] : -b[i]) > ONE) return false;
        }
        return true;
    }
};
