// Compress positive chains and certify the capacity of each correction.
#pragma once
#include "slack.h"

struct Arc {
    int to, rev;
    I cap;
};

struct Transport : Slack {
    using Slack::Slack;
    int deg[Max], idx[Max], nos[Max];

    struct Local {
        I supply;
        int height, n;
        Arc e[4];
    };

    Local g[Max];
    int k = 0;

    int adj[Max][4];

    void skeleton() {
        // Delete leaves not supporting the changing supplies, suppress chains of degree two.
        for (int i = 0; i < n; i++) {
            deg[i] = 0;
            idx[i] = -1;
        }
        for (int i : left) for (int j = 0; j < node[i].n; j++) {
            I h = reserve[i][j] + flow[i][j];
            if (!h) continue;
            int v = node[i].nb[j];
            stock[i][j] = stock[v][node[i].rev[j]] = h;
            adj[i][deg[i]++] = j;
            adj[v][deg[v]++] = node[i].rev[j];
        }
        int total = 0;
        for (int i = 0; i < n; i++) if (!p[i].s && deg[i] == 1) q[total++] = i;
        for (int j = 0; j < total; j++) {
            int i = q[j];
            if (!deg[i]) continue;
            assert(deg[i] == 1 && !p[i].s);
            int a = adj[i][0], v = node[i].nb[a], backidx = node[i].rev[a];
            deg[i] = 0;
            int l = 0;
            while (l < deg[v] && adj[v][l] != backidx) l++;
            assert(l < deg[v]);
            adj[v][l] = adj[v][--deg[v]];
            if (!p[v].s && deg[v] == 1) q[total++] = v;
        }
        k = 0;
        for (int i = 0; i < n; i++) if (p[i].s || deg[i] > 2) {
            nos[k] = i;
            idx[i] = k;
            g[k].n = 0;
            k++;
        }
        for (int u = 0; u < k; u++) {
            int i = nos[u];
            for (int l = 0; l < deg[i]; l++) {
                int j = adj[i][l];
                int v = node[i].nb[j];
                I c = stock[i][j];
                int e = node[i].rev[j];
                while (idx[v] < 0) {
                    assert(deg[v] == 2);
                    int a = adj[v][0] == e ? adj[v][1] : adj[v][0];
                    c = min(c, stock[v][a]);
                    e = node[v].rev[a];
                    v = node[v].nb[a];
                }
                int b = idx[v];
                if (b <= u) continue;
                int r = g[u].n++, s = g[b].n++;
                assert(r < 4 && s < 4);
                g[u].e[r] = {b, s, c};
                g[b].e[s] = {u, r, c};
            }
        }
    }

    bool move1(int group, I radius) {
        for (int u = 0; u < k; u++) {
            auto& v = g[u];
            v.supply = 0;
            for (int j = 0; j < v.n; j++) remaining[u][j] = v.e[j].cap;
        }
        front = back = 0;
        for (int i : active) {
            int u = idx[i];
            int r = p[i].g;
            g[u].supply = p[i].s * (r == group ? radius / 2 : r / 5 != group / 5 ? -radius / 10 : 0);
            if (g[u].supply > 0) queueIds[back++] = u;
        }
        int count = k + 1;
        while (front != back) {
            if (count > k * 2 / 3) {
                int tail = 0;
                count = 0;
                for (int i = 0; i < k; i++) if (g[i].supply < 0) g[i].height = 0, q[tail++] = i;
                else g[i].height = k;
                for (int j = 0; j < tail; j++) {
                    int u = q[j];
                    auto& v = g[u];
                    for (int l = 0; l < v.n; l++) {
                        Arc a = v.e[l];
                        if (g[a.to].height == k && remaining[a.to][a.rev] > 0)
                        g[a.to].height = v.height + 1, q[tail++] = a.to;
                    }
                }
            }
            int i = queueIds[front++ & (M - 1)];
            auto& v = g[i];
            while (v.supply > 0) {
                int h = k, j = -1;
                for (int l = 0; l < v.n; l++) {
                    int a = v.e[l].to;
                    if (remaining[i][l] > 0 && g[a].height < h) j = l, h = g[a].height;
                }
                if (h >= k - 1) return false;
                v.height = h + 1;
                count++;
                auto a = v.e[j];
                auto& ver = g[a.to];
                I d = min(v.supply, remaining[i][j]);
                if (ver.supply <= 0 && ver.supply + d > 0) queueIds[back++ & (M - 1)] = a.to;
                ver.supply += d;
                v.supply -= d;
                remaining[i][j] -= d;
                remaining[a.to][a.rev] += d;
            }
        }

        // Check each signed flow and update symmetric residual capacities.
        for (int u = 0; u < k; u++) {
            auto& v = g[u];
            I val = 0;
            for (int j = 0; j < v.n; j++) {
                auto& a = v.e[j];
                I d = a.cap - remaining[u][j];
                assert(remaining[u][j] >= 0 && a.cap + d == remaining[a.to][a.rev]);
                val += d;
                a.cap -= abs(d);
                assert(a.cap >= 0);
            }
            int i = nos[u], r = p[i].g;
            assert(val == p[i].s * (r == group ? radius / 2 : r / 5 != group / 5 ? -radius / 10 : 0));
        }
        return true;
    }

    int route(int firstg = 0) {
        skeleton();
        for (int j = 0; j < 10; j++) {
            int group = (j + firstg) % 10;
            if (!move1(group, highs[group] - center[group])) return group + 1;
        }
        return 0;
    }

    bool validcenter() {
        for (int i = 0; i < n; i++) {
            I val = 0;
            for (int j = 0; j < node[i].n; j++) {
                int v = node[i].nb[j], l = node[i].rev[j];
                I f = flow[i][j] + (p[i].src ? reserve[i][j] : reserve[v][l]);
                if (f < 0 || f > ONE || flow[i][j] != flow[v][l]) return false;
                val += f;
            }
            if ((p[i].src ? val : -val) != b[i]) return false;
        }
        return true;
    }
};
