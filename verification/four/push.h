// Push and relabel on the bipartite network with prescribed divergences.
#pragma once
#include "shares.h"

struct PR : Shares {
    using Shares::Shares;
    static constexpr int M = 8192;
    int queueIds[M], front, back;
    I cap[Max][4] = {};
    I demand[Max], reserve[Max][4] = {};
    bool fresh = true;
    long long work = 0, breadth = 0;
    int calls = 0;
    void start(bool reset) {
        memcpy(delta, demand, sizeof(I) * n);
        if (reset) {
            memset(flow, 0, sizeof(flow[0]) * n);
            memset(level, 0, sizeof(int) * n);
        } else {
            for (int i : left) {
                auto& m = node[i];
                auto* f = flow[i];
                I total = 0;
                for (int j = 0; j < m.n; j++) {
                    I w = f[j];
                    total += w;
                    delta[m.nb[j]] += w;
                }
                delta[i] -= total;
            }
        }
        front = 0;
        back = 0;
        // Every edge is from left to right. Forward residual capacity is unbounded.
        for (int i : right) if (delta[i] > 0) queueIds[back++] = i;
        for (int i : left) if (delta[i] > 0) {
            auto& m = node[i];
            for (int j = 0; j < m.n; j++) {
                int v = m.nb[j];
                if (delta[v] >= 0) continue;
                I d = min(delta[i], -delta[v]);
                delta[i] -= d;
                delta[v] += d;
                flow[i][j] += d;
                flow[v][m.rev[j]] += d;
                if (!delta[i]) break;
            }
            if (delta[i] > 0) queueIds[back++] = i;
        }
    }

    void bfsback() {
        ++breadth;
        int k = 0;
        for (int i = 0; i < n; i++) {
            if (delta[i] < 0) level[i] = 0, q[k++] = i;
            else level[i] = n;
        }
        for (int l = 0; l < k; l++) {
            int u = q[l];
            auto& a = node[u];
            int d = level[u] + 1;
            if (p[u].src) {
                for (int j = 0; j < a.n; j++) if (flow[u][j] > 0) {
                    int v = a.nb[j];
                    if (level[v] == n) q[k++] = v, level[v] = d;
                }
            } else {
                for (int j = 0; j < a.n; j++) {
                    int v = a.nb[j];
                    if (level[v] == n) q[k++] = v, level[v] = d;
                }
            }
        }
    }

    // The forward arcs have no additional capacity restriction.
    bool balance(bool reset) {
        ++calls;
        start(reset || fresh);
        fresh = false;
        if (front == back) return true;
        int count = 0;
        bool lost = false;
        bfsback();
        while (front != back) {
            if (count > n * 2) {
                bfsback();
                count = 0;
            }
            int i = queueIds[(front++) & (M - 1)];
            bool left = p[i].src;
            auto& v = node[i];
            while (delta[i] > 0) {
                int h = n, edge = -1;
                for (int j = 0; j < v.n; j++) {
                    int k = v.nb[j];
                    if ((left || flow[i][j] > 0) && level[k] < h) {
                        h = level[k];
                        edge = j;
                    }
                }
                count++;
                work++;
                if (h >= n - 1) {
                    level[i] = n;
                    lost = true;
                    break;
                }
                level[i] = h + 1;
                int j = edge, k = v.nb[j];
                I d = left ? delta[i] : min(delta[i], flow[i][j]);
                if (delta[k] <= 0 && delta[k] + d > 0) queueIds[(back++) & (M - 1)] = k;
                delta[i] -= d;
                delta[k] += d;
                flow[i][j] += left ? d : -d;
                flow[k][v.rev[j]] += left ? d : -d;
            }
        }
        return !lost;
    }

    void report() {
        int cnt = 0;
        for (int i = 0; i < n; i++) {
            level[i] = -1;
            if (delta[i] > 0) level[i] = 0, q[cnt++] = i;
        }
        for (int l = 0; l < cnt; l++) {
            int i = q[l];
            auto& m = node[i];
            for (int j = 0; j < m.n; j++) {
                int k = m.nb[j];
                if ((p[i].src || flow[i][j] > 0) && level[k] == -1) level[k] = 0, q[cnt++] = k;
            }
        }
    }

    void adjust() {
        memcpy(demand, b, n * sizeof(I));
        for (int i : left) {
            I u = 0;
            auto& m = node[i];
            for (int j = 0; j < m.n; j++) {
                I c = reserve[i][j];
                u += c;
                demand[m.nb[j]] += c;
            }
            demand[i] -= u;
        }
    }
};
