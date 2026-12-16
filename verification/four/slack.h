// Find lower bounds for the central flow by relaxing deficient cuts.
#pragma once
#include "push.h"

struct Slack : PR {
    using PR::PR;
    int before[Max], seen[Max], path[Max];
    I remaining[Max][4], stock[Max][4];
    int reduc = 0, iters = 0, dead = 0;
    // Give every available edge a tentative lower bound. Repeatedly reduce those crossing deficient cuts.
    void proposed(I a, bool init) {
        for (int i : left) {
            int ni = node[i].n;
            for (int j = 0; j < ni; j++) {
                int v = node[i].nb[j];
                I m = min(b[i], -b[v]);
                reserve[i][j] = init ? min(a, m / 4) : min(reserve[i][j], m / 2);
            }
        }
    }

    bool improve() {
        // Rebuild a feasible lower-bound problem for the nominal weights.
        for (int k = 0; k < 35; k++) {
            adjust();
            iters++;
            if (balance(false)) return true;
            report();
            // Each weak component of either side is a separate cut.
            memset(seen, 0, n * sizeof(int));
            int changed = 0;
            for (int i = 0; i < n; i++) if (!seen[i]) {
                bool plus = level[i] != -1;
                int z = 1;
                q[0] = i;
                seen[i] = 1;
                I raw = 0, load = 0;
                for (int j = 0; j < z; j++) {
                    int v = q[j];
                    auto& m = node[v];
                    raw += b[v];
                    for (int l = 0; l < m.n; l++) {
                        int u = m.nb[l];
                        if ((level[u] != -1) == plus) {
                            if (!seen[u]) q[z++] = u, seen[u] = 1;
                        } else {
                            I r = p[v].src ? reserve[v][l] : reserve[u][m.rev[l]];
                            load += r;
                        }
                    }
                }
                I budget = plus ? -raw : raw;
                if (budget < 0) return false;
                if (load <= budget) continue;
                changed++;
                for (int j = 0; j < z; j++) {
                    int v = q[j];
                    auto& m = node[v];
                    for (int l = 0; l < m.n; l++) {
                        int u = m.nb[l];
                        if ((level[u] != -1) == plus) continue;
                        I& r = p[v].src ? reserve[v][l] : reserve[u][m.rev[l]];
                        r = k < 10 ? I(T(r) * budget / load) : 0;
                    }
                }
            }
            if (!changed) return false;
        }
        return false;
    }
};
