// Certify a box of signed supplies by a central flow and ten corrections.
#pragma once
#include "robust.h"

struct Check : Transport {
    using Transport::Transport;
    int boxes = 0, good = 0, passes = 0, scans = 0, resets = 0, forced = 0;
    bool boxpass(const Bounds& z, bool initial) {
        boxes++;
        ranges(z);
        if (!make(-1)) return false;
        // The total change of a given share is at most this sum of absolute coefficients.
        I radii[2] = {};
        for (int g = 0; g < 10; g++) {
            I rad = highs[g] - center[g];
            assert(rad >= 0 && rad % 10 == 0 && center[g] - lows[g] == rad && center[g] % 10 == 0);
            radii[g / 5] += rad;
        }
        for (int i : active) {
            int g = p[i].g;
            I m = p[i].s * ((highs[g] - center[g]) / 2 + radii[1 - g / 5] / 10);
            if (abs(b[i]) < m || abs(b[i]) > ONE - m) return false;
        }
        int firstg = 0;
        for (int k = 0; k < 2; k++) {
            if (initial || k) resets++;
            proposed(k ? ONE * 6 / 100 : ONE * 4 / 100, initial || k);
            if (!improve()) return false;
            assert(validcenter());
            for (int o = 0; o < (k ? 3 : 2); o++) {
                scans++;
                int f = route(firstg);
                if (f == 0) {
                    good++;
                    return true;
                }
                if (firstg == f - 1) firstg = (firstg + 5) % 10;
                else firstg = f - 1;
            }
        }
        return false;
    }

    // Check a rectangular enclosure. A split is also an enclosure of the same combinatorial case.
    bool certify(const Table& tab, Box b, int depth, bool initial = false) {
        Bounds h;
        h.init(tab, t, b);
        if (boxpass(h, initial)) return true;
        if (depth == 0) return false;
        int x = (b.x0 + b.x1) / 2, y = (b.y0 + b.y1) / 2;
        if (x <= b.x0 || y <= b.y0) return false;
        return certify(tab, {b.x0, b.y0, x, y, 0}, depth - 1) && certify(tab, {x, b.y0, b.x1, y, 0}, depth - 1)
            && certify(tab, {b.x0, y, x, b.y1, 0}, depth - 1) && certify(tab, {x, y, b.x1, b.y1, 0}, depth - 1);
    }
};
