// Use a fresh flow for the subdivision and corner tests.
// Each test uses integer supply and capacity bounds.
#include "cert.h"

struct Exact : Check {
    using Check::Check;
    long long calls_to_corners = 0, full_cubes = 0;
    bool corners() {
        memset(reserve, 0, n * sizeof(reserve[0]));
        for (int j = -2; j < 1024; j++) {
            int mask = j == -2 ? 31 : j == -1 ? 992 : j ^ (j >> 1);
            if (!make(mask)) return false;
            memcpy(demand, b, n * sizeof(I));
            calls_to_corners++;
            if (!balance(false)) return false;
            assert(validcenter());
        }
        full_cubes++;
        return true;
    }

    bool retry(const Table& tab, Box b, int depth) {
        Bounds h;
        h.init(tab, t, b);
        if (boxpass(h, true)) return true;
        int x = (b.x0 + b.x1) / 2, y = (b.y0 + b.y1) / 2;
        if (depth == 0 || x <= b.x0 || y <= b.y0) return corners();
        return retry(tab, {b.x0, b.y0, x, y, 0}, depth - 1) && retry(tab, {x, b.y0, b.x1, y, 0}, depth - 1)
            && retry(tab, {b.x0, y, x, b.y1, 0}, depth - 1) && retry(tab, {x, y, b.x1, b.y1, 0}, depth - 1);
    }
};

int main() {
    Rule rule;
    Table tab;
    int done = 0, num = 0, fail = 0, boxes = 0, scans = 0, retry = 0;
    long long corners = 0, cubes = 0;
    double tt = clock();
    #pragma omp parallel for schedule(dynamic)
    for (int k = 0; k < 1024; k++) {
        Tile t(k);
        auto obj = make_unique<Check>(t, rule);
        auto& s = *obj;
        int ntest = 0, nf = 0, nr = 0, nboxes = 0, nscans = 0;
        long long nc = 0, nu = 0;
        for (int j = 0; j < int(t.regions.size()); j++) {
            auto& [w, b] = t.regions.at(j);
            s.init(w);
            bool ok = s.certify(tab, b, 2, ntest == 0);
            ntest++;
            if (!ok) {
                nr++;
                auto alt = make_unique<Exact>(t, rule);
                alt->init(w);
                ok = alt->retry(tab, b, 3);
                nboxes += alt->boxes;
                nscans += alt->scans;
                nc += alt->calls_to_corners;
                nu += alt->full_cubes;
            }
            if (!ok) {
                nf++;
                #pragma omp critical
                {
                    printf("%d %d\n", k, j);
                    fflush(stdout);
                }
            }
        }
        #pragma omp critical
        {
            done++;
            num += ntest;
            fail += nf;
            boxes += s.boxes + nboxes;
            scans += s.scans + nscans;
            retry += nr;
            corners += nc;
            cubes += nu;
            if (done % 20 == 1)
                fprintf(stderr, "tiles %d cases %d failed %d boxes %d retries %d cubes %lld CPU %.1f\n",
                        done, num, fail, boxes, retry, cubes, (clock() - tt) / CLOCKS_PER_SEC);
        }
    }

    fprintf(stderr, "END tiles %d cases %d failed %d boxes %d scans %d retries %d corners %lld cubes %lld CPU %.1f\n",
            done, num, fail, boxes, scans, retry, corners, cubes, (clock() - tt) / CLOCKS_PER_SEC);
    if (fail || num != 679616 || done != 1024) return 1;
    puts("PASS 1024 tiles, 679616 cases, 0 failures.");
}
