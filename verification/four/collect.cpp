// Store the phase configurations and their enclosing rectangles by tile.
#include "geom.h"

struct Store {
    FILE* f;
    template <class K> void emit(const K& x) {
        static_assert(is_trivially_copyable_v<K>);
        assert(fwrite(&x, sizeof(K), 1, f) == 1);
    }

    template <class K> void span(const vector<K>& x) {
        int n = x.size();
        emit(n);
        assert(fwrite(x.data(), sizeof(K), n, f) == size_t(n));
    }

    Store(Eval& q, int i, string folder) {
        f = fopen((folder + "/" + to_string(i) + ".bin").c_str(), "wb");
        assert(f);
        emit(q.N);
        emit(q.ax);
        emit(q.ay);
        emit(q.n);
        emit(q.ph);
        span(q.vs);
        span(q.gates);
        vector<pair2> cells;
        for (auto& [a, b] : q.regions) cells.push_back({a, b});
        span(cells);
        assert(fclose(f) == 0);
    }

    struct pair2 {
        Eval::Word key;
        Eval::Region box;
    };
};

int main() {
    Rule r;
    int N = 64, start = 0, end = 1024, jump = 1;
    string folder = "expanded";
    int total = 0, ct = 0, mx = 0, bits = 0;
    set<Key> miss;
    double begin = clock();
    #pragma omp parallel for schedule(dynamic)
    for (int i = start; i < end; i += jump) {
        int a = i / (N / 2), b = i % (N / 2);
        Eval q(r, N, a, b);
        q.build();
        assert(!q.abort && q.missing.empty());
        Store save(q, i, folder);
        #pragma omp critical
        {
            total += q.regions.size();
            ct++;
            mx = max(mx, int(q.regions.size()));
            bits = max(bits, int(q.bits.size()));
            for (auto h : q.missing) miss.insert(h);
            if (ct % 50 == 0 || ct == 1)
                printf("processed %d total %d mx %d bits %d unknown %zu cpu %.1f\n",
                       ct, total, mx, bits, miss.size(), (clock() - begin) / CLOCKS_PER_SEC), fflush(stdout);
        }
    }

    printf("END %d %d mx %d bits %d unknown %zu time %.1f\n",
           ct, total, mx, bits, miss.size(), (clock() - begin) / CLOCKS_PER_SEC);
    assert(ct == 1024 && total == 679616 && miss.empty());
}
