// Compute the first six enclosures for both averaging operators.
#include "geom.h"
#include "lattice.h"

int main(int argc, char** argv) {
    int dims[] = {0, 4096, 2048, 2048, 1024, 512, 256};
    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < 24; i++) {
        int k = i / 4 + 1, dir = (i / 2) % 2, mode = i % 2 ? 1 : -1, N = dims[k];
        Z m = 1;
        for (int j = 0; j < k; j++) m *= dir ? gb : alpha;
        vector<short> v(N * N);
        int s = Counts().eval(m, N, mode, v.data());
        FILE* f = fopen(("pretab/" + to_string(i)).c_str(), "wb");
        assert(f);
        assert(fwrite(&N, 4, 1, f) == 1);
        assert(fwrite(v.data(), 2, v.size(), f) == v.size());
        fclose(f);
        printf("k %d dir %d side %d bound %d\n", k, dir, mode, s);
    }
}
