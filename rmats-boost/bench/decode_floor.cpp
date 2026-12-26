// decode_floor THREADS BAM... : wall time of only reading and inflating BGZF blocks (no parsing), the cost no BAM-reading design avoids.
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <libdeflate.h>
#include <omp.h>
#include <vector>
int main(int c, char** v) {
    int T = atoi(v[1]); omp_set_num_threads(T); auto t0 = std::chrono::steady_clock::now(); size_t total = 0;
    for (int a = 2; a < c; a++) {
        FILE* f = fopen(v[a], "rb"); if (!f) return 1; std::vector<uint8_t> in; size_t have = 0; bool eof = false; const size_t CH = 32 << 20;
        while (!eof) {
            in.resize(have + CH); size_t n = fread(&in[have], 1, CH, f); have += n; eof = n < CH; std::vector<std::pair<size_t, size_t>> b; size_t p = 0;
            while (p + 18 <= have) { size_t bs = (in[p + 16] | in[p + 17] << 8) + 1; if (p + bs > have) break; b.push_back({p, bs}); p += bs; }
            #pragma omp parallel reduction(+ : total)
            { auto* d = libdeflate_alloc_decompressor(); std::vector<uint8_t> o(65536);
              #pragma omp for schedule(dynamic, 16)
              for (size_t i = 0; i < b.size(); i++) { size_t u = 0; if (libdeflate_deflate_decompress(d, &in[b[i].first + 18], b[i].second - 26, o.data(), o.size(), &u)) abort(); total += u; }
              libdeflate_free_decompressor(d); }
            std::copy(in.begin() + p, in.begin() + have, in.begin()); have -= p;
        }
        fclose(f);
    }
    printf("%.3f s for %.2f GB inflated\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(), total / 1e9);
}
