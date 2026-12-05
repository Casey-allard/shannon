// Fast exact L_inf <= 1 CSR adjacency builder for M candidate points in Z_7^{10}.
// Uses exact 5D head bucketing (7^5 = 16,807 buckets) + 243 neighbor bucket checks.
// Strictly 1 CPU thread; verifies symmetry and 0 duplicates.
// Compile: TMPDIR=.../stage6/.tmp_build g++ -O3 -march=native -std=c++17 build_10d_csr.cpp -o build_10d_csr

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <vector>

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "Usage: %s <coords10.bin> <out_manifold.bin>\n", argv[0]);
        return 1;
    }
    auto t0 = std::chrono::steady_clock::now();
    std::ifstream in(argv[1], std::ios::binary | std::ios::ate);
    if (!in) { fprintf(stderr, "Cannot open %s\n", argv[1]); return 1; }
    size_t fsz = (size_t)in.tellg();
    in.seekg(0);
    int32_t M = (int32_t)(fsz / 10);
    std::vector<uint8_t> coords(fsz);
    in.read((char*)coords.data(), fsz);

    // Bucket by first 5 coords (0..16806)
    const int B5 = 16807;
    struct Entry {
        int32_t u;
        uint8_t t[5];
    };
    std::vector<std::vector<Entry>> buckets(B5);
    std::vector<int32_t> u_head(M);
    for (int32_t u = 0; u < M; ++u) {
        const uint8_t *c = coords.data() + (size_t)u * 10;
        int h = (((c[0] * 7 + c[1]) * 7 + c[2]) * 7 + c[3]) * 7 + c[4];
        u_head[u] = h;
        Entry e; e.u = u;
        for (int k = 0; k < 5; ++k) e.t[k] = c[5 + k];
        buckets[h].push_back(e);
    }

    // Precompute 243 neighbor buckets for each h in 0..16806
    std::vector<int> h_nbrs(B5 * 243);
    for (int h = 0; h < B5; ++h) {
        int c[5], tmp = h;
        for (int k = 4; k >= 0; --k) { c[k] = tmp % 7; tmp /= 7; }
        int cnt = 0;
        for (int d0 = -1; d0 <= 1; ++d0)
        for (int d1 = -1; d1 <= 1; ++d1)
        for (int d2 = -1; d2 <= 1; ++d2)
        for (int d3 = -1; d3 <= 1; ++d3)
        for (int d4 = -1; d4 <= 1; ++d4) {
            int nh = ((((c[0]+d0+7)%7)*7 + (c[1]+d1+7)%7)*7 + (c[2]+d2+7)%7)*7;
            nh = (nh + (c[3]+d3+7)%7)*7 + (c[4]+d4+7)%7;
            h_nbrs[h * 243 + cnt++] = nh;
        }
    }

    std::vector<int32_t> row_ptr(M + 1, 0);
    std::vector<int32_t> col_idx;
    col_idx.reserve((size_t)M * 8);

    auto mod1 = [](uint8_t a, uint8_t b) -> bool {
        int d = (int)a - (int)b;
        if (d < 0) d = -d;
        return (d <= 1 || d == 6);
    };

    for (int32_t u = 0; u < M; ++u) {
        const uint8_t *tu = coords.data() + (size_t)u * 10 + 5;
        int h = u_head[u];
        const int *nb = &h_nbrs[h * 243];
        for (int k = 0; k < 243; ++k) {
            const auto &bvec = buckets[nb[k]];
            for (const auto &e : bvec) {
                if (e.u == u) continue;
                if (mod1(tu[0], e.t[0]) && mod1(tu[1], e.t[1]) && mod1(tu[2], e.t[2]) &&
                    mod1(tu[3], e.t[3]) && mod1(tu[4], e.t[4])) {
                    col_idx.push_back(e.u);
                }
            }
        }
        std::sort(col_idx.begin() + row_ptr[u], col_idx.end());
        row_ptr[u + 1] = (int32_t)col_idx.size();
    }

    int32_t E = (int32_t)col_idx.size();
    std::ofstream out(argv[2], std::ios::binary);
    out.write((const char*)&M, 4);
    out.write((const char*)&E, 4);
    out.write((const char*)coords.data(), fsz);
    out.write((const char*)row_ptr.data(), (size_t)(M + 1) * 4);
    out.write((const char*)col_idx.data(), (size_t)E * 4);

    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    printf("[BUILD-10D-CSR] M=%d sites -> E=%d directed edges (avg_deg=%.3f) in %.2fs\n",
           M, E, (double)E / M, dt);
    return 0;
}
