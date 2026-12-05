// Generic weighted MIS simulated annealing on a strong product G1 [x] G2 (RTX 4090, sm_89).
// State: z[x] = bitset over V(G2) (W2 uint64 words) of chosen (x, y).
// Exact conflict of (x,y):  sum_{x' in N1[x]} w( z[x'] & N2[y] )  -> bit-sliced AND + POPCOUNT (unweighted)
// Covers (a) fiber/letter strike  G1 = C_7^5 (16807, closed nbhd 243), G2 = letter graph (<=64 letters, weights)
//        (b) restricted-core strike G1 = G2 = H subset Z_7^5 (bitmatrix |H| x ceil(|H|/64)).
// One warp per replica.  <=1 CPU thread (blocking sync).  Zero /tmp.
// Compile: TMPDIR=.../stage6/.tmp_build nvcc -O3 -arch=sm_89 -std=c++17 prod_sa.cu -o prod_sa
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <cstdarg>
#include <chrono>
#include <string>
#include <vector>
#include <fstream>
#include <algorithm>
#define CK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { fprintf(stderr, "CUDA %s @%d\n", cudaGetErrorString(e_), __LINE__); exit(1);} } while (0)
typedef unsigned long long u64;

__device__ __forceinline__ u64 xs64(u64 &s) { s ^= s >> 12; s ^= s << 25; s ^= s >> 27; return s * 0x2545F4914F6CDD1DULL; }

struct Prob {
    int n1, n2, W2, weighted;
    const int *rp1, *ci1;   // closed nbhd CSR of G1
    const u64 *N2;          // closed nbhd bitsets of G2 [n2][W2]
    const int *w2;          // weights
};

__device__ __forceinline__ int wsum_bits(u64 m, const int *w2, int base, int weighted) {
    if (!weighted) return __popcll(m);
    int s = 0; while (m) { int b = __ffsll((long long)m) - 1; s += w2[base + b]; m &= m - 1; } return s;
}

__global__ void sa_kernel(Prob P, u64 *Z, u64 *Zbest, long long *cur, long long *best, u64 *rng, int R,
                          int nmoves, float Thi, float Tlo, int period, long long *gstep, u64 *acc) {
    int warp = (blockIdx.x * blockDim.x + threadIdx.x) >> 5, lane = threadIdx.x & 31;
    if (warp >= R) return;
    const size_t SZ = (size_t)P.n1 * P.W2;
    u64 *z = Z + (size_t)warp * SZ;
    u64 r = rng[warp];
    long long c = cur[warp], b = best[warp], step = gstep[warp];
    u64 nacc = 0;
    // per-replica temperature band
    float th = Thi * (0.5f + (float)(warp % 8) / 8.0f), tl = Tlo;
    for (int mv = 0; mv < nmoves; ++mv, ++step) {
        int x = 0, y = 0; float u = 0.f;
        if (lane == 0) { u64 q = xs64(r); x = (int)(q % (u64)P.n1); y = (int)((q >> 32) % (u64)P.n2); u = (float)(xs64(r) & 0xFFFFFF) / 16777216.0f; }
        x = __shfl_sync(0xffffffffu, x, 0); y = __shfl_sync(0xffffffffu, y, 0); u = __shfl_sync(0xffffffffu, u, 0);
        int wy = y >> 6; u64 by = 1ULL << (y & 63);
        if (z[(size_t)x * P.W2 + wy] & by) continue;
        const u64 *ny = P.N2 + (size_t)y * P.W2;
        int r0 = P.rp1[x], r1 = P.rp1[x + 1], deg = r1 - r0;
        int loss = 0;
        int tot = deg * P.W2;
        for (int t = lane; t < tot; t += 32) {
            int k = t / P.W2, j = t - k * P.W2;
            int xp = P.ci1[r0 + k];
            u64 m = z[(size_t)xp * P.W2 + j] & ny[j];
            if (m) loss += wsum_bits(m, P.w2, j * 64, P.weighted);
        }
        #pragma unroll
        for (int o = 16; o > 0; o >>= 1) loss += __shfl_down_sync(0xffffffffu, loss, o);
        loss = __shfl_sync(0xffffffffu, loss, 0);
        int delta = P.w2[y] - loss;
        float ph = (float)(step % period) / (float)period;
        float T = th * powf(tl / th, ph);
        bool ok = (delta > 0) || (delta == 0 && u < 0.5f) || (u < __expf((float)delta / T));
        if (!ok) continue;
        for (int t = lane; t < tot; t += 32) {
            int k = t / P.W2, j = t - k * P.W2;
            int xp = P.ci1[r0 + k];
            z[(size_t)xp * P.W2 + j] &= ~ny[j];
        }
        __syncwarp();
        if (lane == 0) z[(size_t)x * P.W2 + wy] |= by;
        __syncwarp();
        c += delta; nacc++;
        if (c > b) {
            b = c;
            u64 *zb = Zbest + (size_t)warp * SZ;
            for (size_t i = lane; i < SZ; i += 32) zb[i] = z[i];
            __syncwarp();
        }
    }
    if (lane == 0) { rng[warp] = r; cur[warp] = c; best[warp] = b; gstep[warp] = step; atomicAdd(acc, nacc); }
}

static FILE *g_log = nullptr;
static void LOG(const char *fmt, ...) {
    char buf[4096]; va_list ap; va_start(ap, fmt); vsnprintf(buf, sizeof buf, fmt, ap); va_end(ap);
    printf("%s\n", buf); fflush(stdout); if (g_log) { fprintf(g_log, "%s\n", buf); fflush(g_log); }
}

int main(int argc, char **argv) {
    if (argc < 8) { fprintf(stderr, "usage: prod_sa <prob.bin> <outprefix> <secs> <R> <Thi> <Tlo> <period>\n"); return 1; }
    CK(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
    std::string outp = argv[2]; double secs = atof(argv[3]); int R = atoi(argv[4]);
    float Thi = atof(argv[5]), Tlo = atof(argv[6]); int period = atoi(argv[7]);
    g_log = fopen((outp + ".log").c_str(), "a");
    std::ifstream in(argv[1], std::ios::binary);
    int hdr[5]; in.read((char *)hdr, 20);
    int n1 = hdr[0], n2 = hdr[1], W2 = hdr[2], weighted = hdr[3], nseeds = hdr[4];
    std::vector<int> rp1(n1 + 1); in.read((char *)rp1.data(), (n1 + 1) * 4);
    std::vector<int> ci1(rp1[n1]); in.read((char *)ci1.data(), ci1.size() * 4);
    std::vector<u64> N2((size_t)n2 * W2); in.read((char *)N2.data(), N2.size() * 8);
    std::vector<int> w2(n2); in.read((char *)w2.data(), n2 * 4);
    const size_t SZ = (size_t)n1 * W2;
    std::vector<u64> seeds((size_t)nseeds * SZ); if (nseeds) in.read((char *)seeds.data(), seeds.size() * 8);
    if (!in) { fprintf(stderr, "bad input\n"); return 1; }
    auto value = [&](const u64 *z) { long long v = 0; for (int x = 0; x < n1; ++x) for (int j = 0; j < W2; ++j) { u64 m = z[(size_t)x * W2 + j]; while (m) { int b = __builtin_ctzll(m); v += w2[j * 64 + b]; m &= m - 1; } } return v; };
    auto valid = [&](const u64 *z) {  // exact independence check on host
        for (int x = 0; x < n1; ++x) for (int j = 0; j < W2; ++j) { u64 m = z[(size_t)x * W2 + j]; while (m) {
            int y = j * 64 + __builtin_ctzll(m); m &= m - 1;
            for (int e = rp1[x]; e < rp1[x + 1]; ++e) { int xp = ci1[e];
                for (int jj = 0; jj < W2; ++jj) { u64 mm = z[(size_t)xp * W2 + jj] & N2[(size_t)y * W2 + jj];
                    if (xp == x && jj == j) mm &= ~(1ULL << (y & 63));
                    if (mm) return false; } } } }
        return true; };
    long long seedbest = 0;
    for (int s = 0; s < nseeds; ++s) { long long v = value(&seeds[(size_t)s * SZ]); bool ok = valid(&seeds[(size_t)s * SZ]);
        LOG("[seed %d] value=%lld valid=%d", s, v, (int)ok); if (!ok) return 2; seedbest = std::max(seedbest, v); }
    LOG("=== prod_sa: n1=%d n2=%d W2=%d weighted=%d R=%d T=[%.3f,%.3f] period=%d secs=%.0f state=%.1f MB ===",
        n1, n2, W2, weighted, R, Thi, Tlo, period, secs, 2.0 * R * SZ * 8 / 1e6);
    Prob P; P.n1 = n1; P.n2 = n2; P.W2 = W2; P.weighted = weighted;
    int *d_rp1, *d_ci1, *d_w2; u64 *d_N2, *d_Z, *d_Zb, *d_rng, *d_acc; long long *d_cur, *d_best, *d_step;
    CK(cudaMalloc(&d_rp1, (n1 + 1) * 4)); CK(cudaMalloc(&d_ci1, ci1.size() * 4)); CK(cudaMalloc(&d_w2, n2 * 4));
    CK(cudaMalloc(&d_N2, N2.size() * 8)); CK(cudaMalloc(&d_Z, R * SZ * 8)); CK(cudaMalloc(&d_Zb, R * SZ * 8));
    CK(cudaMalloc(&d_rng, R * 8)); CK(cudaMalloc(&d_cur, R * 8)); CK(cudaMalloc(&d_best, R * 8)); CK(cudaMalloc(&d_step, R * 8)); CK(cudaMalloc(&d_acc, 8));
    CK(cudaMemcpy(d_rp1, rp1.data(), (n1 + 1) * 4, cudaMemcpyHostToDevice)); CK(cudaMemcpy(d_ci1, ci1.data(), ci1.size() * 4, cudaMemcpyHostToDevice));
    CK(cudaMemcpy(d_w2, w2.data(), n2 * 4, cudaMemcpyHostToDevice)); CK(cudaMemcpy(d_N2, N2.data(), N2.size() * 8, cudaMemcpyHostToDevice));
    P.rp1 = d_rp1; P.ci1 = d_ci1; P.N2 = d_N2; P.w2 = d_w2;
    std::vector<u64> h_rng(R); std::vector<long long> h_cur(R), h_best(R), h_step(R, 0);
    for (int r = 0; r < R; ++r) {
        h_rng[r] = 0x9E3779B97F4A7C15ULL * (r + 7) ^ 0xC7C7ULL;
        if (nseeds) { const u64 *src = &seeds[(size_t)(r % nseeds) * SZ];
            CK(cudaMemcpy(d_Z + (size_t)r * SZ, src, SZ * 8, cudaMemcpyHostToDevice)); h_cur[r] = value(src); }
        else { CK(cudaMemset(d_Z + (size_t)r * SZ, 0, SZ * 8)); h_cur[r] = 0; }
        h_best[r] = h_cur[r];
    }
    CK(cudaMemcpy(d_Zb, d_Z, R * SZ * 8, cudaMemcpyDeviceToDevice));
    CK(cudaMemcpy(d_rng, h_rng.data(), R * 8, cudaMemcpyHostToDevice)); CK(cudaMemcpy(d_cur, h_cur.data(), R * 8, cudaMemcpyHostToDevice));
    CK(cudaMemcpy(d_best, h_best.data(), R * 8, cudaMemcpyHostToDevice)); CK(cudaMemcpy(d_step, h_step.data(), R * 8, cudaMemcpyHostToDevice));
    CK(cudaMemset(d_acc, 0, 8));
    long long record = seedbest; int nm = 20000; u64 tot_moves = 0; double last = -1e9;
    auto t0 = std::chrono::steady_clock::now();
    std::vector<u64> hz(SZ);
    while (true) {
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (el >= secs) break;
        auto k0 = std::chrono::steady_clock::now();
        int threads = 256, blocks = (R * 32 + threads - 1) / threads;
        sa_kernel<<<blocks, threads>>>(P, d_Z, d_Zb, d_cur, d_best, d_rng, R, nm, Thi, Tlo, period, d_step, d_acc);
        CK(cudaDeviceSynchronize());
        double kt = std::chrono::duration<double>(std::chrono::steady_clock::now() - k0).count();
        tot_moves += (u64)R * nm;
        if (kt < 1.0) nm = (int)(nm * 1.5); else if (kt > 3.0 && nm > 1000) nm = nm * 2 / 3;
        CK(cudaMemcpy(h_best.data(), d_best, R * 8, cudaMemcpyDeviceToHost));
        int rb = (int)(std::max_element(h_best.begin(), h_best.end()) - h_best.begin());
        if (h_best[rb] > record) {
            CK(cudaMemcpy(hz.data(), d_Zb + (size_t)rb * SZ, SZ * 8, cudaMemcpyDeviceToHost));
            long long v = value(hz.data()); bool ok = valid(hz.data());
            double eln = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            LOG("[NEW-BEST t=%.1fs rep=%d] value=%lld (host recount %lld, valid=%d, seed %lld, +%lld)%s", eln, rb, h_best[rb], v, (int)ok,
                seedbest, v - seedbest, v >= 135092 ? "  >>> >=135092 BEATS WAVE25 <<<" : "");
            if (ok && v == h_best[rb]) {
                record = v;
                std::ofstream o(outp + "_best.bin", std::ios::binary); o.write((const char *)hz.data(), SZ * 8);
            } else { LOG("  !! inconsistent best (gpu %lld vs host %lld valid %d) -- ignored", h_best[rb], v, (int)ok); record = h_best[rb]; }
        }
        double eln = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (eln - last > 30.0) {
            last = eln; CK(cudaMemcpy(h_cur.data(), d_cur, R * 8, cudaMemcpyDeviceToHost)); u64 acc; CK(cudaMemcpy(&acc, d_acc, 8, cudaMemcpyDeviceToHost));
            long long mx = *std::max_element(h_cur.begin(), h_cur.end()); double mean = 0; for (auto v : h_cur) mean += v; mean /= R;
            LOG("[t=%.0fs] moves=%.3g (%.3g/s) acc=%.3g | cur max=%lld mean=%.1f | best=%lld (seed %lld)", eln, (double)tot_moves, tot_moves / eln, (double)acc, mx, mean, record, seedbest);
        }
    }
    if (getenv("PROD_DUMP_ALL")) {  // dump every replica's best state (for nonlinear host-side scoring)
        std::vector<u64> all((size_t)R * SZ); CK(cudaMemcpy(all.data(), d_Zb, all.size() * 8, cudaMemcpyDeviceToHost));
        std::ofstream o(getenv("PROD_DUMP_ALL"), std::ios::binary); o.write((const char *)all.data(), all.size() * 8);
        LOG("dumped %d replica best-states to %s", R, getenv("PROD_DUMP_ALL"));
    }
    LOG("=== prod_sa done: best=%lld (seed %lld) ===", record, seedbest);
    return 0;
}
