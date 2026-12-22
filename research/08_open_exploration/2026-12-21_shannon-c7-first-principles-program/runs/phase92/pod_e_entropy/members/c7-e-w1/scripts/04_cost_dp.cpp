// Exact subset DP over coordinate orders for n=21, D7721.
// Builds cost(S,j) for all S,j (j not in S) and runs shortest-path DP on the
// Boolean lattice, counting tight optimal orders.
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <mutex>
#include <random>
#include <string>
#include <thread>
#include <vector>
#include <algorithm>

static const int M = 7721, N = 21;
static const int NMASK = 1 << 21;

static inline double phi_val(double C) {
    if (C >= 1.0 - 1e-15) return 0.0;
    if (C <= 1.0/3.0 + 1e-14) return 0.6931471805599453094172321214581765680755;
    if (C >= 0.5) {
        double s = std::sqrt(2.0*C - 1.0);
        double a = 0.5*(1.0 - s);
        double b = 0.5*(1.0 + s);
        double h = 0.0;
        if (a > 0.0) h -= a*std::log(a);
        if (b > 0.0) h -= b*std::log(b);
        return h;
    } else {
        double s = std::sqrt((3.0*C - 1.0)*0.5);
        double a = (1.0 - 2.0*s)/3.0;
        double b = (1.0 + s)/3.0;
        double h = 0.0;
        if (a > 0.0) h -= a*std::log(a);
        if (b > 0.0) h -= 2.0*b*std::log(b);
        return h;
    }
}

static inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ull;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebull;
    return x ^ (x >> 31);
}

int main(int argc, char** argv) {
    // usage: 04_cost_dp bench|full Dsig p meta outdir [nbench] [threads]
    if (argc < 6) { fprintf(stderr, "usage: %s bench|full Dsig p meta outdir [nbench] [threads]\n", argv[0]); return 1; }
    std::string mode = argv[1];
    std::vector<uint8_t> D((size_t)M*N);
    { std::ifstream f(argv[2], std::ios::binary); f.read((char*)D.data(), D.size()); }
    std::vector<double> p(M);
    { std::ifstream f(argv[3], std::ios::binary); f.read((char*)p.data(), M*sizeof(double)); }
    double target = 4.4136727443008832;
    { std::ifstream f(argv[4]); std::string s((std::istreambuf_iterator<char>(f)), {});
      size_t pos = s.find("\"target\""); if (pos != std::string::npos) { pos = s.find(':', pos); target = std::stod(s.substr(pos+1)); } }
    std::string outdir = argv[5];
    int nbench = argc > 6 ? atoi(argv[6]) : 1024;
    int nthreads = argc > 7 ? atoi(argv[7]) : 8;

    // column-major digits: digT[j*M + i]
    std::vector<uint8_t> digT((size_t)N*M);
    for (int i = 0; i < M; ++i) for (int j = 0; j < N; ++j) digT[(size_t)j*M + i] = D[(size_t)i*N + j];
    // group key lookup tables: 3 groups of 7 coords
    static uint64_t pow3[N];
    pow3[0] = 1; for (int i = 1; i < N; ++i) pow3[i] = pow3[i-1]*3;
    const int G = 7, NG = 128;
    std::vector<uint64_t> tabs(3ULL * NG * M);
    for (int g = 0; g < 3; ++g) {
        uint64_t* T = tabs.data() + (size_t)g*NG*M;
        // mask 0 all zeros
        memset(T, 0, (size_t)M*sizeof(uint64_t));
        for (int mask = 1; mask < NG; ++mask) {
            int lb = __builtin_ctz(mask);
            int prev = mask & (mask-1);
            int coord = g*G + lb;
            uint64_t w = pow3[coord];
            const uint8_t* col = digT.data() + (size_t)coord*M;
            uint64_t* cur = T + (size_t)mask*M;
            const uint64_t* pr = T + (size_t)prev*M;
            for (int i = 0; i < M; ++i) cur[i] = pr[i] + w*(uint64_t)col[i];
        }
    }
    fprintf(stderr, "tables built\n");

    std::vector<double> cost;
    std::mutex pmtx;
    if (mode == "full") cost.assign((size_t)NMASK * N, 0.0);

    auto t_start = std::chrono::steady_clock::now();
    std::atomic<long long> total_masks_done(0);
    // For bench choose random masks; for full all masks.
    std::vector<int> bench_masks;
    if (mode == "probe") {
        for (int i = 6; i < argc; ++i) bench_masks.push_back(atoi(argv[i]));
        nthreads = 1;
    }
    if (mode == "bench") {
        std::mt19937_64 rng(987654321);
        bench_masks.resize(nbench);
        for (int i = 0; i < nbench; ++i) bench_masks[i] = (int)(rng() % NMASK);
    }

    auto worker = [&](int tid) {
        std::vector<uint64_t> keyA(M), keyB(M), keyTmp(M);
        std::vector<int32_t> rowA(M), rowB(M), rowTmp(M), gidPos(M);
        std::vector<double> cm(3*M + 8);
        std::vector<double> gm(M + 8);
        std::vector<int32_t> rowlist(M);
        int done = 0;
        auto process = [&](int mask) {
            int pc = __builtin_popcount((unsigned)mask);
            if (pc == N) return;
            if (pc == N-1) { /* costs are zero, still validate? leave zeros */ }
            int m0 = mask & 127, m1 = (mask >> 7) & 127, m2 = (mask >> 14) & 127;
            const uint64_t* T0 = tabs.data() + (size_t)m0*M;
            const uint64_t* T1 = tabs.data() + (size_t)(128 + m1)*M;
            const uint64_t* T2 = tabs.data() + (size_t)(256 + m2)*M;
            for (int i = 0; i < M; ++i) {
                keyA[i] = T0[i] + T1[i] + T2[i];
                rowA[i] = i;
            }
            // radix sort (keyA,rowA) by 34-bit key: 3 passes 12,12,10 bits
            uint64_t* kp = keyA.data(); uint64_t* kt = keyB.data();
            int32_t* rp = rowA.data(); int32_t* rt = rowB.data();
            // pass bases: bits 0..11 (4096), 12..23 (4096), 24..33 (1024)
            {
                static thread_local std::vector<int32_t> cnt;
                if (cnt.size() < 4096) cnt.assign(4096, 0);
                for (int pass = 0; pass < 3; ++pass) {
                    int shift = pass==0?0:(pass==1?12:24);
                    int nb = pass<2?12:10;
                    int base = 1<<nb;
                    memset(cnt.data(), 0, base*sizeof(int32_t));
                    uint64_t maskb = (uint64_t)(base-1);
                    for (int i = 0; i < M; ++i) cnt[(int)((kp[i]>>shift)&maskb)]++;
                    int acc = 0;
                    for (int b = 0; b < base; ++b) { int c = cnt[b]; cnt[b] = acc; acc += c; }
                    for (int i = 0; i < M; ++i) {
                        int b = (int)((kp[i]>>shift)&maskb);
                        int pos = cnt[b]++;
                        kt[pos] = kp[i]; rt[pos] = rp[i];
                    }
                    std::swap(kp, kt); std::swap(rp, rt);
                }
            }
            // after 3 swaps: odd number => sorted arrays are in kp/rp which point to keyB/rowB
            // gid per sorted position and group masses
            int ng = 0;
            uint64_t prev = ~0ull;
            for (int r = 0; r < M; ++r) {
                uint64_t k = kp[r];
                if (r == 0 || k != prev) { gm[ng] = 0.0; prev = k; ng++; }
                gidPos[r] = ng - 1;
                // p by original row rp[r]
                gm[ng-1] += p[rp[r]];
            }
            // For each j not in mask compute cost
            uint32_t notmask = ((1u<<N)-1) ^ (uint32_t)mask;
            while (notmask) {
                int j = __builtin_ctz(notmask);
                notmask &= notmask - 1;
                memset(cm.data(), 0, (size_t)(3*ng)*sizeof(double));
                const uint8_t* col = digT.data() + (size_t)j*M;
                for (int r = 0; r < M; ++r) {
                    int i = rp[r];
                    int g = gidPos[r];
                    cm[3*g + col[i]] += p[i];
                }
                double E = 0.0;
                for (int g = 0; g < ng; ++g) {
                    double c0 = cm[3*g], c1 = cm[3*g+1], c2 = cm[3*g+2];
                    double gmB = gm[g];
                    // C = (c0^2+c1^2+c2^2)/gmB^2
                    double ss = c0*c0 + c1*c1 + c2*c2;
                    double C = ss / (gmB*gmB);
                    E += gmB * phi_val(C);
                }
                if (mode == "full") cost[(size_t)mask*N + j] = E;
                else if (mode == "probe") { std::lock_guard<std::mutex> lk(pmtx); printf("PROBE %d %d %.17g\n", mask, j, E); }
                done++;
            }
            done++;
        };
        if (mode == "bench" || mode == "probe") {
            for (int b = tid; b < (int)bench_masks.size(); b += nthreads) process(bench_masks[b]);
        } else {
            std::atomic<int> next(0);
            const int CHUNK = 256;
            while (true) {
                int start = next.fetch_add(CHUNK);
                if (start >= NMASK) break;
                int end = std::min(start+CHUNK, NMASK);
                for (int mask = start; mask < end; ++mask) process(mask);
                total_masks_done.fetch_add(end-start);
            }
        }
    };
    std::vector<std::thread> ts;
    for (int t = 0; t < nthreads; ++t) ts.emplace_back(worker, t);
    for (auto& t : ts) t.join();
    double el = std::chrono::duration<double>(std::chrono::steady_clock::now()-t_start).count();
    if (mode == "bench") {
        printf("BENCH masks=%d threads=%d seconds=%.3f us_per_mask=%.1f\n", nbench, nthreads, el, el*1e6/nbench);
        return 0;
    }
    if (mode == "probe") { return 0; }
    printf("COSTTABLE seconds=%.2f\n", el); fflush(stdout);
    // save cost table
    { std::ofstream f(outdir + "/costs_f64.bin", std::ios::binary); f.write((const char*)cost.data(), cost.size()*sizeof(double)); }
    // DP: shortest path over masks in increasing numeric order (all predecessors smaller)
    std::vector<double> dp(NMASK, 1e300);
    dp[0] = 0.0;
    auto tdp = std::chrono::steady_clock::now();
    for (int mask = 0; mask < NMASK; ++mask) {
        double base = dp[mask];
        if (base >= 1e299) continue;
        const double* row = cost.data() + (size_t)mask*N;
        uint32_t notmask = ((1u<<N)-1) ^ (uint32_t)mask;
        while (notmask) {
            int j = __builtin_ctz(notmask); notmask &= notmask - 1;
            int nm = mask | (1<<j);
            double v = base + row[j];
            if (v < dp[nm]) dp[nm] = v;
        }
    }
    printf("DP seconds=%.2f opt_cost=%.17g Rphi=%.17g\n", std::chrono::duration<double>(std::chrono::steady_clock::now()-tdp).count(), dp[NMASK-1], dp[NMASK-1]-target);
    // count optimal and near-optimal orders via backward DP structure
    // tight edge criterion: dp[mask] + cost[mask,j] <= dp[mask|bit] + eps
    double eps = 1e-11;
    std::vector<unsigned __int128> cnt(NMASK, 0);
    cnt[0] = 1;
    for (int mask = 0; mask < NMASK; ++mask) {
        if (cnt[mask] == 0) continue;
        const double* row = cost.data() + (size_t)mask*N;
        uint32_t notmask = ((1u<<N)-1) ^ (uint32_t)mask;
        while (notmask) {
            int j = __builtin_ctz(notmask); notmask &= notmask - 1;
            int nm = mask | (1<<j);
            if (dp[mask] + row[j] <= dp[nm] + eps) cnt[nm] += cnt[mask];
        }
    }
    auto print_u128 = [](unsigned __int128 v) {
        if (v == 0) { printf("0"); return; }
        char buf[64]; int l = 0;
        while (v) { buf[l++] = '0' + (int)(v%10); v/=10; }
        for (int i=l-1;i>=0;i--) putchar(buf[i]);
    };
    printf("OPT_ORDERS_eps1e-11="); print_u128(cnt[NMASK-1]); printf("\n");
    // reconstruct lexicographically smallest optimal order using backward optimal suffix
    // compute backward dp on optimal path? Use dp reverse from full: F[mask]=min cost from mask to full.
    std::vector<double> F(NMASK, 1e300);
    F[NMASK-1] = 0.0;
    for (int mask = NMASK-2; mask >= 0; --mask) {
        const double* row = cost.data() + (size_t)mask*N;
        double best = 1e300;
        uint32_t notmask = ((1u<<N)-1) ^ (uint32_t)mask;
        while (notmask) {
            int j = __builtin_ctz(notmask); notmask &= notmask - 1;
            double v = row[j] + F[mask | (1<<j)];
            if (v < best) best = v;
        }
        F[mask] = best;
    }
    // lex smallest optimal order
    {
        std::vector<int> order; int mask = 0;
        while (mask != NMASK-1) {
            const double* row = cost.data() + (size_t)mask*N;
            int chosen = -1;
            for (int j = 0; j < N; ++j) if (!(mask & (1<<j))) {
                int nm = mask | (1<<j);
                if (std::fabs(dp[mask] + row[j] + F[nm] - dp[NMASK-1]) <= 1e-9) { chosen = j; break; }
            }
            if (chosen < 0) { printf("RECONSTRUCT_FAILED\n"); break; }
            order.push_back(chosen); mask |= 1<<chosen;
        }
        printf("LEX_OPT_ORDER:"); for (int x : order) printf(" %d", x); printf("\n");
        // evaluate its actual cost from table
        double rc = 0; int mk = 0; for (int x : order) { rc += cost[(size_t)mk*N+x]; mk |= 1<<x; }
        printf("LEX_OPT_COST=%.17g Rphi=%.17g\n", rc, rc-target);
    }
    // Count orders within small gaps of optimum: use backward gap DP? Just count tight to eps variants.
    for (double e : {1e-13, 1e-12, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6}) {
        std::vector<unsigned __int128> c2(NMASK, 0); c2[0] = 1;
        for (int mask = 0; mask < NMASK; ++mask) {
            if (c2[mask] == 0) continue;
            const double* row = cost.data() + (size_t)mask*N;
            uint32_t notmask = ((1u<<N)-1) ^ (uint32_t)mask;
            while (notmask) {
                int j = __builtin_ctz(notmask); notmask &= notmask - 1;
                int nm = mask | (1<<j);
                if (dp[mask] + row[j] <= dp[nm] + e) c2[nm] += c2[mask];
            }
        }
        printf("ORDERS_tol=%.0e=", e); print_u128(c2[NMASK-1]); printf("\n");
    }
    // how many distinct dp final values near opt? Check best 10 orders by searching dp paths? skip
    // Save summary of dp values for interesting masks? Save dp array for later inspection
    { std::ofstream f(outdir + "/dp_f64.bin", std::ios::binary); f.write((const char*)dp.data(), dp.size()*sizeof(double)); }
    return 0;
}
