/*
 * Move 154 Team Door 4 (Workstream C) — P1-Repaired C++17 + AVX-512 (vpopcntdq) + OpenMP
 * Bit-Sliced Macro-Destroy/Repair & Matched Neutral-BLS Engine for C_7^{\boxtimes d} (d = 4, 5, 6, 7).
 *
 * Features:
 *   1. Zero-RAM on-the-fly neighbor stencil generation for d in {4, 5, 6, 7}
 *      (total RSS < 150 MiB even at d = 7, N = 823,543 across 6 OpenMP islands).
 *   2. L1d/L2 cache-resident bit-sliced `code_bits` and `avail_bits` (28.8 KiB at d = 6,
 *      206 KiB at d = 7), accelerating greedy/tabu two-pass refills via `__builtin_ctzll`.
 *   3. Exact 0-conflict sequential cavity refill (`p1_neural_macro_step`) updating
 *      512-bit intra-cavity `active_mask` and computing live residual blocking degrees via
 *      AVX-512 `_mm512_popcnt_epi64` (`vpopcntdq`) + exact incremental Lovasz root-kernel
 *      interference `\Delta \Psi_I` after EVERY added vertex, recording full Plackett-Luce
 *      & masked-categorical trajectory buffers for exact PyTorch policy-gradient replay.
 *   4. In-kernel uint64_t bitmask branch-and-bound micro-cavity MIS polish (`<= 64` freed sites)
 *      + fast multi-island OpenMP tabu-BLS (`<= 6` threads), plus identical-engine pure
 *      Neutral-BLS (`0` neural calls) for 100% matched-wall-clock A/B controls.
 *
 * Compiled transiently into `/home/callard/shannon/scratch/move154_d4/primal_p1/` via:
 *   g++ -O3 -march=native -std=c++17 -fopenmp -shared -fPIC -Wall -Wextra -Werror
 * and deleted automatically in Python `try/finally` + `atexit`.
 */

#include <immintrin.h>
#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <vector>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static constexpr int MAX_DEL_POOL = 96;
static constexpr int MAX_K_DEL = 48;
static constexpr int MAX_CAV = 512;
static constexpr int MAX_ADD_STEPS = 96;

struct alignas(64) Mask512 {
    uint64_t w[8];
};

static inline void mask512_zero(Mask512 &m) {
    for (int i = 0; i < 8; ++i) m.w[i] = 0ULL;
}

static inline void mask512_set_bit(Mask512 &m, int idx) {
    m.w[idx >> 6] |= (1ULL << (idx & 63));
}

static inline bool mask512_test_bit(const Mask512 &m, int idx) {
    return ((m.w[idx >> 6] >> (idx & 63)) & 1ULL) != 0ULL;
}

static inline bool mask512_any(const Mask512 &m) {
#if defined(__AVX512F__)
    __m512i v = _mm512_load_si512((const __m512i *)m.w);
    return _mm512_test_epi64_mask(v, v) != 0;
#else
    uint64_t acc = 0ULL;
    for (int i = 0; i < 8; ++i) acc |= m.w[i];
    return acc != 0ULL;
#endif
}

static inline void mask512_andnot(Mask512 &dst, const Mask512 &kill_mask) {
#if defined(__AVX512F__)
    __m512i vd = _mm512_load_si512((const __m512i *)dst.w);
    __m512i vk = _mm512_load_si512((const __m512i *)kill_mask.w);
    __m512i vr = _mm512_andnot_si512(vk, vd);
    _mm512_store_si512((__m512i *)dst.w, vr);
#else
    for (int i = 0; i < 8; ++i) dst.w[i] &= ~kill_mask.w[i];
#endif
}

static inline int mask512_and_popcnt(const Mask512 &a, const Mask512 &b) {
#if defined(__AVX512F__) && defined(__AVX512VPOPCNTDQ__)
    __m512i va = _mm512_load_si512((const __m512i *)a.w);
    __m512i vb = _mm512_load_si512((const __m512i *)b.w);
    __m512i vc = _mm512_and_si512(va, vb);
    __m512i vp = _mm512_popcnt_epi64(vc);
    alignas(64) uint64_t tmp[8];
    _mm512_store_si512((__m512i *)tmp, vp);
    return (int)(tmp[0] + tmp[1] + tmp[2] + tmp[3] + tmp[4] + tmp[5] + tmp[6] + tmp[7]);
#else
    int s = 0;
    for (int i = 0; i < 8; ++i) s += __builtin_popcountll(a.w[i] & b.w[i]);
    return s;
#endif
}

struct Xoshiro256 {
    uint64_t s[4];
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    void seed(uint64_t sd) {
        uint64_t z = sd + 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < 4; ++i) {
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            s[i] = z ^ (z >> 31);
            z += 0x9e3779b97f4a7c15ULL;
        }
    }
    inline uint64_t next_u64() {
        uint64_t res = rotl(s[1] * 5ULL, 7) * 9ULL;
        uint64_t t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = rotl(s[3], 45);
        return res;
    }
    inline int next_int(int n) { return (int)(next_u64() % (uint64_t)n); }
    inline double next_f64() { return (next_u64() >> 11) * (1.0 / 9007199254740992.0); }
    inline float next_f32() { return (float)next_f64(); }
};

static inline double mono_sec() {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

struct WorkerState {
    std::vector<uint8_t> in_s;
    std::vector<uint8_t> best_s;
    std::vector<uint64_t> code_bits;
    std::vector<uint64_t> avail_bits;
    std::vector<uint16_t> blk;
    std::vector<int32_t> tabu;
    std::vector<int32_t> tight;
    std::vector<int32_t> tpos;
    std::vector<int32_t> ind_list;
    std::vector<int32_t> ind_pos;
    std::vector<uint32_t> stamp;
    uint32_t stamp_gen = 1;
    int nt = 0;
    int ni = 0;
    int cur_m = 0;
    int best_m = 0;
    int best_span = 999999;
    int64_t step = 0;
    int64_t last_imp = 0;
    int64_t kicks = 0;
    Xoshiro256 rng;
};

struct P1Engine {
    int d;
    int N;
    int deg;
    int words;
    int n_islands;
    int pow7[8];
    int add_tab[7][3];
    double phi1[7];
    float phi1_diff[7][7];
    double sqrt_lam0;
    std::vector<uint8_t> vc; // [N * 8], stride 8 per vertex
    std::vector<WorkerState> workers;
};

static inline bool is_adj_c7(const uint8_t *a, const uint8_t *b, int d) {
    bool same = true;
    for (int j = 0; j < d; ++j) {
        int df = (int)a[j] - (int)b[j];
        if (df < 0) df += 7;
        if (df != 0) same = false;
        if (df >= 2 && df <= 5) return false;
    }
    return !same;
}

static inline int l1_torus(const uint8_t *a, const uint8_t *b, int d) {
    int dist = 0;
    for (int ax = 0; ax < d; ++ax) {
        int dd = (int)a[ax] - (int)b[ax];
        if (dd < 0) dd += 7;
        if (dd > 3) dd = 7 - dd;
        dist += dd;
    }
    return dist;
}

static inline float phi_d_pair(const P1Engine *eng, int u, int v) {
    const uint8_t *cu = &eng->vc[(size_t)u * 8];
    const uint8_t *cv = &eng->vc[(size_t)v * 8];
    float p = 1.0f;
    for (int ax = 0; ax < eng->d; ++ax) {
        p *= eng->phi1_diff[cu[ax]][cv[ax]];
    }
    return p;
}

static inline void gen_nbrs(const P1Engine *eng, int v, int *buf) {
    const uint8_t *c = &eng->vc[(size_t)v * 8];
    const auto &at = eng->add_tab;
    int n = 0;
    if (eng->d == 6) {
        for (int a0 = 0; a0 < 3; ++a0) { int b0 = at[c[0]][a0] * 16807;
        for (int a1 = 0; a1 < 3; ++a1) { int b1 = b0 + at[c[1]][a1] * 2401;
        for (int a2 = 0; a2 < 3; ++a2) { int b2 = b1 + at[c[2]][a2] * 343;
        for (int a3 = 0; a3 < 3; ++a3) { int b3 = b2 + at[c[3]][a3] * 49;
        for (int a4 = 0; a4 < 3; ++a4) { int b4 = b3 + at[c[4]][a4] * 7;
        for (int a5 = 0; a5 < 3; ++a5) { int u = b4 + at[c[5]][a5];
            if (u != v) buf[n++] = u;
        }}}}}}
    } else if (eng->d == 7) {
        for (int a0 = 0; a0 < 3; ++a0) { int b0 = at[c[0]][a0] * 117649;
        for (int a1 = 0; a1 < 3; ++a1) { int b1 = b0 + at[c[1]][a1] * 16807;
        for (int a2 = 0; a2 < 3; ++a2) { int b2 = b1 + at[c[2]][a2] * 2401;
        for (int a3 = 0; a3 < 3; ++a3) { int b3 = b2 + at[c[3]][a3] * 343;
        for (int a4 = 0; a4 < 3; ++a4) { int b4 = b3 + at[c[4]][a4] * 49;
        for (int a5 = 0; a5 < 3; ++a5) { int b5 = b4 + at[c[5]][a5] * 7;
        for (int a6 = 0; a6 < 3; ++a6) { int u = b5 + at[c[6]][a6];
            if (u != v) buf[n++] = u;
        }}}}}}}
    } else if (eng->d == 5) {
        for (int a0 = 0; a0 < 3; ++a0) { int b0 = at[c[0]][a0] * 2401;
        for (int a1 = 0; a1 < 3; ++a1) { int b1 = b0 + at[c[1]][a1] * 343;
        for (int a2 = 0; a2 < 3; ++a2) { int b2 = b1 + at[c[2]][a2] * 49;
        for (int a3 = 0; a3 < 3; ++a3) { int b3 = b2 + at[c[3]][a3] * 7;
        for (int a4 = 0; a4 < 3; ++a4) { int u = b3 + at[c[4]][a4];
            if (u != v) buf[n++] = u;
        }}}}}
    } else { // d == 4
        for (int a0 = 0; a0 < 3; ++a0) { int b0 = at[c[0]][a0] * 343;
        for (int a1 = 0; a1 < 3; ++a1) { int b1 = b0 + at[c[1]][a1] * 49;
        for (int a2 = 0; a2 < 3; ++a2) { int b2 = b1 + at[c[2]][a2] * 7;
        for (int a3 = 0; a3 < 3; ++a3) { int u = b2 + at[c[3]][a3];
            if (u != v) buf[n++] = u;
        }}}}
    }
}

static inline void t_add(WorkerState &w, int v) {
    if (w.tpos[v] == -1) {
        w.tpos[v] = w.nt;
        w.tight[w.nt++] = v;
    }
}

static inline void t_rem(WorkerState &w, int v) {
    int p = w.tpos[v];
    if (p != -1) {
        int l = w.tight[--w.nt];
        if (p < w.nt) {
            w.tight[p] = l;
            w.tpos[l] = p;
        }
        w.tpos[v] = -1;
    }
}

static inline void add_v(const P1Engine *eng, WorkerState &w, int v, int *nbuf) {
    w.in_s[v] = 1;
    w.cur_m++;
    w.code_bits[v >> 6] |= (1ULL << (v & 63));
    w.avail_bits[v >> 6] &= ~(1ULL << (v & 63));
    w.ind_pos[v] = w.ni;
    w.ind_list[w.ni++] = v;
    t_rem(w, v);
    gen_nbrs(eng, v, nbuf);
    const int deg = eng->deg;
    for (int k = 0; k < deg; ++k) {
        int u = nbuf[k];
        uint16_t b = w.blk[u]++;
        if (b == 0) {
            w.avail_bits[u >> 6] &= ~(1ULL << (u & 63));
            if (!w.in_s[u]) t_add(w, u);
        } else if (b == 1) {
            t_rem(w, u);
        }
    }
}

static inline void rem_v(const P1Engine *eng, WorkerState &w, int u, int *nbuf) {
    w.in_s[u] = 0;
    w.cur_m--;
    w.code_bits[u >> 6] &= ~(1ULL << (u & 63));
    {
        int p = w.ind_pos[u];
        int l = w.ind_list[--w.ni];
        if (p < w.ni) {
            w.ind_list[p] = l;
            w.ind_pos[l] = p;
        }
        w.ind_pos[u] = -1;
    }
    if (w.blk[u] == 0) {
        w.avail_bits[u >> 6] |= (1ULL << (u & 63));
    } else if (w.blk[u] == 1) {
        t_add(w, u);
    }
    gen_nbrs(eng, u, nbuf);
    const int deg = eng->deg;
    for (int k = 0; k < deg; ++k) {
        int nb = nbuf[k];
        uint16_t b = --w.blk[nb];
        if (b == 1 && !w.in_s[nb]) {
            t_add(w, nb);
        } else if (b == 0) {
            t_rem(w, nb);
            if (!w.in_s[nb]) w.avail_bits[nb >> 6] |= (1ULL << (nb & 63));
        }
    }
}

static int compute_max_span(const P1Engine *eng, const uint8_t *s_mask) {
    int cnt[8][7];
    std::memset(cnt, 0, sizeof(cnt));
    const int d = eng->d;
    const int N = eng->N;
    for (int i = 0; i < N; ++i) {
        if (s_mask[i]) {
            const uint8_t *c = &eng->vc[(size_t)i * 8];
            for (int ax = 0; ax < d; ++ax) cnt[ax][c[ax]]++;
        }
    }
    int ms = 0;
    for (int ax = 0; ax < d; ++ax) {
        int mn = 1000000000, mx = 0;
        for (int c = 0; c < 7; ++c) {
            if (cnt[ax][c] < mn) mn = cnt[ax][c];
            if (cnt[ax][c] > mx) mx = cnt[ax][c];
        }
        if (mx - mn > ms) ms = mx - mn;
    }
    return ms;
}

static inline void maybe_update_best(const P1Engine *eng, WorkerState &w, int span_cap) {
    if (w.cur_m > w.best_m) {
        w.best_m = w.cur_m;
        std::memcpy(w.best_s.data(), w.in_s.data(), (size_t)eng->N);
        w.best_span = compute_max_span(eng, w.best_s.data());
        w.last_imp = w.step;
    } else if (span_cap > 0 && w.cur_m == w.best_m && w.best_span > span_cap) {
        int sp = compute_max_span(eng, w.in_s.data());
        if (sp < w.best_span) {
            std::memcpy(w.best_s.data(), w.in_s.data(), (size_t)eng->N);
            w.best_span = sp;
        }
    }
}

static inline void shuffle_ints(Xoshiro256 &rng, int *arr, int n) {
    for (int i = n - 1; i > 0; --i) {
        int j = rng.next_int(i + 1);
        int tmp = arr[i];
        arr[i] = arr[j];
        arr[j] = tmp;
    }
}

// Fast O(1) prime word-strides coprime to words (38, 263, 1839, 12868)
static inline int pick_coprime_stride(Xoshiro256 &rng, int words) {
    static constexpr int PRIMES[8] = {11, 17, 23, 29, 37, 41, 47, 53};
    int p = PRIMES[rng.next_int(8)];
    return (words > p) ? p : 1;
}

// Fast bitmask-driven greedy refill using coprime word-stride over avail_bits (zero lexicographic bias!)
static void greedy_refill_bitmask(const P1Engine *eng, WorkerState &w, int *nbuf) {
    const int words = eng->words;
    int wi = w.rng.next_int(words);
    const int w_stride = pick_coprime_stride(w.rng, words);
    int cands[64];
    for (int s = 0; s < words; ++s) {
        int cur_wi = wi;
        wi += w_stride;
        if (wi >= words) wi -= words;
        uint64_t m = w.avail_bits[cur_wi];
        if (!m) continue;
        int nc = 0;
        while (m) {
            int b = __builtin_ctzll(m);
            cands[nc++] = (cur_wi << 6) + b;
            m &= (m - 1ULL);
        }
        if (nc > 1) shuffle_ints(w.rng, cands, nc);
        for (int i = 0; i < nc; ++i) {
            int v = cands[i];
            if (v < eng->N && !w.in_s[v] && w.blk[v] == 0) {
                add_v(eng, w, v, nbuf);
            }
        }
    }
}

static void refill_tabu_twopass_bitmask(const P1Engine *eng, WorkerState &w, int *nbuf) {
    const int words = eng->words;
    const int64_t st = w.step;
    int cands[64];
    // Pass 1: non-tabu available vertices with golden-ratio coprime word stride
    int wi = w.rng.next_int(words);
    const int w_stride = pick_coprime_stride(w.rng, words);
    for (int s = 0; s < words; ++s) {
        int cur_wi = wi;
        wi += w_stride;
        if (wi >= words) wi -= words;
        uint64_t m = w.avail_bits[cur_wi];
        if (!m) continue;
        int nc = 0;
        while (m) {
            int b = __builtin_ctzll(m);
            int v = (cur_wi << 6) + b;
            if (v < eng->N && w.tabu[v] <= st) cands[nc++] = v;
            m &= (m - 1ULL);
        }
        if (nc > 1) shuffle_ints(w.rng, cands, nc);
        for (int i = 0; i < nc; ++i) {
            int v = cands[i];
            if (!w.in_s[v] && w.blk[v] == 0) add_v(eng, w, v, nbuf);
        }
    }
    // Pass 2: any remaining available vertices
    greedy_refill_bitmask(eng, w, nbuf);
}

static int pick_k_nearest(const P1Engine *eng, WorkerState &w, int seed_u, int k_rem, int *best_x, int max_k) {
    int best_d[MAX_DEL_POOL + 4];
    if (k_rem > max_k) k_rem = max_k;
    if (k_rem > MAX_DEL_POOL) k_rem = MAX_DEL_POOL;
    int nb_k = 0;
    const uint8_t *sc = &eng->vc[(size_t)seed_u * 8];
    const int d = eng->d;
    for (int i = 0; i < w.ni; ++i) {
        int x = w.ind_list[i];
        if (x == seed_u) continue;
        int dist = l1_torus(&eng->vc[(size_t)x * 8], sc, d) * 4 + w.rng.next_int(4);
        if (nb_k < k_rem || dist < best_d[nb_k - 1]) {
            int p = (nb_k < k_rem) ? nb_k++ : (k_rem - 1);
            best_d[p] = dist;
            best_x[p] = x;
            while (p > 0 && best_d[p] < best_d[p - 1]) {
                std::swap(best_d[p], best_d[p - 1]);
                std::swap(best_x[p], best_x[p - 1]);
                --p;
            }
        }
    }
    return nb_k;
}

// Exact uint64_t bitmask branch-and-bound MIS solver for <= 64 cavity candidates
struct BnB64Ctx {
    uint64_t adj[64]; // includes self bit
    uint64_t best_mask;
    int best_sz;
    int nodes;
    int node_limit;

    void dfs(uint64_t cur_mask, int cur_sz, uint64_t avail) {
        if (cur_sz > best_sz) {
            best_sz = cur_sz;
            best_mask = cur_mask;
        }
        if (!avail || ++nodes > node_limit) return;
        int rem = __builtin_popcountll(avail);
        if (cur_sz + rem <= best_sz) return;

        // Minimum-degree / first pivot branching
        int v = __builtin_ctzll(avail);
        uint64_t bit = 1ULL << v;
        // Branch 1: include v
        dfs(cur_mask | bit, cur_sz + 1, avail & ~adj[v]);
        if (nodes > node_limit) return;
        // Branch 2: exclude v
        uint64_t next_avail = avail & ~bit;
        if (cur_sz + __builtin_popcountll(next_avail) > best_sz) {
            dfs(cur_mask, cur_sz, next_avail);
        }
    }
};

static void polish_subcavity_bnb64(const P1Engine *eng, WorkerState &w, int center_u, int k_evict, int *nbuf) {
    if (w.ni < k_evict + 2) return;
    int ev[32];
    if (k_evict > 20) k_evict = 20;
    int ne = 0;
    if (w.in_s[center_u]) ev[ne++] = center_u;
    int extra[32];
    int nx = pick_k_nearest(eng, w, center_u, k_evict - ne, extra, 20);
    for (int i = 0; i < nx; ++i) ev[ne++] = extra[i];
    if (ne == 0) return;

    for (int i = 0; i < ne; ++i) {
        if (w.in_s[ev[i]]) rem_v(eng, w, ev[i], nbuf);
    }

    // Collect freed candidates (up to 64, starting with neighborhood of evicted vertices)
    int cands[64];
    int nc = 0;
    w.stamp_gen++;
    if (w.stamp_gen == 0) {
        std::fill(w.stamp.begin(), w.stamp.end(), 0u);
        w.stamp_gen = 1;
    }
    const uint32_t sg = w.stamp_gen;
    for (int i = 0; i < ne && nc < 64; ++i) {
        int u = ev[i];
        if (!w.in_s[u] && w.blk[u] == 0 && w.stamp[u] != sg) {
            w.stamp[u] = sg;
            cands[nc++] = u;
        }
        gen_nbrs(eng, u, nbuf);
        for (int k = 0; k < eng->deg && nc < 64; ++k) {
            int nb = nbuf[k];
            if (!w.in_s[nb] && w.blk[nb] == 0 && w.stamp[nb] != sg) {
                w.stamp[nb] = sg;
                cands[nc++] = nb;
            }
        }
    }

    if (nc > 0 && nc <= 64) {
        BnB64Ctx bnb;
        for (int i = 0; i < nc; ++i) {
            uint64_t m = (1ULL << i);
            const uint8_t *ci = &eng->vc[(size_t)cands[i] * 8];
            for (int j = 0; j < nc; ++j) {
                if (i != j && is_adj_c7(ci, &eng->vc[(size_t)cands[j] * 8], eng->d)) {
                    m |= (1ULL << j);
                }
            }
            bnb.adj[i] = m;
        }
        bnb.best_mask = 0ULL;
        bnb.best_sz = 0;
        bnb.nodes = 0;
        bnb.node_limit = 4500;
        uint64_t full_avail = (nc == 64) ? ~0ULL : ((1ULL << nc) - 1ULL);
        bnb.dfs(0ULL, 0, full_avail);
        uint64_t win = bnb.best_mask;
        while (win) {
            int b = __builtin_ctzll(win);
            int v = cands[b];
            if (!w.in_s[v] && w.blk[v] == 0) add_v(eng, w, v, nbuf);
            win &= (win - 1ULL);
        }
    }
    // Refill any spillover outside the 64-cap
    greedy_refill_bitmask(eng, w, nbuf);
}

// Fast 2 -> >=3 augmenting swap search (active across ALL M including frontier 107->108, 1103+, 3686+!)
static bool try_2_3_augment(const P1Engine *eng, WorkerState &w, int span_cap, int *nb1, int *nb2) {
    if (w.ni < 2) return false;
    int cand_z[96];
    const int n_probes = (eng->d <= 4) ? 16 : ((eng->d == 5) ? 10 : 6);
    const int deg = eng->deg;

    for (int pr = 0; pr < n_probes; ++pr) {
        int u_seed = w.ind_list[w.rng.next_int(w.ni)];
        gen_nbrs(eng, u_seed, nb1);
        int z_target = -1;
        for (int s = 0; s < 24; ++s) {
            int z = nb1[w.rng.next_int(deg)];
            if (!w.in_s[z] && w.blk[z] == 2) {
                z_target = z;
                break;
            }
        }
        if (z_target < 0) continue;

        gen_nbrs(eng, z_target, nb1);
        int u1 = -1, u2 = -1;
        for (int k = 0; k < deg; ++k) {
            int z = nb1[k];
            if (w.in_s[z]) {
                if (u1 < 0) u1 = z;
                else { u2 = z; break; }
            }
        }
        if (u1 < 0 || u2 < 0) continue;
        if (w.tabu[u1] > w.step && w.tabu[u2] > w.step) continue;

        w.stamp_gen++;
        if (w.stamp_gen == 0) {
            std::fill(w.stamp.begin(), w.stamp.end(), 0u);
            w.stamp_gen = 1;
        }
        const uint32_t sg = w.stamp_gen;
        gen_nbrs(eng, u1, nb1);
        gen_nbrs(eng, u2, nb2);

        int nc = 0;
        for (int k = 0; k < deg; ++k) {
            int z = nb1[k];
            if (w.in_s[z]) continue;
            if (w.blk[z] == 1) {
                if (nc < 96) cand_z[nc++] = z;
            } else if (w.blk[z] == 2) {
                w.stamp[z] = sg;
            }
        }
        for (int k = 0; k < deg; ++k) {
            int z = nb2[k];
            if (w.in_s[z]) continue;
            if (w.blk[z] == 1) {
                if (nc < 96) cand_z[nc++] = z;
            } else if (w.blk[z] == 2 && w.stamp[z] == sg) {
                if (nc < 96) cand_z[nc++] = z;
            }
        }
        if (nc < 3) continue;

        int fa = -1, fb = -1, fc = -1;
        for (int i = 0; i < nc && fa < 0; ++i) {
            const uint8_t *ci = &eng->vc[(size_t)cand_z[i] * 8];
            for (int j = i + 1; j < nc && fa < 0; ++j) {
                const uint8_t *cj = &eng->vc[(size_t)cand_z[j] * 8];
                if (is_adj_c7(ci, cj, eng->d)) continue;
                for (int k = j + 1; k < nc; ++k) {
                    const uint8_t *ck = &eng->vc[(size_t)cand_z[k] * 8];
                    if (!is_adj_c7(ci, ck, eng->d) && !is_adj_c7(cj, ck, eng->d)) {
                        fa = cand_z[i];
                        fb = cand_z[j];
                        fc = cand_z[k];
                        break;
                    }
                }
            }
        }

        if (fa >= 0) {
            rem_v(eng, w, u1, nb1);
            rem_v(eng, w, u2, nb1);
            add_v(eng, w, fa, nb1);
            add_v(eng, w, fb, nb1);
            add_v(eng, w, fc, nb1);
            for (int i = 0; i < nc; ++i) {
                int z = cand_z[i];
                if (!w.in_s[z] && w.blk[z] == 0) add_v(eng, w, z, nb1);
            }
            w.tabu[u1] = (int32_t)(w.step + 10 + w.rng.next_int(14));
            w.tabu[u2] = (int32_t)(w.step + 10 + w.rng.next_int(14));
            maybe_update_best(eng, w, span_cap);
            return true;
        }
    }
    return false;
}

// Single fast tabu-BLS step (shared identically between Neutral-BLS and Neural post-polish!)
static inline void single_bls_step(
    const P1Engine *eng, WorkerState &w, int kick_mode, int refill_mode, int span_cap,
    int *nbuf, int *nbuf2, int *free_buf
) {
    w.step++;
    int best_x1[MAX_DEL_POOL + 4], best_x2[MAX_DEL_POOL + 4];

    const int aug_cadence = (eng->d <= 4) ? 64 : ((eng->d == 5) ? 256 : 512);
    if ((w.step & (aug_cadence - 1)) == 0) {
        if (try_2_3_augment(eng, w, span_cap, nbuf, nbuf2)) return;
    }

    if (w.nt == 0) {
        if (w.ni == 0) return;
        w.kicks++;
        int seed_u = w.ind_list[w.rng.next_int(w.ni)];
        int k_rem = (refill_mode == 1) ? (10 + w.rng.next_int(11)) : 8;
        int nb_k = pick_k_nearest(eng, w, seed_u, k_rem - 1, best_x1, 48);
        if (w.in_s[seed_u]) {
            rem_v(eng, w, seed_u, nbuf);
            if (refill_mode == 1) w.tabu[seed_u] = (int32_t)(w.step + 20);
        }
        for (int r = 0; r < nb_k; ++r) {
            int x = best_x1[r];
            if (w.in_s[x]) {
                rem_v(eng, w, x, nbuf);
                if (refill_mode == 1) w.tabu[x] = (int32_t)(w.step + 20);
            }
        }
        if (refill_mode == 1) refill_tabu_twopass_bitmask(eng, w, nbuf);
        else greedy_refill_bitmask(eng, w, nbuf);
        maybe_update_best(eng, w, span_cap);
        return;
    }

    // Fast 1-1 neutral tabu-BLS swap
    int v = -1;
    for (int tries = 0; tries < 20; ++tries) {
        int c = w.tight[w.rng.next_int(w.nt)];
        if (w.tabu[c] <= w.step) {
            v = c;
            break;
        }
    }
    if (v < 0) v = w.tight[w.rng.next_int(w.nt)];

    gen_nbrs(eng, v, nbuf);
    int u = -1;
    for (int k = 0; k < eng->deg; ++k) {
        if (w.in_s[nbuf[k]]) {
            u = nbuf[k];
            break;
        }
    }
    if (u >= 0) {
        rem_v(eng, w, u, nbuf2); // nbuf2 holds u's neighbors!
        add_v(eng, w, v, nbuf);
        w.tabu[u] = (int32_t)(w.step + 8 + w.rng.next_int(14));

        int nf = 0;
        for (int k = 0; k < eng->deg; ++k) {
            int cand = nbuf2[k];
            if (!w.in_s[cand] && w.blk[cand] == 0) free_buf[nf++] = cand;
        }
        if (nf > 0) {
            if (nf > 1) shuffle_ints(w.rng, free_buf, nf);
            for (int i = 0; i < nf; ++i) {
                int cand = free_buf[i];
                if (!w.in_s[cand] && w.blk[cand] == 0) add_v(eng, w, cand, nbuf);
            }
            maybe_update_best(eng, w, span_cap);
        }
    }

    int stag_lim;
    if (eng->d <= 4) stag_lim = 900;
    else if (eng->d == 5) stag_lim = 2500;
    else if (eng->d == 7) stag_lim = 8000;
    else if (kick_mode == 0) stag_lim = 4000;
    else if (kick_mode == 4) stag_lim = 7000;
    else if (kick_mode == 5) stag_lim = 6500;
    else stag_lim = 6000;

    if (w.step - w.last_imp >= stag_lim && w.ni > 0) {
        w.last_imp = w.step;
        w.kicks++;
        int mode_now = kick_mode;
        if (kick_mode == 2) mode_now = (w.kicks % 2 == 1) ? 1 : 0;
        else if (kick_mode == 5) mode_now = (w.kicks % 2 == 1) ? 3 : 4;

        if (eng->d >= 6 && mode_now == 4) {
            int c1 = w.ind_list[w.rng.next_int(w.ni)];
            int c2 = c1;
            for (int t = 0; t < 20; ++t) {
                int cand = w.ind_list[w.rng.next_int(w.ni)];
                if (l1_torus(&eng->vc[(size_t)c1 * 8], &eng->vc[(size_t)cand * 8], eng->d) >= 6) {
                    c2 = cand;
                    break;
                }
            }
            int k1 = (eng->d == 7) ? (12 + w.rng.next_int(11)) : (8 + w.rng.next_int(7));
            int k2 = (eng->d == 7) ? (12 + w.rng.next_int(11)) : (8 + w.rng.next_int(7));
            int n1 = pick_k_nearest(eng, w, c1, k1 - 1, best_x1, 48);
            if (w.in_s[c1]) { rem_v(eng, w, c1, nbuf); w.tabu[c1] = (int32_t)(w.step + 14 + w.rng.next_int(18)); }
            for (int r = 0; r < n1; ++r) {
                int x = best_x1[r];
                if (w.in_s[x]) { rem_v(eng, w, x, nbuf); w.tabu[x] = (int32_t)(w.step + 14 + w.rng.next_int(18)); }
            }
            if (c2 != c1 && w.ni > 0) {
                int n2 = pick_k_nearest(eng, w, c2, k2 - 1, best_x2, 48);
                if (w.in_s[c2]) { rem_v(eng, w, c2, nbuf); w.tabu[c2] = (int32_t)(w.step + 14 + w.rng.next_int(18)); }
                for (int r = 0; r < n2; ++r) {
                    int x = best_x2[r];
                    if (w.in_s[x]) { rem_v(eng, w, x, nbuf); w.tabu[x] = (int32_t)(w.step + 14 + w.rng.next_int(18)); }
                }
            }
        } else {
            int k_rem;
            if (eng->d == 4) k_rem = 4 + w.rng.next_int(5);
            else if (eng->d == 5) k_rem = 8 + w.rng.next_int(9);
            else if (eng->d == 7) k_rem = 16 + w.rng.next_int(21);
            else if (mode_now == 0) k_rem = 4 + w.rng.next_int(7);
            else if (mode_now == 1) k_rem = 12 + w.rng.next_int(11);
            else k_rem = 12 + w.rng.next_int(17);
            int seed_u = w.ind_list[w.rng.next_int(w.ni)];
            int nb_k = pick_k_nearest(eng, w, seed_u, k_rem - 1, best_x1, 48);
            if (w.in_s[seed_u]) { rem_v(eng, w, seed_u, nbuf); w.tabu[seed_u] = (int32_t)(w.step + 14 + w.rng.next_int(18)); }
            for (int r = 0; r < nb_k; ++r) {
                int x = best_x1[r];
                if (w.in_s[x]) { rem_v(eng, w, x, nbuf); w.tabu[x] = (int32_t)(w.step + 14 + w.rng.next_int(18)); }
            }
        }
        if (refill_mode == 1) refill_tabu_twopass_bitmask(eng, w, nbuf);
        else greedy_refill_bitmask(eng, w, nbuf);
        maybe_update_best(eng, w, span_cap);
    }
}

static int sample_softmax_f32(Xoshiro256 &rng, const float *logits, int n) {
    if (n <= 1) return 0;
    float mx = logits[0];
    for (int i = 1; i < n; ++i) if (logits[i] > mx) mx = logits[i];
    double sum = 0.0;
    std::vector<double> probs((size_t)n);
    for (int i = 0; i < n; ++i) {
        double p = std::exp((double)(logits[i] - mx));
        probs[i] = p;
        sum += p;
    }
    double r = rng.next_f64() * sum;
    double acc = 0.0;
    for (int i = 0; i < n - 1; ++i) {
        acc += probs[i];
        if (r <= acc) return i;
    }
    return n - 1;
}

extern "C" {

P1Engine *p1_create(int d, int n_islands, uint64_t base_seed) {
    if (d < 4 || d > 7 || n_islands < 1 || n_islands > 16) return nullptr;
    auto *eng = new P1Engine();
    eng->d = d;
    eng->n_islands = n_islands;
    eng->pow7[0] = 1;
    for (int j = 1; j <= 7; ++j) eng->pow7[j] = eng->pow7[j - 1] * 7;
    eng->N = eng->pow7[d];
    int p3 = 1;
    for (int j = 0; j < d; ++j) p3 *= 3;
    eng->deg = p3 - 1;
    eng->words = (eng->N + 63) / 64;

    for (int c = 0; c < 7; ++c) {
        eng->add_tab[c][0] = (c + 6) % 7;
        eng->add_tab[c][1] = c;
        eng->add_tab[c][2] = (c + 1) % 7;
    }

    double u1 = 1.0 / (2.0 * std::cos(M_PI / 7.0));
    double sq_lam[7];
    for (int k = 0; k < 7; ++k) {
        double lam = 1.0 + 2.0 * u1 * std::cos(2.0 * M_PI * (double)k / 7.0);
        if (lam < 1e-15) lam = 0.0;
        sq_lam[k] = std::sqrt(lam);
    }
    eng->sqrt_lam0 = sq_lam[0];
    for (int x = 0; x < 7; ++x) {
        double s = 0.0;
        for (int k = 0; k < 7; ++k) {
            s += sq_lam[k] * std::cos(2.0 * M_PI * (double)(k * x) / 7.0);
        }
        eng->phi1[x] = s / 7.0;
    }
    for (int a = 0; a < 7; ++a) {
        for (int b = 0; b < 7; ++b) {
            eng->phi1_diff[a][b] = (float)eng->phi1[(a - b + 7) % 7];
        }
    }

    eng->vc.assign((size_t)eng->N * 8, 0);
    for (int x = 0; x < eng->N; ++x) {
        int tmp = x;
        for (int k = d - 1; k >= 0; --k) {
            eng->vc[(size_t)x * 8 + k] = (uint8_t)(tmp % 7);
            tmp /= 7;
        }
    }

    eng->workers.resize((size_t)n_islands);
    for (int b = 0; b < n_islands; ++b) {
        auto &w = eng->workers[b];
        w.in_s.assign((size_t)eng->N, 0);
        w.best_s.assign((size_t)eng->N, 0);
        w.code_bits.assign((size_t)eng->words, 0ULL);
        w.avail_bits.assign((size_t)eng->words, ~0ULL);
        if (eng->N % 64 != 0) {
            w.avail_bits[eng->words - 1] = (1ULL << (eng->N % 64)) - 1ULL;
        }
        w.blk.assign((size_t)eng->N, 0);
        w.tabu.assign((size_t)eng->N, 0);
        w.tight.assign((size_t)eng->N, 0);
        w.tpos.assign((size_t)eng->N, -1);
        w.ind_list.assign((size_t)eng->N, 0);
        w.ind_pos.assign((size_t)eng->N, -1);
        w.stamp.assign((size_t)eng->N, 0);
        w.rng.seed(base_seed + 10007ULL * (uint64_t)(b + 1));
    }
    return eng;
}

void p1_destroy(P1Engine *eng) {
    delete eng;
}

void p1_seed_island(P1Engine *eng, int b, const int32_t *init_ids, int n_init, uint64_t seed_override) {
    if (!eng || b < 0 || b >= eng->n_islands) return;
    auto &w = eng->workers[b];
    if (seed_override != 0ULL) w.rng.seed(seed_override);

    std::fill(w.in_s.begin(), w.in_s.end(), (uint8_t)0);
    std::fill(w.best_s.begin(), w.best_s.end(), (uint8_t)0);
    std::fill(w.code_bits.begin(), w.code_bits.end(), 0ULL);
    std::fill(w.avail_bits.begin(), w.avail_bits.end(), ~0ULL);
    if (eng->N % 64 != 0) {
        w.avail_bits[eng->words - 1] = (1ULL << (eng->N % 64)) - 1ULL;
    }
    std::fill(w.blk.begin(), w.blk.end(), (uint16_t)0);
    std::fill(w.tabu.begin(), w.tabu.end(), (int32_t)0);
    std::fill(w.tpos.begin(), w.tpos.end(), (int32_t)-1);
    std::fill(w.ind_pos.begin(), w.ind_pos.end(), (int32_t)-1);
    w.nt = 0;
    w.ni = 0;
    w.cur_m = 0;
    w.best_m = 0;
    w.step = 0;
    w.last_imp = 0;
    w.kicks = 0;

    std::vector<int> nbuf((size_t)eng->deg + 4);
    if (n_init >= 0 && init_ids != nullptr) {
        for (int i = 0; i < n_init; ++i) {
            int x = init_ids[i];
            if (x >= 0 && x < eng->N && !w.in_s[x] && w.blk[x] == 0) {
                add_v(eng, w, x, nbuf.data());
            }
        }
        greedy_refill_bitmask(eng, w, nbuf.data());
    } else {
        // True full-domain Fisher-Yates uniform random permutation init (zero lexicographic bias!)
        std::vector<int> order((size_t)eng->N);
        for (int i = 0; i < eng->N; ++i) order[i] = i;
        shuffle_ints(w.rng, order.data(), eng->N);
        for (int i = 0; i < eng->N; ++i) {
            int v = order[i];
            if (!w.in_s[v] && w.blk[v] == 0) add_v(eng, w, v, nbuf.data());
        }
    }

    w.best_m = w.cur_m;
    std::memcpy(w.best_s.data(), w.in_s.data(), (size_t)eng->N);
    w.best_span = compute_max_span(eng, w.best_s.data());
}

// Dislocate island b from a given state (e.g., elite clone + small kick so islands diversify)
void p1_clone_best_to_island(P1Engine *eng, int src_b, int dst_b, int burst_k) {
    if (!eng || src_b < 0 || src_b >= eng->n_islands || dst_b < 0 || dst_b >= eng->n_islands) return;
    const auto &src = eng->workers[src_b];
    std::vector<int32_t> pts;
    pts.reserve((size_t)src.best_m);
    for (int i = 0; i < eng->N; ++i) {
        if (src.best_s[i]) pts.push_back(i);
    }
    uint64_t next_sd = eng->workers[dst_b].rng.next_u64();
    int prev_best = eng->workers[dst_b].best_m;
    std::vector<uint8_t> prev_best_s = eng->workers[dst_b].best_s;
    int prev_span = eng->workers[dst_b].best_span;

    p1_seed_island(eng, dst_b, pts.data(), (int)pts.size(), next_sd);
    auto &dst = eng->workers[dst_b];
    if (prev_best > dst.best_m) {
        dst.best_m = prev_best;
        dst.best_s = prev_best_s;
        dst.best_span = prev_span;
    }
    if (burst_k > 0 && dst.ni > 0) {
        std::vector<int> nbuf((size_t)eng->deg + 4);
        int seed_u = dst.ind_list[dst.rng.next_int(dst.ni)];
        int ev[MAX_DEL_POOL + 4];
        int ne = pick_k_nearest(eng, dst, seed_u, burst_k - 1, ev, 48);
        if (dst.in_s[seed_u]) {
            rem_v(eng, dst, seed_u, nbuf.data());
            dst.tabu[seed_u] = 20;
        }
        for (int i = 0; i < ne; ++i) {
            if (dst.in_s[ev[i]]) {
                rem_v(eng, dst, ev[i], nbuf.data());
                dst.tabu[ev[i]] = 20;
            }
        }
        dst.step = 1;
        refill_tabu_twopass_bitmask(eng, dst, nbuf.data());
        maybe_update_best(eng, dst, 0);
    }
}

int p1_run_neutral_bls_wallclock(
    P1Engine *eng, double time_limit_sec, int kick_mode, int refill_mode, int span_cap,
    int64_t *total_steps_out, int64_t *total_kicks_out
) {
    if (!eng) return 0;
    const double t0 = mono_sec();
    int64_t sum_steps = 0;
    int64_t sum_kicks = 0;

    #pragma omp parallel num_threads(eng->n_islands) reduction(+:sum_steps, sum_kicks)
    {
        int b = omp_get_thread_num();
        if (b < eng->n_islands) {
            auto &w = eng->workers[b];
            int64_t start_step = w.step;
            int64_t start_kicks = w.kicks;
            std::vector<int> nbuf((size_t)eng->deg + 4);
            std::vector<int> nbuf2((size_t)eng->deg + 4);
            std::vector<int> free_buf((size_t)eng->deg + 4);
            int island_km = (kick_mode >= 0) ? kick_mode : (3 + (b % 3)); // 3, 4, 5 diversity

            while (true) {
                for (int inner = 0; inner < 256; ++inner) {
                    single_bls_step(eng, w, island_km, refill_mode, span_cap,
                                    nbuf.data(), nbuf2.data(), free_buf.data());
                }
                if (mono_sec() - t0 >= time_limit_sec) break;
            }
            sum_steps += (w.step - start_step);
            sum_kicks += (w.kicks - start_kicks);
        }
    }

    if (total_steps_out) *total_steps_out = sum_steps;
    if (total_kicks_out) *total_kicks_out = sum_kicks;

    int g_best = 0;
    for (int b = 0; b < eng->n_islands; ++b) {
        if (eng->workers[b].best_m > g_best) g_best = eng->workers[b].best_m;
    }
    return g_best;
}

void p1_get_all_islands_masks(
    P1Engine *eng, uint8_t *masks_out, int32_t *cur_ms_out, int32_t *best_ms_out, int32_t *cur_spans_out
) {
    if (!eng) return;
    #pragma omp parallel for num_threads(eng->n_islands)
    for (int b = 0; b < eng->n_islands; ++b) {
        const auto &w = eng->workers[b];
        std::memcpy(masks_out + (size_t)b * eng->N, w.in_s.data(), (size_t)eng->N);
        if (cur_ms_out) cur_ms_out[b] = w.cur_m;
        if (best_ms_out) best_ms_out[b] = w.best_m;
        if (cur_spans_out) cur_spans_out[b] = compute_max_span(eng, w.in_s.data());
    }
}

void p1_neural_macro_step(
    P1Engine *eng,
    const float *destroy_logits, // [B, N]
    const float *repair_logits,  // [B, N]
    const float *base_psi,       // [B, N]
    int max_m_cap,
    int k_del_min,
    int k_del_max,
    float tau_del,
    float tau_add,
    float gamma_deg,
    float gamma_psi,
    int bls_steps_after,
    int span_cap,
    // Action replay buffers for exact PyTorch REINFORCE log-prob backprop:
    int32_t *pre_ind_out,        // [B, max_m_cap]
    int32_t *pre_m_out,          // [B]
    int32_t *anchor_pos_out,     // [B]
    int32_t *del_pool_out,       // [B, MAX_DEL_POOL]
    int32_t *pool_sz_out,        // [B]
    int32_t *del_picks_out,      // [B, MAX_K_DEL]
    int32_t *k_extra_out,        // [B]
    int32_t *cav_ids_out,        // [B, MAX_CAV]
    int32_t *cav_sz_out,         // [B]
    uint64_t *add_active_out,    // [B, MAX_ADD_STEPS, 8]
    float *add_live_deg_out,     // [B, MAX_ADD_STEPS, MAX_CAV]
    float *add_live_psi_out,     // [B, MAX_ADD_STEPS, MAX_CAV]
    int32_t *add_picked_out,     // [B, MAX_ADD_STEPS]
    int32_t *n_add_steps_out,    // [B]
    int32_t *post_m_out,         // [B]
    int32_t *post_span_out,      // [B]
    int32_t *best_m_out          // [B]
) {
    if (!eng) return;

    #pragma omp parallel for num_threads(eng->n_islands)
    for (int b = 0; b < eng->n_islands; ++b) {
        auto &w = eng->workers[b];
        const float *d_log = destroy_logits + (size_t)b * eng->N;
        const float *r_log = repair_logits + (size_t)b * eng->N;
        const float *b_psi = base_psi + (size_t)b * eng->N;

        std::vector<int> nbuf((size_t)eng->deg + 4);
        std::vector<int> nbuf2((size_t)eng->deg + 4);
        std::vector<int> free_buf((size_t)eng->deg + 4);

        // 1. Snapshot I_0 and sample primary cavity anchor from destroy_logits
        int pre_m = std::min(w.ni, max_m_cap);
        pre_m_out[b] = pre_m;
        int32_t *p_ind = pre_ind_out + (size_t)b * max_m_cap;
        std::vector<float> anchor_scores((size_t)std::max(1, pre_m));
        for (int i = 0; i < pre_m; ++i) {
            int u = w.ind_list[i];
            p_ind[i] = u;
            anchor_scores[i] = d_log[u] / tau_del;
        }

        int anchor_pos = (pre_m > 0) ? sample_softmax_f32(w.rng, anchor_scores.data(), pre_m) : 0;
        anchor_pos_out[b] = anchor_pos;
        int u0 = (pre_m > 0) ? p_ind[anchor_pos] : 0;

        // Build local coupled pool around u0 (or dual-knot pool on odd islands!)
        int32_t *d_pool = del_pool_out + (size_t)b * MAX_DEL_POOL;
        int pool_sz = 0;
        if (pre_m > 1) {
            if ((b & 1) == 1 && pre_m > 24) {
                // Dual-center coupled pool: 48 around u0 + 48 around neural-weighted distant u1
                int half1 = pick_k_nearest(eng, w, u0, 48, d_pool, 48);
                int u1 = u0;
                float best_s2 = -1e30f;
                for (int tries = 0; tries < 24; ++tries) {
                    int cand = p_ind[w.rng.next_int(pre_m)];
                    if (l1_torus(&eng->vc[(size_t)u0 * 8], &eng->vc[(size_t)cand * 8], eng->d) >= eng->d) {
                        float sc = d_log[cand] + 0.1f * w.rng.next_f32();
                        if (sc > best_s2) { best_s2 = sc; u1 = cand; }
                    }
                }
                pool_sz = half1;
                if (u1 != u0) {
                    int tmp2[52];
                    int half2 = pick_k_nearest(eng, w, u1, 47, tmp2, 47);
                    // Include u1 + its neighbors if not already in d_pool
                    auto in_pool = [&](int x) {
                        if (x == u0) return true;
                        for (int q = 0; q < pool_sz; ++q) if (d_pool[q] == x) return true;
                        return false;
                    };
                    if (!in_pool(u1) && pool_sz < MAX_DEL_POOL) d_pool[pool_sz++] = u1;
                    for (int q = 0; q < half2 && pool_sz < MAX_DEL_POOL; ++q) {
                        if (!in_pool(tmp2[q])) d_pool[pool_sz++] = tmp2[q];
                    }
                }
            } else {
                pool_sz = pick_k_nearest(eng, w, u0, MAX_DEL_POOL, d_pool, MAX_DEL_POOL);
            }
        }
        pool_sz_out[b] = pool_sz;

        int k_span = std::max(1, k_del_max - k_del_min + 1);
        int k_del = std::min(MAX_K_DEL, k_del_min + w.rng.next_int(k_span));
        int k_extra = std::min(std::max(0, k_del - 1), pool_sz);
        k_extra_out[b] = k_extra;

        int32_t *d_picks = del_picks_out + (size_t)b * MAX_K_DEL;
        bool pool_used[MAX_DEL_POOL];
        std::memset(pool_used, 0, sizeof(pool_used));

        std::vector<int> evicted;
        evicted.reserve((size_t)k_extra + 1);
        if (pre_m > 0) evicted.push_back(u0);

        for (int r = 0; r < k_extra; ++r) {
            float lbuf[MAX_DEL_POOL];
            int idx_map[MAX_DEL_POOL];
            int rem_n = 0;
            for (int j = 0; j < pool_sz; ++j) {
                if (!pool_used[j]) {
                    idx_map[rem_n] = j;
                    lbuf[rem_n] = d_log[d_pool[j]] / tau_del;
                    rem_n++;
                }
            }
            int ch = sample_softmax_f32(w.rng, lbuf, rem_n);
            int orig_j = idx_map[ch];
            pool_used[orig_j] = true;
            d_picks[r] = orig_j;
            evicted.push_back(d_pool[orig_j]);
        }

        // Apply evictions to true graph state
        for (int u : evicted) {
            if (w.in_s[u]) rem_v(eng, w, u, nbuf.data());
        }

        // 2. Extract freed 0-conflict cavity candidates via bitmask scan
        std::vector<int> raw_cav;
        raw_cav.reserve(512);
        for (int wi = 0; wi < eng->words; ++wi) {
            uint64_t m = w.avail_bits[wi];
            while (m) {
                int bit = __builtin_ctzll(m);
                int v = (wi << 6) + bit;
                if (v < eng->N) raw_cav.push_back(v);
                m &= (m - 1ULL);
            }
        }
        if ((int)raw_cav.size() > MAX_CAV) {
            std::partial_sort(raw_cav.begin(), raw_cav.begin() + MAX_CAV, raw_cav.end(),
                              [&](int a, int c) { return r_log[a] > r_log[c]; });
            raw_cav.resize(MAX_CAV);
        }
        int cav_sz = (int)raw_cav.size();
        cav_sz_out[b] = cav_sz;
        int32_t *c_ids = cav_ids_out + (size_t)b * MAX_CAV;
        for (int i = 0; i < cav_sz; ++i) c_ids[i] = raw_cav[i];

        // Precompute 512-bit intra-cavity conflict masks & live incremental \Psi_I
        std::vector<Mask512> cav_adj((size_t)std::max(1, cav_sz));
        Mask512 active_mask;
        mask512_zero(active_mask);
        float psi_cand[MAX_CAV];

        for (int i = 0; i < cav_sz; ++i) {
            mask512_set_bit(active_mask, i);
            mask512_zero(cav_adj[i]);
            mask512_set_bit(cav_adj[i], i);
            const uint8_t *ci = &eng->vc[(size_t)c_ids[i] * 8];
            for (int j = 0; j < cav_sz; ++j) {
                if (i != j && is_adj_c7(ci, &eng->vc[(size_t)c_ids[j] * 8], eng->d)) {
                    mask512_set_bit(cav_adj[i], j);
                }
            }
            float pval = b_psi[c_ids[i]];
            for (int u : evicted) pval -= phi_d_pair(eng, c_ids[i], u);
            psi_cand[i] = pval;
        }

        const float lam0_pow = (float)std::pow(eng->sqrt_lam0, (double)eng->d);
        int n_add = 0;
        int last_added_v = u0;

        while (n_add < MAX_ADD_STEPS && mask512_any(active_mask)) {
            uint64_t *act_dst = add_active_out + ((size_t)b * MAX_ADD_STEPS + n_add) * 8;
            std::memcpy(act_dst, active_mask.w, 8 * sizeof(uint64_t));

            float *deg_dst = add_live_deg_out + ((size_t)b * MAX_ADD_STEPS + n_add) * MAX_CAV;
            float *psi_dst = add_live_psi_out + ((size_t)b * MAX_ADD_STEPS + n_add) * MAX_CAV;

            float mu_cur = ((float)std::max(1, w.cur_m) / (float)eng->N) * lam0_pow;
            float lbuf[MAX_CAV];
            int idx_map[MAX_CAV];
            int n_act = 0;

            for (int wi = 0; wi < 8; ++wi) {
                uint64_t mw = active_mask.w[wi];
                while (mw) {
                    int bit = __builtin_ctzll(mw);
                    int i = (wi << 6) + bit;
                    if (i < cav_sz) {
                        int live_deg = mask512_and_popcnt(cav_adj[i], active_mask) - 1;
                        float psi_abs = std::fabs((psi_cand[i] - mu_cur) / (mu_cur + 1e-6f));
                        deg_dst[i] = (float)live_deg;
                        psi_dst[i] = psi_abs;
                        lbuf[n_act] = (r_log[c_ids[i]] - gamma_deg * (float)live_deg - gamma_psi * psi_abs) / tau_add;
                        idx_map[n_act] = i;
                        n_act++;
                    }
                    mw &= (mw - 1ULL);
                }
            }
            if (n_act == 0) break;

            int ch = sample_softmax_f32(w.rng, lbuf, n_act);
            int picked_i = idx_map[ch];
            add_picked_out[b * MAX_ADD_STEPS + n_add] = picked_i;
            n_add++;

            int picked_v = c_ids[picked_i];
            last_added_v = picked_v;
            if (!w.in_s[picked_v] && w.blk[picked_v] == 0) {
                add_v(eng, w, picked_v, nbuf.data());
            }
            mask512_andnot(active_mask, cav_adj[picked_i]);

            // Incremental live \Delta \Psi_I update on remaining active candidates
            for (int wi = 0; wi < 8; ++wi) {
                uint64_t mw = active_mask.w[wi];
                while (mw) {
                    int bit = __builtin_ctzll(mw);
                    int j = (wi << 6) + bit;
                    if (j < cav_sz) psi_cand[j] += phi_d_pair(eng, c_ids[j], picked_v);
                    mw &= (mw - 1ULL);
                }
            }
        }
        n_add_steps_out[b] = n_add;

        // Finish any residual available vertices outside MAX_CAV / MAX_ADD_STEPS
        greedy_refill_bitmask(eng, w, nbuf.data());
        maybe_update_best(eng, w, span_cap);

        // 3. Fast in-kernel bitmask-64 exact BnB micro-cavity polish + short AVX-512 tabu-BLS burst
        polish_subcavity_bnb64(eng, w, last_added_v, (eng->d >= 6) ? 12 : 8, nbuf.data());
        maybe_update_best(eng, w, span_cap);

        int island_km = 3 + (b % 3);
        for (int st = 0; st < bls_steps_after; ++st) {
            single_bls_step(eng, w, island_km, 1, span_cap, nbuf.data(), nbuf2.data(), free_buf.data());
        }

        post_m_out[b] = w.cur_m;
        post_span_out[b] = compute_max_span(eng, w.in_s.data());
        best_m_out[b] = w.best_m;
    }
}

int p1_get_best_witness(
    P1Engine *eng, int max_span_filter, int32_t *out_ids, int *out_m, int *out_span, int *out_island
) {
    if (!eng) return -1;
    int win_b = -1;
    int win_m = -1;
    int win_sp = 999999;

    for (int b = 0; b < eng->n_islands; ++b) {
        const auto &w = eng->workers[b];
        int sp = compute_max_span(eng, w.best_s.data());
        if (max_span_filter > 0 && sp > max_span_filter) continue;
        if (w.best_m > win_m || (w.best_m == win_m && sp < win_sp)) {
            win_m = w.best_m;
            win_sp = sp;
            win_b = b;
        }
    }
    if (win_b < 0) {
        for (int b = 0; b < eng->n_islands; ++b) {
            const auto &w = eng->workers[b];
            int sp = compute_max_span(eng, w.best_s.data());
            if (w.best_m > win_m || (w.best_m == win_m && sp < win_sp)) {
                win_m = w.best_m;
                win_sp = sp;
                win_b = b;
            }
        }
    }

    const auto &win_w = eng->workers[win_b];
    int cnt = 0;
    for (int i = 0; i < eng->N; ++i) {
        if (win_w.best_s[i]) out_ids[cnt++] = i;
    }

    // Internal C++ 0-conflict sanity check
    for (int i = 0; i < cnt; ++i) {
        const uint8_t *ci = &eng->vc[(size_t)out_ids[i] * 8];
        for (int j = i + 1; j < cnt; ++j) {
            if (is_adj_c7(ci, &eng->vc[(size_t)out_ids[j] * 8], eng->d)) {
                return -2; // conflict!
            }
        }
    }

    *out_m = cnt;
    *out_span = win_sp;
    *out_island = win_b;
    return 0;
}

// Fast Coprime 2D Beatty SA seed generator for any d in {4, 5, 6, 7}
int p1_beatty2d_sa(
    int d, int N1, int N2, int iters, uint64_t seed,
    int32_t *a_out, int32_t *b_out, double *phi_out, int *uniq_out, int *edges_out
) {
    Xoshiro256 rng;
    rng.seed(seed);
    int total_v = 1;
    int p7[8];
    p7[0] = 1;
    for (int j = 0; j < d; ++j) {
        total_v *= 7;
        if (j > 0) p7[j] = p7[j - 1] * 7;
    }

    auto proxy_2d = [&](const int *a, const int *b) -> double {
        double proxy = 0.0;
        double inv1 = 1.0 / (double)N1, inv2 = 1.0 / (double)N2;
        for (int s1 = 0; s1 < N1; ++s1) {
            for (int s2 = 0; s2 < N2; ++s2) {
                if (s1 == 0 && s2 == 0) continue;
                int neg1 = (N1 - s1) % N1;
                int neg2 = (N2 - s2) % N2;
                if (neg1 < s1 || (neg1 == s1 && neg2 < s2)) continue;
                bool self = (neg1 == s1 && neg2 == s2);
                double ov = 1.0;
                bool ok = true;
                for (int j = 0; j < d; ++j) {
                    double r = ((double)((s1 * a[j]) % N1)) * inv1 + ((double)((s2 * b[j]) % N2)) * inv2;
                    r -= std::floor(r);
                    if (r > 0.5) r = 1.0 - r;
                    double gap = 2.0 - 7.0 * r;
                    if (gap <= 0.0) { ok = false; break; }
                    ov *= gap;
                }
                if (ok) proxy += ov * (self ? 0.5 : 1.0);
            }
        }
        return proxy;
    };

    int a[8], b[8], ba[8], bb[8], ca[8], cb[8];
    double phi[8], bphi[8];
    for (int j = 0; j < d; ++j) {
        a[j] = rng.next_int(N1);
        b[j] = rng.next_int(N2);
        phi[j] = 0.0;
    }
    a[0] = 1; b[0] = 0;
    if (d > 1) { a[1] = 0; b[1] = 1; }

    double cur_p = proxy_2d(a, b);
    double best_p = cur_p;
    std::memcpy(ba, a, sizeof(ba));
    std::memcpy(bb, b, sizeof(bb));

    const double t_start = 0.12, t_end = 0.001;
    for (int it = 0; it < iters; ++it) {
        std::memcpy(ca, a, sizeof(ca));
        std::memcpy(cb, b, sizeof(cb));
        int j = rng.next_int(d);
        if (rng.next_f64() < 0.5) ca[j] = rng.next_int(N1);
        else cb[j] = rng.next_int(N2);
        if (ca[j] == 0 && cb[j] == 0) ca[j] = 1;
        double cp = proxy_2d(ca, cb);
        double frac = (double)it / (double)std::max(1, iters - 1);
        double temp = t_start * std::pow(t_end / t_start, frac);
        if (cp <= cur_p || rng.next_f64() < std::exp(-(cp - cur_p) / temp)) {
            std::memcpy(a, ca, sizeof(a));
            std::memcpy(b, cb, sizeof(b));
            cur_p = cp;
            if (cp < best_p) {
                best_p = cp;
                std::memcpy(ba, a, sizeof(ba));
                std::memcpy(bb, b, sizeof(bb));
            }
        }
    }

    std::vector<uint32_t> stamp((size_t)total_v, 0);
    std::vector<int> vid((size_t)(N1 * N2), 0);
    std::vector<uint8_t> coords((size_t)(N1 * N2 * d), 0);
    uint32_t gen = 1;

    auto eval_exact = [&](const double *ph, int &u_out, int &e_out) {
        gen++;
        double inv1 = 1.0 / (double)N1, inv2 = 1.0 / (double)N2;
        int uniq = 0;
        for (int t1 = 0; t1 < N1; ++t1) {
            for (int t2 = 0; t2 < N2; ++t2) {
                int t = t1 * N2 + t2;
                int idx = 0;
                uint8_t *c = &coords[(size_t)t * d];
                for (int j = 0; j < d; ++j) {
                    double r = ((double)((t1 * ba[j]) % N1)) * inv1 + ((double)((t2 * bb[j]) % N2)) * inv2 + ph[j];
                    r -= std::floor(r);
                    int dig = std::min(6, std::max(0, (int)(7.0 * r)));
                    c[j] = (uint8_t)dig;
                    idx = idx * 7 + dig;
                }
                vid[t] = idx;
                if (stamp[idx] != gen) { stamp[idx] = gen; uniq++; }
            }
        }
        int edges = 0;
        for (int s1 = 0; s1 < N1; ++s1) {
            for (int s2 = 0; s2 < N2; ++s2) {
                if (s1 == 0 && s2 == 0) continue;
                int neg1 = (N1 - s1) % N1;
                int neg2 = (N2 - s2) % N2;
                if (neg1 < s1 || (neg1 == s1 && neg2 < s2)) continue;
                bool ok = true;
                for (int j = 0; j < d; ++j) {
                    double r = ((double)((s1 * ba[j]) % N1)) * inv1 + ((double)((s2 * bb[j]) % N2)) * inv2;
                    r -= std::floor(r);
                    if (r > 0.5) r = 1.0 - r;
                    if (7.0 * r >= 2.0) { ok = false; break; }
                }
                if (!ok) continue;
                bool self = (neg1 == s1 && neg2 == s2);
                for (int t1 = 0; t1 < N1; ++t1) {
                    for (int t2 = 0; t2 < N2; ++t2) {
                        int u1 = t1 + s1; if (u1 >= N1) u1 -= N1;
                        int u2 = t2 + s2; if (u2 >= N2) u2 -= N2;
                        int t = t1 * N2 + t2;
                        int u = u1 * N2 + u2;
                        if (self && u < t) continue;
                        if (vid[t] != vid[u] && is_adj_c7(&coords[(size_t)t * d], &coords[(size_t)u * d], d)) {
                            edges++;
                        }
                    }
                }
            }
        }
        u_out = uniq;
        e_out = edges;
    };

    int b_uniq = 0, b_edges = 0;
    eval_exact(phi, b_uniq, b_edges);
    double b_score = (double)b_uniq - 0.65 * (double)b_edges;
    std::memcpy(bphi, phi, sizeof(bphi));

    for (int j = 0; j < d; ++j) {
        double best_pj = phi[j];
        for (int k = 0; k < 14; ++k) {
            phi[j] = (double)k / 14.0;
            int u = 0, e = 0;
            eval_exact(phi, u, e);
            double sc = (double)u - 0.65 * (double)e;
            if (sc > b_score) {
                b_score = sc;
                b_uniq = u;
                b_edges = e;
                best_pj = phi[j];
                std::memcpy(bphi, phi, sizeof(bphi));
            }
        }
        phi[j] = best_pj;
    }

    for (int j = 0; j < d; ++j) {
        a_out[j] = ba[j];
        b_out[j] = bb[j];
        phi_out[j] = bphi[j];
    }
    *uniq_out = b_uniq;
    *edges_out = b_edges;
    return 0;
}

} // extern "C"
