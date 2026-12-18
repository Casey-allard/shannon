// Stage 6 / opus-gpu-strike: FULL-GRAPH C_7^{box 10} parallel local-ILS with rollback (RTX 4090, sm_89).
// Whole graph: 7^10 = 282,475,249 vertices, closed nbhd 3^10 = 59,049.
// State per replica: W[v] = (cnt << 52) | sum, cnt = #S in N[v] (closed), sum = sum of their ids
//   -> one 64-bit atomicAdd per neighbour per add/remove; cnt==1 => unique blocker = sum (O(1)).
// Walker blocks run local episodes: kick (force-insert a 1/2/3-tight vertex), greedy free refill,
// (1,2)-swaps around freshly 1-tight vertices, chained kicks (depth<=DMAX); undo if net<0.
// Concurrency: all state updates are commutative atomics; each insert is verified post-fence
// (Dekker argument => never two adjacent survivors).  Host does exact global |S| / edge audits.
// Compile: TMPDIR=.../stage6/.tmp_build nvcc -O3 -arch=sm_89 -std=c++17 ils10d.cu -o ils10d
#include <cuda_runtime.h>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <fstream>
#include <algorithm>
#include <cmath>
#include <cstdarg>

#define CK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { fprintf(stderr, "CUDA %s @%d\n", cudaGetErrorString(e_), __LINE__); exit(1);} } while (0)
typedef unsigned long long u64;
#define NV 282475249
#define NOFF 59049
#define ONE_CNT (1ULL << 52)
#define SUM_MASK ((1ULL << 52) - 1)
#ifndef NTH
#define NTH 1024
#endif
#define LOGCAP 96
#define FQCAP 256
#define TQCAP 512
#define TABU 64

__constant__ int c_p7[10] = {40353607, 5764801, 823543, 117649, 16807, 2401, 343, 49, 7, 1};

__device__ __forceinline__ u64 xs64(u64 &s) { s ^= s >> 12; s ^= s << 25; s ^= s >> 27; return s * 0x2545F4914F6CDD1DULL; }
__device__ __forceinline__ void dec10(int v, int c[10]) { for (int i = 9; i >= 0; --i) { c[i] = v % 7; v /= 7; } }
__device__ __forceinline__ bool adj10(int a, int b) {  // closed adjacency (a==b counts as adjacent)
    for (int i = 9; i >= 0; --i) { int d = a % 7 - b % 7; a /= 7; b /= 7; if (d < 0) d = -d; if (d > 1 && d < 6) return false; }
    return true;
}
__device__ __forceinline__ bool inS(const unsigned *bits, int v) { return (bits[v >> 5] >> (v & 31)) & 1u; }

struct Shared {
    int head[243], tail[243];
    int logv[LOGCAP]; int logt[LOGCAP]; int nlog;
    int fq[FQCAP]; int fqh, fqt;
    int tqu[TQCAP], tqy[TQCAP]; int tqh, tqt;
    int tabu[TABU]; int tabu_pos;
    int blk[16]; int nblk;
    int v, pick, net, flag, tmp, depth, center, status, bc;
    u64 rng;
};

// build neighbourhood tables of v (all threads)
__device__ void nbhd(Shared &s, int v) {
    __syncthreads();
    int t = threadIdx.x;
    if (t < 243) {
        int c[10]; dec10(v, c);
        int h = 0, tl = 0, r = t;
        for (int j = 4; j >= 0; --j) { int o = r % 3 - 1; r /= 3;
            h += ((c[j] + o + 7) % 7) * c_p7[j];
            tl += ((c[j + 5] + o + 7) % 7) * c_p7[j + 5]; }
        s.head[t] = h; s.tail[t] = tl;
    }
    __syncthreads();
}

// add v (all threads). returns 1 = added & survives, 0 = added but conflicting, -1 = bit already set (no-op)
__device__ int blk_add(Shared &s, u64 *W, unsigned *bits, int v, long long *gsz) {
    __syncthreads();
    if (threadIdx.x == 0) { unsigned m = 1u << (v & 31); unsigned o = atomicOr(&bits[v >> 5], m); s.flag = (o & m) ? -1 : 1; }
    __syncthreads();
    if (s.flag < 0) { __syncthreads(); return -1; }
    nbhd(s, v);
    const u64 inc = ONE_CNT + (u64)v;
    for (int k = threadIdx.x; k < NOFF; k += NTH) atomicAdd(&W[s.head[k / 243] + s.tail[k % 243]], inc);
    if (threadIdx.x == 0) atomicAdd((unsigned long long *)gsz, 1ULL);
    __threadfence();
    __syncthreads();
    if (threadIdx.x == 0) { u64 w = atomicAdd(&W[v], 0ULL); s.flag = ((w >> 52) == 1ULL) ? 1 : 0; }
    __syncthreads();
    int r = s.flag;
    __syncthreads();
    return r;
}

// remove v (all threads) iff its bit is set; collect newly-free / newly-1-tight into queues if collect
__device__ bool blk_rem(Shared &s, u64 *W, unsigned *bits, int v, long long *gsz, bool collect) {
    __syncthreads();
    if (threadIdx.x == 0) { unsigned m = 1u << (v & 31); unsigned o = atomicAnd(&bits[v >> 5], ~m); s.flag = (o & m) ? 1 : 0; }
    __syncthreads();
    if (!s.flag) { __syncthreads(); return false; }
    nbhd(s, v);
    if (threadIdx.x == 0) atomicAdd((unsigned long long *)gsz, (u64)(-1LL));
    const u64 dec = (u64)0 - (ONE_CNT + (u64)v);
    for (int k = threadIdx.x; k < NOFF; k += NTH) {
        int nb = s.head[k / 243] + s.tail[k % 243];
        u64 old = atomicAdd(&W[nb], dec);
        if (!collect || nb == v) continue;
        u64 c = old >> 52;
        if (c == 1ULL) { int p = atomicAdd(&s.fqt, 1); if (p < FQCAP) s.fq[p] = nb; }
        else if (c == 2ULL) {
            int y = (int)((old & SUM_MASK) - (u64)v);
            int p = atomicAdd(&s.tqt, 1); if (p < TQCAP) { s.tqu[p] = nb; s.tqy[p] = y; }
        }
    }
    __threadfence();
    __syncthreads();
    if (threadIdx.x == 0) { if (s.fqt > FQCAP) s.fqt = FQCAP; if (s.tqt > TQCAP) s.tqt = TQCAP; }
    __syncthreads();
    return true;
}

__device__ void tabu_push(Shared &s, int v) { if (threadIdx.x == 0) { s.tabu[s.tabu_pos] = v; s.tabu_pos = (s.tabu_pos + 1) % TABU; } }
__device__ bool is_tabu(const Shared &s, int v) { for (int i = 0; i < TABU; ++i) if (s.tabu[i] == v) return true; return false; }

__device__ int bcast(Shared &s, int val) {
    __syncthreads(); if (threadIdx.x == 0) s.bc = val; __syncthreads(); int r = s.bc; __syncthreads(); return r;
}
__device__ __forceinline__ int is_free(const u64 *W, const unsigned *bits, int u) { return (!inS(bits, u) && (W[u] >> 52) == 0ULL) ? 1 : 0; }

// logged ops
__device__ bool op_add(Shared &s, u64 *W, unsigned *bits, int v, long long *gsz) {
    int r = blk_add(s, W, bits, v, gsz);
    if (r < 0) return false;
    if (threadIdx.x == 0) { s.logv[s.nlog] = v; s.logt[s.nlog] = 1; s.nlog++; s.net++; }
    __syncthreads();
    if (r == 0) {  // conflict with concurrent walker: back out (logged as rem)
        if (blk_rem(s, W, bits, v, gsz, false)) {
            if (threadIdx.x == 0) { s.logv[s.nlog] = v; s.logt[s.nlog] = 0; s.nlog++; s.net--; }
        }
        __syncthreads();
        return false;
    }
    return true;
}
__device__ bool op_rem(Shared &s, u64 *W, unsigned *bits, int v, long long *gsz) {
    bool ok = blk_rem(s, W, bits, v, gsz, true);
    if (ok) {
        tabu_push(s, v);
        if (threadIdx.x == 0) { s.logv[s.nlog] = v; s.logt[s.nlog] = 0; s.nlog++; s.net--; }
    }
    __syncthreads();
    return ok;
}

// sample random vertex near center (radius rad per coord; rad<0 => global) with cnt==tgt, !inS, !tabu
__device__ int sample_kick(Shared &s, const u64 *W, const unsigned *bits, int center, int rad, int tgt, u64 seed) {
    if (threadIdx.x == 0) s.pick = -1;
    __syncthreads();
    u64 r = seed ^ (0x9E3779B97F4A7C15ULL * (threadIdx.x + 1));
    int cc[10]; if (rad >= 0) dec10(center, cc);
    for (int tr = 0; tr < 8; ++tr) {
        int v;
        if (rad < 0) v = (int)(xs64(r) % (u64)NV);
        else { v = 0; u64 q = xs64(r);
            for (int j = 0; j < 10; ++j) { int o = (int)(q % (2 * rad + 1)) - rad; q /= (2 * rad + 1); v += ((cc[j] + o + 7) % 7) * c_p7[j]; } }
        if (s.pick >= 0) break;
        if (inS(bits, v)) continue;
        u64 w = W[v];
        if ((int)(w >> 52) != tgt) continue;
        if (is_tabu(s, v)) continue;
        atomicCAS(&s.pick, -1, v);
        break;
    }
    __syncthreads();
    return s.pick;
}

// pick from class list (cnt==tgt) or from the tq chain queue (chain=1)
__device__ int sample_list(Shared &s, const u64 *W, const unsigned *bits, const int *lst, int n, int tgt, int chain, u64 seed) {
    if (threadIdx.x == 0) s.pick = -1;
    __syncthreads();
    u64 r = seed ^ (0x9E3779B97F4A7C15ULL * (threadIdx.x + 1));
    for (int tr = 0; tr < 2; ++tr) {
        int v;
        if (chain) { int nq = s.tqt; if (nq <= 0) break; v = s.tqu[(int)(xs64(r) % (u64)nq)]; }
        else { if (n <= 0) break; v = lst[(int)(xs64(r) % (u64)n)]; }
        if (s.pick >= 0) break;
        if (inS(bits, v)) continue;
        if ((int)(W[v] >> 52) != tgt) continue;
        if (is_tabu(s, v)) continue;
        atomicCAS(&s.pick, -1, v);
        break;
    }
    __syncthreads();
    return s.pick;
}

// find partner w in N[y]: 1-tight with blocker y, !inS, not adjacent to u, w != u
__device__ int scan_partner(Shared &s, const u64 *W, const unsigned *bits, int y, int u) {
    nbhd(s, y);
    if (threadIdx.x == 0) s.pick = -1;
    __syncthreads();
    for (int k = threadIdx.x; k < NOFF; k += NTH) {
        if (s.pick >= 0) break;
        int nb = s.head[k / 243] + s.tail[k % 243];
        if (nb == y || nb == u) continue;
        u64 w = W[nb];
        if ((w >> 52) != 1ULL || (int)(w & SUM_MASK) != y) continue;
        if (inS(bits, nb) || adj10(nb, u)) continue;
        atomicCAS(&s.pick, -1, nb);
    }
    __syncthreads();
    return s.pick;
}

struct Stats { u64 episodes, kept0, improved, undone, conflicts, swaps12, kicks; long long netsum; };

__global__ void __launch_bounds__(NTH) walker_kernel(u64 *Wall, unsigned *bitsall, long long *gsz_all, int nw_per_rep,
    int n_ep, u64 seed, int DMAX, int p1, int p2, Stats *stats, int *last_center,
    const int *lists, const int *lcnt, int LCAP) {
    __shared__ Shared s;
    const int rep = blockIdx.x / nw_per_rep;
    u64 *W = Wall + (size_t)rep * NV;
    unsigned *bits = bitsall + (size_t)rep * ((NV + 31) / 32);
    long long *gsz = gsz_all + rep;
    if (threadIdx.x == 0) {
        s.rng = seed ^ (0xD1B54A32D192ED03ULL * (blockIdx.x + 1)); xs64(s.rng);
        s.tabu_pos = 0; s.center = last_center[blockIdx.x];
    }
    for (int i = threadIdx.x; i < TABU; i += NTH) s.tabu[i] = -1;
    __syncthreads();
    long long l_net = 0; u64 l_ep = 0, l_k0 = 0, l_imp = 0, l_und = 0, l_conf = 0, l_sw = 0, l_kick = 0;

    for (int ep = 0; ep < n_ep; ++ep) {
        if (threadIdx.x == 0) { s.nlog = 0; s.net = 0; s.depth = 0; s.fqh = s.fqt = 0; s.tqh = s.tqt = 0; s.status = 0;
            u64 q = xs64(s.rng); s.tmp = (int)(q % 100); if (s.center < 0 || (q >> 20) % 4 == 0) s.center = -1; }
        __syncthreads();
        // ---------------- kick loop ----------------
        while (true) {
            int roll = s.tmp;
            int tgt = (roll < p1) ? 1 : ((roll < p1 + p2) ? 2 : 3);
            u64 sd; if (threadIdx.x == 0) s.rng ^= (u64)ep * 0x632BE59BD9B4E019ULL;
            __syncthreads(); sd = s.rng ^ ((u64)s.depth << 40); __syncthreads();
            if (threadIdx.x == 0) xs64(s.rng);
            int v;
            if (s.depth == 0) {
                const int *lst = lists + ((size_t)rep * 3 + (tgt - 1)) * LCAP;
                int n = min(lcnt[rep * 3 + (tgt - 1)], LCAP);
                v = sample_list(s, W, bits, lst, n, tgt, 0, sd);
            } else {
                v = -1;
                if ((sd >> 33) & 1ULL) { tgt = 1; v = sample_list(s, W, bits, nullptr, 0, 1, 1, sd); }
                if (v < 0) { tgt = ((sd >> 35) % 3 == 0) ? 2 : 1; v = sample_kick(s, W, bits, s.center, 1, tgt, sd ^ 0xABCDEFULL); }
                if (v < 0 && tgt == 1) { tgt = 2; v = sample_kick(s, W, bits, s.center, 1, 2, sd ^ 0x1234567ULL); }
            }
            if (v < 0) break;
            // blockers of v
            if (threadIdx.x == 0) s.nblk = 0;
            __syncthreads();
            if (tgt == 1) {
                if (threadIdx.x == 0) { u64 w = W[v]; int y = (int)(w & SUM_MASK);
                    if ((w >> 52) == 1ULL && y >= 0 && y < NV && inS(bits, y) && adj10(y, v) && y != v) { s.blk[0] = y; s.nblk = 1; } }
                __syncthreads();
            } else {
                nbhd(s, v);
                for (int k = threadIdx.x; k < NOFF; k += NTH) {
                    int nb = s.head[k / 243] + s.tail[k % 243];
                    if (nb != v && inS(bits, nb)) { int p = atomicAdd(&s.nblk, 1); if (p < 16) s.blk[p] = nb; }
                }
                __syncthreads();
                if (threadIdx.x == 0 && s.nblk != tgt) s.nblk = 0;
                __syncthreads();
            }
            int nb_ = s.nblk;
            if (nb_ == 0 || s.nlog + nb_ + 2 > LOGCAP - 8) break;
            for (int i = 0; i < nb_; ++i) op_rem(s, W, bits, s.blk[i], gsz);
            l_kick++;
            if (!bcast(s, is_free(W, bits, v))) break;
            if (!op_add(s, W, bits, v, gsz)) { l_conf++; break; }
            if (threadIdx.x == 0) s.center = v;
            __syncthreads();
            // ---------------- repair: free refill + (1,2)-swaps ----------------
            int guard = 0;
            while (guard++ < 64 && s.nlog < LOGCAP - 6) {
                if (s.fqh < s.fqt) {
                    int u = s.fq[s.fqh];
                    __syncthreads();
                    if (threadIdx.x == 0) s.fqh++;
                    __syncthreads();
                    if (bcast(s, is_free(W, bits, u))) { if (!op_add(s, W, bits, u, gsz)) l_conf++; }
                    continue;
                }
                if (s.tqh < s.tqt) {
                    int u = s.tqu[s.tqh], y = s.tqy[s.tqh];
                    __syncthreads();
                    if (threadIdx.x == 0) s.tqh++;
                    __syncthreads();
                    int okv = 0;
                    if (threadIdx.x == 0 && y >= 0 && y < NV && !inS(bits, u) && inS(bits, y)) {
                        u64 wu = W[u]; okv = ((wu >> 52) == 1ULL && (int)(wu & SUM_MASK) == y); }
                    if (!bcast(s, okv)) continue;
                    // partner inside the queue first
                    if (threadIdx.x == 0) s.pick = -1;
                    __syncthreads();
                    for (int i = s.tqh + threadIdx.x; i < s.tqt; i += NTH)
                        if (s.tqy[i] == y && s.tqu[i] != u && !adj10(s.tqu[i], u)) atomicCAS(&s.pick, -1, s.tqu[i]);
                    __syncthreads();
                    int w2 = s.pick, okw = 0;
                    if (threadIdx.x == 0 && w2 >= 0) { u64 ww = W[w2]; okw = (!inS(bits, w2) && (ww >> 52) == 1ULL && (int)(ww & SUM_MASK) == y); }
                    if (!bcast(s, okw)) w2 = -1;
                    if (w2 < 0) w2 = scan_partner(s, W, bits, y, u);
                    if (w2 < 0) continue;
                    op_rem(s, W, bits, y, gsz);
                    if (bcast(s, is_free(W, bits, u))) { if (!op_add(s, W, bits, u, gsz)) l_conf++; }
                    if (bcast(s, is_free(W, bits, w2))) { if (!op_add(s, W, bits, w2, gsz)) l_conf++; }
                    l_sw++;
                    continue;
                }
                break;
            }
            if (s.net >= 0) break;
            if (threadIdx.x == 0) { s.depth++; s.center = v; s.tmp = (int)(xs64(s.rng) % 100); }
            __syncthreads();
            if (s.depth >= DMAX) break;
        }
        // ---------------- accept / undo ----------------
        if (s.net < 0) {
            for (int i = s.nlog - 1; i >= 0; --i) {
                int v = s.logv[i];
                if (s.logt[i] == 1) { if (bcast(s, inS(bits, v) ? 1 : 0)) blk_rem(s, W, bits, v, gsz, false); }
                else { if (bcast(s, is_free(W, bits, v))) { if (blk_add(s, W, bits, v, gsz) == 0) blk_rem(s, W, bits, v, gsz, false); } }
            }
            l_und++;
        } else if (s.nlog > 0) {
            if (s.net > 0) l_imp++; else l_k0++;
            l_net += s.net;
        }
        l_ep++;
        __syncthreads();
    }
    if (threadIdx.x == 0) {
        atomicAdd(&stats->episodes, l_ep); atomicAdd(&stats->kept0, l_k0); atomicAdd(&stats->improved, l_imp);
        atomicAdd(&stats->undone, l_und); atomicAdd(&stats->conflicts, l_conf); atomicAdd(&stats->swaps12, l_sw);
        atomicAdd(&stats->kicks, l_kick); atomicAdd((unsigned long long *)&stats->netsum, (u64)l_net);
        last_center[blockIdx.x] = s.center;
    }
}

// bulk init: add list of vertices (no verification)
__global__ void init_add_kernel(u64 *W, unsigned *bits, const int *ids, int n) {
    __shared__ int head[243], tail[243];
    for (int i = blockIdx.x; i < n; i += gridDim.x) {
        int v = ids[i];
        __syncthreads();
        if (threadIdx.x < 243) {
            int c[10]; dec10(v, c); int h = 0, tl = 0, r = threadIdx.x;
            for (int j = 4; j >= 0; --j) { int o = r % 3 - 1; r /= 3;
                h += ((c[j] + o + 7) % 7) * c_p7[j]; tl += ((c[j + 5] + o + 7) % 7) * c_p7[j + 5]; }
            head[threadIdx.x] = h; tail[threadIdx.x] = tl;
        }
        __syncthreads();
        const u64 inc = ONE_CNT + (u64)v;
        for (int k = threadIdx.x; k < NOFF; k += blockDim.x) atomicAdd(&W[head[k / 243] + tail[k % 243]], inc);
        if (threadIdx.x == 0) atomicOr(&bits[v >> 5], 1u << (v & 31));
    }
}

// audit: |S| and conflict count sum_{v in S}(cnt-1); list conflicting S vertices (cap)
__global__ void audit_kernel(const u64 *W, const unsigned *bits, u64 *out, int *conf_list, int cap) {
    u64 ls = 0, le = 0;
    for (long long v = blockIdx.x * (long long)blockDim.x + threadIdx.x; v < NV; v += (long long)gridDim.x * blockDim.x) {
        if ((bits[v >> 5] >> (v & 31)) & 1u) {
            ls++;
            u64 c = W[v] >> 52;
            if (c != 1ULL) { le += c - 1; unsigned long long p = atomicAdd(&out[2], 1ULL); if (p < (u64)cap) conf_list[p] = (int)v; }
        }
    }
    atomicAdd(&out[0], ls); atomicAdd(&out[1], le);
}

// remove listed vertices (one block each, sequential per block)
__global__ void rem_list_kernel(u64 *W, unsigned *bits, const int *ids, int n) {
    __shared__ int head[243], tail[243];
    for (int i = blockIdx.x; i < n; i += gridDim.x) {
        int v = ids[i];
        __syncthreads();
        if (threadIdx.x < 243) {
            int c[10]; dec10(v, c); int h = 0, tl = 0, r = threadIdx.x;
            for (int j = 4; j >= 0; --j) { int o = r % 3 - 1; r /= 3;
                h += ((c[j] + o + 7) % 7) * c_p7[j]; tl += ((c[j + 5] + o + 7) % 7) * c_p7[j + 5]; }
            head[threadIdx.x] = h; tail[threadIdx.x] = tl;
        }
        __syncthreads();
        const u64 dec = (u64)0 - (ONE_CNT + (u64)v);
        for (int k = threadIdx.x; k < NOFF; k += blockDim.x) atomicAdd(&W[head[k / 243] + tail[k % 243]], dec);
        if (threadIdx.x == 0) atomicAnd(&bits[v >> 5], ~(1u << (v & 31)));
    }
}

// global free-vertex scan (walkers idle): free = !inS && cnt==0
__global__ void free_scan_kernel(const u64 *W, const unsigned *bits, int *list, unsigned long long *n, int cap) {
    for (long long v = blockIdx.x * (long long)blockDim.x + threadIdx.x; v < NV; v += (long long)gridDim.x * blockDim.x) {
        if (((bits[v >> 5] >> (v & 31)) & 1u) == 0 && (W[v] >> 52) == 0ULL) {
            unsigned long long p = atomicAdd(n, 1ULL); if (p < (u64)cap) list[p] = (int)v; }
    }
}
// sequential greedy refill by one block (walkers idle => no races)
__global__ void refill_kernel(u64 *W, unsigned *bits, const int *list, int n, unsigned long long *added) {
    __shared__ int head[243], tail[243]; __shared__ int ok;
    for (int i = 0; i < n; ++i) {
        int v = list[i];
        __syncthreads();
        if (threadIdx.x == 0) ok = (((bits[v >> 5] >> (v & 31)) & 1u) == 0 && (W[v] >> 52) == 0ULL);
        __syncthreads();
        if (!ok) continue;
        if (threadIdx.x < 243) {
            int c[10]; dec10(v, c); int h = 0, tl = 0, r = threadIdx.x;
            for (int j = 4; j >= 0; --j) { int o = r % 3 - 1; r /= 3;
                h += ((c[j] + o + 7) % 7) * c_p7[j]; tl += ((c[j + 5] + o + 7) % 7) * c_p7[j + 5]; }
            head[threadIdx.x] = h; tail[threadIdx.x] = tl;
        }
        __syncthreads();
        const u64 inc = ONE_CNT + (u64)v;
        for (int k = threadIdx.x; k < NOFF; k += blockDim.x) atomicAdd(&W[head[k / 243] + tail[k % 243]], inc);
        if (threadIdx.x == 0) { atomicOr(&bits[v >> 5], 1u << (v & 31)); (*added)++; }
        __threadfence(); __syncthreads();
    }
}

__global__ void hist_kernel(const u64 *W, const unsigned *bits, unsigned long long *h) {
    __shared__ unsigned long long sh[16];
    if (threadIdx.x < 16) sh[threadIdx.x] = 0;
    __syncthreads();
    for (long long v = blockIdx.x * (long long)blockDim.x + threadIdx.x; v < NV; v += (long long)gridDim.x * blockDim.x) {
        if (((bits[v >> 5] >> (v & 31)) & 1u) == 0) { u64 c = W[v] >> 52; atomicAdd(&sh[c < 15 ? c : 15], 1ULL); }
    }
    __syncthreads();
    if (threadIdx.x < 16) atomicAdd(&h[threadIdx.x], sh[threadIdx.x]);
}

__global__ void class_list_kernel(const u64 *W, const unsigned *bits, int *lists, int *lcnt, int LCAP) {
    for (long long v = blockIdx.x * (long long)blockDim.x + threadIdx.x; v < NV; v += (long long)gridDim.x * blockDim.x) {
        if (((bits[v >> 5] >> (v & 31)) & 1u) == 0) { u64 c = W[v] >> 52;
            if (c >= 1 && c <= 3) { int p = atomicAdd(&lcnt[c - 1], 1); if (p < LCAP) lists[(size_t)(c - 1) * LCAP + p] = (int)v; } }
    }
}

static FILE *g_log = nullptr;
static double PRINT_EVERY = 30.0; static int P1 = 30, P2 = 50;
static void LOG(const char *fmt, ...) {
    char buf[2048]; va_list ap; va_start(ap, fmt); vsnprintf(buf, sizeof buf, fmt, ap); va_end(ap);
    printf("%s\n", buf); fflush(stdout);
    if (g_log) { fprintf(g_log, "%s\n", buf); fflush(g_log); }
}

static std::vector<int> read_i32(const std::string &p) {
    std::ifstream in(p, std::ios::binary | std::ios::ate); size_t n = in.tellg(); in.seekg(0);
    std::vector<int> v(n / 4); in.read((char *)v.data(), n); return v;
}

int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage: ils10d <outdir> <secs> <nw_per_rep> <DMAX> seed1.i32 [seed2.i32 ...]\n"); return 1; }
    std::string outdir = argv[1]; double secs = atof(argv[2]); int NW = atoi(argv[3]); int DMAX = atoi(argv[4]);
    int R = argc - 5;
    std::vector<std::string> seedp; for (int i = 5; i < argc; ++i) seedp.push_back(argv[i]);
    if (getenv("ILS_P1")) P1 = atoi(getenv("ILS_P1")); if (getenv("ILS_P2")) P2 = atoi(getenv("ILS_P2"));
    if (getenv("ILS_PRINT")) PRINT_EVERY = atof(getenv("ILS_PRINT"));
    g_log = fopen((outdir + "/ils10d.log").c_str(), "a");
    CK(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
    const size_t NB = (NV + 31) / 32;
    LOG("=== ILS10D start: R=%d replicas, NW=%d walkers/rep, DMAX=%d, secs=%.0f, VRAM=%.2f GiB ===", R, NW, DMAX, secs,
        (R * ((double)NV * 8 + NB * 4)) / (1 << 30));
    u64 *W; unsigned *bits; long long *gsz; Stats *dst; int *d_ids, *d_conf, *d_center; u64 *d_aud;
    CK(cudaMalloc(&W, (size_t)R * NV * 8)); CK(cudaMalloc(&bits, (size_t)R * NB * 4));
    CK(cudaMalloc(&gsz, R * 8)); CK(cudaMalloc(&dst, sizeof(Stats))); CK(cudaMalloc(&d_aud, 3 * 8));
    CK(cudaMalloc(&d_conf, 65536 * 4)); CK(cudaMalloc(&d_center, R * NW * 4));
    const int LCAP = 1 << 21; int *d_lists, *d_lcnt;
    CK(cudaMalloc(&d_lists, (size_t)R * 3 * LCAP * 4)); CK(cudaMalloc(&d_lcnt, R * 3 * 4));
    std::vector<int> hc(R * NW, -1); CK(cudaMemcpy(d_center, hc.data(), R * NW * 4, cudaMemcpyHostToDevice));
    CK(cudaMemset(W, 0, (size_t)R * NV * 8)); CK(cudaMemset(bits, 0, (size_t)R * NB * 4)); CK(cudaMemset(dst, 0, sizeof(Stats)));
    std::vector<long long> best(R), seedsz(R);
    std::vector<std::vector<unsigned>> bestbits(R, std::vector<unsigned>(NB));
    size_t maxn = 0; std::vector<std::vector<int>> seeds(R);
    for (int r = 0; r < R; ++r) { seeds[r] = read_i32(seedp[r]); maxn = std::max(maxn, seeds[r].size()); }
    CK(cudaMalloc(&d_ids, std::max(maxn, (size_t)1 << 20) * 4));
    auto audit = [&](int r, u64 &sz, u64 &edges, u64 &nconf) {
        CK(cudaMemset(d_aud, 0, 24));
        audit_kernel<<<1024, 256>>>(W + (size_t)r * NV, bits + (size_t)r * NB, d_aud, d_conf, 65536);
        CK(cudaDeviceSynchronize()); u64 h[3]; CK(cudaMemcpy(h, d_aud, 24, cudaMemcpyDeviceToHost));
        sz = h[0]; edges = h[1]; nconf = h[2];
    };
    auto load_set = [&](int r, const std::vector<int> &ids) {
        CK(cudaMemset(W + (size_t)r * NV, 0, (size_t)NV * 8)); CK(cudaMemset(bits + (size_t)r * NB, 0, NB * 4));
        CK(cudaMemcpy(d_ids, ids.data(), ids.size() * 4, cudaMemcpyHostToDevice));
        init_add_kernel<<<2048, 256>>>(W + (size_t)r * NV, bits + (size_t)r * NB, d_ids, (int)ids.size());
        CK(cudaDeviceSynchronize());
    };
    long long record = 0;
    for (int r = 0; r < R; ++r) {
        auto t0 = std::chrono::steady_clock::now();
        load_set(r, seeds[r]);
        u64 sz, e, nc; audit(r, sz, e, nc);
        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        LOG("[seed %d] %s : |S|=%llu edges=%llu (load+audit %.2fs)", r, seedp[r].c_str(), sz, e, dt);
        if (e != 0) { LOG("seed not independent!"); return 2; }
        {   unsigned long long *dh; CK(cudaMalloc(&dh, 16 * 8)); CK(cudaMemset(dh, 0, 128));
            hist_kernel<<<1024, 256>>>(W + (size_t)r * NV, bits + (size_t)r * NB, dh); CK(cudaDeviceSynchronize());
            unsigned long long hh[16]; CK(cudaMemcpy(hh, dh, 128, cudaMemcpyDeviceToHost)); CK(cudaFree(dh));
            std::string hs; for (int i = 0; i < 16; ++i) hs += std::to_string(hh[i]) + " ";
            LOG("[seed %d] non-S cnt histogram (0..15+): %s", r, hs.c_str()); }
        best[r] = seedsz[r] = (long long)sz; record = std::max(record, (long long)sz);
        CK(cudaMemcpy(bestbits[r].data(), bits + (size_t)r * NB, NB * 4, cudaMemcpyDeviceToHost));
        long long g = (long long)sz; CK(cudaMemcpy(gsz + r, &g, 8, cudaMemcpyHostToDevice));
    }
    const long long SEED_RECORD = record;
    auto t0 = std::chrono::steady_clock::now();
    int n_ep = 40; u64 seed = 0xC7C7C7C7ULL; int it = 0; double last_print = -1e9;
    Stats prev{}; memset(&prev, 0, sizeof prev); u64 tot_refill = 0;
    while (true) {
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (el >= secs) break;
        auto k0 = std::chrono::steady_clock::now();
        // tgt mix: p1% plateau (1-tight), p2% 2-tight kick, rest 3-tight kick
        int p1 = P1, p2 = P2;
        CK(cudaMemset(d_lcnt, 0, R * 3 * 4));
        for (int r = 0; r < R; ++r)
            class_list_kernel<<<1024, 256>>>(W + (size_t)r * NV, bits + (size_t)r * NB, d_lists + (size_t)r * 3 * LCAP, d_lcnt + r * 3, LCAP);
        walker_kernel<<<R * NW, NTH>>>(W, bits, gsz, NW, n_ep, seed + (u64)it * 0x9E3779B97F4A7C15ULL, DMAX, p1, p2, dst, d_center,
                                       d_lists, d_lcnt, LCAP);
        CK(cudaDeviceSynchronize());
        double kt = std::chrono::duration<double>(std::chrono::steady_clock::now() - k0).count();
        if (kt < 1.0 && n_ep < 4000) n_ep = (int)(n_ep * 1.5) + 1; else if (kt > 4.0 && n_ep > 4) n_ep = n_ep * 2 / 3;
        it++;
        for (int r = 0; r < R; ++r) {
            {   // global hole refill
                CK(cudaMemset(d_aud, 0, 24));
                free_scan_kernel<<<1024, 256>>>(W + (size_t)r * NV, bits + (size_t)r * NB, d_conf, d_aud, 65536);
                CK(cudaDeviceSynchronize()); u64 nf; CK(cudaMemcpy(&nf, d_aud, 8, cudaMemcpyDeviceToHost));
                if (nf > 0) {
                    refill_kernel<<<1, 256>>>(W + (size_t)r * NV, bits + (size_t)r * NB, d_conf, (int)std::min<u64>(nf, 65536), d_aud + 1);
                    CK(cudaDeviceSynchronize()); u64 na; CK(cudaMemcpy(&na, d_aud + 1, 8, cudaMemcpyDeviceToHost));
                    tot_refill += na;
                }
            }
            u64 sz, e, nc; audit(r, sz, e, nc);
            { long long g = (long long)sz; CK(cudaMemcpy(gsz + r, &g, 8, cudaMemcpyHostToDevice)); }
            if (e > 0) {  // concurrency glitch: drop conflicting S vertices (both ends) & re-audit
                int n = (int)std::min<u64>(nc, 65536);
                rem_list_kernel<<<256, 256>>>(W + (size_t)r * NV, bits + (size_t)r * NB, d_conf, n);
                CK(cudaDeviceSynchronize());
                audit(r, sz, e, nc);
                LOG("[fix r=%d] removed %d conflicting -> |S|=%llu edges=%llu", r, n, sz, e);
                long long g = (long long)sz; CK(cudaMemcpy(gsz + r, &g, 8, cudaMemcpyHostToDevice));
            }
            if (e == 0 && (long long)sz > best[r]) {
                best[r] = (long long)sz;
                CK(cudaMemcpy(bestbits[r].data(), bits + (size_t)r * NB, NB * 4, cudaMemcpyDeviceToHost));
                double eln = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                LOG("[NEW-BEST r=%d t=%.1fs] |S|=%lld (seed %lld, +%lld) rate=%.10f%s", r, eln, best[r], seedsz[r], best[r] - seedsz[r],
                    pow((double)best[r], 0.1), best[r] >= 135092 ? "  >>> BEATS WAVE25 (>=135092) <<<" : "");
                if (best[r] > record) {
                    record = best[r];
                    std::string fn = outdir + "/WIT_ILS10D_r" + std::to_string(r) + "_sz" + std::to_string(best[r]) + ".txt";
                    FILE *f = fopen(fn.c_str(), "w");
                    for (size_t w = 0; w < NB; ++w) { unsigned x = bestbits[r][w]; while (x) { int b = __builtin_ctz(x); fprintf(f, "%lld\n", (long long)w * 32 + b); x &= x - 1; } }
                    fclose(f); LOG("  witness -> %s", fn.c_str());
                }
            }
            if ((long long)sz < best[r] - 40) {  // drift guard: restore best
                std::vector<int> ids; for (size_t w = 0; w < NB; ++w) { unsigned x = bestbits[r][w]; while (x) { int b = __builtin_ctz(x); ids.push_back((int)(w * 32 + b)); x &= x - 1; } }
                load_set(r, ids); long long g = best[r]; CK(cudaMemcpy(gsz + r, &g, 8, cudaMemcpyHostToDevice));
                LOG("[restore r=%d] |S| %llu -> best %lld", r, sz, best[r]);
            }
        }
        double eln = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (eln - last_print > PRINT_EVERY) {
            last_print = eln; Stats h; CK(cudaMemcpy(&h, dst, sizeof h, cudaMemcpyDeviceToHost));
            std::vector<long long> cur(R); CK(cudaMemcpy(cur.data(), gsz, R * 8, cudaMemcpyDeviceToHost));
            std::string cs, bs; for (int r = 0; r < R; ++r) { cs += std::to_string(cur[r]) + " "; bs += std::to_string(best[r]) + " "; }
            LOG("[t=%.0fs it=%d n_ep=%d] cur=[%s] best=[%s] | ep=%llu (%.0f/s) kept0=%llu impr=%llu undone=%llu kicks=%llu sw12=%llu conf=%llu netsum=%lld refill=%llu",
                eln, it, n_ep, cs.c_str(), bs.c_str(), h.episodes, h.episodes / eln,
                h.kept0, h.improved, h.undone, h.kicks, h.swaps12, h.conflicts, h.netsum, tot_refill);
            prev = h;
        }
    }
    long long fb = 0; for (int r = 0; r < R; ++r) fb = std::max(fb, best[r]);
    LOG("=== ILS10D done: best per replica: %lld %lld %lld %lld | overall %lld (seed record %lld) ===",
        best[0], R > 1 ? best[1] : 0, R > 2 ? best[2] : 0, R > 3 ? best[3] : 0, fb, SEED_RECORD);
    return 0;
}
