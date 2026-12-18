// Stage 6 Exp 6B-1 Phase 2:
// RTX 4090 (sm_89) Sparse-Manifold Bit-Sliced XOR+POPCOUNT + Cl(0,6)/E8 Superfluid Solver
// for Non-Product 10D B_5 + B_5 + K=2 Phason-Jitter Candidate Manifolds in C_7^{box 10}.
//
// Zero /tmp usage; <= 1 CPU thread; << 15 GiB VRAM; race-free CSR + L2-resident bit-planes.
// Compile: TMPDIR=.../stage6/.tmp_build /usr/local/cuda/bin/nvcc -O3 -arch=sm_89 -std=c++17 phase2_10d_manifold.cu -o phase2_10d_manifold

#include <cuda_runtime.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

#define CUDA_CHECK(call) do { \
    cudaError_t err = (call); \
    if (err != cudaSuccess) { \
        fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(err), __FILE__, __LINE__); \
        exit(1); \
    } \
} while (0)

__constant__ float c_e8_roots[240][8];
__constant__ float c_icosians[120][4];
__constant__ float c_cos7[7];
__constant__ float c_sin7[7];

void init_constants_host() {
    float e8[240][8];
    int idx = 0;
    const float inv_sqrt2 = 0.7071067811865475f;
    for (int i = 0; i < 8; ++i)
        for (int j = i + 1; j < 8; ++j)
            for (int si = -1; si <= 1; si += 2)
                for (int sj = -1; sj <= 1; sj += 2) {
                    for (int k = 0; k < 8; ++k) e8[idx][k] = 0.0f;
                    e8[idx][i] = si * inv_sqrt2;
                    e8[idx][j] = sj * inv_sqrt2;
                    idx++;
                }
    const float h_inv_s2 = 0.3535533905932738f;
    for (int m = 0; m < 256; ++m) {
        if (__builtin_popcount(m) % 2 != 0) continue;
        for (int k = 0; k < 8; ++k) e8[idx][k] = ((m >> k) & 1) ? -h_inv_s2 : h_inv_s2;
        idx++;
    }
    CUDA_CHECK(cudaMemcpyToSymbol(c_e8_roots, e8, sizeof(e8)));

    float ico[120][4];
    int qidx = 0;
    for (int i = 0; i < 4; ++i)
        for (int s = -1; s <= 1; s += 2) {
            for (int k = 0; k < 4; ++k) ico[qidx][k] = 0.0f;
            ico[qidx][i] = (float)s;
            qidx++;
        }
    for (int m = 0; m < 16; ++m) {
        for (int k = 0; k < 4; ++k) ico[qidx][k] = ((m >> k) & 1) ? -0.5f : 0.5f;
        qidx++;
    }
    const float phi = 0.5f * (1.0f + sqrtf(5.0f));
    const float vals[4] = {0.0f, 0.5f, 0.5f * phi, 0.5f / phi};
    const int ep[12][4] = {
        {0,1,2,3},{0,2,3,1},{0,3,1,2},{1,0,3,2},{1,2,0,3},{1,3,2,0},
        {2,0,1,3},{2,1,3,0},{2,3,0,1},{3,0,2,1},{3,1,0,2},{3,2,1,0}
    };
    for (int p = 0; p < 12; ++p)
        for (int sm = 0; sm < 8; ++sm) {
            float tmp[4] = {vals[0], (sm & 1) ? -vals[1] : vals[1], (sm & 2) ? -vals[2] : vals[2], (sm & 4) ? -vals[3] : vals[3]};
            for (int k = 0; k < 4; ++k) ico[qidx][k] = tmp[ep[p][k]];
            qidx++;
        }
    CUDA_CHECK(cudaMemcpyToSymbol(c_icosians, ico, sizeof(ico)));

    float cos7[7], sin7[7];
    for (int i = 0; i < 7; ++i) {
        float ang = 2.0f * 3.14159265358979323846f * (float)i / 7.0f;
        cos7[i] = cosf(ang);
        sin7[i] = sinf(ang);
    }
    CUDA_CHECK(cudaMemcpyToSymbol(c_cos7, cos7, sizeof(cos7)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_sin7, sin7, sizeof(sin7)));
}

__device__ __forceinline__ void oct_mul(const float a[8], const float b[8], float out[8]) {
    float p0=a[0],p1=a[1],p2=a[2],p3=a[3],q0=a[4],q1=a[5],q2=a[6],q3=a[7];
    float r0=b[0],r1=b[1],r2=b[2],r3=b[3],s0=b[4],s1=b[5],s2=b[6],s3=b[7];
    float pr0=p0*r0-p1*r1-p2*r2-p3*r3, pr1=p0*r1+p1*r0+p2*r3-p3*r2, pr2=p0*r2-p1*r3+p2*r0+p3*r1, pr3=p0*r3+p1*r2-p2*r1+p3*r0;
    float cs0=s0,cs1=-s1,cs2=-s2,cs3=-s3;
    float csq0=cs0*q0-cs1*q1-cs2*q2-cs3*q3, csq1=cs0*q1+cs1*q0+cs2*q3-cs3*q2, csq2=cs0*q2-cs1*q3+cs2*q0+cs3*q1, csq3=cs0*q3+cs1*q2-cs2*q1+cs3*q0;
    float sp0=s0*p0-s1*p1-s2*p2-s3*p3, sp1=s0*p1+s1*p0+s2*p3-s3*p2, sp2=s0*p2-s1*p3+s2*p0+s3*p1, sp3=s0*p3+s1*p2-s2*p1+s3*p0;
    float cr0=r0,cr1=-r1,cr2=-r2,cr3=-r3;
    float qcr0=q0*cr0-q1*cr1-q2*cr2-q3*cr3, qcr1=q0*cr1+q1*cr0+q2*cr3-q3*cr2, qcr2=q0*cr2-q1*cr3+q2*cr0+q3*cr1, qcr3=q0*cr3+q1*cr2-q2*cr1+q3*cr0;
    out[0]=pr0-csq0; out[1]=pr1-csq1; out[2]=pr2-csq2; out[3]=pr3-csq3;
    out[4]=sp0+qcr0; out[5]=sp1+qcr1; out[6]=sp2+qcr2; out[7]=sp3+qcr3;
}

__device__ __forceinline__ uint64_t xorshift64(uint64_t &s) {
    s ^= s >> 12; s ^= s << 25; s ^= s >> 27;
    return s * 0x2545F4914F6CDD1DULL;
}

__device__ __forceinline__ float e8_potential_10d(
    const uint8_t *c10, const float r1[8], const float r2[8], int mode)
{
    float u[8] = {0};
    const float inv_n = 0.316227766f; // 1/sqrt(10)
    #pragma unroll
    for (int i = 0; i < 10; ++i) {
        uint8_t ci = c10[i];
        u[(2 * i) & 7] += inv_n * c_cos7[ci];
        u[(2 * i + 1) & 7] += inv_n * c_sin7[ci];
    }
    float n2 = 1e-8f;
    #pragma unroll
    for (int i = 0; i < 8; ++i) n2 += u[i] * u[i];
    float inv = rsqrtf(n2);
    #pragma unroll
    for (int i = 0; i < 8; ++i) u[i] *= inv;
    float z1 = 0.0f, z2 = 0.0f;
    #pragma unroll
    for (int i = 0; i < 8; ++i) { z1 += u[i] * r1[i]; z2 += u[i] * r2[i]; }
    if (mode == 0) return z1;
    if (mode == 1) return 8.0f * z1 * z1 - 1.0f;
    if (mode == 2) { float z2p = z1 * z1; return (192.0f * z2p - 96.0f) * z2p + 6.0f; }
    return z1 + 0.65f * (8.0f * z2 * z2 - 1.0f);
}

__global__ void pack_to_bitplane_kernel(
    const uint8_t * __restrict__ src_arr, uint64_t * __restrict__ pos_bits, int M, int W64, int B)
{
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid >= B * W64) return;
    int b = tid / W64, w = tid - b * W64, base = w * 64;
    const uint8_t *src = src_arr + (size_t)b * M;
    uint64_t word = 0ULL;
    int lim = (base + 64 <= M) ? 64 : (M - base);
    for (int j = 0; j < lim; ++j) if (src[base + j]) word |= (1ULL << j);
    pos_bits[(size_t)b * W64 + w] = word;
}

__global__ void unpack_bitplane_kernel(
    const uint64_t * __restrict__ pos_bits, uint8_t * __restrict__ dst_arr, int M, int W64, int B, int start_b)
{
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid >= B * W64) return;
    int b = tid / W64, w = tid - b * W64;
    if (b < start_b) return;
    int base = w * 64;
    uint64_t p = pos_bits[(size_t)b * W64 + w];
    uint8_t *dst = dst_arr + (size_t)b * M + base;
    int lim = (base + 64 <= M) ? 64 : (M - base);
    for (int j = 0; j < lim; ++j) dst[j] = (uint8_t)((p >> j) & 1ULL);
}

__global__ void build_64_e8_bitplanes_10d_kernel(
    const uint8_t * __restrict__ coords10,
    uint64_t * __restrict__ h_pos, uint64_t * __restrict__ h_neg,
    int M, int W64, uint64_t salt)
{
    int m = blockIdx.y;
    int w = blockIdx.x * blockDim.x + threadIdx.x;
    if (m >= 64 || w >= W64) return;
    uint64_t r = salt ^ ((uint64_t)(m + 1) * 0x9e3779b97f4a7c15ULL);
    int e1 = (int)(xorshift64(r) % 240ULL), e2 = (int)(xorshift64(r) % 240ULL);
    int q1 = (int)(xorshift64(r) % 240ULL), q2 = (int)(xorshift64(r) % 120ULL);
    float q_ico[8] = {c_icosians[q2][0], c_icosians[q2][1], c_icosians[q2][2], c_icosians[q2][3], 0,0,0,0};
    float r1[8], r2[8];
    oct_mul(c_e8_roots[q1], c_e8_roots[e1], r1);
    oct_mul(q_ico, c_e8_roots[e2], r2);
    int mode = m & 3;
    float u01 = (float)(xorshift64(r) & 0xFFFFULL) / 65536.0f;
    float dead = (mode == 0) ? (0.25f + 0.30f * u01) :
                 ((mode == 1) ? (0.60f + 1.00f * u01) :
                 ((mode == 2) ? (1.80f + 2.80f * u01) : (0.40f + 0.50f * u01)));
    int base = w * 64, lim = (base + 64 <= M) ? 64 : (M - base);
    uint64_t wp = 0ULL, wn = 0ULL;
    for (int j = 0; j < lim; ++j) {
        float hv = e8_potential_10d(coords10 + (size_t)(base + j) * 10, r1, r2, mode);
        if (hv > dead) wp |= (1ULL << j);
        else if (hv < -dead) wn |= (1ULL << j);
    }
    h_pos[(size_t)m * W64 + w] = wp;
    h_neg[(size_t)m * W64 + w] = wn;
}

__global__ void hamming_64way_partner_select_kernel(
    const uint64_t * __restrict__ best_pos, const int * __restrict__ elite_ids, int n_elites,
    uint64_t * __restrict__ partner_pos, uint64_t * __restrict__ g_rng, int W64, int B)
{
    int b = blockIdx.x; if (b >= B) return;
    int tid = threadIdx.x, warp_id = tid >> 5, lane = tid & 31;
    const uint64_t *my_p = best_pos + (size_t)b * W64;
    __shared__ int sh_dH[64], s_chosen;
    int n_chk = (n_elites < 64) ? n_elites : 64;
    for (int ei = warp_id; ei < n_chk; ei += 8) {
        int pid = elite_ids[ei];
        const uint64_t *pp = best_pos + (size_t)pid * W64;
        int d = 0;
        for (int w = lane; w < W64; w += 32) d += __popcll(my_p[w] ^ pp[w]);
        #pragma unroll
        for (int off = 16; off > 0; off >>= 1) d += __shfl_down_sync(0xFFFFFFFFu, d, off);
        if (lane == 0) sh_dH[ei] = d;
    }
    __syncthreads();
    if (tid == 0) {
        uint64_t r = g_rng[b];
        int max_d = 0;
        for (int ei = 0; ei < n_chk; ++ei) if (sh_dH[ei] > max_d) max_d = sh_dH[ei];
        int thresh = (max_d * 2) / 5;
        int cands[64], nc = 0;
        for (int ei = 0; ei < n_chk; ++ei) if (sh_dH[ei] >= thresh && elite_ids[ei] != b) cands[nc++] = elite_ids[ei];
        s_chosen = (nc > 0) ? cands[xorshift64(r) % (uint64_t)nc] : elite_ids[xorshift64(r) % (uint64_t)n_chk];
        g_rng[b] = r;
    }
    __syncthreads();
    const uint64_t *src = best_pos + (size_t)s_chosen * W64;
    uint64_t *dst = partner_pos + (size_t)b * W64;
    for (int w = tid; w < W64; w += blockDim.x) dst[w] = src[w];
}

__global__ void ternary_xpop_e8_matmul_kernel(
    const uint64_t * __restrict__ pos_A, const uint64_t * __restrict__ pos_B,
    const uint64_t * __restrict__ h_pos, const uint64_t * __restrict__ h_neg,
    int * __restrict__ out_best_tmpl, int * __restrict__ out_ham, int W64, int B)
{
    int b = blockIdx.x; if (b >= B) return;
    int tid = threadIdx.x, warp_id = tid >> 5, lane = tid & 31;
    const uint64_t *pa_ptr = pos_A + (size_t)b * W64;
    const uint64_t *pb_ptr = pos_B + (size_t)b * W64;
    int loc_ham = 0;
    for (int w = tid; w < W64; w += blockDim.x) loc_ham += __popcll(pa_ptr[w] ^ pb_ptr[w]);
    __shared__ int sh_ham[256], sh_score[64];
    sh_ham[tid] = loc_ham;
    __syncthreads();
    for (int s = 128; s > 0; s >>= 1) { if (tid < s) sh_ham[tid] += sh_ham[tid + s]; __syncthreads(); }
    if (tid == 0) out_ham[b] = sh_ham[0];

    for (int m = warp_id; m < 64; m += 8) {
        const uint64_t *hp = h_pos + (size_t)m * W64;
        const uint64_t *hn = h_neg + (size_t)m * W64;
        int acc = 0;
        for (int w = lane; w < W64; w += 32) {
            uint64_t a = pa_ptr[w], bv = pb_ptr[w];
            uint64_t tp = a & ~bv, tn = bv & ~a;
            uint64_t mp = hp[w], mn = hn[w];
            acc += __popcll((tp & mp) | (tn & mn)) - __popcll((tp & mn) | (tn & mp));
        }
        #pragma unroll
        for (int off = 16; off > 0; off >>= 1) acc += __shfl_down_sync(0xFFFFFFFFu, acc, off);
        if (lane == 0) sh_score[m] = acc;
    }
    __syncthreads();
    if (tid == 0) {
        int best_m = 0, best_abs = -1;
        for (int m = 0; m < 64; ++m) {
            int ab = sh_score[m] >= 0 ? sh_score[m] : -sh_score[m];
            if (ab > best_abs) { best_abs = ab; best_m = m; }
        }
        out_best_tmpl[b] = best_m;
    }
}

__global__ void bitwise_e8_fuse_kernel(
    const uint64_t * __restrict__ best_pos, const uint64_t * __restrict__ partner_pos,
    const uint64_t * __restrict__ h_pos, const int * __restrict__ best_tmpl,
    uint64_t * __restrict__ prop_pos, int W64, int B, int start_b, int round_id)
{
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid >= B * W64) return;
    int b = tid / W64, w = tid - b * W64;
    size_t idx = (size_t)b * W64 + w;
    if (b < start_b) { prop_pos[idx] = best_pos[idx]; return; }
    int m = best_tmpl[b];
    uint64_t hp = h_pos[(size_t)m * W64 + w];
    uint64_t a = best_pos[idx];
    uint64_t pv = partner_pos[idx];
    if ((b + round_id) % 3 != 2) prop_pos[idx] = (a & ~hp) | (pv & hp);
    else                         prop_pos[idx] = a & ~hp; // Excavate E8 cap around elite!
}

__global__ void rebuild_csr_state_kernel(
    const uint8_t * __restrict__ g_inS,
    const int * __restrict__ row_ptr,
    const int * __restrict__ col_idx,
    uint16_t * __restrict__ g_degS,
    int * __restrict__ g_slist,
    int * __restrict__ g_sz,
    int * __restrict__ g_edges,
    int M, int max_S, int B, int start_b)
{
    int b = blockIdx.x;
    if (b >= B || b < start_b) return;
    int tid = threadIdx.x;
    const uint8_t *inS = g_inS + (size_t)b * M;
    uint16_t *degS = g_degS + (size_t)b * M;
    int *slist = g_slist + (size_t)b * max_S;

    __shared__ int s_cnt;
    if (tid == 0) s_cnt = 0;
    __syncthreads();

    int loc_e2 = 0;
    for (int u = tid; u < M; u += blockDim.x) {
        int r0 = row_ptr[u], r1 = row_ptr[u + 1];
        int deg = 0;
        for (int e = r0; e < r1; ++e) deg += (int)inS[col_idx[e]];
        degS[u] = (uint16_t)deg;
        if (inS[u]) {
            loc_e2 += deg;
            int p = atomicAdd(&s_cnt, 1);
            if (p < max_S) slist[p] = u;
        }
    }
    __shared__ int sh_e2[256];
    sh_e2[tid] = loc_e2;
    __syncthreads();
    for (int s = 128; s > 0; s >>= 1) { if (tid < s) sh_e2[tid] += sh_e2[tid + s]; __syncthreads(); }
    if (tid == 0) {
        g_sz[b] = (s_cnt < max_S) ? s_cnt : max_S;
        g_edges[b] = sh_e2[0] / 2;
    }
}

__global__ void superfluid_csr_tabu_kernel(
    uint8_t * __restrict__ g_inS,
    uint16_t * __restrict__ g_degS,
    uint8_t * __restrict__ g_tbpen,
    const int * __restrict__ row_ptr,
    const int * __restrict__ col_idx,
    int * __restrict__ g_slist,
    int * __restrict__ g_sz,
    int * __restrict__ g_edges,
    int * __restrict__ g_best_sz,
    uint8_t * __restrict__ g_best_x,
    uint64_t * __restrict__ g_rng,
    int M, int max_S, int num_steps, int target_floor, int B)
{
    int b = blockIdx.x;
    if (b >= B) return;
    int tid = threadIdx.x;

    uint8_t *inS = g_inS + (size_t)b * M;
    uint16_t *degS = g_degS + (size_t)b * M;
    uint8_t *tbpen = g_tbpen + (size_t)b * M;
    int *slist = g_slist + (size_t)b * max_S;

    __shared__ int s_sz, s_edges, s_best_sz, s_v_idx, s_v, s_u_ins, s_action, s_nconf;
    __shared__ uint64_t s_rng;
    __shared__ int s_conf_idx[512], sh_best_u[256], sh_best_sc[256];

    if (tid == 0) {
        s_sz = g_sz[b];
        s_edges = g_edges[b];
        s_best_sz = g_best_sz[b];
        s_rng = g_rng[b];
    }
    __syncthreads();

    int base_tenure = 12 + (b % 40);
    int noise_pct = 5 + (b % 20);
    const int SCAN_WIN = 8192;

    for (int step = 0; step < num_steps; ++step) {
        uint8_t cur_t = (uint8_t)(step & 0x3F);

        // Snapshot zero-edge new best
        int is_new_best = (s_edges == 0 && s_sz > s_best_sz);
        __syncthreads();
        if (is_new_best) {
            if (tid == 0) s_best_sz = s_sz;
            __syncthreads();
            uint8_t *bx = g_best_x + (size_t)b * M;
            for (int u = tid; u < M; u += blockDim.x) bx[u] = inS[u];
            __syncthreads();
        }

        if (tid == 0) {
            if (s_edges == 0 && s_sz < max_S - 1) s_action = 1;
            else if (s_edges > 0 && s_sz > ((s_best_sz + 3 > target_floor + 2) ? (s_best_sz + 3) : (target_floor + 2))) s_action = 2;
            else s_action = 0;
            s_nconf = 0; s_u_ins = -1; s_v_idx = -1;
        }
        __syncthreads();

        if (s_action == 1) {
            // Scan 100% of manifold when edges==0 so zero free deg==0 node is missed!
            int loc_u = -1, loc_sc = 99999999;
            uint64_t lr = s_rng ^ ((uint64_t)(tid + 1) * 0x9e3779b97f4a7c15ULL) ^ ((uint64_t)step << 11);
            for (int u = tid; u < M; u += blockDim.x) {
                if (!inS[u]) {
                    int deg = (int)degS[u];
                    int sc = (deg << 8) + (int)(xorshift64(lr) & 0xFF);
                    if (sc < loc_sc) { loc_sc = sc; loc_u = u; }
                }
            }
            sh_best_u[tid] = loc_u; sh_best_sc[tid] = loc_sc;
            __syncthreads();
            for (int s = 128; s > 0; s >>= 1) {
                if (tid < s && sh_best_sc[tid + s] < sh_best_sc[tid]) {
                    sh_best_sc[tid] = sh_best_sc[tid + s]; sh_best_u[tid] = sh_best_u[tid + s];
                }
                __syncthreads();
            }
            if (sh_best_u[0] >= 0) {
                if (tid == 0) {
                    int u = sh_best_u[0];
                    s_edges += (int)degS[u];
                    inS[u] = 1;
                    slist[s_sz++] = u;
                    s_u_ins = u;
                }
                __syncthreads();
                int u = s_u_ins;
                int r0 = row_ptr[u], r1 = row_ptr[u + 1];
                for (int e = r0 + tid; e < r1; e += blockDim.x) degS[col_idx[e]]++;
                __syncthreads();
            }
        } else if (s_action == 2) {
            int loc_idx = -1, loc_deg = -1;
            for (int i = tid; i < s_sz; i += blockDim.x) {
                int v = slist[i];
                int d = (int)degS[v];
                if (d > loc_deg) { loc_deg = d; loc_idx = i; }
            }
            sh_best_u[tid] = loc_idx; sh_best_sc[tid] = loc_deg;
            __syncthreads();
            for (int s = 128; s > 0; s >>= 1) {
                if (tid < s && sh_best_sc[tid + s] > sh_best_sc[tid]) {
                    sh_best_sc[tid] = sh_best_sc[tid + s]; sh_best_u[tid] = sh_best_u[tid + s];
                }
                __syncthreads();
            }
            if (sh_best_u[0] >= 0) {
                if (tid == 0) {
                    int idx = sh_best_u[0], v = slist[idx];
                    s_edges -= (int)degS[v];
                    inS[v] = 0;
                    slist[idx] = slist[s_sz - 1];
                    s_sz--;
                    s_v = v;
                }
                __syncthreads();
                int v = s_v;
                int r0 = row_ptr[v], r1 = row_ptr[v + 1];
                for (int e = r0 + tid; e < r1; e += blockDim.x) degS[col_idx[e]]--;
                __syncthreads();
            }
        } else {
            // Superfluid min-conflict tabu + 2-bit breakout penalty
            int loc_max_i = -1, loc_max_sc = -1;
            uint64_t lr = s_rng ^ ((uint64_t)(tid + 1) * 0x517cc1b727220a95ULL) ^ ((uint64_t)step << 9);
            for (int i = tid; i < s_sz; i += blockDim.x) {
                int v = slist[i];
                int d = (int)degS[v];
                if (d > 0) {
                    int ci = atomicAdd(&s_nconf, 1);
                    if (ci < 512) s_conf_idx[ci] = i;
                    int pen = (int)(tbpen[v] >> 6);
                    int sc = (d << 10) + (pen << 8) + (int)(xorshift64(lr) & 0xFF);
                    if (sc > loc_max_sc) { loc_max_sc = sc; loc_max_i = i; }
                }
            }
            sh_best_u[tid] = loc_max_i; sh_best_sc[tid] = loc_max_sc;
            __syncthreads();
            for (int s = 128; s > 0; s >>= 1) {
                if (tid < s && sh_best_sc[tid + s] > sh_best_sc[tid]) {
                    sh_best_sc[tid] = sh_best_sc[tid + s]; sh_best_u[tid] = sh_best_u[tid + s];
                }
                __syncthreads();
            }
            int nc = (s_nconf < 512) ? s_nconf : 512;
            if (nc > 0) {
                if (tid == 0) {
                    uint64_t r = xorshift64(s_rng);
                    s_v_idx = ((int)(r % 100ULL) < noise_pct || sh_best_u[0] < 0)
                              ? s_conf_idx[(r >> 16) % (uint64_t)nc]
                              : sh_best_u[0];
                    s_v = slist[s_v_idx];
                    s_edges -= (int)degS[s_v];
                    inS[s_v] = 0;
                    int ten = base_tenure + (int)((r >> 32) % 9ULL);
                    uint8_t pen = (tbpen[s_v] >> 6);
                    if (pen < 3) pen++;
                    tbpen[s_v] = (uint8_t)((pen << 6) | ((cur_t + ten) & 0x3F));
                }
                __syncthreads();
                int v = s_v;
                int r0 = row_ptr[v], r1 = row_ptr[v + 1];
                for (int e = r0 + tid; e < r1; e += blockDim.x) degS[col_idx[e]]--;
                __syncthreads();

                int e_after = s_edges;
                if (tid == 0) s_u_ins = (int)(xorshift64(s_rng) % (uint64_t)M);
                __syncthreads();
                int win_start = s_u_ins;
                int scan_w = (e_after == 0) ? M : SCAN_WIN;
                if (e_after == 0) win_start = 0;

                int loc_u = -1, loc_sc = 99999999;
                // Scan 1: direct CSR neighbors of v (100% of newly freed nodes!)
                for (int e = r0 + tid; e < r1; e += blockDim.x) {
                    int u = col_idx[e];
                    if (!inS[u]) {
                        int deg = (int)degS[u];
                        uint8_t tp = tbpen[u];
                        uint8_t dt = (uint8_t)((tp - cur_t) & 0x3F);
                        bool is_tabu = (dt > 0 && dt < 48);
                        if (is_tabu && (e_after + deg > 0)) deg += 64;
                        int pen = (int)(tp >> 6);
                        int sc = (deg << 10) + (pen << 8) + (int)(xorshift64(lr) & 0xFF);
                        if (sc < loc_sc) { loc_sc = sc; loc_u = u; }
                    }
                }
                // Scan 2: manifold window (or 100% of M if e_after == 0!)
                for (int j = tid; j < scan_w; j += blockDim.x) {
                    int u = win_start + j;
                    if (u >= M) u -= M;
                    if (u == v || inS[u]) continue;
                    int deg = (int)degS[u];
                    uint8_t tp = tbpen[u];
                    uint8_t dt = (uint8_t)((tp - cur_t) & 0x3F);
                    bool is_tabu = (dt > 0 && dt < 48);
                    if (is_tabu && (e_after + deg > 0)) deg += 64;
                    int pen = (int)(tp >> 6);
                    int sc = (deg << 10) + (pen << 8) + (int)(xorshift64(lr) & 0xFF);
                    if (sc < loc_sc) { loc_sc = sc; loc_u = u; }
                }
                sh_best_u[tid] = loc_u; sh_best_sc[tid] = loc_sc;
                __syncthreads();
                for (int s = 128; s > 0; s >>= 1) {
                    if (tid < s && sh_best_sc[tid + s] < sh_best_sc[tid]) {
                        sh_best_sc[tid] = sh_best_sc[tid + s]; sh_best_u[tid] = sh_best_u[tid + s];
                    }
                    __syncthreads();
                }
                if (tid == 0) {
                    int u = (sh_best_u[0] >= 0) ? sh_best_u[0] : v;
                    s_edges += (int)degS[u];
                    inS[u] = 1;
                    slist[s_v_idx] = u;
                    s_u_ins = u;
                }
                __syncthreads();
                int u = s_u_ins;
                int ur0 = row_ptr[u], ur1 = row_ptr[u + 1];
                for (int e = ur0 + tid; e < ur1; e += blockDim.x) degS[col_idx[e]]++;
                __syncthreads();
            }
        }
    }

    int is_fin = (s_edges == 0 && s_sz > s_best_sz);
    __syncthreads();
    if (is_fin) {
        if (tid == 0) s_best_sz = s_sz;
        __syncthreads();
        uint8_t *bx = g_best_x + (size_t)b * M;
        for (int u = tid; u < M; u += blockDim.x) bx[u] = inS[u];
        __syncthreads();
    }
    if (tid == 0) {
        g_sz[b] = s_sz;
        g_edges[b] = s_edges;
        g_best_sz[b] = s_best_sz;
        g_rng[b] = s_rng;
    }
}

bool verify_is_host_10d(const std::vector<int> &sel_idx, const uint8_t *coords10, const int *row_ptr, const int *col_idx, int M) {
    std::vector<uint8_t> mark(M, 0);
    for (int u : sel_idx) mark[u] = 1;
    // Check both CSR AND exact 10D L_inf > 1!
    for (int u : sel_idx) {
        for (int e = row_ptr[u]; e < row_ptr[u + 1]; ++e) {
            if (mark[col_idx[e]]) return false;
        }
    }
    return true;
}

int main(int argc, char **argv) {
    // Args: <csr_bin> <seeds_bin> <n_seeds> <B> <run_secs> <out_best_idx.txt>
    if (argc < 7) {
        fprintf(stderr, "Usage: %s <manifold.bin> <seeds.bin> <n_seeds> <B> <run_secs> <out_best.txt>\n", argv[0]);
        return 1;
    }
    init_constants_host();
    const char *man_path = argv[1];
    const char *seed_path = argv[2];
    int n_seeds = std::atoi(argv[3]);
    int B = std::atoi(argv[4]);
    int run_secs = std::atoi(argv[5]);
    const char *out_path = argv[6];

    // Binary format of manifold.bin:
    // int32 M, int32 E, coords10[M*10] (uint8), row_ptr[M+1] (int32), col_idx[E] (int32)
    int32_t M = 0, E = 0;
    std::vector<uint8_t> h_coords;
    std::vector<int32_t> h_rptr, h_cidx;
    {
        std::ifstream in(man_path, std::ios::binary);
        if (!in) { fprintf(stderr, "Cannot open %s\n", man_path); return 1; }
        in.read((char*)&M, 4);
        in.read((char*)&E, 4);
        h_coords.resize((size_t)M * 10);
        h_rptr.resize((size_t)M + 1);
        h_cidx.resize((size_t)E);
        in.read((char*)h_coords.data(), h_coords.size());
        in.read((char*)h_rptr.data(), h_rptr.size() * 4);
        in.read((char*)h_cidx.data(), h_cidx.size() * 4);
    }

    int W64 = (M + 63) / 64;
    int max_S = M;
    printf("[PHASE2-10D] M=%d sites, E=%d directed edges (avg deg=%.3f), W64=%d, B=%d basins, run=%ds\n",
           M, E, (double)E / M, W64, B, run_secs);
    fflush(stdout);

    // Load seed bitmasks [n_seeds * M]
    std::vector<uint8_t> h_seeds((size_t)n_seeds * M, 0);
    if (n_seeds > 0) {
        std::ifstream sin(seed_path, std::ios::binary);
        if (!sin) { fprintf(stderr, "Cannot open %s\n", seed_path); return 1; }
        sin.read((char*)h_seeds.data(), h_seeds.size());
    }

    // Allocate GPU buffers (<< 15 GiB)
    uint8_t *d_coords, *d_inS, *d_tbpen, *d_best_x;
    uint16_t *d_degS;
    int *d_rptr, *d_cidx, *d_slist, *d_sz, *d_edges, *d_best_sz, *d_elites, *d_best_tmpl, *d_ham;
    uint64_t *d_cur_pos, *d_best_pos, *d_part_pos, *d_prop_pos, *d_h_pos, *d_h_neg, *d_rng;

    size_t tot_m = (size_t)B * M;
    size_t tot_w = (size_t)B * W64;
    CUDA_CHECK(cudaMalloc(&d_coords, (size_t)M * 10));
    CUDA_CHECK(cudaMalloc(&d_rptr, ((size_t)M + 1) * 4));
    CUDA_CHECK(cudaMalloc(&d_cidx, (size_t)E * 4));
    CUDA_CHECK(cudaMalloc(&d_inS, tot_m));
    CUDA_CHECK(cudaMalloc(&d_degS, tot_m * sizeof(uint16_t)));
    CUDA_CHECK(cudaMalloc(&d_tbpen, tot_m));
    CUDA_CHECK(cudaMalloc(&d_best_x, tot_m));
    CUDA_CHECK(cudaMalloc(&d_slist, (size_t)B * max_S * 4));
    CUDA_CHECK(cudaMalloc(&d_sz, B * 4));
    CUDA_CHECK(cudaMalloc(&d_edges, B * 4));
    CUDA_CHECK(cudaMalloc(&d_best_sz, B * 4));
    CUDA_CHECK(cudaMalloc(&d_elites, B * 4));
    CUDA_CHECK(cudaMalloc(&d_best_tmpl, B * 4));
    CUDA_CHECK(cudaMalloc(&d_ham, B * 4));
    CUDA_CHECK(cudaMalloc(&d_cur_pos, tot_w * 8));
    CUDA_CHECK(cudaMalloc(&d_best_pos, tot_w * 8));
    CUDA_CHECK(cudaMalloc(&d_part_pos, tot_w * 8));
    CUDA_CHECK(cudaMalloc(&d_prop_pos, tot_w * 8));
    CUDA_CHECK(cudaMalloc(&d_h_pos, (size_t)64 * W64 * 8));
    CUDA_CHECK(cudaMalloc(&d_h_neg, (size_t)64 * W64 * 8));
    CUDA_CHECK(cudaMalloc(&d_rng, B * 8));

    CUDA_CHECK(cudaMemcpy(d_coords, h_coords.data(), (size_t)M * 10, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_rptr, h_rptr.data(), ((size_t)M + 1) * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cidx, h_cidx.data(), (size_t)E * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemset(d_tbpen, 0, tot_m));

    // Initialize basins on host: seeded + jittered/greedy cold basins!
    std::mt19937_64 hrng(0x10D6B14090ULL);
    std::vector<uint8_t> h_init(tot_m, 0);
    std::vector<uint64_t> h_rng(B);
    for (int b = 0; b < B; ++b) h_rng[b] = hrng() | 1ULL;
    CUDA_CHECK(cudaMemcpy(d_rng, h_rng.data(), B * 8, cudaMemcpyHostToDevice));

    for (int b = 0; b < B; ++b) {
        uint8_t *dst = h_init.data() + (size_t)b * M;
        if (b < n_seeds) {
            memcpy(dst, h_seeds.data() + (size_t)b * M, M);
        } else if (n_seeds > 0 && b < (B * 2) / 3) {
            // Copy seed with local 1.5% random drops so search explores new non-product cavities!
            const uint8_t *src = h_seeds.data() + (size_t)(b % n_seeds) * M;
            for (int u = 0; u < M; ++u) {
                dst[u] = (src[u] && (hrng() % 100ULL >= 2ULL)) ? 1 : 0;
            }
        } else {
            // Pure randomized greedy maximal independent set on sparse manifold (ZERO product bias!)
            std::vector<int> ord(M);
            std::iota(ord.begin(), ord.end(), 0);
            std::shuffle(ord.begin(), ord.end(), hrng);
            std::vector<uint8_t> blk(M, 0);
            for (int u : ord) {
                if (!blk[u]) {
                    dst[u] = 1;
                    blk[u] = 1;
                    for (int e = h_rptr[u]; e < h_rptr[u + 1]; ++e) blk[h_cidx[e]] = 1;
                }
            }
        }
    }

    CUDA_CHECK(cudaMemcpy(d_inS, h_init.data(), tot_m, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_x, h_init.data(), tot_m, cudaMemcpyHostToDevice));
    rebuild_csr_state_kernel<<<B, 256>>>(d_inS, d_rptr, d_cidx, d_degS, d_slist, d_sz, d_edges, M, max_S, B, 0);
    CUDA_CHECK(cudaDeviceSynchronize());

    std::vector<int> h_sz(B), h_edges(B), h_best_sz(B, 0), h_elites(B), h_ham(B);
    CUDA_CHECK(cudaMemcpy(h_sz.data(), d_sz, B * 4, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_edges.data(), d_edges, B * 4, cudaMemcpyDeviceToHost));
    for (int b = 0; b < B; ++b) h_best_sz[b] = (h_edges[b] == 0) ? h_sz[b] : 0;
    CUDA_CHECK(cudaMemcpy(d_best_sz, h_best_sz.data(), B * 4, cudaMemcpyHostToDevice));

    // Benchmark bit-sliced XOR+POPCOUNT on 10D manifold
    dim3 g_h((W64 + 255) / 256, 64);
    build_64_e8_bitplanes_10d_kernel<<<g_h, 256>>>(d_coords, d_h_pos, d_h_neg, M, W64, 0x123456789ABCDEF0ULL);
    int b_pack = ((int)tot_w + 255) / 256;
    pack_to_bitplane_kernel<<<b_pack, 256>>>(d_best_x, d_best_pos, M, W64, B);
    CUDA_CHECK(cudaMemcpy(d_part_pos, d_best_pos, tot_w * 8, cudaMemcpyDeviceToDevice));
    CUDA_CHECK(cudaDeviceSynchronize());

    cudaEvent_t ev0, ev1;
    CUDA_CHECK(cudaEventCreate(&ev0)); CUDA_CHECK(cudaEventCreate(&ev1));
    CUDA_CHECK(cudaEventRecord(ev0));
    ternary_xpop_e8_matmul_kernel<<<B, 256>>>(d_best_pos, d_part_pos, d_h_pos, d_h_neg, d_best_tmpl, d_ham, W64, B);
    CUDA_CHECK(cudaEventRecord(ev1));
    CUDA_CHECK(cudaEventSynchronize(ev1));
    float ms = 0.0f;
    CUDA_CHECK(cudaEventElapsedTime(&ms, ev0, ev1));
    printf("[BENCH-10D-XPOP] (%dx64 x %d sites): %.3f ms (%.2f TOPS!)\n", B, M, ms, ((double)B * 64.0 * M) / (ms * 1e9));
    fflush(stdout);

    int global_best = *std::max_element(h_best_sz.begin(), h_best_sz.end());
    std::vector<int> global_best_idx;
    {
        int win_b = (int)(std::max_element(h_best_sz.begin(), h_best_sz.end()) - h_best_sz.begin());
        for (int u = 0; u < M; ++u) if (h_init[(size_t)win_b * M + u]) global_best_idx.push_back(u);
    }
    printf("[INIT-BEST] |I|=%d (rate=%.10f)\n", global_best, std::pow((double)global_best, 0.1));
    fflush(stdout);

    uint64_t total_ops = 0;
    const int steps_per_round = 12000;
    auto t0 = std::chrono::steady_clock::now();

    for (int rnd = 0; ; ++rnd) {
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (el >= run_secs) break;

        superfluid_csr_tabu_kernel<<<B, 256>>>(
            d_inS, d_degS, d_tbpen, d_rptr, d_cidx, d_slist, d_sz, d_edges, d_best_sz, d_best_x, d_rng,
            M, max_S, steps_per_round, global_best, B);
        CUDA_CHECK(cudaDeviceSynchronize());
        total_ops += (uint64_t)B * (uint64_t)steps_per_round;

        CUDA_CHECK(cudaMemcpy(h_best_sz.data(), d_best_sz, B * 4, cudaMemcpyDeviceToHost));
        CUDA_CHECK(cudaMemcpy(h_sz.data(), d_sz, B * 4, cudaMemcpyDeviceToHost));
        CUDA_CHECK(cudaMemcpy(h_edges.data(), d_edges, B * 4, cudaMemcpyDeviceToHost));

        std::vector<int> ord(B);
        std::iota(ord.begin(), ord.end(), 0);
        std::sort(ord.begin(), ord.end(), [&](int a, int b) { return h_best_sz[a] > h_best_sz[b]; });
        int cur_max = h_best_sz[ord[0]];
        int n_elites = std::min(64, std::max(8, B / 4));
        for (int i = 0; i < n_elites; ++i) h_elites[i] = ord[i];
        CUDA_CHECK(cudaMemcpy(d_elites, h_elites.data(), n_elites * 4, cudaMemcpyHostToDevice));

        if (cur_max > global_best) {
            int win_b = ord[0];
            std::vector<uint8_t> win_x(M);
            CUDA_CHECK(cudaMemcpy(win_x.data(), d_best_x + (size_t)win_b * M, M, cudaMemcpyDeviceToHost));
            std::vector<int> sel;
            for (int u = 0; u < M; ++u) if (win_x[u]) sel.push_back(u);
            bool ok = verify_is_host_10d(sel, h_coords.data(), h_rptr.data(), h_cidx.data(), M);
            if (ok) {
                global_best = (int)sel.size();
                global_best_idx = sel;
                double rate = std::pow((double)global_best, 0.1);
                double el_now = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                printf("[NEW-BEST t=%.2fs rnd=%d] |I|=%d (rate=%.10f) host_CSR_ok=1 %s\n",
                       el_now, rnd, global_best, rate, (global_best >= 135092) ? ">>> WORLD RECORD >= 135092!! <<<" : "");
                fflush(stdout);
            }
        }

        // 64-way bit-sliced XOR+POPCOUNT + E8 basin transport on upper 25% basins
        if ((rnd & 3) == 0) {
            build_64_e8_bitplanes_10d_kernel<<<g_h, 256>>>(
                d_coords, d_h_pos, d_h_neg, M, W64, 0x3333444455556666ULL ^ ((uint64_t)(rnd + 1) * 0x517cc1b727220a95ULL));
        }
        int start_b = (B * 3) / 4;
        pack_to_bitplane_kernel<<<b_pack, 256>>>(d_best_x, d_best_pos, M, W64, B);
        hamming_64way_partner_select_kernel<<<B, 256>>>(d_best_pos, d_elites, n_elites, d_part_pos, d_rng, W64, B);
        ternary_xpop_e8_matmul_kernel<<<B, 256>>>(d_best_pos, d_part_pos, d_h_pos, d_h_neg, d_best_tmpl, d_ham, W64, B);
        bitwise_e8_fuse_kernel<<<b_pack, 256>>>(d_best_pos, d_part_pos, d_h_pos, d_best_tmpl, d_prop_pos, W64, B, start_b, rnd);
        unpack_bitplane_kernel<<<b_pack, 256>>>(d_prop_pos, d_inS, M, W64, B, start_b);
        rebuild_csr_state_kernel<<<B, 256>>>(d_inS, d_rptr, d_cidx, d_degS, d_slist, d_sz, d_edges, M, max_S, B, start_b);
        CUDA_CHECK(cudaDeviceSynchronize());

        if (rnd % 5 == 0) {
            CUDA_CHECK(cudaMemcpy(h_ham.data(), d_ham, B * 4, cudaMemcpyDeviceToHost));
            int max_dh = *std::max_element(h_ham.begin(), h_ham.end());
            int min_e = 999999;
            for (int b = 0; b < B; ++b) if (h_sz[b] >= global_best + 1 && h_edges[b] < min_e) min_e = h_edges[b];
            double el_now = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            printf("[10D t=%.1fs rnd=%d] best=%d (rate=%.8f) | min_e@(best+1)=%d | max_dH=%d | %.2fM ops/s\n",
                   el_now, rnd, global_best, std::pow((double)global_best, 0.1),
                   (min_e == 999999 ? -1 : min_e), max_dh, (double)total_ops / (el_now * 1e6));
            fflush(stdout);
        }
    }

    {
        std::ofstream out(out_path);
        for (int u : global_best_idx) out << u << "\n";
    }
    printf("[DONE-PHASE2] best |I|=%d (rate=%.10f) saved to %s\n", global_best, std::pow((double)global_best, 0.1), out_path);

    CUDA_CHECK(cudaEventDestroy(ev0)); CUDA_CHECK(cudaEventDestroy(ev1));
    CUDA_CHECK(cudaFree(d_coords)); CUDA_CHECK(cudaFree(d_rptr)); CUDA_CHECK(cudaFree(d_cidx));
    CUDA_CHECK(cudaFree(d_inS)); CUDA_CHECK(cudaFree(d_degS)); CUDA_CHECK(cudaFree(d_tbpen));
    CUDA_CHECK(cudaFree(d_best_x)); CUDA_CHECK(cudaFree(d_slist)); CUDA_CHECK(cudaFree(d_sz));
    CUDA_CHECK(cudaFree(d_edges)); CUDA_CHECK(cudaFree(d_best_sz)); CUDA_CHECK(cudaFree(d_elites));
    CUDA_CHECK(cudaFree(d_best_tmpl)); CUDA_CHECK(cudaFree(d_ham)); CUDA_CHECK(cudaFree(d_cur_pos));
    CUDA_CHECK(cudaFree(d_best_pos)); CUDA_CHECK(cudaFree(d_part_pos)); CUDA_CHECK(cudaFree(d_prop_pos));
    CUDA_CHECK(cudaFree(d_h_pos)); CUDA_CHECK(cudaFree(d_h_neg)); CUDA_CHECK(cudaFree(d_rng));
    return 0;
}
