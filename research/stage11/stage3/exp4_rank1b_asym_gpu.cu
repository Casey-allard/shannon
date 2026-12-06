// Stage 11 Tier 2 Rank #4 (LB Rank #1B): RTX 4090 Bit-Sliced Ternary XOR+POPCOUNT (mod Z/256Z)
// + k<=6 Superfluid Escape + Asymmetric (H != V, D >> A, N/B > 1/2) Joint (I0, I1, X) GPU Engine.
// Exports top 100 distinct zero-float verified F=0 masks (I0, I1, X) to exp4_top100.json for 9950X CP-SAT.

#include <cuda_runtime.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <vector>

#define NV 16807
#define DEG 243
#define WORDS 263

#define CUDA_CHECK(call) do { \
    cudaError_t err = (call); \
    if (err != cudaSuccess) { \
        fprintf(stderr, "CUDA err %s at %s:%d\n", cudaGetErrorString(err), __FILE__, __LINE__); \
        exit(1); \
    } \
} while (0)

__device__ __host__ __forceinline__ uint64_t xorshift64_u(uint64_t &s) {
    s ^= s >> 12; s ^= s << 25; s ^= s >> 27;
    return s * 0x2545F4914F6CDD1DULL;
}

__constant__ int c_c2[7][2] = {{0,0},{1,5},{2,4},{3,5},{4,3},{5,1},{5,2}};
__constant__ int c_c4a[49][4] = {
    {0,0,0,0},{0,1,5,0},{0,2,4,0},{0,3,5,0},{0,4,1,0},{0,4,3,0},{0,5,2,0},
    {1,0,0,5},{1,1,5,4},{1,2,5,4},{1,3,4,4},{1,4,1,4},{1,4,2,4},{1,5,3,5},
    {2,0,0,5},{2,1,4,4},{2,2,5,4},{2,3,4,4},{2,4,2,4},{2,5,1,4},{2,5,3,4},
    {3,0,0,4},{3,1,5,5},{3,2,5,5},{3,3,4,5},{3,4,1,5},{3,4,2,5},{3,5,3,5},
    {4,0,0,2},{4,1,5,3},{4,2,4,3},{4,2,5,1},{4,3,4,1},{4,3,5,3},{4,4,1,1},
    {4,4,1,3},{4,4,2,1},{4,4,3,3},{4,5,2,3},{4,5,3,1},{5,0,0,1},{5,0,0,3},
    {5,1,5,1},{5,1,5,2},{5,2,4,2},{5,3,5,2},{5,4,3,2},{5,5,1,2},{5,5,2,2}
};

__device__ __host__ __forceinline__ void sigma_dh(const double w[6], double out[6]) {
    out[0] = w[0]; out[1] = w[1];
    out[2] = w[3]; out[3] = w[2];
    out[4] = w[5]; out[5] = w[4];
}

__device__ __host__ __forceinline__ void apply_s2a_dh(const double a[6], const double b[6], double out[6]) {
    out[0] = a[0]*b[0] + a[4]*b[3] + a[5]*b[2] + a[3]*b[5] + a[2]*b[4];
    out[1] = a[1]*b[1] + (a[2] + a[3]) * (b[2] + b[3]);
    out[2] = a[2]*b[1] + a[1]*b[3];
    out[3] = a[3]*b[1] + a[1]*b[2];
    out[4] = a[4]*b[1] + a[1]*b[5];
    out[5] = a[5]*b[1] + a[1]*b[4];
}

__device__ __host__ __forceinline__ void apply_hetgao_ofself_dh(const double a[6], const double b[6], double out[6]) {
    // HetLeftInput.ofSelf: j0N=a[1], j0A=a[2], j0D=a[3], jHo=a[3], jHi=a[2]+a[1], jVo=a[2], jVi=a[3]+a[1]
    out[0] = a[0]*b[0] + a[4]*b[3] + a[5]*b[2] + a[3]*b[5] + a[2]*b[4];
    out[1] = a[1]*b[1] + a[3]*b[3] + a[2]*b[2];
    out[2] = a[2]*b[1] + (a[2] + a[1])*b[3];
    out[3] = a[3]*b[1] + (a[3] + a[1])*b[2];
    out[4] = a[4]*b[1] + a[1]*b[5];
    out[5] = a[5]*b[1] + a[1]*b[4];
}

__device__ __host__ __forceinline__ void apply_s3b_dh(const double x[6], const double y[6], const double z[6], double out[6]) {
    out[0] = x[0]*y[0]*z[0] + x[0]*y[4]*z[2] + x[1]*y[2]*z[5] + x[1]*y[3]*z[4] + x[1]*y[5]*z[3]
           + x[2]*y[0]*z[4] + x[2]*y[4]*z[1] + x[2]*y[4]*z[3] + x[3]*y[0]*z[5] + x[3]*y[5]*z[1]
           + x[3]*y[5]*z[3] + x[4]*y[1]*z[3] + x[4]*y[3]*z[1] + x[4]*y[3]*z[3] + x[5]*y[1]*z[2]
           + x[5]*y[2]*z[0] + x[5]*y[3]*z[2];
    out[1] = x[0]*y[5]*z[3] + x[1]*y[1]*z[1] + x[1]*y[5]*z[2] + x[2]*y[1]*z[4] + x[2]*y[3]*z[4]
           + x[2]*y[4]*z[1] + x[3]*y[1]*z[5] + x[3]*y[3]*z[4] + x[3]*y[4]*z[1] + x[4]*y[5]*z[3];
    out[2] = x[1]*y[0]*z[2] + x[1]*y[2]*z[1] + x[2]*y[0]*z[0] + x[2]*y[2]*z[5] + x[2]*y[4]*z[2];
    out[3] = x[1]*y[0]*z[3] + x[1]*y[3]*z[1] + x[3]*y[0]*z[0] + x[3]*y[2]*z[5] + x[3]*y[4]*z[2];
    out[4] = x[1]*y[1]*z[4] + x[1]*y[4]*z[1] + x[4]*y[1]*z[1] + x[4]*y[5]*z[5];
    out[5] = x[1]*y[1]*z[5] + x[1]*y[5]*z[1] + x[5]*y[1]*z[1] + x[5]*y[5]*z[5];
}

__device__ __host__ __forceinline__ double eval_c2_dh(const double a[6], const double b[6]) {
    const int c2[7][2] = {{0,0},{1,5},{2,4},{3,5},{4,3},{5,1},{5,2}};
    double s = 0.0;
    for (int i = 0; i < 7; ++i) s += a[c2[i][0]] * b[c2[i][1]];
    return s;
}

__device__ __forceinline__ double eval_c4a_dev(const double a[6], const double b[6], const double c[6], const double d[6]) {
    double s = 0.0;
    for (int i = 0; i < 49; ++i)
        s += a[c_c4a[i][0]] * b[c_c4a[i][1]] * c[c_c4a[i][2]] * d[c_c4a[i][3]];
    return s;
}

__device__ __host__ double eval_bpz_rate_dh(const double w5[6]) {
    double best = 0.0;
    for (int ori = 0; ori < 2; ++ori) {
        double r5[6], sr5[6], r10[6], r15[6], sr15[6], r20[6], r30[6], r35[6], r45[6], r60[6], r70[6];
        double r30h[6], r40h[6], r55h[6], r75h[6], tmp[6], sr30[6];
        if (ori == 0) for (int i = 0; i < 6; ++i) r5[i] = w5[i];
        else sigma_dh(w5, r5);

        sigma_dh(r5, sr5);
        apply_s2a_dh(sr5, r5, r10);
        apply_s2a_dh(r10, r5, r15);
        sigma_dh(r15, sr15);
        apply_s2a_dh(r15, sr5, r20);
        apply_s2a_dh(r10, r20, r30);
        apply_s2a_dh(r20, r15, r35);
        apply_s2a_dh(r30, sr15, r45);
        apply_s2a_dh(r30, r30, r60);
        apply_s2a_dh(r35, r35, r70);

        apply_s3b_dh(r30, r60, r45, tmp);
        best = fmax(best, pow(fmax(eval_c2_dh(tmp, tmp), 1.0), 1.0 / 270.0));
        apply_s3b_dh(r30, r70, r45, tmp);
        best = fmax(best, pow(fmax(eval_c2_dh(tmp, tmp), 1.0), 1.0 / 290.0));
        apply_s3b_dh(r35, r70, r45, tmp);
        best = fmax(best, pow(fmax(eval_c2_dh(tmp, tmp), 1.0), 1.0 / 300.0));

        // Direct self-contained hetGao ofSelf path (d=340)
        apply_hetgao_ofself_dh(r20, r10, r30h);
        apply_hetgao_ofself_dh(r30h, r10, r40h);
        apply_hetgao_ofself_dh(r45, r10, r55h);
        apply_hetgao_ofself_dh(r45, r30, r75h);
        apply_s3b_dh(r40h, r75h, r55h, tmp);
        best = fmax(best, pow(fmax(eval_c2_dh(tmp, tmp), 1.0), 1.0 / 340.0));
        // Mixed orientation check
        sigma_dh(r75h, sr30);
        apply_s3b_dh(r40h, sr30, r55h, tmp);
        best = fmax(best, pow(fmax(eval_c2_dh(tmp, tmp), 1.0), 1.0 / 340.0));

        apply_s3b_dh(r15, r30, r15, tmp);
        best = fmax(best, pow(fmax(eval_c2_dh(tmp, tmp), 1.0), 1.0 / 120.0));
        apply_s3b_dh(r20, r45, r30, tmp);
        best = fmax(best, pow(fmax(eval_c2_dh(tmp, tmp), 1.0), 1.0 / 190.0));
    }
    return best;
}

__global__ void exp4_gpu_kernel(
    const uint16_t* __restrict__ d_nbrs,   // [NV * DEG]
    const uint64_t* __restrict__ d_hpos,   // [64 * WORDS]
    const uint64_t* __restrict__ d_hneg,   // [64 * WORDS]
    uint64_t* g_bits0, uint64_t* g_bits1, uint64_t* g_bitsX,
    uint8_t* g_c0, uint8_t* g_c1, uint8_t* g_cX,
    uint8_t* g_cH, uint8_t* g_cV,
    uint64_t* g_rng,
    const int* __restrict__ d_mode,
    const double* __restrict__ d_temp,
    double* g_best_rate,
    int* g_best_counts,
    uint64_t* g_best_bits,
    int iters,
    int R
) {
    int r = blockIdx.x;
    if (r >= R) return;
    int lane = threadIdx.x;

    uint64_t* b0 = g_bits0 + (size_t)r * WORDS;
    uint64_t* b1 = g_bits1 + (size_t)r * WORDS;
    uint64_t* bX = g_bitsX + (size_t)r * WORDS;
    uint8_t* c0 = g_c0 + (size_t)r * NV;
    uint8_t* c1 = g_c1 + (size_t)r * NV;
    uint8_t* cX = g_cX + (size_t)r * NV;
    uint8_t* cH = g_cH + (size_t)r * NV;
    uint8_t* cV = g_cV + (size_t)r * NV;

    __shared__ uint64_t s_b0[WORDS], s_b1[WORDS], s_bX[WORDS];
    __shared__ uint64_t s_f0[WORDS], s_f1[WORDS], s_fX[WORDS];
    __shared__ uint64_t s_rng;
    __shared__ double s_score, s_temp, s_best_r;
    __shared__ int s_mode, s_best_c[7];
    __shared__ int s_action_phase, s_seed_v, s_nblk, s_blk[12], s_nadd, s_add[32], s_best_tmpl;
    __shared__ int s_undo_type[48], s_undo_v[48], s_undo_n;
    __shared__ int s_accept, s_new_best, s_cur_B, s_cur_H, s_cur_V, s_cur_F;

    for (int w = lane; w < WORDS; w += 32) {
        s_b0[w] = b0[w];
        s_b1[w] = b1[w];
        s_bX[w] = bX[w];
        uint64_t f0 = 0, f1 = 0, fX = 0;
        int base = w * 64;
        for (int b = 0; b < 64 && base + b < NV; ++b) {
            int idx = base + b;
            if (c0[idx] == 0) f0 |= (1ULL << b);
            if (c1[idx] == 0) f1 |= (1ULL << b);
            if (cX[idx] == 0) fX |= (1ULL << b);
        }
        s_f0[w] = f0; s_f1[w] = f1; s_fX[w] = fX;
    }
    if (lane == 0) {
        s_rng = g_rng[r];
        s_temp = d_temp[r];
        s_mode = d_mode[r];
        s_best_r = g_best_rate[r];
        s_best_tmpl = (int)(xorshift64_u(s_rng) & 63ULL);
    }
    __syncwarp();

    auto update_cnt = [&](uint8_t* cArr, int v, int delta) {
        const uint16_t* nb = d_nbrs + (size_t)v * DEG;
        for (int k = lane; k < DEG; k += 32) {
            cArr[nb[k]] = (uint8_t)((int)cArr[nb[k]] + delta);
        }
        __syncwarp();
    };

    auto update_cnt_and_free = [&](uint8_t* cArr, uint64_t* s_f, int v, int delta) {
        const uint16_t* nb = d_nbrs + (size_t)v * DEG;
        for (int k = lane; k < DEG; k += 32) {
            int u = nb[k];
            uint8_t oldv = cArr[u];
            uint8_t newv = (uint8_t)((int)oldv + delta);
            cArr[u] = newv;
            if (oldv == 0 && newv > 0) {
                atomicAnd((unsigned long long*)&s_f[u >> 6], ~(1ULL << (u & 63)));
            } else if (oldv > 0 && newv == 0) {
                atomicOr((unsigned long long*)&s_f[u >> 6], (1ULL << (u & 63)));
            }
        }
        __syncwarp();
    };

    // Exact bit-set membership update + log to undo buffer if record==true
    auto apply_toggle = [&](int tp, int v, bool record) {
        // tp: 0=+I0, 1=-I0, 2=+I1, 3=-I1, 4=+X, 5=-X
        if (lane == 0 && record && s_undo_n < 48) {
            s_undo_type[s_undo_n] = tp;
            s_undo_v[s_undo_n] = v;
            s_undo_n++;
        }
        int w = v >> 6;
        uint64_t mask = 1ULL << (v & 63);
        bool in0 = (s_b0[w] & mask) != 0ULL;
        bool in1 = (s_b1[w] & mask) != 0ULL;
        __syncwarp();

        if (tp == 0) { // +I0
            if (lane == 0) s_b0[w] |= mask;
            __syncwarp();
            update_cnt_and_free(c0, s_f0, v, +1);
            if (!in1) update_cnt(cH, v, +1);
            else update_cnt(cV, v, -1);
        } else if (tp == 1) { // -I0
            if (lane == 0) s_b0[w] &= ~mask;
            __syncwarp();
            update_cnt_and_free(c0, s_f0, v, -1);
            if (!in1) update_cnt(cH, v, -1);
            else update_cnt(cV, v, +1);
        } else if (tp == 2) { // +I1
            if (lane == 0) s_b1[w] |= mask;
            __syncwarp();
            update_cnt_and_free(c1, s_f1, v, +1);
            if (!in0) update_cnt(cV, v, +1);
            else update_cnt(cH, v, -1);
        } else if (tp == 3) { // -I1
            if (lane == 0) s_b1[w] &= ~mask;
            __syncwarp();
            update_cnt_and_free(c1, s_f1, v, -1);
            if (!in0) update_cnt(cV, v, -1);
            else update_cnt(cH, v, +1);
        } else if (tp == 4) { // +X
            if (lane == 0) s_bX[w] |= mask;
            __syncwarp();
            update_cnt_and_free(cX, s_fX, v, +1);
        } else { // -X
            if (lane == 0) s_bX[w] &= ~mask;
            __syncwarp();
            update_cnt_and_free(cX, s_fX, v, -1);
        }
    };

    auto eval_all = [&](double &rate_out, double &obj_out, int counts[7]) {
        int lB = 0, lH = 0, lV = 0, lN = 0, lA = 0, lD = 0, lF = 0;
        for (int w = lane; w < WORDS; w += 32) {
            uint64_t v0 = s_b0[w], v1 = s_b1[w], vX = s_bX[w];
            lB += __popcll(v0 & v1);
            lH += __popcll(v0 & ~v1);
            lV += __popcll(v1 & ~v0);
            uint64_t rem = vX;
            int base = w * 64;
            while (rem) {
                int bit = __ffsll(rem) - 1;
                int idx = base + bit;
                bool hh = (cH[idx] > 0), hv = (cV[idx] > 0);
                if (hh && hv) lF++;
                else if (hv) lA++;
                else if (hh) lD++;
                else lN++;
                rem &= (rem - 1);
            }
        }
        for (int off = 16; off > 0; off >>= 1) {
            lB += __shfl_down_sync(0xffffffff, lB, off);
            lH += __shfl_down_sync(0xffffffff, lH, off);
            lV += __shfl_down_sync(0xffffffff, lV, off);
            lN += __shfl_down_sync(0xffffffff, lN, off);
            lA += __shfl_down_sync(0xffffffff, lA, off);
            lD += __shfl_down_sync(0xffffffff, lD, off);
            lF += __shfl_down_sync(0xffffffff, lF, off);
        }
        if (lane == 0) {
            counts[0] = lB; counts[1] = lN; counts[2] = lA; counts[3] = lD;
            counts[4] = lH; counts[5] = lV; counts[6] = lF;
            double w5[6] = {(double)lB, (double)lN, (double)lA, (double)lD, (double)lH, (double)lV};
            rate_out = eval_bpz_rate_dh(w5);
            double bonus = -0.0025 * (double)lF;
            if (s_mode == 1) bonus += 2.5e-6 * (double)abs(lH - lV) + 1.0e-6 * (double)abs(lD - lA);
            else if (s_mode == 2) bonus += 3.0e-6 * (double)(lN + lD) - 1.5e-6 * (double)lB;
            else if (s_mode == 3) bonus += 2.5e-6 * (double)abs(lD - lA) + 1.5e-6 * (double)(lH + lV);
            else if (s_mode == 4) bonus += 2.0e-6 * (double)lD - 1.0e-6 * (double)lA;
            else if (s_mode == 5) bonus = -0.0008 * (double)lF + 3.0e-6 * (double)(lN + lD + lA);
            obj_out = rate_out + bonus;
        }
        __syncwarp();
    };

    // Initial eval
    int cur_c[7];
    double cur_rate = 0.0, cur_obj = 0.0;
    eval_all(cur_rate, cur_obj, cur_c);
    if (lane == 0) {
        s_score = cur_obj;
        s_cur_B = cur_c[0]; s_cur_H = cur_c[4]; s_cur_V = cur_c[5]; s_cur_F = cur_c[6];
        if (cur_c[6] == 0 && cur_rate > s_best_r) {
            s_best_r = cur_rate;
            for (int k = 0; k < 7; ++k) s_best_c[k] = cur_c[k];
        }
    }
    __syncwarp();

    for (int it = 0; it < iters; ++it) {
        // Every 250 moves, run bit-sliced ternary XOR+POPCOUNT mod Z/256Z across 64 harmonic templates
        if ((it % 250) == 0) {
            uint8_t best_res = 0;
            int best_m = 0;
            for (int m = 0; m < 64; ++m) {
                const uint64_t* hp = d_hpos + (size_t)m * WORDS;
                const uint64_t* hn = d_hneg + (size_t)m * WORDS;
                int acc = 0;
                for (int w = lane; w < WORDS; w += 32) {
                    uint64_t a = s_b0[w], bv = s_b1[w];
                    uint64_t tp = a & ~bv, tn = bv & ~a;
                    acc += __popcll((tp & hp[w]) | (tn & hn[w])) - __popcll((tp & hn[w]) | (tn & hp[w]));
                }
                for (int off = 16; off > 0; off >>= 1) acc += __shfl_down_sync(0xffffffff, acc, off);
                if (lane == 0) {
                    uint8_t z256 = (uint8_t)(acc & 0xFF);
                    uint8_t fold = (z256 > 128) ? (256 - z256) : z256;
                    if (fold >= best_res) { best_res = fold; best_m = m; }
                }
            }
            if (lane == 0) s_best_tmpl = best_m;
            __syncwarp();
        }

        if (lane == 0) {
            uint64_t rv = xorshift64_u(s_rng);
            uint32_t ph_r = (uint32_t)(rv % 100ULL);
            // 0=I0 (30%), 1=I1 (30%), 2=X (40%)
            s_action_phase = (ph_r < 30) ? 0 : ((ph_r < 60) ? 1 : 2);
            // Pick a seed vertex not currently in set (biased 25% toward harmonic bitplane s_best_tmpl)
            int v = (int)((rv >> 12) % NV);
            const uint64_t* target_b = (s_action_phase == 0) ? s_b0 : ((s_action_phase == 1) ? s_b1 : s_bX);
            if (((xorshift64_u(s_rng) & 3ULL) == 0)) {
                const uint64_t* tm = ((s_action_phase & 1) ? d_hneg : d_hpos) + (size_t)s_best_tmpl * WORDS;
                for (int tr = 0; tr < 8; ++tr) {
                    int widx = (int)(xorshift64_u(s_rng) % WORDS);
                    uint64_t cand_m = tm[widx] & ~target_b[widx];
                    if (widx == WORDS - 1) cand_m &= ((1ULL << (NV - 64 * (WORDS - 1))) - 1ULL);
                    if (cand_m) { v = widx * 64 + __ffsll(cand_m) - 1; break; }
                }
            } else {
                for (int tr = 0; tr < 6; ++tr) {
                    if (((target_b[v >> 6] >> (v & 63)) & 1ULL) == 0ULL) break;
                    v = (int)(xorshift64_u(s_rng) % NV);
                }
            }
            s_seed_v = v;
            s_nblk = 0;
            s_nadd = 0;
            s_undo_n = 0;
        }
        __syncwarp();

        int ph = s_action_phase;
        int sv = s_seed_v;
        uint64_t* tb = (ph == 0) ? s_b0 : ((ph == 1) ? s_b1 : s_bX);
        uint64_t* tf = (ph == 0) ? s_f0 : ((ph == 1) ? s_f1 : s_fX);
        int rem_tp = (ph == 0) ? 1 : ((ph == 1) ? 3 : 5);
        int add_tp = (ph == 0) ? 0 : ((ph == 1) ? 2 : 4);

        // If sv already in tb, propose a multi-drop (1..4) around a random cluster; else find blockers of sv
        bool already_in = ((tb[sv >> 6] >> (sv & 63)) & 1ULL) != 0ULL;
        bool valid_move = true;
        if (already_in) {
            if (lane == 0) { s_blk[0] = sv; s_nblk = 1; }
            __syncwarp();
        } else {
            // Skip X add if strict F=0 mode and sv hits both cH and cV
            if (ph == 2 && s_mode <= 4 && cH[sv] > 0 && cV[sv] > 0 && (it % 8 != 0)) {
                valid_move = false;
            }
            if (valid_move) {
                const uint16_t* nb = d_nbrs + (size_t)sv * DEG;
                for (int k = lane; k < DEG; k += 32) {
                    int u = nb[k];
                    if ((tb[u >> 6] >> (u & 63)) & 1ULL) {
                        int idx = atomicAdd(&s_nblk, 1);
                        if (idx < 12) s_blk[idx] = u;
                    }
                }
                __syncwarp();
                if (s_nblk > 6 || s_nblk == 0) {
                    // For superfluid escape, if s_nblk > 6 skip; if 0 we just add sv directly!
                    if (s_nblk > 6) valid_move = false;
                }
            }
        }

        if (!valid_move) continue;

        int nb_rm = s_nblk;
        for (int i = 0; i < nb_rm; ++i) {
            apply_toggle(rem_tp, s_blk[i], true);
        }
        if (!already_in) {
            apply_toggle(add_tp, sv, true);
        }

        // Greedy free-refill scan across s_f (c==0) with random cyclic start word!
        int w_start = 0;
        if (lane == 0) w_start = (int)(xorshift64_u(s_rng) % WORDS);
        w_start = __shfl_sync(0xffffffff, w_start, 0);

        for (int pass = 0; pass < 9; ++pass) {
            // Check 32 consecutive words per pass across the 32 lanes
            int cand_v = -1;
            int w_base = w_start + pass * 32;
            if (w_base < w_start + WORDS) {
                int w = (w_base + lane) % WORDS;
                uint64_t fw = tf[w];
                if (fw) {
                    int bit = __ffsll(fw) - 1;
                    int v = w * 64 + bit;
                    if (v < NV) {
                        if (!(ph == 2 && s_mode <= 4 && cH[v] > 0 && cV[v] > 0)) {
                            cand_v = v;
                        }
                    }
                }
            }
            unsigned mask = __ballot_sync(0xffffffff, cand_v >= 0);
            while (mask) {
                int ln = __ffs(mask) - 1;
                int cv = __shfl_sync(0xffffffff, cand_v, ln);
                // Re-verify still free!
                if ((tf[cv >> 6] >> (cv & 63)) & 1ULL) {
                    apply_toggle(add_tp, cv, true);
                    if (s_undo_n >= 44) { mask = 0; break; }
                }
                mask &= ~(1u << ln);
            }
            if (s_undo_n >= 44) break;
        }

        // Evaluate new state
        double new_rate = 0.0, new_obj = 0.0;
        int new_c[7];
        eval_all(new_rate, new_obj, new_c);

        if (lane == 0) {
            double dE = new_obj - s_score;
            bool acc = (dE >= 0.0);
            if (!acc && s_temp > 1e-9) {
                double u01 = (double)((xorshift64_u(s_rng) >> 11) + 1ULL) / 9007199254740992.0;
                double prob = exp(dE / s_temp);
                if (u01 < prob) acc = true;
            }
            s_accept = acc ? 1 : 0;
            s_new_best = 0;
            if (acc) {
                s_score = new_obj;
                s_cur_B = new_c[0]; s_cur_H = new_c[4]; s_cur_V = new_c[5]; s_cur_F = new_c[6];
                if (new_c[6] == 0 && new_rate > s_best_r) {
                    s_best_r = new_rate;
                    for (int k = 0; k < 7; ++k) s_best_c[k] = new_c[k];
                    s_new_best = 1;
                }
            }
        }
        __syncwarp();

        if (s_new_best) {
            uint64_t* dst0 = g_best_bits + (size_t)r * 3 * WORDS;
            uint64_t* dst1 = dst0 + WORDS;
            uint64_t* dstX = dst1 + WORDS;
            for (int w = lane; w < WORDS; w += 32) {
                dst0[w] = s_b0[w];
                dst1[w] = s_b1[w];
                dstX[w] = s_bX[w];
            }
            if (lane == 0) {
                g_best_rate[r] = s_best_r;
                for (int k = 0; k < 7; ++k) g_best_counts[r * 7 + k] = s_best_c[k];
            }
            __syncwarp();
        }

        if (!s_accept) {
            int nundo = s_undo_n;
            for (int ui = nundo - 1; ui >= 0; --ui) {
                int ut = s_undo_type[ui];
                int uv = s_undo_v[ui];
                apply_toggle(ut ^ 1, uv, false);
            }
        }
        __syncwarp();
    }

    for (int w = lane; w < WORDS; w += 32) {
        b0[w] = s_b0[w];
        b1[w] = s_b1[w];
        bX[w] = s_bX[w];
    }
    if (lane == 0) g_rng[r] = s_rng;
}

static bool host_verify_indep5(const std::vector<int>& S, int coords[NV][5]) {
    for (size_t i = 0; i < S.size(); ++i) {
        int u = S[i];
        for (size_t j = i + 1; j < S.size(); ++j) {
            int v = S[j];
            bool adj = true;
            for (int k = 0; k < 5; ++k) {
                int d = abs(coords[u][k] - coords[v][k]);
                if (d > 3) d = 7 - d;
                if (d >= 2) { adj = false; break; }
            }
            if (adj) return false;
        }
    }
    return true;
}

int main(int argc, char** argv) {
    if (argc < 5) {
        fprintf(stderr, "Usage: %s <exp4_seeds.bin> <out_top100.json> <secs> <R>\n", argv[0]);
        return 1;
    }
    const char* seeds_path = argv[1];
    const char* out_json = argv[2];
    double max_secs = atof(argv[3]);
    int R = atoi(argv[4]);

    // Sanity check eval_bpz_rate_dh on exact Wave26 baseR5 (359,322,19,26,8,8)
    double sanity_w5[6] = {359.0, 322.0, 19.0, 26.0, 8.0, 8.0};
    double sanity_r = eval_bpz_rate_dh(sanity_w5);
    printf("Host eval_bpz_rate_dh(359,322,19,26,8,8) = %.12f\n", sanity_r);
    if (fabs(sanity_r - 3.258819792881) > 1e-8) {
        fprintf(stderr, "Sanity rate mismatch! Expected 3.258819792881 got %.12f\n", sanity_r);
        return 1;
    }

    int coords[NV][5];
    std::vector<uint16_t> h_nbrs((size_t)NV * DEG);
    for (int v = 0; v < NV; ++v) {
        int tmp = v;
        for (int i = 4; i >= 0; --i) { coords[v][i] = tmp % 7; tmp /= 7; }
    }
    for (int v = 0; v < NV; ++v) {
        int cnt = 0;
        for (int d0 = -1; d0 <= 1; ++d0)
        for (int d1 = -1; d1 <= 1; ++d1)
        for (int d2 = -1; d2 <= 1; ++d2)
        for (int d3 = -1; d3 <= 1; ++d3)
        for (int d4 = -1; d4 <= 1; ++d4) {
            int nid = (coords[v][0] + d0 + 7) % 7;
            nid = nid * 7 + (coords[v][1] + d1 + 7) % 7;
            nid = nid * 7 + (coords[v][2] + d2 + 7) % 7;
            nid = nid * 7 + (coords[v][3] + d3 + 7) % 7;
            nid = nid * 7 + (coords[v][4] + d4 + 7) % 7;
            h_nbrs[(size_t)v * DEG + cnt++] = (uint16_t)nid;
        }
    }

    // Build 64 harmonic balanced-ternary bitplanes (Hoffman ±3 + bivectors)
    std::vector<uint64_t> h_hpos(64 * WORDS, 0ULL), h_hneg(64 * WORDS, 0ULL);
    uint64_t hseed = 0xCAFEBABE12345678ULL;
    const double two_pi_7 = 6.2831853071795864769 / 7.0;
    for (int m = 0; m < 64; ++m) {
        int f1[5], f2[5];
        for (int i = 0; i < 5; ++i) {
            f1[i] = ((m >> (i % 4)) & 1) ? 3 : ((int)(xorshift64_u(hseed) % 7));
            f2[i] = (int)(xorshift64_u(hseed) % 7);
        }
        double ph = (double)(xorshift64_u(hseed) & 0xFFFF) * (6.2831853 / 65536.0);
        for (int v = 0; v < NV; ++v) {
            double a1 = 0.0, a2 = 0.0;
            for (int k = 0; k < 5; ++k) {
                a1 += f1[k] * coords[v][k];
                a2 += f2[k] * coords[v][k];
            }
            double hv = cos(two_pi_7 * a1 + ph) + 0.7 * sin(two_pi_7 * a2 - 0.5 * ph);
            if (hv > 0.55) h_hpos[(size_t)m * WORDS + (v >> 6)] |= (1ULL << (v & 63));
            else if (hv < -0.55) h_hneg[(size_t)m * WORDS + (v >> 6)] |= (1ULL << (v & 63));
        }
    }

    // Read exp4_seeds.bin
    FILE* fs = fopen(seeds_path, "rb");
    if (!fs) { fprintf(stderr, "Cannot open %s\n", seeds_path); return 1; }
    int n_seeds = 0;
    if (fread(&n_seeds, 4, 1, fs) != 1) return 1;
    struct SeedT { std::vector<int> i0, i1, ix; };
    std::vector<SeedT> seeds(n_seeds);
    for (int i = 0; i < n_seeds; ++i) {
        for (int p = 0; p < 3; ++p) {
            int l = 0;
            if (fread(&l, 4, 1, fs) != 1) return 1;
            std::vector<int>& dst = (p == 0) ? seeds[i].i0 : ((p == 1) ? seeds[i].i1 : seeds[i].ix);
            dst.resize(l);
            if (l > 0 && fread(dst.data(), 4, l, fs) != (size_t)l) return 1;
        }
    }
    fclose(fs);

    std::vector<uint64_t> h_bits0((size_t)R * WORDS, 0ULL), h_bits1((size_t)R * WORDS, 0ULL), h_bitsX((size_t)R * WORDS, 0ULL);
    std::vector<uint64_t> h_best_bits((size_t)R * 3 * WORDS, 0ULL);
    std::vector<uint8_t> h_c0((size_t)R * NV, 0), h_c1((size_t)R * NV, 0), h_cX((size_t)R * NV, 0);
    std::vector<uint8_t> h_cH((size_t)R * NV, 0), h_cV((size_t)R * NV, 0);
    std::vector<uint64_t> h_rng(R);
    std::vector<int> h_mode(R), h_best_counts(R * 7, 0);
    std::vector<double> h_temp(R, 1e-4), h_best_rate(R, 0.0);

    for (int r = 0; r < R; ++r) {
        const SeedT& sd = seeds[r % n_seeds];
        h_rng[r] = 0x9e3779b97f4a7c15ULL * (uint64_t)(r + 17) ^ 0xBF58476D1CE4E5B9ULL;
        h_mode[r] = r % 6;
        std::vector<uint8_t> m0(NV, 0), m1(NV, 0);
        for (int v : sd.i0) {
            h_bits0[(size_t)r * WORDS + (v >> 6)] |= (1ULL << (v & 63));
            m0[v] = 1;
            for (int k = 0; k < DEG; ++k) h_c0[(size_t)r * NV + h_nbrs[(size_t)v * DEG + k]]++;
        }
        for (int v : sd.i1) {
            h_bits1[(size_t)r * WORDS + (v >> 6)] |= (1ULL << (v & 63));
            m1[v] = 1;
            for (int k = 0; k < DEG; ++k) h_c1[(size_t)r * NV + h_nbrs[(size_t)v * DEG + k]]++;
        }
        for (int v : sd.ix) {
            h_bitsX[(size_t)r * WORDS + (v >> 6)] |= (1ULL << (v & 63));
            for (int k = 0; k < DEG; ++k) h_cX[(size_t)r * NV + h_nbrs[(size_t)v * DEG + k]]++;
        }
        for (int v = 0; v < NV; ++v) {
            if (m0[v] && !m1[v]) for (int k = 0; k < DEG; ++k) h_cH[(size_t)r * NV + h_nbrs[(size_t)v * DEG + k]]++;
            if (m1[v] && !m0[v]) for (int k = 0; k < DEG; ++k) h_cV[(size_t)r * NV + h_nbrs[(size_t)v * DEG + k]]++;
        }
        int c7[7] = {0};
        for (int v = 0; v < NV; ++v) {
            if (m0[v] && m1[v]) c7[0]++;
            else if (m0[v] && !m1[v]) c7[4]++;
            else if (m1[v] && !m0[v]) c7[5]++;
        }
        for (int v : sd.ix) {
            bool hh = h_cH[(size_t)r * NV + v] > 0;
            bool hv = h_cV[(size_t)r * NV + v] > 0;
            if (hh && hv) c7[6]++; else if (hv) c7[2]++; else if (hh) c7[3]++; else c7[1]++;
        }
        double w5[6] = {(double)c7[0], (double)c7[1], (double)c7[2], (double)c7[3], (double)c7[4], (double)c7[5]};
        double rt = (c7[6] == 0) ? eval_bpz_rate_dh(w5) : 0.0;
        h_best_rate[r] = rt;
        for (int k = 0; k < 7; ++k) h_best_counts[r * 7 + k] = c7[k];
        memcpy(h_best_bits.data() + (size_t)r * 3 * WORDS, h_bits0.data() + (size_t)r * WORDS, WORDS * 8);
        memcpy(h_best_bits.data() + (size_t)r * 3 * WORDS + WORDS, h_bits1.data() + (size_t)r * WORDS, WORDS * 8);
        memcpy(h_best_bits.data() + (size_t)r * 3 * WORDS + 2 * WORDS, h_bitsX.data() + (size_t)r * WORDS, WORDS * 8);
    }

    uint16_t* d_nbrs;
    uint64_t *d_hpos, *d_hneg, *d_b0, *d_b1, *d_bX, *d_best_bits, *d_rng;
    uint8_t *d_c0, *d_c1, *d_cX, *d_cH, *d_cV;
    int *d_mode, *d_best_counts;
    double *d_temp, *d_best_rate;

    CUDA_CHECK(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
    CUDA_CHECK(cudaMalloc(&d_nbrs, (size_t)NV * DEG * 2));
    CUDA_CHECK(cudaMalloc(&d_hpos, 64 * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_hneg, 64 * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_b0, (size_t)R * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_b1, (size_t)R * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_bX, (size_t)R * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_best_bits, (size_t)R * 3 * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_c0, (size_t)R * NV));
    CUDA_CHECK(cudaMalloc(&d_c1, (size_t)R * NV));
    CUDA_CHECK(cudaMalloc(&d_cX, (size_t)R * NV));
    CUDA_CHECK(cudaMalloc(&d_cH, (size_t)R * NV));
    CUDA_CHECK(cudaMalloc(&d_cV, (size_t)R * NV));
    CUDA_CHECK(cudaMalloc(&d_rng, R * 8));
    CUDA_CHECK(cudaMalloc(&d_mode, R * 4));
    CUDA_CHECK(cudaMalloc(&d_temp, R * 8));
    CUDA_CHECK(cudaMalloc(&d_best_rate, R * 8));
    CUDA_CHECK(cudaMalloc(&d_best_counts, R * 7 * 4));

    CUDA_CHECK(cudaMemcpy(d_nbrs, h_nbrs.data(), (size_t)NV * DEG * 2, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_hpos, h_hpos.data(), 64 * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_hneg, h_hneg.data(), 64 * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_b0, h_bits0.data(), (size_t)R * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_b1, h_bits1.data(), (size_t)R * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_bX, h_bitsX.data(), (size_t)R * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_bits, h_best_bits.data(), (size_t)R * 3 * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_c0, h_c0.data(), (size_t)R * NV, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_c1, h_c1.data(), (size_t)R * NV, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cX, h_cX.data(), (size_t)R * NV, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cH, h_cH.data(), (size_t)R * NV, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cV, h_cV.data(), (size_t)R * NV, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_rng, h_rng.data(), R * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_mode, h_mode.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_rate, h_best_rate.data(), R * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_counts, h_best_counts.data(), R * 7 * 4, cudaMemcpyHostToDevice));

    printf("=== EXP4 RTX 4090 GPU STARTED: R=%d n_seeds=%d secs=%.1f ===\n", R, n_seeds, max_secs);
    fflush(stdout);

    auto t0 = std::chrono::steady_clock::now();
    auto t_last = t0;
    const int iters_per_launch = 2000;
    int epoch = 0;

    while (true) {
        double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (elapsed >= max_secs) break;
        double cyc = fmod(elapsed, 45.0) / 45.0;
        for (int r = 0; r < R; ++r) {
            double ladder = 1.2e-6 * pow(500.0, (r % 16) / 15.0);
            h_temp[r] = ladder * (0.08 + 0.92 * (1.0 - cyc));
        }
        CUDA_CHECK(cudaMemcpy(d_temp, h_temp.data(), R * 8, cudaMemcpyHostToDevice));
        exp4_gpu_kernel<<<R, 32>>>(
            d_nbrs, d_hpos, d_hneg, d_b0, d_b1, d_bX, d_c0, d_c1, d_cX, d_cH, d_cV,
            d_rng, d_mode, d_temp, d_best_rate, d_best_counts, d_best_bits, iters_per_launch, R
        );
        CUDA_CHECK(cudaDeviceSynchronize());
        epoch++;

        double since = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_last).count();
        if (since >= 15.0 || epoch == 1) {
            t_last = std::chrono::steady_clock::now();
            CUDA_CHECK(cudaMemcpy(h_best_rate.data(), d_best_rate, R * 8, cudaMemcpyDeviceToHost));
            CUDA_CHECK(cudaMemcpy(h_best_counts.data(), d_best_counts, R * 7 * 4, cudaMemcpyDeviceToHost));
            int best_r = (int)(std::max_element(h_best_rate.begin(), h_best_rate.end()) - h_best_rate.begin());
            const int* bc = &h_best_counts[best_r * 7];
            double moves = (double)epoch * iters_per_launch * R;
            printf("[t=%.1fs ep=%d moves=%.3e] best_rate=%.12f (r=%d m=%d B=%d N=%d A=%d D=%d H=%d V=%d F=%d)\n",
                   elapsed, epoch, moves, h_best_rate[best_r], best_r, h_mode[best_r],
                   bc[0], bc[1], bc[2], bc[3], bc[4], bc[5], bc[6]);
            fflush(stdout);
        }
    }

    double tot_elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    double tot_moves = (double)epoch * iters_per_launch * R;
    CUDA_CHECK(cudaMemcpy(h_best_rate.data(), d_best_rate, R * 8, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_best_counts.data(), d_best_counts, R * 7 * 4, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_best_bits.data(), d_best_bits, (size_t)R * 3 * WORDS * 8, cudaMemcpyDeviceToHost));

    // Re-verify ALL replicas on CPU from raw bits, deduplicate distinct (I0, I1) F=0 masks, export top 100
    struct Cand {
        double rate;
        int rep;
        int counts[7];
        uint64_t sig;
        std::vector<int> i0, i1, ix;
    };
    std::vector<Cand> cands;
    std::set<uint64_t> seen_sigs;

    for (int r = 0; r < R; ++r) {
        Cand c;
        c.rate = h_best_rate[r];
        c.rep = r;
        const uint64_t* src0 = h_best_bits.data() + (size_t)r * 3 * WORDS;
        const uint64_t* src1 = src0 + WORDS;
        const uint64_t* srcX = src1 + WORDS;
        std::vector<uint8_t> m0(NV, 0), m1(NV, 0), nH(NV, 0), nV(NV, 0);
        for (int v = 0; v < NV; ++v) {
            if ((src0[v >> 6] >> (v & 63)) & 1ULL) { c.i0.push_back(v); m0[v] = 1; }
            if ((src1[v >> 6] >> (v & 63)) & 1ULL) { c.i1.push_back(v); m1[v] = 1; }
            if ((srcX[v >> 6] >> (v & 63)) & 1ULL) { c.ix.push_back(v); }
        }
        if (!host_verify_indep5(c.i0, coords) || !host_verify_indep5(c.i1, coords) || !host_verify_indep5(c.ix, coords)) {
            fprintf(stderr, "FATAL: replica %d best failed pairwise independence!\n", r);
            return 1;
        }
        for (int v = 0; v < NV; ++v) {
            if (m0[v] && !m1[v]) for (int k = 0; k < DEG; ++k) nH[h_nbrs[(size_t)v * DEG + k]] = 1;
            if (m1[v] && !m0[v]) for (int k = 0; k < DEG; ++k) nV[h_nbrs[(size_t)v * DEG + k]] = 1;
        }
        int cc[7] = {0};
        for (int v = 0; v < NV; ++v) {
            if (m0[v] && m1[v]) cc[0]++;
            else if (m0[v] && !m1[v]) cc[4]++;
            else if (m1[v] && !m0[v]) cc[5]++;
        }
        for (int v : c.ix) {
            if (nH[v] && nV[v]) cc[6]++;
            else if (nV[v]) cc[2]++;
            else if (nH[v]) cc[3]++;
            else cc[1]++;
        }
        for (int k = 0; k < 7; ++k) {
            if (cc[k] != h_best_counts[r * 7 + k]) {
                fprintf(stderr, "FATAL: count mismatch on rep %d idx %d (cpu=%d gpu=%d)\n", r, k, cc[k], h_best_counts[r * 7 + k]);
                return 1;
            }
            c.counts[k] = cc[k];
        }
        if (cc[6] != 0) continue;
        uint64_t sig = 0x123456789ABCDEF0ULL;
        for (int v : c.i0) sig = sig * 1315423911ULL + (uint64_t)(v + 1);
        for (int v : c.i1) sig = sig * 2654435761ULL + (uint64_t)(v + 100003);
        c.sig = sig;
        if (seen_sigs.insert(sig).second) cands.push_back(std::move(c));
    }

    std::sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b) { return a.rate > b.rate; });
    int n_export = std::min<int>(100, (int)cands.size());

    FILE* fj = fopen(out_json, "w");
    fprintf(fj, "{\n  \"elapsed_s\": %.3f,\n  \"total_moves\": %.0f,\n  \"distinct_f0_masks\": %zu,\n  \"top_candidates\": [\n",
            tot_elapsed, tot_moves, cands.size());
    for (int i = 0; i < n_export; ++i) {
        const Cand& c = cands[i];
        fprintf(fj, "    {\"rank\": %d, \"rep\": %d, \"gpu_rate\": %.12f, \"counts\": [%d,%d,%d,%d,%d,%d,%d], \"I0\": [",
                i, c.rep, c.rate, c.counts[0], c.counts[1], c.counts[2], c.counts[3], c.counts[4], c.counts[5], c.counts[6]);
        for (size_t k = 0; k < c.i0.size(); ++k) fprintf(fj, "%s%d", k ? "," : "", c.i0[k]);
        fprintf(fj, "], \"I1\": [");
        for (size_t k = 0; k < c.i1.size(); ++k) fprintf(fj, "%s%d", k ? "," : "", c.i1[k]);
        fprintf(fj, "], \"X\": [");
        for (size_t k = 0; k < c.ix.size(); ++k) fprintf(fj, "%s%d", k ? "," : "", c.ix[k]);
        fprintf(fj, "]}%s\n", (i + 1 < n_export) ? "," : "");
    }
    fprintf(fj, "  ]\n}\n");
    fclose(fj);

    if (!cands.empty()) {
        const Cand& top = cands[0];
        printf("=== EXP4 GPU DONE [t=%.2fs moves=%.3e] distinct_F0=%zu exported=%d best=%.12f (B=%d,N=%d,A=%d,D=%d,H=%d,V=%d) ===\n",
               tot_elapsed, tot_moves, cands.size(), n_export, top.rate,
               top.counts[0], top.counts[1], top.counts[2], top.counts[3], top.counts[4], top.counts[5]);
    }
    return 0;
}
