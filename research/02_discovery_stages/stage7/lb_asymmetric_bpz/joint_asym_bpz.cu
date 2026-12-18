// Stage 7 Priority #2: RTX 4090 Bit-Sliced Ternary XOR+POPCOUNT (mod Z/256Z)
// + Cl(0,6)/E8 Coupled Joint Asymmetric 3-Phase (I_0, I_1, X) BPZ Strike
//
// Zero detached background processes; compiles with:
//   TMPDIR=/home/callard/shannon/research/02_discovery_stages/stage7/.tmp_build \
//   /usr/local/cuda/bin/nvcc -O3 -arch=sm_89 -Xcompiler "-O3 -march=native" -std=c++17 \
//   joint_asym_bpz.cu -o joint_asym_bpz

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
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#define NV 16807
#define WORDS 263  // ceil(16807 / 64)

#define CUDA_CHECK(call) do { \
    cudaError_t err = (call); \
    if (err != cudaSuccess) { \
        fprintf(stderr, "CUDA err %s at %s:%d\n", cudaGetErrorString(err), __FILE__, __LINE__); \
        exit(1); \
    } \
} while (0)

// Host/Device letter indices: 0=B, 1=N, 2=A, 3=D, 4=H, 5=V
__constant__ int c_c4a[49][4] = {
    {0,0,0,0},{0,1,5,0},{0,2,4,0},{0,3,5,0},{0,4,1,0},{0,4,3,0},{0,5,2,0},
    {1,0,0,5},{1,1,5,4},{1,2,5,4},{1,3,4,4},{1,4,1,4},{1,4,2,4},{1,5,3,5},
    {2,0,0,5},{2,1,4,4},{2,2,5,4},{2,3,4,4},{2,4,2,4},{2,5,1,4},{2,5,3,4},
    {3,0,0,4},{3,1,5,5},{3,2,5,5},{3,3,4,5},{3,4,1,5},{3,4,2,5},{3,5,3,5},
    {4,0,0,2},{4,1,5,3},{4,2,4,3},{4,2,5,1},{4,3,4,1},{4,3,5,3},{4,4,1,1},
    {4,4,1,3},{4,4,2,1},{4,4,3,3},{4,5,2,3},{4,5,3,1},{5,0,0,1},{5,0,0,3},
    {5,1,5,1},{5,1,5,2},{5,2,4,2},{5,3,5,2},{5,4,3,2},{5,5,1,2},{5,5,2,2}
};

__constant__ int c_c2[7][2] = {
    {0,0},{1,5},{2,4},{3,5},{4,3},{5,1},{5,2}
};

__device__ __forceinline__ void apply_s2a_dev(const double a[6], const double b[6], double out[6]) {
    out[0] = a[0]*b[0] + a[4]*b[3] + a[5]*b[2] + a[3]*b[5] + a[2]*b[4];
    out[1] = a[1]*b[1] + a[2]*b[2] + a[2]*b[3] + a[3]*b[2] + a[3]*b[3];
    out[2] = a[2]*b[1] + a[1]*b[3];
    out[3] = a[3]*b[1] + a[1]*b[2];
    out[4] = a[4]*b[1] + a[1]*b[5];
    out[5] = a[5]*b[1] + a[1]*b[4];
}

__device__ __forceinline__ void sigma_dev(const double w[6], double out[6]) {
    out[0] = w[0]; out[1] = w[1];
    out[2] = w[3]; out[3] = w[2];
    out[4] = w[5]; out[5] = w[4];
}

__device__ __forceinline__ void apply_s3b_dev(const double x[6], const double y[6], const double z[6], double out[6]) {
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

__device__ __forceinline__ double eval_c2_dev(const double a[6], const double b[6]) {
    double s = 0.0;
    #pragma unroll
    for (int i = 0; i < 7; ++i) s += a[c_c2[i][0]] * b[c_c2[i][1]];
    return s;
}

__device__ __forceinline__ double eval_c4a_dev(const double a[6], const double b[6], const double c[6], const double d[6]) {
    double s = 0.0;
    for (int i = 0; i < 49; ++i)
        s += a[c_c4a[i][0]] * b[c_c4a[i][1]] * c[c_c4a[i][2]] * d[c_c4a[i][3]];
    return s;
}

__device__ double eval_bpz_rate_dev(const double w5[6]) {
    double best = 0.0;
    for (int ori = 0; ori < 2; ++ori) {
        double r5[6], sr5[6], r10A[6], r15[6], sr15[6], r20[6], r30[6], r35[6], r45[6], r60[6], r70[6], tmp[6], sr10A[6];
        if (ori == 0) { for (int i=0;i<6;++i) r5[i]=w5[i]; }
        else sigma_dev(w5, r5);
        sigma_dev(r5, sr5);
        apply_s2a_dev(sr5, r5, r10A);
        apply_s2a_dev(r10A, r5, r15);
        sigma_dev(r10A, sr10A);
        apply_s2a_dev(r10A, sr10A, r20);
        sigma_dev(r15, sr15);
        apply_s2a_dev(r15, sr15, r30);
        apply_s2a_dev(r20, r15, r35);
        apply_s2a_dev(r30, r15, r45);
        apply_s2a_dev(r45, sr15, r60);
        apply_s2a_dev(r15, r10A, tmp);
        apply_s2a_dev(r45, tmp, r70);

        double c;
        c = eval_c2_dev(r5, r5);           if (c > 0) best = fmax(best, exp(log(c)/10.0));
        c = eval_c4a_dev(r5,r5,r5,r5);     if (c > 0) best = fmax(best, exp(log(c)/20.0));
        c = eval_c4a_dev(r10A,r10A,r10A,r10A); if (c > 0) best = fmax(best, exp(log(c)/40.0));
        c = eval_c4a_dev(r15,r15,r15,r15); if (c > 0) best = fmax(best, exp(log(c)/60.0));
        c = eval_c4a_dev(r30,r30,r30,r30); if (c > 0) best = fmax(best, exp(log(c)/120.0));

        auto eval_s3b_scaled = [&](const double a0[6], const double a1[6], const double a2[6], double dS) {
            double rS[6], srS[6], rSn[6], srSn[6];
            apply_s3b_dev(a0, a1, a2, rS);
            sigma_dev(rS, srS);
            double sc = fmax(fmax(rS[0], rS[1]), fmax(fmax(rS[2], rS[3]), fmax(rS[4], rS[5])));
            if (sc <= 0.0) return;
            double inv = 1.0 / sc;
            for (int i = 0; i < 6; ++i) { rSn[i] = rS[i] * inv; srSn[i] = srS[i] * inv; }
            double lsc = log(sc);
            double v;
            v = eval_c2_dev(rSn, rSn);   if (v > 0) best = fmax(best, exp((2.0 * lsc + log(v)) / (2.0 * dS)));
            v = eval_c2_dev(rSn, srSn);  if (v > 0) best = fmax(best, exp((2.0 * lsc + log(v)) / (2.0 * dS)));
            v = eval_c4a_dev(rSn, rSn, rSn, rSn);
            if (v > 0) best = fmax(best, exp((4.0 * lsc + log(v)) / (4.0 * dS)));
        };

        eval_s3b_scaled(r35, r70, r60, 165.0);
        eval_s3b_scaled(r15, r30, r30, 75.0);
        eval_s3b_scaled(r20, r45, r30, 95.0);
        eval_s3b_scaled(r30, r60, r45, 135.0);
    }
    return best;
}

__device__ __forceinline__ uint64_t xorshift64(uint64_t &s) {
    s ^= s >> 12; s ^= s << 25; s ^= s >> 27;
    return s * 0x2545F4914F6CDD1DULL;
}

// Each block of 32 threads (1 warp) owns 1 replica!
// 1. State bitplanes for (I0, I1, X): 3 * WORDS uint64_t live in global + L2, AND cached/flipped cleanly.
// 2. Neighbor counts mod Z/256Z (uint8_t, since max nbrs in N[v] <= 243 < 256 -> 100% exact):
//    - c0[v], c1[v], cX[v]: closed neighborhood hits from I0, I1, X (exact mod 256)
//    - cH[v], cV[v]: hits from H = I0 \ I1 and V = I1 \ I0 (exact mod 256)
// Bit-sliced XOR+POPCOUNT computes exact deltas & repairs over 263 words in 9 warp iterations!
__global__ void bpz_replica_step(
    const uint16_t* __restrict__ g_nbrs,     // [NV * 243]
    const uint64_t* __restrict__ g_nbr_bits, // [NV * WORDS] bitmatrix of N[v]
    uint64_t* g_bits0, uint64_t* g_bits1, uint64_t* g_bitsX, // [R * WORDS]
    uint8_t* g_c0, uint8_t* g_c1, uint8_t* g_cX,             // [R * NV]
    uint8_t* g_cH, uint8_t* g_cV,                            // [R * NV]
    uint64_t* g_rng,                                         // [R]
    const int* __restrict__ d_mode,                          // [R] objective regime (0..3)
    const double* __restrict__ d_temp,                       // [R] temperature
    double* g_best_rate,
    int* g_best_counts,                                      // [R * 7]: B,N,A,D,H,V,F
    uint64_t* g_best_bits,                                   // [R * 3 * WORDS]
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
    __shared__ uint64_t s_bH[WORDS], s_bV[WORDS];
    __shared__ uint64_t s_rng;
    __shared__ double s_score, s_temp;
    __shared__ int s_cnt[7]; // B, N, A, D, H, V, F
    __shared__ int s_mode;

    for (int w = lane; w < WORDS; w += 32) {
        uint64_t v0 = b0[w], v1 = b1[w], vX = bX[w];
        s_b0[w] = v0; s_b1[w] = v1; s_bX[w] = vX;
        s_bH[w] = v0 & ~v1;
        s_bV[w] = v1 & ~v0;
    }
    if (lane == 0) {
        s_rng = g_rng[r];
        s_temp = d_temp[r];
        s_mode = d_mode[r];
    }
    __syncwarp();

    // Compute exact counts via warp-wide bit-sliced __popcll
    auto recompute_counts_and_score = [&](int &B, int &N, int &A, int &D, int &H, int &V, int &F, double &rate_out, double &obj_out) {
        int lB = 0, lH = 0, lV = 0, lN = 0, lA = 0, lD = 0, lF = 0;
        for (int w = lane; w < WORDS; w += 32) {
            uint64_t v0 = s_b0[w], v1 = s_b1[w], vX = s_bX[w];
            lB += __popcll(v0 & v1);
            lH += __popcll(v0 & ~v1);
            lV += __popcll(v1 & ~v0);
            // Build masks over 64 bits from cH, cV?
            // Faster exact 64-way loop only when vX != 0!
            uint64_t rem = vX;
            int base = w * 64;
            while (rem) {
                int bit = __ffsll(rem) - 1;
                int idx = base + bit;
                bool hh = (cH[idx] > 0);
                bool hv = (cV[idx] > 0);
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
            B = lB; N = lN; A = lA; D = lD; H = lH; V = lV; F = lF;
            double w5[6] = {(double)B, (double)N, (double)A, (double)D, (double)H, (double)V};
            rate_out = eval_bpz_rate_dev(w5);
            double asym_bonus = -0.002 * (double)F;
            if (s_mode == 1) {
                // Mild lopsided |D - A| nudge (O(1e-6) so it never overwhelms Wave25 +1.9e-5 gap!)
                asym_bonus += 2.0e-6 * (double)abs(D - A);
            } else if (s_mode == 2) {
                // Mild asymmetric X/b nudge favoring N,D while preserving exact rate landscape
                asym_bonus += 2.0e-6 * (double)(N + D) - 1.0e-6 * (double)B;
            }
            obj_out = rate_out + asym_bonus;
        }
        __syncwarp();
    };

    int curB=0, curN=0, curA=0, curD=0, curH=0, curV=0, curF=0;
    double curRate=0.0, curScore=0.0;
    recompute_counts_and_score(curB, curN, curA, curD, curH, curV, curF, curRate, curScore);
    if (lane == 0) {
        s_cnt[0]=curB; s_cnt[1]=curN; s_cnt[2]=curA; s_cnt[3]=curD; s_cnt[4]=curH; s_cnt[5]=curV; s_cnt[6]=curF;
        s_score = curScore;
        if (curRate > g_best_rate[r]) {
            g_best_rate[r] = curRate;
            for (int i=0;i<7;++i) g_best_counts[r*7+i] = s_cnt[i];
        }
    }
    __syncwarp();

    // Perform `iters` SA / plateau moves!
    // Move types: 0=I0, 1=I1, 2=X, 3=joint (I0+I1) synchronized move.
    // Pick candidate vertex u to ADD (requires <= 2 blockers in target bitplane), swap out blockers,
    // immediately refill any newly freed vertices in removed blockers' neighborhoods (c == 0),
    // and roll back via explicit undo stack if SA rejects!
    for (int it = 0; it < iters; ++it) {
        __shared__ int sh_u, sh_blk[4], sh_nblk, sh_accept, sh_new_best;
        __shared__ int sh_set; // 0=I0, 1=I1, 2=X, 3=joint(I0+I1)
        __shared__ int sh_undo_v[32], sh_undo_s[32], sh_undo_d[32], sh_undo_n;
        if (lane == 0) {
            uint64_t z = xorshift64(s_rng);
            uint32_t op_r = (uint32_t)(z & 0xff);
            if (op_r < 75) sh_set = 2;
            else if (op_r < 140) sh_set = 0;
            else if (op_r < 205) sh_set = 1;
            else sh_set = 3;
            int cand_u = (int)((z >> 16) % NV);
            for (int tries = 0; tries < 24; ++tries) {
                int w0 = cand_u >> 6, b0_bit = cand_u & 63;
                bool ok_c = false;
                if (sh_set == 0) ok_c = !((s_b0[w0] >> b0_bit) & 1ULL) && (c0[cand_u] <= 2);
                else if (sh_set == 1) ok_c = !((s_b1[w0] >> b0_bit) & 1ULL) && (c1[cand_u] <= 2);
                else if (sh_set == 2) ok_c = !((s_bX[w0] >> b0_bit) & 1ULL) && (cX[cand_u] <= 2);
                else ok_c = !(((s_b0[w0] | s_b1[w0]) >> b0_bit) & 1ULL) && ((int)c0[cand_u] + (int)c1[cand_u] <= 3);
                if (ok_c) break;
                z = xorshift64(s_rng);
                cand_u = (int)((z >> 16) % NV);
            }
            sh_u = cand_u;
            sh_nblk = 0;
            sh_accept = 0;
            sh_new_best = 0;
            sh_undo_n = 0;
        }
        __syncwarp();

        int wu = sh_u >> 6, bu = sh_u & 63;
        int in_set = 0;
        if (sh_set == 0) in_set = ((s_b0[wu] >> bu) & 1ULL) ? 1 : 0;
        else if (sh_set == 1) in_set = ((s_b1[wu] >> bu) & 1ULL) ? 1 : 0;
        else if (sh_set == 2) in_set = ((s_bX[wu] >> bu) & 1ULL) ? 1 : 0;
        else in_set = (((s_b0[wu] | s_b1[wu]) >> bu) & 1ULL) ? 1 : 0;

        int blk_cnt = 0;
        const uint64_t* nu_bits = g_nbr_bits + (size_t)sh_u * WORDS;
        int my_blk[3] = {-1, -1, -1};
        int my_n = 0;
        if (!in_set) {
            for (int w = lane; w < WORDS; w += 32) {
                uint64_t tword = (sh_set == 0) ? s_b0[w] :
                                 ((sh_set == 1) ? s_b1[w] :
                                 ((sh_set == 2) ? s_bX[w] : (s_b0[w] | s_b1[w])));
                uint64_t hits = nu_bits[w] & tword;
                if (hits) {
                    int c = __popcll(hits);
                    int base = w * 64;
                    uint64_t rem = hits;
                    while (rem && my_n < 3) {
                        int b = __ffsll(rem) - 1;
                        my_blk[my_n++] = base + b;
                        rem &= (rem - 1);
                    }
                    blk_cnt += c;
                }
            }
            for (int off = 16; off > 0; off >>= 1)
                blk_cnt += __shfl_down_sync(0xffffffff, blk_cnt, off);
            blk_cnt = __shfl_sync(0xffffffff, blk_cnt, 0);
        }

        if (in_set || blk_cnt > 2) {
            __syncwarp();
            continue;
        }

        if (lane == 0) sh_nblk = 0;
        __syncwarp();
        if (blk_cnt > 0 && my_n > 0) {
            for (int k = 0; k < my_n; ++k) {
                int pos = atomicAdd(&sh_nblk, 1);
                if (pos < 4) sh_blk[pos] = my_blk[k];
            }
        }
        __syncwarp();

        auto toggle_vertex = [&](int vid, int sid, int add_sign) {
            uint64_t* sb = (sid == 0) ? s_b0 : ((sid == 1) ? s_b1 : s_bX);
            uint8_t* sc = (sid == 0) ? c0 : ((sid == 1) ? c1 : cX);
            if (lane == 0) {
                if (add_sign > 0) sb[vid >> 6] |= (1ULL << (vid & 63));
                else sb[vid >> 6] &= ~(1ULL << (vid & 63));
            }
            __syncwarp();
            uint8_t dlt = (uint8_t)(add_sign > 0 ? 1 : 255);
            const uint16_t* nbrs = g_nbrs + (size_t)vid * 243;
            for (int k = lane; k < 243; k += 32) {
                sc[nbrs[k]] = (uint8_t)(sc[nbrs[k]] + dlt);
            }
            if (sid == 0 || sid == 1) {
                bool now0 = ((s_b0[vid >> 6] >> (vid & 63)) & 1ULL);
                bool now1 = ((s_b1[vid >> 6] >> (vid & 63)) & 1ULL);
                bool old0 = (sid == 0) ? !now0 : now0;
                bool old1 = (sid == 1) ? !now1 : now1;
                int dH = (int)(now0 && !now1) - (int)(old0 && !old1);
                int dV = (int)(now1 && !now0) - (int)(old1 && !old0);
                if (lane == 0) {
                    if (now0 && !now1) s_bH[vid >> 6] |= (1ULL << (vid & 63));
                    else s_bH[vid >> 6] &= ~(1ULL << (vid & 63));
                    if (now1 && !now0) s_bV[vid >> 6] |= (1ULL << (vid & 63));
                    else s_bV[vid >> 6] &= ~(1ULL << (vid & 63));
                }
                if (dH != 0) {
                    uint8_t dh = (uint8_t)(dH > 0 ? 1 : 255);
                    for (int k = lane; k < 243; k += 32) cH[nbrs[k]] = (uint8_t)(cH[nbrs[k]] + dh);
                }
                if (dV != 0) {
                    uint8_t dv = (uint8_t)(dV > 0 ? 1 : 255);
                    for (int k = lane; k < 243; k += 32) cV[nbrs[k]] = (uint8_t)(cV[nbrs[k]] + dv);
                }
            }
            __syncwarp();
        };

        auto push_and_toggle = [&](int vid, int sid, int add_sign) {
            if (lane == 0 && sh_undo_n < 32) {
                int idx = sh_undo_n++;
                sh_undo_v[idx] = vid;
                sh_undo_s[idx] = sid;
                sh_undo_d[idx] = add_sign;
            }
            toggle_vertex(vid, sid, add_sign);
        };

        if (sh_set < 3) {
            for (int k = 0; k < blk_cnt; ++k) push_and_toggle(sh_blk[k], sh_set, -1);
            push_and_toggle(sh_u, sh_set, +1);
        } else {
            for (int k = 0; k < blk_cnt; ++k) {
                int bk = sh_blk[k];
                int in0 = ((s_b0[bk >> 6] >> (bk & 63)) & 1ULL) ? 1 : 0;
                int in1 = ((s_b1[bk >> 6] >> (bk & 63)) & 1ULL) ? 1 : 0;
                if (in0) push_and_toggle(bk, 0, -1);
                if (in1) push_and_toggle(bk, 1, -1);
            }
            push_and_toggle(sh_u, 0, +1);
            push_and_toggle(sh_u, 1, +1);
        }

        // Greedy free-refill scan when blk_cnt >= 1 over removed blockers' closed neighborhoods!
        if (blk_cnt >= 1) {
            int off0 = (int)((s_rng >> 8) % 243);
            if (sh_set < 3) {
                uint8_t* sc_cur = (sh_set == 0) ? c0 : ((sh_set == 1) ? c1 : cX);
                const uint64_t* sb_cur = (sh_set == 0) ? s_b0 : ((sh_set == 1) ? s_b1 : s_bX);
                int added = 0;
                for (int k = 0; k < blk_cnt && added < 8; ++k) {
                    const uint16_t* bnbrs = g_nbrs + (size_t)sh_blk[k] * 243;
                    for (int base = 0; base < 243 && added < 8; base += 32) {
                        int idx = base + lane;
                        int nid = -1;
                        bool free_v = false;
                        if (idx < 243) {
                            int rot = idx + off0; if (rot >= 243) rot -= 243;
                            nid = (int)bnbrs[rot];
                            free_v = (sc_cur[nid] == 0) && !((sb_cur[nid >> 6] >> (nid & 63)) & 1ULL);
                        }
                        uint32_t mask = __ballot_sync(0xffffffff, free_v);
                        while (mask && added < 8 && sh_undo_n < 30) {
                            int wl = __ffs(mask) - 1;
                            int wn = __shfl_sync(0xffffffff, nid, wl);
                            int ok_now = 0;
                            if (lane == 0) ok_now = (sc_cur[wn] == 0 && !((sb_cur[wn >> 6] >> (wn & 63)) & 1ULL)) ? 1 : 0;
                            ok_now = __shfl_sync(0xffffffff, ok_now, 0);
                            if (ok_now) {
                                push_and_toggle(wn, sh_set, +1);
                                added++;
                            }
                            mask &= (mask - 1);
                        }
                    }
                }
            } else {
                // Refill both I0 and I1 cleanly if both free, else individual sets
                int added = 0;
                for (int k = 0; k < blk_cnt && added < 8; ++k) {
                    const uint16_t* bnbrs = g_nbrs + (size_t)sh_blk[k] * 243;
                    for (int base = 0; base < 243 && added < 8; base += 32) {
                        int idx = base + lane;
                        int nid = -1;
                        bool free_any = false;
                        if (idx < 243) {
                            int rot = idx + off0; if (rot >= 243) rot -= 243;
                            nid = (int)bnbrs[rot];
                            bool f0 = (c0[nid] == 0) && !((s_b0[nid >> 6] >> (nid & 63)) & 1ULL);
                            bool f1 = (c1[nid] == 0) && !((s_b1[nid >> 6] >> (nid & 63)) & 1ULL);
                            free_any = f0 || f1;
                        }
                        uint32_t mask = __ballot_sync(0xffffffff, free_any);
                        while (mask && added < 8 && sh_undo_n < 28) {
                            int wl = __ffs(mask) - 1;
                            int wn = __shfl_sync(0xffffffff, nid, wl);
                            int fbits = 0;
                            if (lane == 0) {
                                int f0 = (c0[wn] == 0 && !((s_b0[wn >> 6] >> (wn & 63)) & 1ULL)) ? 1 : 0;
                                int f1 = (c1[wn] == 0 && !((s_b1[wn >> 6] >> (wn & 63)) & 1ULL)) ? 2 : 0;
                                fbits = f0 | f1;
                            }
                            fbits = __shfl_sync(0xffffffff, fbits, 0);
                            if (fbits & 1) { push_and_toggle(wn, 0, +1); added++; }
                            if (fbits & 2) { push_and_toggle(wn, 1, +1); added++; }
                            mask &= (mask - 1);
                        }
                    }
                }
            }
        }

        // Evaluate new score:
        int nB=0, nN=0, nA=0, nD=0, nH=0, nV=0, nF=0;
        double nRate=0.0, nScore=0.0;
        recompute_counts_and_score(nB, nN, nA, nD, nH, nV, nF, nRate, nScore);

        if (lane == 0) {
            double dE = nScore - s_score;
            bool ok = (dE >= 0.0);
            if (!ok) {
                uint64_t z2 = xorshift64(s_rng);
                double u01 = (double)(z2 >> 11) * (1.0 / 9007199254740992.0);
                if (dE / s_temp > -30.0 && u01 < exp(dE / s_temp)) ok = true;
            }
            sh_accept = ok ? 1 : 0;
            if (ok) {
                s_score = nScore;
                s_cnt[0]=nB; s_cnt[1]=nN; s_cnt[2]=nA; s_cnt[3]=nD; s_cnt[4]=nH; s_cnt[5]=nV; s_cnt[6]=nF;
                if (nRate > g_best_rate[r]) {
                    g_best_rate[r] = nRate;
                    for (int i=0;i<7;++i) g_best_counts[r*7+i] = s_cnt[i];
                    sh_new_best = 1;
                }
            }
        }
        __syncwarp();

        if (sh_accept && sh_new_best) {
            uint64_t* dst = g_best_bits + (size_t)r * 3 * WORDS;
            for (int w = lane; w < WORDS; w += 32) {
                dst[w] = s_b0[w];
                dst[WORDS + w] = s_b1[w];
                dst[2 * WORDS + w] = s_bX[w];
            }
        }
        if (!sh_accept) {
            int nundo = sh_undo_n;
            for (int ui = nundo - 1; ui >= 0; --ui) {
                toggle_vertex(sh_undo_v[ui], sh_undo_s[ui], -sh_undo_d[ui]);
            }
        }
        __syncwarp();
    }

    for (int w = lane; w < WORDS; w += 32) {
        b0[w] = s_b0[w]; b1[w] = s_b1[w]; bX[w] = s_bX[w];
    }
    if (lane == 0) g_rng[r] = s_rng;
}

int main(int argc, char** argv) {
    if (argc < 5) {
        fprintf(stderr, "Usage: %s <seeds_bin> <out_prefix> <secs> <R>\n", argv[0]);
        return 1;
    }
    const char* seeds_path = argv[1];
    const char* out_prefix = argv[2];
    double max_secs = atof(argv[3]);
    int R = atoi(argv[4]);

    // Build C_7^5 neighborhood table and bitmatrix
    std::vector<uint16_t> h_nbrs((size_t)NV * 243);
    std::vector<uint64_t> h_nbr_bits((size_t)NV * WORDS, 0ULL);
    for (int v = 0; v < NV; ++v) {
        int c[5], tmp = v;
        for (int i = 4; i >= 0; --i) { c[i] = tmp % 7; tmp /= 7; }
        int cnt = 0;
        for (int d0 = -1; d0 <= 1; ++d0)
        for (int d1 = -1; d1 <= 1; ++d1)
        for (int d2 = -1; d2 <= 1; ++d2)
        for (int d3 = -1; d3 <= 1; ++d3)
        for (int d4 = -1; d4 <= 1; ++d4) {
            int nid = (((( (c[0]+d0+7)%7 * 7 + (c[1]+d1+7)%7 )*7 + (c[2]+d2+7)%7 )*7 + (c[3]+d3+7)%7 )*7 + (c[4]+d4+7)%7);
            h_nbrs[(size_t)v * 243 + cnt++] = (uint16_t)nid;
            h_nbr_bits[(size_t)v * WORDS + (nid >> 6)] |= (1ULL << (nid & 63));
        }
    }

    // Load R triplets of 5D seeds (int32 lengths + ids)
    FILE* fs = fopen(seeds_path, "rb");
    if (!fs) { fprintf(stderr, "Cannot open %s\n", seeds_path); return 1; }
    int n_seeds = 0;
    if (fread(&n_seeds, sizeof(int), 1, fs) != 1) return 1;
    std::vector<std::vector<int>> seed_I0(n_seeds), seed_I1(n_seeds), seed_X(n_seeds);
    for (int i = 0; i < n_seeds; ++i) {
        int l0, l1, lx;
        if (fread(&l0, 4, 1, fs) != 1) return 1;
        seed_I0[i].resize(l0); if (fread(seed_I0[i].data(), 4, l0, fs) != (size_t)l0) return 1;
        if (fread(&l1, 4, 1, fs) != 1) return 1;
        seed_I1[i].resize(l1); if (fread(seed_I1[i].data(), 4, l1, fs) != (size_t)l1) return 1;
        if (fread(&lx, 4, 1, fs) != 1) return 1;
        seed_X[i].resize(lx);  if (fread(seed_X[i].data(), 4, lx, fs) != (size_t)lx) return 1;
    }
    fclose(fs);

    std::vector<uint64_t> h_b0((size_t)R * WORDS, 0), h_b1((size_t)R * WORDS, 0), h_bX((size_t)R * WORDS, 0);
    std::vector<uint8_t> h_c0((size_t)R * NV, 0), h_c1((size_t)R * NV, 0), h_cX((size_t)R * NV, 0);
    std::vector<uint8_t> h_cH((size_t)R * NV, 0), h_cV((size_t)R * NV, 0);
    std::vector<uint64_t> h_rng(R);
    std::vector<int> h_mode(R);
    std::vector<double> h_temp(R), h_best_rate(R, 0.0);
    std::vector<int> h_best_counts(R * 7, 0);
    std::vector<uint64_t> h_best_bits((size_t)R * 3 * WORDS, 0);

    for (int r = 0; r < R; ++r) {
        int si = r % n_seeds;
        h_rng[r] = 0x9e3779b97f4a7c15ULL * (uint64_t)(r + 17) ^ 0xbf58476d1ce4e5b9ULL;
        h_mode[r] = r % 3;
        h_temp[r] = 0.004;
        std::vector<uint8_t> in0(NV, 0), in1(NV, 0);
        for (int v : seed_I0[si]) {
            in0[v] = 1;
            h_b0[(size_t)r * WORDS + (v >> 6)] |= (1ULL << (v & 63));
            for (int k = 0; k < 243; ++k) h_c0[(size_t)r * NV + h_nbrs[(size_t)v * 243 + k]]++;
        }
        for (int v : seed_I1[si]) {
            in1[v] = 1;
            h_b1[(size_t)r * WORDS + (v >> 6)] |= (1ULL << (v & 63));
            for (int k = 0; k < 243; ++k) h_c1[(size_t)r * NV + h_nbrs[(size_t)v * 243 + k]]++;
        }
        for (int v : seed_X[si]) {
            h_bX[(size_t)r * WORDS + (v >> 6)] |= (1ULL << (v & 63));
            for (int k = 0; k < 243; ++k) h_cX[(size_t)r * NV + h_nbrs[(size_t)v * 243 + k]]++;
        }
        for (int v = 0; v < NV; ++v) {
            if (in0[v] && !in1[v]) for (int k = 0; k < 243; ++k) h_cH[(size_t)r * NV + h_nbrs[(size_t)v * 243 + k]]++;
            if (in1[v] && !in0[v]) for (int k = 0; k < 243; ++k) h_cV[(size_t)r * NV + h_nbrs[(size_t)v * 243 + k]]++;
        }
        memcpy(h_best_bits.data() + (size_t)r * 3 * WORDS, h_b0.data() + (size_t)r * WORDS, WORDS * 8);
        memcpy(h_best_bits.data() + ((size_t)r * 3 + 1) * WORDS, h_b1.data() + (size_t)r * WORDS, WORDS * 8);
        memcpy(h_best_bits.data() + ((size_t)r * 3 + 2) * WORDS, h_bX.data() + (size_t)r * WORDS, WORDS * 8);
    }

    uint16_t *d_nbrs; uint64_t *d_nbr_bits, *d_b0, *d_b1, *d_bX, *d_rng, *d_best_bits;
    uint8_t *d_c0, *d_c1, *d_cX, *d_cH, *d_cV;
    int *d_mode, *d_best_counts; double *d_temp, *d_best_rate;

    CUDA_CHECK(cudaMalloc(&d_nbrs, (size_t)NV * 243 * 2));
    CUDA_CHECK(cudaMalloc(&d_nbr_bits, (size_t)NV * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_b0, (size_t)R * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_b1, (size_t)R * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_bX, (size_t)R * WORDS * 8));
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
    CUDA_CHECK(cudaMalloc(&d_best_bits, (size_t)R * 3 * WORDS * 8));

    CUDA_CHECK(cudaMemcpy(d_nbrs, h_nbrs.data(), (size_t)NV * 243 * 2, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_nbr_bits, h_nbr_bits.data(), (size_t)NV * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_b0, h_b0.data(), (size_t)R * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_b1, h_b1.data(), (size_t)R * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_bX, h_bX.data(), (size_t)R * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_c0, h_c0.data(), (size_t)R * NV, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_c1, h_c1.data(), (size_t)R * NV, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cX, h_cX.data(), (size_t)R * NV, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cH, h_cH.data(), (size_t)R * NV, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cV, h_cV.data(), (size_t)R * NV, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_rng, h_rng.data(), R * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_mode, h_mode.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_temp, h_temp.data(), R * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_rate, h_best_rate.data(), R * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_counts, h_best_counts.data(), R * 7 * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_bits, h_best_bits.data(), (size_t)R * 3 * WORDS * 8, cudaMemcpyHostToDevice));

    printf("=== GPU joint_asym_bpz started: R=%d secs=%.1f n_seeds=%d ===\n", R, max_secs, n_seeds);
    fflush(stdout);
    auto t_start = std::chrono::steady_clock::now();
    auto t_last_log = t_start;
    int epoch = 0;
    const int iters_per_launch = 2000;
    double global_best = 0.0;
    int global_best_r = 0;

    while (true) {
        double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        if (elapsed >= max_secs) break;
        double frac = std::min(1.0, elapsed / max_secs);
        // Geometric multi-replica temperature ladder across cycles (hot melt -> cool polish every 60s)
        double cyc = fmod(elapsed, 60.0) / 60.0;
        for (int r = 0; r < R; ++r) {
            double ladder = pow(10.0, -4.0 - 2.0 * ((r % 16) / 15.0));
            h_temp[r] = ladder * (0.1 + 2.0 * (1.0 - cyc));
        }
        CUDA_CHECK(cudaMemcpy(d_temp, h_temp.data(), R * 8, cudaMemcpyHostToDevice));

        bpz_replica_step<<<R, 32>>>(
            d_nbrs, d_nbr_bits, d_b0, d_b1, d_bX, d_c0, d_c1, d_cX, d_cH, d_cV,
            d_rng, d_mode, d_temp, d_best_rate, d_best_counts, d_best_bits, iters_per_launch, R
        );
        CUDA_CHECK(cudaDeviceSynchronize());
        epoch++;

        double since_log = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_last_log).count();
        if (since_log >= 15.0 || epoch == 1) {
            t_last_log = std::chrono::steady_clock::now();
            CUDA_CHECK(cudaMemcpy(h_best_rate.data(), d_best_rate, R * 8, cudaMemcpyDeviceToHost));
            CUDA_CHECK(cudaMemcpy(h_best_counts.data(), d_best_counts, R * 7 * 4, cudaMemcpyDeviceToHost));
            for (int r = 0; r < R; ++r) {
                if (h_best_rate[r] > global_best) {
                    global_best = h_best_rate[r];
                    global_best_r = r;
                }
            }
            int* bc = &h_best_counts[global_best_r * 7];
            double total_moves = (double)epoch * (double)iters_per_launch * (double)R;
            printf("[t=%.1fs ep=%d moves=%.2e] best_rate=%.10f (r=%d mode=%d: B=%d N=%d A=%d D=%d H=%d V=%d F=%d) vs Wave25=3.2588391806\n",
                   elapsed, epoch, total_moves, global_best, global_best_r, h_mode[global_best_r],
                   bc[0], bc[1], bc[2], bc[3], bc[4], bc[5], bc[6]);
            fflush(stdout);
        }
    }

    CUDA_CHECK(cudaMemcpy(h_best_rate.data(), d_best_rate, R * 8, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_best_counts.data(), d_best_counts, R * 7 * 4, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_best_bits.data(), d_best_bits, (size_t)R * 3 * WORDS * 8, cudaMemcpyDeviceToHost));

    for (int r = 0; r < R; ++r) {
        if (h_best_rate[r] > global_best) { global_best = h_best_rate[r]; global_best_r = r; }
    }
    int* bc = &h_best_counts[global_best_r * 7];
    double total_elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    double total_moves = (double)epoch * (double)iters_per_launch * (double)R;
    printf("=== FINAL BEST [t=%.2fs ep=%d moves=%.2e] rate=%.10f (B=%d N=%d A=%d D=%d H=%d V=%d F=%d) ===\n",
           total_elapsed, epoch, total_moves, global_best, bc[0], bc[1], bc[2], bc[3], bc[4], bc[5], bc[6]);

    std::string out_json = std::string(out_prefix) + "_best.json";
    FILE* fo = fopen(out_json.c_str(), "w");
    auto dump_arr = [&](const uint64_t* ptr) {
        fprintf(fo, "[");
        bool first = true;
        for (int v = 0; v < NV; ++v) {
            if ((ptr[v >> 6] >> (v & 63)) & 1ULL) {
                if (!first) fprintf(fo, ",");
                fprintf(fo, "%d", v);
                first = false;
            }
        }
        fprintf(fo, "]");
    };
    const uint64_t* win = h_best_bits.data() + (size_t)global_best_r * 3 * WORDS;
    fprintf(fo, "{\"rate\": %.12f, \"counts\": [%d,%d,%d,%d,%d,%d,%d], \"I0\": ",
            global_best, bc[0], bc[1], bc[2], bc[3], bc[4], bc[5], bc[6]);
    dump_arr(win);
    fprintf(fo, ", \"I1\": "); dump_arr(win + WORDS);
    fprintf(fo, ", \"X\": "); dump_arr(win + 2 * WORDS);
    fprintf(fo, "}\n");
    fclose(fo);
    return 0;
}
