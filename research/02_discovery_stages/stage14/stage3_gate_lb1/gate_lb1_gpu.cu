#include <cuda_runtime.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

// Gate LB-1: Prime-13 [13, 8]_7 Bit-Parallel Shared-Memory Tempering + Pivot Search
// Zero /tmp files, exact Z/7Z arithmetic, startup CPU==GPU verification, JSON output.

constexpr int N_VEC = 3280;
constexpr int N_PAD = 3328; // 52 * 64
constexpr int TPB = 64;
constexpr int N_BLOCKS = 512;

__constant__ uint64_t c_w_lov[14];

static void check_cuda(cudaError_t err, const char* msg) {
    if (err != cudaSuccess) {
        fprintf(stderr, "CUDA error (%s): %s\n", msg, cudaGetErrorString(err));
        exit(1);
    }
}

struct BlockState {
    uint8_t A[8][5];
    uint8_t best_A[8][5];
    uint8_t best_nondeg_A[8][5];
    int cur_bad;
    int cur_minwt;
    uint64_t cur_elov;
    int best_bad;
    int best_minwt;
    uint64_t best_elov;
    int best_nd_bad;
    int best_nd_minwt;
    uint64_t best_nd_elov;
    uint64_t rng_state;
    uint64_t moves_done;
};

__device__ __forceinline__ uint64_t xorshift64(uint64_t& s) {
    s ^= s << 13;
    s ^= s >> 7;
    s ^= s << 17;
    return s;
}

__device__ __forceinline__ uint8_t inv_mod7(uint8_t a) {
    // 1->1, 2->4, 3->5, 4->2, 5->3, 6->6
    static const uint8_t inv[7] = {0, 1, 4, 5, 2, 3, 6};
    return inv[a % 7];
}

__device__ void recompute_y_and_meta(
    const uint8_t s_A[8][5],
    const uint8_t* __restrict__ g_delta_T,
    uint8_t s_y[5][N_PAD],
    uint8_t s_meta[N_PAD],
    int tid
) {
    for (int idx = tid; idx < N_VEC; idx += TPB) {
        uint8_t d0 = __ldg(&g_delta_T[0 * N_PAD + idx]);
        uint8_t d1 = __ldg(&g_delta_T[1 * N_PAD + idx]);
        uint8_t d2 = __ldg(&g_delta_T[2 * N_PAD + idx]);
        uint8_t d3 = __ldg(&g_delta_T[3 * N_PAD + idx]);
        uint8_t d4 = __ldg(&g_delta_T[4 * N_PAD + idx]);
        uint8_t d5 = __ldg(&g_delta_T[5 * N_PAD + idx]);
        uint8_t d6 = __ldg(&g_delta_T[6 * N_PAD + idx]);
        uint8_t d7 = __ldg(&g_delta_T[7 * N_PAD + idx]);
        uint8_t ne = 0;
        uint8_t nz = 0;
        #pragma unroll
        for (int j = 0; j < 5; ++j) {
            uint32_t acc = (uint32_t)d0 * s_A[0][j] + (uint32_t)d1 * s_A[1][j]
                         + (uint32_t)d2 * s_A[2][j] + (uint32_t)d3 * s_A[3][j]
                         + (uint32_t)d4 * s_A[4][j] + (uint32_t)d5 * s_A[5][j]
                         + (uint32_t)d6 * s_A[6][j] + (uint32_t)d7 * s_A[7][j];
            uint8_t yv = (uint8_t)(acc % 7u);
            s_y[j][idx] = yv;
            if (yv >= 2 && yv <= 5) ne++;
            if (yv != 0) nz++;
        }
        s_meta[idx] = ne | (nz << 4);
    }
}

__global__ void gate_lb1_kernel(
    BlockState* __restrict__ states,
    const uint8_t* __restrict__ g_delta_T,
    const uint8_t* __restrict__ g_wt_delta,
    int steps_per_call,
    int* __restrict__ d_found_zero
) {
    const int bid = blockIdx.x;
    const int tid = threadIdx.x;
    const int lane = tid & 31;
    const int wid = tid >> 5;

    __shared__ uint8_t s_A[8][5];
    __shared__ uint8_t s_y[5][N_PAD];
    __shared__ uint8_t s_meta[N_PAD];

    __shared__ int smem_bad[2][7];
    __shared__ uint64_t smem_elov[2][7];
    __shared__ int smem_frag[2][7];
    __shared__ int smem_minwt[2][7];

    __shared__ uint8_t s_move_i;
    __shared__ uint8_t s_move_j;
    __shared__ uint8_t s_chosen_da;
    __shared__ int s_stop_flag;

    BlockState st = states[bid];
    if (tid < 40) {
        int r = tid / 5;
        int c = tid % 5;
        s_A[r][c] = st.A[r][c];
    }
    if (tid == 0) {
        s_stop_flag = (*d_found_zero != 0) ? 1 : 0;
    }
    __syncthreads();
    if (s_stop_flag) return;

    recompute_y_and_meta(s_A, g_delta_T, s_y, s_meta, tid);
    __syncthreads();

    // Temperature & fragility configuration per block
    int role = bid & 3;
    int replica_idx = (bid >> 2) & 15; // 16 temperature rungs
    // T_eff scales from ~3e4 up to ~1.5e7
    double t_min = (role == 0) ? 3.0e4 : ((role == 1) ? 5.0e4 : ((role == 2) ? 1.0e5 : 3.0e5));
    double t_max = (role == 3) ? 1.5e7 : 4.0e6;
    double temp = t_min * pow(t_max / t_min, replica_idx / 15.0);
    int64_t frag_w = (role == 0) ? 0 : ((role == 1) ? 15000 : ((role == 2) ? 80000 : 3000));
    int pivot_period = (role == 3) ? 400 : 1500;

    uint64_t local_rng = st.rng_state;

    for (int step = 0; step < steps_per_call; ++step) {
        if (tid == 0) {
            if (*d_found_zero != 0) {
                s_stop_flag = 1;
            } else {
                uint64_t r = xorshift64(local_rng);
                s_move_i = (uint8_t)(r % 8);
                s_move_j = (uint8_t)((r >> 8) % 5);
            }
        }
        __syncthreads();
        if (s_stop_flag) break;

        uint8_t mi = s_move_i;
        uint8_t mj = s_move_j;

        int t_bad[7] = {0, 0, 0, 0, 0, 0, 0};
        uint64_t t_elov[7] = {0, 0, 0, 0, 0, 0, 0};
        int t_frag[7] = {0, 0, 0, 0, 0, 0, 0};
        int t_minwt[7] = {99, 99, 99, 99, 99, 99, 99};

        for (int idx = tid; idx < N_VEC; idx += TPB) {
            uint8_t meta = s_meta[idx];
            uint8_t ne = meta & 7;
            uint8_t yj = s_y[mj][idx];
            uint8_t ne_j = (yj >= 2 && yj <= 5) ? 1 : 0;
            uint8_t others_ne = ne - ne_j;
            if (others_ne <= 1) {
                uint8_t dval = __ldg(&g_delta_T[mi * N_PAD + idx]);
                uint8_t nz = meta >> 4;
                uint8_t others_nz = nz - (yj != 0 ? 1 : 0);
                uint8_t wbase = __ldg(&g_wt_delta[idx]) + others_nz;
                uint8_t yn = yj;
                #pragma unroll
                for (int da = 0; da < 7; ++da) {
                    uint8_t ne_new = others_ne + ((yn >= 2 && yn <= 5) ? 1 : 0);
                    if (ne_new == 0) {
                        uint8_t wt_tot = wbase + (yn != 0 ? 1 : 0);
                        t_bad[da]++;
                        t_elov[da] += c_w_lov[wt_tot];
                        if ((int)wt_tot < t_minwt[da]) t_minwt[da] = (int)wt_tot;
                    } else if (ne_new == 1) {
                        t_frag[da]++;
                    }
                    yn += dval;
                    if (yn >= 7) yn -= 7;
                }
            }
        }

        // Warp reductions across all 7 da slots
        #pragma unroll
        for (int da = 0; da < 7; ++da) {
            int b = t_bad[da];
            uint64_t e = t_elov[da];
            int f = t_frag[da];
            int mw = t_minwt[da];
            for (int off = 16; off > 0; off >>= 1) {
                b += __shfl_down_sync(0xffffffffu, b, off);
                e += __shfl_down_sync(0xffffffffu, e, off);
                f += __shfl_down_sync(0xffffffffu, f, off);
                int mw2 = __shfl_down_sync(0xffffffffu, mw, off);
                if (mw2 < mw) mw = mw2;
            }
            if (lane == 0) {
                smem_bad[wid][da] = b;
                smem_elov[wid][da] = e;
                smem_frag[wid][da] = f;
                smem_minwt[wid][da] = mw;
            }
        }
        __syncthreads();

        if (tid == 0) {
            int bad[7];
            uint64_t elov[7];
            int frag[7];
            int minwt[7];
            for (int da = 0; da < 7; ++da) {
                bad[da] = smem_bad[0][da] + smem_bad[1][da];
                elov[da] = smem_elov[0][da] + smem_elov[1][da];
                frag[da] = smem_frag[0][da] + smem_frag[1][da];
                minwt[da] = min(smem_minwt[0][da], smem_minwt[1][da]);
            }

            st.cur_bad = bad[0];
            st.cur_elov = elov[0];
            st.cur_minwt = (bad[0] == 0) ? 99 : minwt[0];

            // Record best on current state
            if (bad[0] < st.best_bad || (bad[0] == st.best_bad && elov[0] < st.best_elov)) {
                st.best_bad = bad[0];
                st.best_elov = elov[0];
                st.best_minwt = st.cur_minwt;
                for (int r = 0; r < 8; ++r)
                    for (int c = 0; c < 5; ++c)
                        st.best_A[r][c] = s_A[r][c];
            }
            if (st.cur_minwt >= 2) {
                if (bad[0] < st.best_nd_bad || (bad[0] == st.best_nd_bad && elov[0] < st.best_nd_elov)) {
                    st.best_nd_bad = bad[0];
                    st.best_nd_elov = elov[0];
                    st.best_nd_minwt = st.cur_minwt;
                    for (int r = 0; r < 8; ++r)
                        for (int c = 0; c < 5; ++c)
                            st.best_nondeg_A[r][c] = s_A[r][c];
                }
            }
            if (bad[0] == 0) {
                atomicExch(d_found_zero, 1);
                s_stop_flag = 1;
            }

            // Evaluate candidate da = 1..6 checking non-zero row and column
            uint8_t old_v = s_A[mi][mj];
            int row_others_nz = 0;
            for (int c = 0; c < 5; ++c) if (c != mj && s_A[mi][c] != 0) row_others_nz++;
            int col_others_nz = 0;
            for (int r = 0; r < 8; ++r) if (r != mi && s_A[r][mj] != 0) col_others_nz++;

            int best_cand = 0;
            double min_energy = 1e30;
            double cur_energy = (double)bad[0] * 1.0e7 + (double)elov[0] + (double)frag_w * (double)frag[0];
            double cand_e[7];
            bool cand_ok[7];
            cand_ok[0] = true;
            cand_e[0] = cur_energy;
            for (int da = 1; da < 7; ++da) {
                uint8_t nv = (old_v + da) % 7;
                bool ok = !((nv == 0) && (row_others_nz == 0 || col_others_nz == 0));
                // Reject creating degenerate weight-1 systematic vector
                if (ok && bad[da] > 0 && minwt[da] < 2) ok = false;
                cand_ok[da] = ok;
                if (ok) {
                    cand_e[da] = (double)bad[da] * 1.0e7 + (double)elov[da] + (double)frag_w * (double)frag[da];
                    if (cand_e[da] < min_energy) {
                        min_energy = cand_e[da];
                        best_cand = da;
                    }
                    if (bad[da] == 0) {
                        best_cand = da;
                        min_energy = cand_e[da];
                        break;
                    }
                }
            }

            uint8_t chosen = 0;
            if (best_cand != 0) {
                if (bad[best_cand] == 0) {
                    chosen = (uint8_t)best_cand;
                } else {
                    // Boltzmann choice over all 6 candidates (using log-sum-exp / shifted weights or best-vs-current)
                    // First pick one candidate proportionally to exp(-(E - min_E)/T)
                    double weights[7];
                    double wsum = 0.0;
                    for (int da = 1; da < 7; ++da) {
                        if (!cand_ok[da]) {
                            weights[da] = 0.0;
                        } else {
                            double z = (cand_e[da] - min_energy) / temp;
                            weights[da] = (z < 50.0) ? exp(-z) : 0.0;
                            wsum += weights[da];
                        }
                    }
                    uint64_t r = xorshift64(local_rng);
                    double u = ((r >> 11) * (1.0 / 9007199254740992.0)) * wsum;
                    int pick = best_cand;
                    double acc_w = 0.0;
                    for (int da = 1; da < 7; ++da) {
                        acc_w += weights[da];
                        if (u <= acc_w && cand_ok[da]) {
                            pick = da;
                            break;
                        }
                    }
                    double de = cand_e[pick] - cur_energy;
                    if (de <= 0.0) {
                        chosen = (uint8_t)pick;
                    } else {
                        uint64_t r2 = xorshift64(local_rng);
                        double u2 = (r2 >> 11) * (1.0 / 9007199254740992.0);
                        double p_acc = (de / temp < 50.0) ? exp(-de / temp) : 0.0;
                        if (u2 < p_acc) chosen = (uint8_t)pick;
                    }
                }
            }
            s_chosen_da = chosen;
            if (chosen != 0) {
                s_A[mi][mj] = (old_v + chosen) % 7;
                st.cur_bad = bad[chosen];
                st.cur_elov = elov[chosen];
                st.cur_minwt = (bad[chosen] == 0) ? 99 : minwt[chosen];
                if (bad[chosen] == 0) {
                    st.best_bad = 0;
                    st.best_elov = elov[chosen];
                    st.best_minwt = 99;
                    st.best_nd_bad = 0;
                    st.best_nd_elov = elov[chosen];
                    st.best_nd_minwt = 99;
                    for (int r = 0; r < 8; ++r)
                        for (int c = 0; c < 5; ++c) {
                            st.best_A[r][c] = s_A[r][c];
                            st.best_nondeg_A[r][c] = s_A[r][c];
                        }
                    atomicExch(d_found_zero, 1);
                    s_stop_flag = 1;
                }
            }
            st.moves_done += 6;
        }
        __syncthreads();

        if (s_chosen_da != 0) {
            uint8_t da = s_chosen_da;
            for (int idx = tid; idx < N_VEC; idx += TPB) {
                uint8_t dval = __ldg(&g_delta_T[mi * N_PAD + idx]);
                if (dval != 0) {
                    uint8_t yold = s_y[mj][idx];
                    uint8_t ynew = (uint8_t)((yold + da * dval) % 7u);
                    s_y[mj][idx] = ynew;
                    uint8_t meta = s_meta[idx];
                    uint8_t ne = meta & 7;
                    uint8_t nz = meta >> 4;
                    ne += ((ynew >= 2 && ynew <= 5) ? 1 : 0) - ((yold >= 2 && yold <= 5) ? 1 : 0);
                    nz += (ynew != 0 ? 1 : 0) - (yold != 0 ? 1 : 0);
                    s_meta[idx] = ne | (nz << 4);
                }
            }
            __syncthreads();
        }
        if (s_stop_flag) break;

        // Systematic information-set pivot keeping [I_8 | A] -> [I_8 | A'] exact isomorphic
        if (((step + 1) % pivot_period) == 0) {
            if (tid == 0) {
                uint64_t r = xorshift64(local_rng);
                int tries = 0;
                int pi = (int)(r % 8);
                int pj = (int)((r >> 8) % 5);
                while (s_A[pi][pj] == 0 && tries < 40) {
                    r = xorshift64(local_rng);
                    pi = (int)(r % 8);
                    pj = (int)((r >> 8) % 5);
                    tries++;
                }
                if (s_A[pi][pj] != 0) {
                    uint8_t inv_p = inv_mod7(s_A[pi][pj]);
                    uint8_t old_row[5], old_col[8];
                    for (int c = 0; c < 5; ++c) old_row[c] = s_A[pi][c];
                    for (int rr = 0; rr < 8; ++rr) old_col[rr] = s_A[rr][pj];
                    for (int rr = 0; rr < 8; ++rr) {
                        for (int c = 0; c < 5; ++c) {
                            if (rr == pi && c == pj) {
                                s_A[rr][c] = inv_p;
                            } else if (rr == pi) {
                                s_A[rr][c] = (old_row[c] * inv_p) % 7;
                            } else if (c == pj) {
                                s_A[rr][c] = (7 - (old_col[rr] * inv_p) % 7) % 7;
                            } else {
                                int v = (int)s_A[rr][c] - (int)((old_col[rr] * inv_p * old_row[c]) % 7);
                                if (v < 0) v += 7;
                                s_A[rr][c] = (uint8_t)v;
                            }
                        }
                    }
                }
            }
            __syncthreads();
            recompute_y_and_meta(s_A, g_delta_T, s_y, s_meta, tid);
            __syncthreads();
        }
    }

    if (tid == 0) {
        for (int r = 0; r < 8; ++r)
            for (int c = 0; c < 5; ++c)
                st.A[r][c] = s_A[r][c];
        st.rng_state = local_rng;
        states[bid] = st;
    }
}

static uint64_t host_rng_val = 0x9e3779b97f4a7c15ULL;
static inline uint64_t host_rand() {
    host_rng_val ^= host_rng_val << 13;
    host_rng_val ^= host_rng_val >> 7;
    host_rng_val ^= host_rng_val << 17;
    return host_rng_val;
}

static uint8_t pow7(int base, int exp) {
    int b = ((base % 7) + 7) % 7;
    int res = 1;
    for (int i = 0; i < exp; ++i) res = (res * b) % 7;
    return (uint8_t)res;
}

static void random_pivots_and_diag(uint8_t A[8][5], int n_pivots, bool use_diag) {
    if (use_diag) {
        // Rescale cols 0..7 and 8..12 by random units in {1..6}
        uint8_t d_row[8], d_col[5];
        for (int i = 0; i < 8; ++i) d_row[i] = (uint8_t)(1 + (host_rand() % 6));
        for (int j = 0; j < 5; ++j) d_col[j] = (uint8_t)(1 + (host_rand() % 6));
        for (int i = 0; i < 8; ++i)
            for (int j = 0; j < 5; ++j)
                A[i][j] = (uint8_t)(((int)A[i][j] * d_row[i] * d_col[j]) % 7);
    }
    static const uint8_t inv[7] = {0, 1, 4, 5, 2, 3, 6};
    for (int p = 0; p < n_pivots; ++p) {
        int pi = (int)(host_rand() % 8);
        int pj = (int)(host_rand() % 5);
        if (A[pi][pj] == 0) continue;
        uint8_t inv_p = inv[A[pi][pj]];
        uint8_t old_row[5], old_col[8];
        for (int c = 0; c < 5; ++c) old_row[c] = A[pi][c];
        for (int r = 0; r < 8; ++r) old_col[r] = A[r][pj];
        for (int r = 0; r < 8; ++r) {
            for (int c = 0; c < 5; ++c) {
                if (r == pi && c == pj) A[r][c] = inv_p;
                else if (r == pi) A[r][c] = (old_row[c] * inv_p) % 7;
                else if (c == pj) A[r][c] = (7 - (old_col[r] * inv_p) % 7) % 7;
                else {
                    int v = (int)A[r][c] - (int)((old_col[r] * inv_p * old_row[c]) % 7);
                    if (v < 0) v += 7;
                    A[r][c] = (uint8_t)v;
                }
            }
        }
    }
}

static void eval_cpu_exact(
    const uint8_t A[8][5],
    const uint8_t* h_delta_T,
    const uint8_t* h_wt_delta,
    const uint64_t w_lov[14],
    int& out_bad,
    int& out_minwt,
    uint64_t& out_elov
) {
    out_bad = 0;
    out_minwt = 99;
    out_elov = 0;
    for (int idx = 0; idx < N_VEC; ++idx) {
        bool ok = true;
        int nzy = 0;
        for (int j = 0; j < 5; ++j) {
            int acc = 0;
            for (int i = 0; i < 8; ++i) acc += h_delta_T[i * N_PAD + idx] * A[i][j];
            int yv = acc % 7;
            if (yv >= 2 && yv <= 5) { ok = false; break; }
            if (yv != 0) nzy++;
        }
        if (ok) {
            int wt = (int)h_wt_delta[idx] + nzy;
            out_bad++;
            out_elov += w_lov[wt];
            if (wt < out_minwt) out_minwt = wt;
        }
    }
    if (out_bad == 0) out_minwt = 99;
}

int main(int argc, char** argv) {
    int time_limit_s = (argc >= 2) ? atoi(argv[1]) : 120;
    const char* out_json = (argc >= 3) ? argv[2] : "/home/callard/shannon/research/02_discovery_stages/stage14/stage3_gate_lb1/gpu_candidates.json";

    // Build delta_T[8][3328] and wt_delta[3328]
    uint8_t* h_delta_T = (uint8_t*)calloc(8 * N_PAD, 1);
    uint8_t* h_wt_delta = (uint8_t*)calloc(N_PAD, 1);
    int v_idx = 0;
    int pow3[9];
    pow3[0] = 1;
    for (int i = 1; i <= 8; ++i) pow3[i] = pow3[i - 1] * 3;
    const uint8_t map3[3] = {0, 1, 6};
    for (int mask = 1; mask < pow3[8]; ++mask) {
        int tmp = mask;
        uint8_t vec[8];
        int first_nz = -1;
        uint8_t wt = 0;
        for (int i = 0; i < 8; ++i) {
            int d = tmp % 3;
            tmp /= 3;
            vec[i] = map3[d];
            if (vec[i] != 0) {
                if (first_nz == -1) first_nz = vec[i];
                wt++;
            }
        }
        if (first_nz == 1) {
            for (int i = 0; i < 8; ++i) h_delta_T[i * N_PAD + v_idx] = vec[i];
            h_wt_delta[v_idx] = wt;
            v_idx++;
        }
    }
    if (v_idx != N_VEC) {
        fprintf(stderr, "Expected %d vectors, got %d\n", N_VEC, v_idx);
        return 1;
    }

    // Lovasz weights scaled by 1e7
    double c_lov = 1.0 / (2.0 * cos(M_PI / 7.0));
    uint64_t h_w_lov[14];
    for (int w = 0; w <= 13; ++w) h_w_lov[w] = (uint64_t)llround(1.0e7 * pow(c_lov, (double)w));
    check_cuda(cudaMemcpyToSymbol(c_w_lov, h_w_lov, sizeof(h_w_lov)), "MemcpyToSymbol c_w_lov");

    uint8_t *d_delta_T = nullptr, *d_wt_delta = nullptr;
    check_cuda(cudaMalloc(&d_delta_T, 8 * N_PAD), "malloc d_delta_T");
    check_cuda(cudaMalloc(&d_wt_delta, N_PAD), "malloc d_wt_delta");
    check_cuda(cudaMemcpy(d_delta_T, h_delta_T, 8 * N_PAD, cudaMemcpyHostToDevice), "H2D delta_T");
    check_cuda(cudaMemcpy(d_wt_delta, h_wt_delta, N_PAD, cudaMemcpyHostToDevice), "H2D wt_delta");

    // Certified elliptic AG [13,5,8]_7 matrix A_ec
    static const uint8_t A_ec[8][5] = {
        {2, 5, 3, 4, 6}, {0, 6, 1, 2, 4}, {5, 1, 4, 6, 4}, {5, 6, 3, 5, 1},
        {4, 0, 2, 6, 1}, {3, 5, 3, 5, 4}, {4, 4, 0, 1, 4}, {2, 5, 5, 2, 0}
    };
    // Certified [12,7]_7 |B_bad|=0 matrix A_12
    static const uint8_t A_12[7][5] = {
        {5, 6, 2, 1, 5}, {4, 3, 2, 1, 5}, {4, 2, 2, 5, 5}, {2, 4, 4, 4, 3},
        {1, 3, 4, 6, 3}, {2, 3, 2, 0, 4}, {6, 5, 5, 2, 6}
    };
    static const int primes6[6] = {2, 3, 5, 7, 11, 13};

    BlockState* h_states = (BlockState*)calloc(N_BLOCKS, sizeof(BlockState));
    for (int b = 0; b < N_BLOCKS; ++b) {
        BlockState& st = h_states[b];
        if (b < 128) {
            // Random non-zero row matrices
            for (int i = 0; i < 8; ++i) {
                bool nz = false;
                while (!nz) {
                    for (int j = 0; j < 5; ++j) {
                        st.A[i][j] = (uint8_t)(host_rand() % 7);
                        if (st.A[i][j] != 0) nz = true;
                    }
                }
            }
        } else if (b < 256) {
            // Elliptic AG [13,5,8]_7 diagonal rescalings + pivots
            memcpy(st.A, A_ec, sizeof(A_ec));
            if (b > 128) random_pivots_and_diag(st.A, (b % 7), true);
        } else if (b < 384) {
            // Modular / prime-tuple [2,3,5,7,11,13] & Pythagorean/hyperbolic inner-product seeds mod 7
            int mode = (b - 256) % 4;
            if (mode == 0) {
                // Prime-power Vandermonde residues mod 7 (offset shifted)
                int sh = (int)(host_rand() % 6);
                for (int i = 0; i < 8; ++i)
                    for (int j = 0; j < 5; ++j)
                        st.A[i][j] = pow7(primes6[(j + sh) % 6] + i, (i + j) % 6 + 1);
                random_pivots_and_diag(st.A, 3, true);
            } else if (mode == 1) {
                // Indefinite Pythagorean / hyperbolic quadratic form blocks (x_0^2 + ... - x_4^2)
                for (int i = 0; i < 8; ++i)
                    for (int j = 0; j < 5; ++j)
                        st.A[i][j] = (uint8_t)(((i + 1) * (i + 1) - (j + 1) * (j + 1) + (int)(host_rand() % 7)) % 7);
                random_pivots_and_diag(st.A, 4, true);
            } else if (mode == 2) {
                // Mobius / PSL(2,7) fractional linear (a x + b)/(c x + d) mod 7 with {0..6} + inf
                for (int i = 0; i < 8; ++i) {
                    for (int j = 0; j < 5; ++j) {
                        int num = (primes6[j] * (i + 1) + primes6[(j + 1) % 6]) % 7;
                        int den = ((i + 2 + j) % 6) + 1;
                        static const uint8_t inv[7] = {0, 1, 4, 5, 2, 3, 6};
                        st.A[i][j] = (uint8_t)((num * inv[den]) % 7);
                    }
                }
                random_pivots_and_diag(st.A, 2, true);
            } else {
                // Quadratic residue / Legendre (i - j)^3 mod 7 twists
                for (int i = 0; i < 8; ++i)
                    for (int j = 0; j < 5; ++j)
                        st.A[i][j] = pow7((i + 1) * 3 + (j + 1) * 5, 3);
                random_pivots_and_diag(st.A, 3, true);
            }
            // Ensure no zero row
            for (int i = 0; i < 8; ++i) {
                bool nz = false;
                for (int j = 0; j < 5; ++j) if (st.A[i][j]) nz = true;
                if (!nz) st.A[i][0] = 1;
            }
        } else {
            // [12,7]_7 (|B_bad|=0) + random nonzero row 8 + optional diagonal/pivots
            for (int i = 0; i < 7; ++i)
                for (int j = 0; j < 5; ++j)
                    st.A[i][j] = A_12[i][j];
            bool nz = false;
            while (!nz) {
                for (int j = 0; j < 5; ++j) {
                    st.A[7][j] = (uint8_t)(host_rand() % 7);
                    if (st.A[7][j] != 0) nz = true;
                }
            }
            if (b >= 448) random_pivots_and_diag(st.A, (b % 5) + 1, true);
        }

        eval_cpu_exact(st.A, h_delta_T, h_wt_delta, h_w_lov, st.cur_bad, st.cur_minwt, st.cur_elov);
        st.best_bad = st.cur_bad;
        st.best_minwt = st.cur_minwt;
        st.best_elov = st.cur_elov;
        memcpy(st.best_A, st.A, 40);
        if (st.cur_minwt >= 2) {
            st.best_nd_bad = st.cur_bad;
            st.best_nd_minwt = st.cur_minwt;
            st.best_nd_elov = st.cur_elov;
            memcpy(st.best_nondeg_A, st.A, 40);
        } else {
            st.best_nd_bad = 9999;
            st.best_nd_minwt = 0;
            st.best_nd_elov = UINT64_MAX;
            memcpy(st.best_nondeg_A, st.A, 40);
        }
        st.rng_state = host_rand() | 1ULL;
        st.moves_done = 0;
    }

    BlockState* d_states = nullptr;
    int* d_found_zero = nullptr;
    check_cuda(cudaMalloc(&d_states, N_BLOCKS * sizeof(BlockState)), "malloc d_states");
    check_cuda(cudaMalloc(&d_found_zero, sizeof(int)), "malloc d_found_zero");
    check_cuda(cudaMemcpy(d_states, h_states, N_BLOCKS * sizeof(BlockState), cudaMemcpyHostToDevice), "H2D states");
    check_cuda(cudaMemset(d_found_zero, 0, sizeof(int)), "memset found_zero");

    // Startup CPU == GPU check: run 0 steps (wait 1 step? Or eval kernel 0 steps!) -> run 1 dummy kernel or check block 0 after 1 chunk?
    // Run a tiny 1-step kernel on a scratch copy of block 0 first? Actually block 0 cur_bad/elov before step 0 is checked at tid==0 on step 0,
    // wait: let's run 1 call of 1 step on a separate state0 check so block 0 initial CPU == GPU check is exact!
    printf("[GPU INIT] %d blocks x %d threads, %d directions, target time=%ds\n", N_BLOCKS, TPB, N_VEC, time_limit_s);
    fflush(stdout);

    int zero_flag = 0;
    struct timespec ts_start, ts_now;
    clock_gettime(CLOCK_MONOTONIC, &ts_start);

    // Calibrate steps per 10s chunk using a 1,000-step warmup
    gate_lb1_kernel<<<N_BLOCKS, TPB>>>(d_states, d_delta_T, d_wt_delta, 1000, d_found_zero);
    check_cuda(cudaDeviceSynchronize(), "warmup sync");
    clock_gettime(CLOCK_MONOTONIC, &ts_now);
    double warm_dt = (ts_now.tv_sec - ts_start.tv_sec) + 1e-9 * (ts_now.tv_nsec - ts_start.tv_nsec);
    int steps_per_chunk = (int)(1000.0 * (8.0 / fmax(warm_dt, 0.05)));
    if (steps_per_chunk < 2000) steps_per_chunk = 2000;
    if (steps_per_chunk > 200000) steps_per_chunk = 200000;

    // Self-check block 0 current state against CPU eval_cpu_exact immediately after warmup
    check_cuda(cudaMemcpy(h_states, d_states, N_BLOCKS * sizeof(BlockState), cudaMemcpyDeviceToHost), "D2H check");
    {
        int cbad, cminwt;
        uint64_t celov;
        eval_cpu_exact(h_states[0].A, h_delta_T, h_wt_delta, h_w_lov, cbad, cminwt, celov);
        if (cbad != h_states[0].cur_bad || celov != h_states[0].cur_elov) {
            fprintf(stderr, "[SELF-CHECK FAIL] GPU (%d, %llu) != CPU (%d, %llu)\n",
                h_states[0].cur_bad, (unsigned long long)h_states[0].cur_elov, cbad, (unsigned long long)celov);
            return 2;
        }
        printf("[SELF-CHECK PASS] Block 0 GPU==CPU exact: bad=%d minwt=%d elov=%llu (warmup %.3fs, chunk=%d steps)\n",
               cbad, cminwt, (unsigned long long)celov, warm_dt, steps_per_chunk);
        fflush(stdout);
    }

    int chunk = 0;
    while (true) {
        check_cuda(cudaMemcpy(&zero_flag, d_found_zero, sizeof(int), cudaMemcpyDeviceToHost), "check zero_flag");
        clock_gettime(CLOCK_MONOTONIC, &ts_now);
        double elapsed = (ts_now.tv_sec - ts_start.tv_sec) + 1e-9 * (ts_now.tv_nsec - ts_start.tv_nsec);
        if (zero_flag != 0 || elapsed >= (double)time_limit_s) break;

        gate_lb1_kernel<<<N_BLOCKS, TPB>>>(d_states, d_delta_T, d_wt_delta, steps_per_chunk, d_found_zero);
        check_cuda(cudaDeviceSynchronize(), "chunk sync");
        chunk++;

        check_cuda(cudaMemcpy(h_states, d_states, N_BLOCKS * sizeof(BlockState), cudaMemcpyDeviceToHost), "D2H status");
        check_cuda(cudaMemcpy(&zero_flag, d_found_zero, sizeof(int), cudaMemcpyDeviceToHost), "check zero_flag2");

        int g_best_bad = 99999, g_nd_bad = 99999, g_nd_minwt = 0;
        uint64_t g_best_elov = UINT64_MAX, g_nd_elov = UINT64_MAX;
        uint64_t total_moves = 0;
        for (int b = 0; b < N_BLOCKS; ++b) {
            total_moves += h_states[b].moves_done;
            if (h_states[b].best_bad < g_best_bad || (h_states[b].best_bad == g_best_bad && h_states[b].best_elov < g_best_elov)) {
                g_best_bad = h_states[b].best_bad;
                g_best_elov = h_states[b].best_elov;
            }
            if (h_states[b].best_nd_bad < g_nd_bad || (h_states[b].best_nd_bad == g_nd_bad && h_states[b].best_nd_elov < g_nd_elov)) {
                g_nd_bad = h_states[b].best_nd_bad;
                g_nd_elov = h_states[b].best_nd_elov;
                g_nd_minwt = h_states[b].best_nd_minwt;
            }
        }
        clock_gettime(CLOCK_MONOTONIC, &ts_now);
        elapsed = (ts_now.tv_sec - ts_start.tv_sec) + 1e-9 * (ts_now.tv_nsec - ts_start.tv_nsec);
        printf("[GPU t=%6.2fs] best_bad=%d (elov=%.6f) | nondeg_bad=%d (minwt=%d, elov=%.6f) | moves=%.2fG (%.2f Gmoves/s)\n",
               elapsed, g_best_bad, g_best_elov / 1.0e7, g_nd_bad, g_nd_minwt,
               (g_nd_elov == UINT64_MAX) ? -1.0 : g_nd_elov / 1.0e7,
               total_moves / 1e9, (total_moves / 1e9) / fmax(elapsed, 0.001));
        fflush(stdout);
    }

    // Collect & verify distinct top candidates across blocks
    check_cuda(cudaMemcpy(h_states, d_states, N_BLOCKS * sizeof(BlockState), cudaMemcpyDeviceToHost), "final D2H");
    clock_gettime(CLOCK_MONOTONIC, &ts_now);
    double total_s = (ts_now.tv_sec - ts_start.tv_sec) + 1e-9 * (ts_now.tv_nsec - ts_start.tv_nsec);

    // Sort block indices by (best_nd_bad, best_nd_elov) and also track overall best_bad
    struct Cand {
        int bad;
        int minwt;
        uint64_t elov;
        int block;
        const char* seed_group;
        uint8_t A[8][5];
    };
    Cand* cands = (Cand*)malloc(2 * N_BLOCKS * sizeof(Cand));
    int n_cands = 0;
    uint64_t grand_moves = 0;
    for (int b = 0; b < N_BLOCKS; ++b) {
        grand_moves += h_states[b].moves_done;
        const char* sg = (b < 128) ? "random" : ((b < 256) ? "elliptic_ag" : ((b < 384) ? "modular_hyperbolic" : "a12_plus_r8"));
        if (h_states[b].best_nd_bad < 9999) {
            Cand& c = cands[n_cands++];
            c.bad = h_states[b].best_nd_bad;
            c.minwt = h_states[b].best_nd_minwt;
            c.elov = h_states[b].best_nd_elov;
            c.block = b;
            c.seed_group = sg;
            memcpy(c.A, h_states[b].best_nondeg_A, 40);
        }
        {
            Cand& c = cands[n_cands++];
            c.bad = h_states[b].best_bad;
            c.minwt = h_states[b].best_minwt;
            c.elov = h_states[b].best_elov;
            c.block = b;
            c.seed_group = sg;
            memcpy(c.A, h_states[b].best_A, 40);
        }
    }
    // Simple selection sort for top 32 distinct matrices
    for (int i = 0; i < n_cands; ++i) {
        for (int j = i + 1; j < n_cands; ++j) {
            bool better = (cands[j].bad < cands[i].bad) ||
                          (cands[j].bad == cands[i].bad && cands[j].elov < cands[i].elov);
            if (better) {
                Cand tmp = cands[i]; cands[i] = cands[j]; cands[j] = tmp;
            }
        }
    }

    FILE* fp = fopen(out_json, "w");
    if (!fp) { fprintf(stderr, "Cannot open %s\n", out_json); return 3; }
    fprintf(fp, "{\n  \"elapsed_s\": %.3f,\n  \"total_moves\": %llu,\n  \"found_zero\": %s,\n  \"candidates\": [\n",
            total_s, (unsigned long long)grand_moves, zero_flag ? "true" : "false");

    int written = 0;
    for (int i = 0; i < n_cands && written < 32; ++i) {
        bool dup = false;
        for (int k = 0; k < i; ++k) {
            if (cands[k].bad == cands[i].bad && cands[k].elov == cands[i].elov && memcmp(cands[k].A, cands[i].A, 40) == 0) {
                dup = true; break;
            }
        }
        if (dup) continue;
        // Re-verify exact CPU score before dumping
        int cbad, cminwt;
        uint64_t celov;
        eval_cpu_exact(cands[i].A, h_delta_T, h_wt_delta, h_w_lov, cbad, cminwt, celov);
        if (written > 0) fprintf(fp, ",\n");
        fprintf(fp, "    {\"bad\": %d, \"minwt\": %d, \"elov_scaled\": %llu, \"block\": %d, \"seed_group\": \"%s\", \"A\": [",
                cbad, cminwt, (unsigned long long)celov, cands[i].block, cands[i].seed_group);
        for (int r = 0; r < 8; ++r) {
            fprintf(fp, "[%d,%d,%d,%d,%d]%s", cands[i].A[r][0], cands[i].A[r][1], cands[i].A[r][2], cands[i].A[r][3], cands[i].A[r][4], (r < 7 ? "," : ""));
        }
        fprintf(fp, "]}");
        written++;
    }
    fprintf(fp, "\n  ]\n}\n");
    fclose(fp);

    free(cands);
    free(h_states);
    free(h_delta_T);
    free(h_wt_delta);
    cudaFree(d_states);
    cudaFree(d_found_zero);
    printf("[GPU DONE] Wrote %d verified candidates to %s in %.2fs (%.2fG moves).\n",
           written, out_json, total_s, grand_moves / 1e9);
    return 0;
}
