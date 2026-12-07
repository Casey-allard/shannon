// Stage 20 Cycle 2 — Wedge C Strikes 2A & 2B: RTX 4090 Turbo C_7^d / C_5 x C_7^d Forge v2
// Two modes:
//   --mode maxis     : Strike 2B — C_5 x C_7^3 (>= 75 -> 1125 > 1109!) & C_5 x C_7^4 (>= 247 -> 12202!)
//                      Standard C_5 adjacency ("c5_adj": "std_014"), exact (2,1) gain-move detector,
//                      incremental W[v]=(cnt<<40)|sum_blocker, Island-Model elite broadcast!
//   --mode portforge : Strike 2A — RTX 4090 High-Port 367-Orbit Harvester in C_7^5!
//                      Walks |S|=367 (or >367!) basins maximizing (#1-tight*10 + #2-tight) port richness
//                      and exports ALL distinct high-port 367-orbits to JSON for 5D FFT & Wedge D CP-SAT!
// Compile: TMPDIR=.../_nvcc_tmp /usr/local/cuda/bin/nvcc -O3 -arch=sm_89 c7_gpu_forge_v2.cu -o c7_gpu_forge_v2

#include <cuda_runtime.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#define CUDA_CHECK(call) do { \
    cudaError_t err = (call); \
    if (err != cudaSuccess) { \
        fprintf(stderr, "CUDA error %s:%d: %s\n", __FILE__, __LINE__, cudaGetErrorString(err)); \
        exit(1); \
    } \
} while (0)

constexpr int MAX_D = 6;
constexpr int MAX_S = 512;
constexpr int THREADS = 256;
constexpr int MAX_T0 = 512;
constexpr int MAX_T1 = 4096;
constexpr int MAX_T2 = 2048;

__constant__ int c_D;
__constant__ int c_Hsize; // 1 (K1) or 5 (std C5)
__constant__ int c_NV7;   // 7^D
__constant__ int c_NV;    // Hsize * 7^D
__constant__ int c_DEG;   // closed neighborhood size (3^D for K1, 3*3^D for C5)
__constant__ int c_pow7[MAX_D];
__constant__ int8_t c_offs[243][5]; // up to D=5 -> 243 offsets in {-1,0,1}^D

struct ReplicaState {
    int best_size;
    int best_port_score; // in portforge mode: 10*t1_ext + t2_ext at max size
    int t1_ext;
    int t2_ext;
    int h_counts[8];
    int verts[MAX_S];
};

__device__ __forceinline__ uint64_t xorshift64(uint64_t &s) {
    s ^= s >> 12; s ^= s << 25; s ^= s >> 27;
    return s * 0x2545F4914F6CDD1DULL;
}

__device__ __forceinline__ bool dev_conflict_c7(int enc1, int enc2, int D, int Hsize, int NV7) {
    if (Hsize == 5) {
        int a1 = enc1 / NV7, a2 = enc2 / NV7;
        int da = a1 - a2; if (da < 0) da += 5;
        if (da == 2 || da == 3) return false; // std C_5: close iff da in {0,1,4}
    }
    int v1 = enc1 % NV7, v2 = enc2 % NV7;
    for (int i = D - 1; i >= 0; --i) {
        int x1 = v1 % 7, x2 = v2 % 7;
        v1 /= 7; v2 /= 7;
        int d = x1 - x2; if (d < 0) d += 7;
        if (d >= 2 && d <= 5) return false; // C_7: close iff d in {0,1,6}
    }
    return true;
}

// Parallel add/remove vertex `enc` into `W` (256 threads/block cooperate over closed neighborhood!)
__device__ __forceinline__ void update_W_parallel(
    uint64_t *W, int enc, int delta_cnt, int64_t delta_sum, int tid,
    int D, int Hsize, int NV7, int n3)
{
    int a0 = (Hsize == 5) ? (enc / NV7) : 0;
    int v0 = enc % NV7;
    int c0[5];
    int rem = v0;
    for (int i = D - 1; i >= 0; --i) { c0[i] = rem % 7; rem /= 7; }

    int n_a = (Hsize == 5) ? 3 : 1;
    int total_nb = n_a * n3;
    uint64_t add_val = ((uint64_t)(int64_t)delta_cnt << 40) + (uint64_t)delta_sum;
    // Note: since cnt >= 0 and sum >= 0 always, adding/subtracting packed 64-bit works cleanly if done separately!
    for (int k = tid; k < total_nb; k += THREADS) {
        int ai_off = k / n3;
        int oi = k % n3;
        int a = a0;
        if (Hsize == 5) {
            int da = (ai_off == 0) ? 0 : ((ai_off == 1) ? 1 : 4);
            a = a0 + da; if (a >= 5) a -= 5;
        }
        int nv = 0;
        for (int i = 0; i < D; ++i) {
            int x = c0[i] + c_offs[oi][i];
            if (x < 0) x += 7; else if (x >= 7) x -= 7;
            nv = nv * 7 + x;
        }
        int nb = a * NV7 + nv;
        uint64_t old = W[nb];
        int64_t cnt = (int64_t)(old >> 40) + delta_cnt;
        int64_t sum = (int64_t)(old & 0xFFFFFFFFFFULL) + delta_sum;
        W[nb] = ((uint64_t)cnt << 40) | (uint64_t)sum;
    }
    (void)add_val;
}

__global__ void c7_forge_v2_kernel(
    uint64_t *d_W_all,
    uint8_t *d_in_all,
    const uint8_t *d_forbid,
    ReplicaState *d_states,
    const ReplicaState *d_elites,
    int n_elites,
    int steps_per_epoch,
    uint64_t seed_base,
    int epoch,
    int mode_portforge)
{
    const int bid = blockIdx.x;
    const int tid = threadIdx.x;
    const int D = c_D;
    const int Hsize = c_Hsize;
    const int NV7 = c_NV7;
    const int NV = c_NV;
    int n3 = 1; for (int i = 0; i < D; ++i) n3 *= 3;

    uint64_t *W = d_W_all + (size_t)bid * NV;
    uint8_t *in_S = d_in_all + (size_t)bid * NV;

    __shared__ int sh_t0[MAX_T0];
    __shared__ int sh_t1_v[MAX_T1];
    __shared__ int sh_t1_b[MAX_T1];
    __shared__ int sh_t2_v[MAX_T2];
    __shared__ int sh_n0, sh_n1, sh_n2;
    __shared__ int sh_pair_found, sh_pair_u, sh_pair_v, sh_pair_b;

    __shared__ int sh_S[MAX_S];
    __shared__ int sh_cur_size;
    __shared__ int sh_best_size;
    __shared__ int sh_best_port;
    __shared__ int sh_best_t1, sh_best_t2;
    __shared__ int sh_best_verts[MAX_S];
    __shared__ int sh_no_imp;
    __shared__ int sh_kick_str;
    __shared__ int sh_rot;
    __shared__ uint64_t sh_rng;
    __shared__ int sh_tabu[64];
    __shared__ int sh_tabu_pos;

    // Action broadcast from tid=0 to all threads for parallel W updates
    __shared__ int sh_op_nrem, sh_op_nadd;
    __shared__ int sh_op_rem[16];
    __shared__ int sh_op_add[4];

    for (int i = tid; i < NV; i += THREADS) {
        W[i] = (d_forbid && d_forbid[i]) ? (1000ULL << 40) : 0ULL;
        in_S[i] = 0;
    }
    if (tid < 64) sh_tabu[tid] = -1;
    __syncthreads();

    // Initialize replica
    if (tid == 0) {
        sh_rng = seed_base ^ (uint64_t)(bid + 1) * 0x9E3779B97F4A7C15ULL ^ (uint64_t)(epoch + 1) * 0xBF58476D1CE4E5B9ULL;
        xorshift64(sh_rng);
        sh_cur_size = 0;
        sh_best_size = d_states[bid].best_size;
        sh_best_port = d_states[bid].best_port_score;
        sh_best_t1 = d_states[bid].t1_ext;
        sh_best_t2 = d_states[bid].t2_ext;
        for (int k = 0; k < sh_best_size; ++k) sh_best_verts[k] = d_states[bid].verts[k];
        sh_no_imp = 0;
        sh_tabu_pos = 0;
        sh_kick_str = mode_portforge ? (2 + (bid % 5)) : (2 + (bid % 11));

        const ReplicaState *src = nullptr;
        if (n_elites > 0 && ((epoch > 0 && (bid & 1) == 0) || (epoch == 0 && (bid % 5) != 4))) {
            src = &d_elites[bid % n_elites];
        } else if (epoch > 0 && sh_best_size > 0 && (bid % 4) != 3) {
            src = &d_states[bid];
        }

        if (src != nullptr && src->best_size > 0) {
            sh_cur_size = src->best_size;
            for (int k = 0; k < sh_cur_size; ++k) sh_S[k] = src->verts[k];
            if (sh_cur_size > sh_best_size) {
                sh_best_size = sh_cur_size;
                sh_best_port = src->best_port_score;
                sh_best_t1 = src->t1_ext; sh_best_t2 = src->t2_ext;
                for (int k = 0; k < sh_cur_size; ++k) sh_best_verts[k] = sh_S[k];
            }
            // Drop random subset on perturbed copies so blocks explore distinct neighborhoods
            int drop = (epoch > 0 || bid >= n_elites) ? (1 + (int)(xorshift64(sh_rng) % (sh_kick_str + 2))) : 0;
            for (int d = 0; d < drop && sh_cur_size > 2; ++d) {
                int idx = (int)(xorshift64(sh_rng) % sh_cur_size);
                sh_S[idx] = sh_S[sh_cur_size - 1];
                sh_cur_size--;
            }
        } else {
            int v0 = (int)(xorshift64(sh_rng) % NV);
            while (d_forbid && d_forbid[v0]) v0 = (v0 + 1) % NV;
            sh_S[0] = v0;
            sh_cur_size = 1;
        }
    }
    __syncthreads();

    // Populate initial W and in_S in parallel
    int init_sz = sh_cur_size;
    for (int k = 0; k < init_sz; ++k) {
        int v = sh_S[k];
        if (tid == 0) in_S[v] = 1;
        update_W_parallel(W, v, +1, (int64_t)v, tid, D, Hsize, NV7, n3);
        __syncthreads();
    }

    const int max_stall = mode_portforge ? (40 + (bid % 40)) : (20 + (bid % 28));

    for (int step = 0; step < steps_per_epoch; ++step) {
        if (tid == 0) {
            sh_n0 = 0; sh_n1 = 0; sh_n2 = 0;
            sh_pair_found = 0;
            sh_rot = (int)(xorshift64(sh_rng) % NV);
        }
        __syncthreads();

        int rot = sh_rot;
        for (int idx = tid; idx < NV; idx += THREADS) {
            int v = idx + rot; if (v >= NV) v -= NV;
            uint64_t wv = W[v];
            int cnt = (int)(wv >> 40);
            if (cnt == 0) {
                int p = atomicAdd(&sh_n0, 1);
                if (p < MAX_T0) sh_t0[p] = v;
            } else if (cnt == 1) {
                if (!in_S[v]) {
                    int b = (int)(wv & 0xFFFFFFFFFFULL);
                    int p = atomicAdd(&sh_n1, 1);
                    if (p < MAX_T1) { sh_t1_v[p] = v; sh_t1_b[p] = b; }
                }
            } else if (cnt == 2) {
                int p = atomicAdd(&sh_n2, 1);
                if (p < MAX_T2) sh_t2_v[p] = v;
            }
        }
        __syncthreads();

        int n0 = min(sh_n0, MAX_T0);
        int n1 = min(sh_n1, MAX_T1);
        int n2 = min(sh_n2, MAX_T2);

        // Record best state (including port richness in portforge mode!)
        if (tid == 0) {
            int pscore = 10 * sh_n1 + sh_n2;
            bool is_better = false;
            if (sh_cur_size > sh_best_size) is_better = true;
            else if (mode_portforge && sh_cur_size == sh_best_size && pscore > sh_best_port) is_better = true;
            if (is_better) {
                sh_best_size = sh_cur_size;
                sh_best_port = pscore;
                sh_best_t1 = sh_n1;
                sh_best_t2 = sh_n2;
                for (int k = 0; k < sh_cur_size; ++k) sh_best_verts[k] = sh_S[k];
            }
        }

        // Exact parallel (2, 1) gain-move detector when n0 == 0 and n1 >= 2!
        if (n0 == 0 && n1 >= 2) {
            for (int i = tid; i < n1; i += THREADS) {
                if (sh_pair_found) break;
                int bi = sh_t1_b[i];
                int ui = sh_t1_v[i];
                for (int j = i + 1; j < n1; ++j) {
                    if (sh_t1_b[j] == bi) {
                        int vj = sh_t1_v[j];
                        if (!dev_conflict_c7(ui, vj, D, Hsize, NV7)) {
                            if (atomicCAS(&sh_pair_found, 0, 1) == 0) {
                                sh_pair_u = ui; sh_pair_v = vj; sh_pair_b = bi;
                            }
                            break;
                        }
                    }
                }
            }
            __syncthreads();
        }

        // Thread 0 decides the move
        if (tid == 0) {
            sh_op_nrem = 0; sh_op_nadd = 0;
            if (n0 > 0) {
                int v = sh_t0[xorshift64(sh_rng) % n0];
                sh_op_add[sh_op_nadd++] = v;
                sh_no_imp = 0;
            } else if (sh_pair_found) {
                sh_op_rem[sh_op_nrem++] = sh_pair_b;
                sh_op_add[sh_op_nadd++] = sh_pair_u;
                sh_op_add[sh_op_nadd++] = sh_pair_v;
                sh_no_imp = 0;
            } else {
                sh_no_imp++;
                bool do_kick = (sh_no_imp >= max_stall) || (n1 == 0);
                if (!do_kick) {
                    int r0 = (int)(xorshift64(sh_rng) % n1);
                    int chosen = -1;
                    int lim = min(n1, 128);
                    for (int k = 0; k < lim; ++k) {
                        int i = (r0 + k) % n1;
                        int v = sh_t1_v[i];
                        bool tab = false;
                        for (int t = 0; t < 64; ++t) if (sh_tabu[t] == v) { tab = true; break; }
                        if (!tab) { chosen = i; break; }
                    }
                    if (chosen >= 0) {
                        int b = sh_t1_b[chosen];
                        int v = sh_t1_v[chosen];
                        sh_tabu[sh_tabu_pos & 63] = b; sh_tabu_pos++;
                        sh_op_rem[sh_op_nrem++] = b;
                        sh_op_add[sh_op_nadd++] = v;
                    } else {
                        do_kick = true;
                    }
                }
                if (do_kick) {
                    sh_no_imp = 0;
                    uint64_t r = xorshift64(sh_rng);
                    if (n2 > 0 && (r % 3ULL) != 2ULL) {
                        // Force-insert a 2-tight vertex by evicting its 2 blockers (find blockers by scanning sh_S!)
                        int v2 = sh_t2_v[r % n2];
                        int fcnt = 0;
                        for (int k = 0; k < sh_cur_size; ++k) {
                            if (dev_conflict_c7(sh_S[k], v2, D, Hsize, NV7)) {
                                sh_op_rem[sh_op_nrem++] = sh_S[k];
                                fcnt++;
                                if (fcnt == 2) break;
                            }
                        }
                        sh_op_add[sh_op_nadd++] = v2;
                    } else {
                        int drop = 2 + (int)((r >> 10) % sh_kick_str);
                        if (drop > 12) drop = 12;
                        for (int d = 0; d < drop && sh_cur_size - sh_op_nrem > 2; ++d) {
                            int idx = (int)(xorshift64(sh_rng) % sh_cur_size);
                            int cand = sh_S[idx];
                            bool dup = false;
                            for (int j = 0; j < sh_op_nrem; ++j) if (sh_op_rem[j] == cand) dup = true;
                            if (!dup) sh_op_rem[sh_op_nrem++] = cand;
                        }
                    }
                }
            }
            // Update sh_S and in_S
            for (int r = 0; r < sh_op_nrem; ++r) {
                int rv = sh_op_rem[r];
                in_S[rv] = 0;
                for (int k = 0; k < sh_cur_size; ++k) {
                    if (sh_S[k] == rv) { sh_S[k] = sh_S[sh_cur_size - 1]; sh_cur_size--; break; }
                }
            }
            for (int a = 0; a < sh_op_nadd; ++a) {
                int av = sh_op_add[a];
                in_S[av] = 1;
                sh_S[sh_cur_size++] = av;
            }
        }
        __syncthreads();

        // Execute parallel W updates
        for (int r = 0; r < sh_op_nrem; ++r) {
            update_W_parallel(W, sh_op_rem[r], -1, -(int64_t)sh_op_rem[r], tid, D, Hsize, NV7, n3);
            __syncthreads();
        }
        for (int a = 0; a < sh_op_nadd; ++a) {
            update_W_parallel(W, sh_op_add[a], +1, +(int64_t)sh_op_add[a], tid, D, Hsize, NV7, n3);
            __syncthreads();
        }
    }

    if (tid == 0) {
        d_states[bid].best_size = sh_best_size;
        d_states[bid].best_port_score = sh_best_port;
        d_states[bid].t1_ext = sh_best_t1;
        d_states[bid].t2_ext = sh_best_t2;
        for (int a = 0; a < 8; ++a) d_states[bid].h_counts[a] = 0;
        for (int k = 0; k < sh_best_size; ++k) {
            int v = sh_best_verts[k];
            d_states[bid].verts[k] = v;
            d_states[bid].h_counts[(Hsize == 5) ? (v / NV7) : 0]++;
        }
    }
}

static void decode_host(int v7, int D, int c[MAX_D]) {
    int rem = v7;
    for (int i = D - 1; i >= 0; --i) { c[i] = rem % 7; rem /= 7; }
}

static bool host_conflict_c7(int e1, int e2, int D, int Hsize, int nv7) {
    if (Hsize == 5) {
        int da = ((e1 / nv7) - (e2 / nv7) + 5) % 5;
        if (da == 2 || da == 3) return false;
    }
    int c1[MAX_D], c2[MAX_D];
    decode_host(e1 % nv7, D, c1);
    decode_host(e2 % nv7, D, c2);
    for (int i = 0; i < D; ++i) {
        int d = (c1[i] - c2[i] + 7) % 7;
        if (d >= 2 && d <= 5) return false;
    }
    return true;
}

static bool verify_host(const std::vector<int> &verts, int D, int Hsize, int nv7) {
    for (size_t i = 0; i < verts.size(); ++i)
        for (size_t j = i + 1; j < verts.size(); ++j)
            if (verts[i] == verts[j] || host_conflict_c7(verts[i], verts[j], D, Hsize, nv7)) {
                fprintf(stderr, "FATAL HOST CONFLICT at %zu vs %zu!\n", i, j);
                return false;
            }
    return true;
}

static std::vector<std::vector<int>> load_seeds(const std::string &path, int D, int Hsize, int nv7) {
    std::vector<std::vector<int>> all;
    std::ifstream fin(path);
    if (!fin) { fprintf(stderr, "Cannot open seed file: %s\n", path.c_str()); exit(1); }
    std::vector<int> cur;
    std::string line;
    while (std::getline(fin, line)) {
        if (line.empty()) continue;
        if (line[0] == '#') {
            if (!cur.empty()) { all.push_back(cur); cur.clear(); }
            continue;
        }
        std::stringstream ss(line);
        int a = 0;
        if (Hsize == 5) ss >> a;
        int v7 = 0;
        for (int i = 0; i < D; ++i) { int x; ss >> x; v7 = v7 * 7 + ((x % 7 + 7) % 7); }
        cur.push_back(a * nv7 + v7);
    }
    if (!cur.empty()) all.push_back(cur);
    return all;
}

int main(int argc, char **argv) {
    std::string mode = "maxis", hname = "C5", seed_path = "", forbid_path = "", out_json = "";
    int D = 3, blocks = 1024, epochs = 10, steps = 5000;
    uint64_t seed = 20260721ULL;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--mode" && i + 1 < argc) mode = argv[++i];
        else if (a == "--H" && i + 1 < argc) hname = argv[++i];
        else if (a == "--D" && i + 1 < argc) D = atoi(argv[++i]);
        else if (a == "--blocks" && i + 1 < argc) blocks = atoi(argv[++i]);
        else if (a == "--epochs" && i + 1 < argc) epochs = atoi(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) steps = atoi(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed = strtoull(argv[++i], nullptr, 10);
        else if (a == "--seed-file" && i + 1 < argc) seed_path = argv[++i];
        else if (a == "--forbid-file" && i + 1 < argc) forbid_path = argv[++i];
        else if (a == "--out" && i + 1 < argc) out_json = argv[++i];
    }

    int Hsize = (hname == "C5") ? 5 : 1;
    int nv7 = 1; for (int i = 0; i < D; ++i) nv7 *= 7;
    int NV = Hsize * nv7;
    int mode_pf = (mode == "portforge") ? 1 : 0;

    int n3 = 1; for (int i = 0; i < D; ++i) n3 *= 3;
    int8_t h_offs[243][5] = {};
    for (int k = 0; k < n3; ++k) {
        int rem = k;
        for (int i = D - 1; i >= 0; --i) { h_offs[k][i] = (int8_t)((rem % 3) - 1); rem /= 3; }
    }
    CUDA_CHECK(cudaMemcpyToSymbol(c_D, &D, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_Hsize, &Hsize, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_NV7, &nv7, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_NV, &NV, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_offs, h_offs, sizeof(h_offs)));

    std::vector<ReplicaState> h_states(blocks);
    memset(h_states.data(), 0, blocks * sizeof(ReplicaState));
    std::vector<ReplicaState> h_elites;
    if (!seed_path.empty()) {
        auto seeds = load_seeds(seed_path, D, Hsize, nv7);
        for (auto &sv : seeds) {
            if (!verify_host(sv, D, Hsize, nv7)) { fprintf(stderr, "Invalid seed!\n"); exit(1); }
            ReplicaState st{};
            st.best_size = (int)sv.size();
            for (size_t i = 0; i < sv.size(); ++i) {
                st.verts[i] = sv[i];
                st.h_counts[(Hsize == 5) ? (sv[i] / nv7) : 0]++;
            }
            if ((int)h_elites.size() < 32) h_elites.push_back(st);
        }
        printf("[SEED] Loaded %zu verified seed basins from %s\n", h_elites.size(), seed_path.c_str());
    }

    uint64_t *d_W_all = nullptr; uint8_t *d_in_all = nullptr; uint8_t *d_forbid = nullptr;
    std::vector<uint8_t> h_forbid(NV, 0);
    if (!forbid_path.empty()) {
        std::ifstream ff(forbid_path);
        int fv, fcnt = 0;
        while (ff >> fv) { if (fv >= 0 && fv < NV) { h_forbid[fv] = 1; fcnt++; } }
        CUDA_CHECK(cudaMalloc(&d_forbid, NV * sizeof(uint8_t)));
        CUDA_CHECK(cudaMemcpy(d_forbid, h_forbid.data(), NV * sizeof(uint8_t), cudaMemcpyHostToDevice));
        printf("[FORBID] Loaded %d forbidden vertices from %s\n", fcnt, forbid_path.c_str());
    }
    ReplicaState *d_states = nullptr, *d_elites = nullptr;
    CUDA_CHECK(cudaMalloc(&d_W_all, (size_t)blocks * NV * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&d_in_all, (size_t)blocks * NV * sizeof(uint8_t)));
    CUDA_CHECK(cudaMalloc(&d_states, blocks * sizeof(ReplicaState)));
    CUDA_CHECK(cudaMalloc(&d_elites, 32 * sizeof(ReplicaState)));
    CUDA_CHECK(cudaMemcpy(d_states, h_states.data(), blocks * sizeof(ReplicaState), cudaMemcpyHostToDevice));

    ReplicaState global_best{};
    if (!h_elites.empty()) global_best = h_elites[0];

    // In portforge mode, collect ALL distinct high-port solutions across epochs!
    std::map<std::pair<int,int>, std::vector<int>> port_pool; // keyed by (t1_ext, t2_ext) -> verts

    printf("[C7-V2] mode=%s H=%s D=%d NV=%d blocks=%d epochs=%d steps=%d\n",
           mode.c_str(), hname.c_str(), D, NV, blocks, epochs, steps);
    fflush(stdout);

    for (int ep = 0; ep < epochs; ++ep) {
        int ne = std::min((int)h_elites.size(), 32);
        if (ne > 0) CUDA_CHECK(cudaMemcpy(d_elites, h_elites.data(), ne * sizeof(ReplicaState), cudaMemcpyHostToDevice));
        c7_forge_v2_kernel<<<blocks, THREADS>>>(d_W_all, d_in_all, d_forbid, d_states, d_elites, ne, steps, seed, ep, mode_pf);
        CUDA_CHECK(cudaDeviceSynchronize());
        CUDA_CHECK(cudaMemcpy(h_states.data(), d_states, blocks * sizeof(ReplicaState), cudaMemcpyDeviceToHost));

        std::vector<int> ord(blocks);
        for (int i = 0; i < blocks; ++i) ord[i] = i;
        std::sort(ord.begin(), ord.end(), [&](int a, int b) {
            if (h_states[a].best_size != h_states[b].best_size) return h_states[a].best_size > h_states[b].best_size;
            return h_states[a].best_port_score > h_states[b].best_port_score;
        });

        auto &top = h_states[ord[0]];
        if (top.best_size > global_best.best_size ||
            (mode_pf && top.best_size == global_best.best_size && top.best_port_score > global_best.best_port_score)) {
            global_best = top;
        }

        if (mode_pf) {
            for (int i = 0; i < blocks; ++i) {
                if (h_states[i].best_size == global_best.best_size) {
                    auto key = std::make_pair(h_states[i].t1_ext, h_states[i].t2_ext);
                    if (port_pool.find(key) == port_pool.end() && port_pool.size() < 256) {
                        port_pool[key] = std::vector<int>(h_states[i].verts, h_states[i].verts + h_states[i].best_size);
                    }
                }
            }
        }

        std::vector<ReplicaState> next_elites;
        next_elites.push_back(global_best);
        for (int idx : ord) {
            if ((int)next_elites.size() >= 32) break;
            if (h_states[idx].best_size < global_best.best_size - (mode_pf ? 0 : 1)) break;
            bool dup = false;
            for (auto &e : next_elites) {
                if (e.best_size == h_states[idx].best_size && e.t1_ext == h_states[idx].t1_ext && e.t2_ext == h_states[idx].t2_ext &&
                    e.verts[0] == h_states[idx].verts[0]) { dup = true; break; }
            }
            if (!dup) next_elites.push_back(h_states[idx]);
        }
        h_elites = std::move(next_elites);

        int hits = 0;
        for (int i = 0; i < blocks; ++i) if (h_states[i].best_size == global_best.best_size) hits++;
        if (Hsize == 5) {
            int lift = 0;
            for (int a = 0; a < 5; ++a) lift += global_best.h_counts[a] * global_best.h_counts[(2 * a) % 5];
            printf("  [ep %d/%d] best=%d (hits=%d/%d) counts=[%d,%d,%d,%d,%d] C5^2_lift(d=%d)=%d (root=%.9f)\n",
                   ep + 1, epochs, global_best.best_size, hits, blocks,
                   global_best.h_counts[0], global_best.h_counts[1], global_best.h_counts[2],
                   global_best.h_counts[3], global_best.h_counts[4], 2 * D, lift, pow((double)lift, 1.0 / (2 * D)));
        } else {
            printf("  [ep %d/%d] best=%d (hits=%d/%d) max_t1=%d max_t2=%d pool=%zu\n",
                   ep + 1, epochs, global_best.best_size, hits, blocks,
                   global_best.t1_ext, global_best.t2_ext, port_pool.size());
        }
        fflush(stdout);
    }

    std::vector<int> bv(global_best.verts, global_best.verts + global_best.best_size);
    if (!verify_host(bv, D, Hsize, nv7)) { fprintf(stderr, "VERIFICATION FAILED!\n"); exit(1); }
    printf("[HOST VERIFIED 0 CONFLICTS] mode=%s H=%s D=%d M=%zu\n", mode.c_str(), hname.c_str(), D, bv.size());

    if (!out_json.empty()) {
        std::ofstream fout(out_json);
        if (mode_pf) {
            fout << "{\n  \"mode\": \"portforge\", \"D\": " << D << ", \"best_size\": " << global_best.best_size << ",\n";
            fout << "  \"n_crystals\": " << port_pool.size() << ",\n  \"crystals\": [\n";
            size_t ci = 0;
            for (auto it = port_pool.rbegin(); it != port_pool.rend(); ++it, ++ci) {
                if (!verify_host(it->second, D, Hsize, nv7)) { fprintf(stderr, "Pool crystal conflict!\n"); exit(1); }
                fout << "    {\"t1_ext\": " << it->first.first << ", \"t2_ext\": " << it->first.second
                     << ", \"size\": " << it->second.size() << ", \"verts\": [";
                for (size_t k = 0; k < it->second.size(); ++k) fout << (k ? "," : "") << it->second[k];
                fout << "]}" << (ci + 1 < port_pool.size() ? "," : "") << "\n";
            }
            fout << "  ]\n}\n";
        } else {
            fout << "{\n  \"graph\": \"" << hname << " x C_7^" << D << "\",\n";
            fout << "  \"H\": \"" << hname << "\",\n";
            if (Hsize == 5) fout << "  \"c5_adj\": \"std_014\",\n";
            fout << "  \"d\": " << D << ",\n  \"size\": " << bv.size() << ",\n  \"h_counts\": [";
            for (int a = 0; a < Hsize; ++a) fout << (a ? "," : "") << global_best.h_counts[a];
            fout << "],\n";
            if (Hsize == 5) {
                int lift = 0;
                for (int a = 0; a < 5; ++a) lift += global_best.h_counts[a] * global_best.h_counts[(2 * a) % 5];
                fout << "  \"c5_sq_lift_dim\": " << (2 * D) << ",\n  \"c5_sq_lift_size\": " << lift << ",\n";
                fout << "  \"c7_lb_root\": " << pow((double)lift, 1.0 / (2 * D)) << ",\n";
            }
            fout << "  \"vertices\": [\n";
            for (size_t i = 0; i < bv.size(); ++i) {
                int a = (Hsize == 5) ? (bv[i] / nv7) : 0;
                int c[MAX_D]; decode_host(bv[i] % nv7, D, c);
                fout << "    [" << a << ", [";
                for (int k = 0; k < D; ++k) fout << (k ? "," : "") << c[k];
                fout << "]]" << (i + 1 < bv.size() ? "," : "") << "\n";
            }
            fout << "  ]\n}\n";
        }
    }

    cudaFree(d_W_all); cudaFree(d_in_all); cudaFree(d_states); cudaFree(d_elites);
    return 0;
}
