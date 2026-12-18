// c7_torus_md_gpu.cu
// Stage 12 Expert A1: Continuous 7-Torus Open-2 Cube Packing via Multi-Replica
// Soft-Lp -> True-Linf MD (Langevin Annealing + Defect-Targeted Basin Hopping + FIRE)
// Compile: TMPDIR=/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/.tmp_build \
//          /usr/local/cuda/bin/nvcc -O3 -arch=sm_89 -std=c++17 c7_torus_md_gpu.cu -o c7_torus_md_gpu

#include <cuda_runtime.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#define MAX_D 10
#define BLOCK_THREADS 256
#define TILE_J 256

#define CUDA_CHECK(call)                                                       \
  do {                                                                         \
    cudaError_t err = (call);                                                  \
    if (err != cudaSuccess) {                                                  \
      fprintf(stderr, "CUDA error %s:%d: %s\n", __FILE__, __LINE__,            \
              cudaGetErrorString(err));                                        \
      exit(1);                                                                 \
    }                                                                          \
  } while (0)

struct ReplicaMetrics {
  float energy;
  float min_dist;
  float p_dot_v;
  float f2;
  float v2;
  float dt;
  float alpha;
  int n_pos;
  int ov_pairs; // pairs with true L_inf < 2.0
};

#define MAX_CAP_ACT 96
#define TWO_PI_DIV_7 0.8975979010256552f

struct SpecMode {
  int8_t k[MAX_D];
  float w;
  uint8_t type; // 0 = fixed marginal, 1 = adaptive condensation cap pool, 2 = pure3
  uint8_t pad;  // Hamming weight hw(k) for split cap thresholds
};

// ---------------- Device PRNG (xorshift64* + Box-Muller) ----------------
__device__ __forceinline__ uint64_t xorshift64(uint64_t &s) {
  s ^= s >> 12;
  s ^= s << 25;
  s ^= s >> 27;
  return s * 2685821657736338717ULL;
}

__device__ __forceinline__ float rand_uniform(uint64_t &s) {
  uint64_t x = xorshift64(s);
  return ((x >> 40) + 0.5f) * (1.0f / 16777216.0f);
}

__device__ __forceinline__ float rand_normal(uint64_t &s) {
  float u1 = fmaxf(rand_uniform(s), 1e-7f);
  float u2 = rand_uniform(s);
  return sqrtf(-2.0f * logf(u1)) * cosf(6.28318530718f * u2);
}

__device__ __forceinline__ float wrap7(float x) {
  x -= 7.0f * floorf(x * (1.0f / 7.0f));
  if (x >= 7.0f) x -= 7.0f;
  if (x < 0.0f) x += 7.0f;
  return x;
}

__device__ __forceinline__ float torus_delta(float xi, float xj) {
  float d = xi - xj;
  if (d > 3.5f) d -= 7.0f;
  else if (d < -3.5f) d += 7.0f;
  return d;
}

__device__ __forceinline__ float fast_pow_int(float base, int exp) {
  float res = 1.0f;
  float b = base;
  int e = exp;
  while (e > 0) {
    if (e & 1) res *= b;
    b *= b;
    e >>= 1;
  }
  return res;
}

// Block reduction helpers (256 threads = 8 warps)
__device__ __forceinline__ void block_reduce_sum_min(
    float &sum1, float &sum2, float &sum3, float &min1, int &sum_int) {
  __shared__ float s_sum1[8], s_sum2[8], s_sum3[8], s_min1[8];
  __shared__ int s_int[8];

  unsigned mask = 0xffffffffu;
  int lane = threadIdx.x & 31;
  int wid = threadIdx.x >> 5;

  for (int offset = 16; offset > 0; offset >>= 1) {
    sum1 += __shfl_down_sync(mask, sum1, offset);
    sum2 += __shfl_down_sync(mask, sum2, offset);
    sum3 += __shfl_down_sync(mask, sum3, offset);
    min1 = fminf(min1, __shfl_down_sync(mask, min1, offset));
    sum_int += __shfl_down_sync(mask, sum_int, offset);
  }
  if (lane == 0) {
    s_sum1[wid] = sum1;
    s_sum2[wid] = sum2;
    s_sum3[wid] = sum3;
    s_min1[wid] = min1;
    s_int[wid] = sum_int;
  }
  __syncthreads();
  if (wid == 0) {
    sum1 = (lane < 8) ? s_sum1[lane] : 0.0f;
    sum2 = (lane < 8) ? s_sum2[lane] : 0.0f;
    sum3 = (lane < 8) ? s_sum3[lane] : 0.0f;
    min1 = (lane < 8) ? s_min1[lane] : 1e9f;
    sum_int = (lane < 8) ? s_int[lane] : 0;
    for (int offset = 4; offset > 0; offset >>= 1) {
      sum1 += __shfl_down_sync(mask, sum1, offset);
      sum2 += __shfl_down_sync(mask, sum2, offset);
      sum3 += __shfl_down_sync(mask, sum3, offset);
      min1 = fminf(min1, __shfl_down_sync(mask, min1, offset));
      sum_int += __shfl_down_sync(mask, sum_int, offset);
    }
    if (lane == 0) {
      s_sum1[0] = sum1;
      s_sum2[0] = sum2;
      s_sum3[0] = sum3;
      s_min1[0] = min1;
      s_int[0] = sum_int;
    }
  }
  __syncthreads();
  sum1 = s_sum1[0];
  sum2 = s_sum2[0];
  sum3 = s_sum3[0];
  min1 = s_min1[0];
  sum_int = s_int[0];
}

// Compute pairwise forces, energy, stress, min_dist, ov_pairs for replica `rep`.
// Optional gentle long-range soft-tail out to r_tail (strictly 0 when tail_w == 0)
// pos layout: [rep][k][i]
__device__ void compute_forces_device(
    int rep, int d, int M, float r_cut, int p_norm,
    float r_tail, float tail_w,
    const float *__restrict__ pos,
    float *__restrict__ frc,
    float *__restrict__ stress,
    float &out_energy, float &out_min_dist, int &out_ov_pairs) {
  __shared__ float s_x[MAX_D * TILE_J];

  const float *rep_pos = pos + (size_t)rep * d * M;
  float *rep_frc = frc + (size_t)rep * d * M;
  float *rep_stress = stress + (size_t)rep * M;

  const float eps = 1e-5f;
  const float inv_p = (p_norm > 0) ? (1.0f / (float)p_norm) : 0.0f;
  const float r_check = (tail_w > 0.0f && r_tail > r_cut) ? r_tail : r_cut;

  float thr_E = 0.0f;
  float thr_min_d = 10.0f;
  int thr_ov = 0;

  for (int i0 = 0; i0 < M; i0 += blockDim.x) {
    int i = i0 + threadIdx.x;
    bool active_i = (i < M);
    float xi[MAX_D];
    float fi[MAX_D];
    for (int k = 0; k < d; ++k) {
      xi[k] = active_i ? rep_pos[k * M + i] : 0.0f;
      fi[k] = 0.0f;
    }
    float si = 0.0f;

    for (int j0 = 0; j0 < M; j0 += TILE_J) {
      int tile_n = min(TILE_J, M - j0);
      if (threadIdx.x < tile_n) {
        for (int k = 0; k < d; ++k) {
          s_x[k * TILE_J + threadIdx.x] = rep_pos[k * M + (j0 + threadIdx.x)];
        }
      }
      __syncthreads();

      if (active_i) {
        for (int jj = 0; jj < tile_n; ++jj) {
          int j = j0 + jj;
          if (j == i) continue;

          float dlt[MAX_D];
          float ad[MAX_D];
          float m_true = 0.0f;
          for (int k = 0; k < d; ++k) {
            float dk = torus_delta(xi[k], s_x[k * TILE_J + jj]);
            dlt[k] = dk;
            float ak = fabsf(dk);
            ad[k] = ak;
            if (ak > m_true) m_true = ak;
          }

          if (i < j) {
            if (m_true < thr_min_d) thr_min_d = m_true;
            if (m_true < 2.0f) thr_ov++;
          }

          if (p_norm > 0) {
            float dk_s[MAX_D];
            float m_s = 0.0f;
            for (int k = 0; k < d; ++k) {
              float ds = sqrtf(dlt[k] * dlt[k] + eps * eps);
              dk_s[k] = ds;
              if (ds > m_s) m_s = ds;
            }
            if (m_s < r_check) {
              float inv_ms = 1.0f / m_s;
              float u_pm1[MAX_D];
              float S = 0.0f;
              for (int k = 0; k < d; ++k) {
                float u = dk_s[k] * inv_ms;
                float upm1 = fast_pow_int(u, p_norm - 1);
                u_pm1[k] = upm1;
                S += u * upm1;
              }
              float dp = m_s * powf(S, inv_p);
              float coeff_tot = 0.0f;
              if (dp < r_cut) {
                float gap = r_cut - dp;
                float ep = 0.5f * gap * gap;
                if (i < j) thr_E += ep;
                si += ep;
                coeff_tot += gap;
              }
              if (tail_w > 0.0f && dp < r_tail) {
                float g_tail = r_tail - dp;
                coeff_tot += tail_w * g_tail;
              }
              if (coeff_tot > 0.0f) {
                float coeff = coeff_tot * (dp * inv_ms) / S;
                for (int k = 0; k < d; ++k) {
                  fi[k] += coeff * u_pm1[k] * (dlt[k] / dk_s[k]);
                }
              }
            }
          } else {
            if (m_true < r_cut) {
              float gap = r_cut - m_true;
              float ep = 0.5f * gap * gap;
              if (i < j) thr_E += ep;
              si += ep;
              if (m_true > 1e-6f) {
                int n_tie = 0;
                float thresh = m_true - 1e-5f;
                for (int k = 0; k < d; ++k) {
                  if (ad[k] >= thresh) n_tie++;
                }
                float inv_tie = gap / (float)max(1, n_tie);
                for (int k = 0; k < d; ++k) {
                  if (ad[k] >= thresh) {
                    float sgn = (dlt[k] >= 0.0f) ? 1.0f : -1.0f;
                    fi[k] += inv_tie * sgn;
                  }
                }
              } else {
                int axis = (i + j) % d;
                fi[axis] += (i < j ? 1.0f : -1.0f) * gap;
              }
            }
          }
        }
      }
      __syncthreads();
    }

    if (active_i) {
      for (int k = 0; k < d; ++k) {
        rep_frc[k * M + i] = fi[k];
      }
      rep_stress[i] = si;
    }
  }

  float dummy2 = 0.0f, dummy3 = 0.0f;
  block_reduce_sum_min(thr_E, dummy2, dummy3, thr_min_d, thr_ov);
  out_energy = thr_E;
  out_min_dist = thr_min_d;
  out_ov_pairs = thr_ov;
}

// Helper: Compute C_m, S_m for a list of SpecMode indices using 8 warps, then apply spectral forces
__device__ void add_spectral_forces_device(
    int d, int M,
    const float *__restrict__ rep_pos,
    float *__restrict__ rep_frc,
    int n_marg, int n_pool,
    const SpecMode *__restrict__ spec_modes,
    float marg_w, float pure3_w, float cap_w, float cap_tau, float cap_tau_low,
    bool do_refresh_cap,
    int &s_n_act_cap,
    int *s_act_idx) {
  bool any_marg = ((marg_w > 0.0f || pure3_w > 0.0f) && n_marg > 0);
  bool any_cap = (cap_w > 0.0f && n_pool > 0);
  if (!any_marg && !any_cap) return;

  __shared__ float s_mCk[320];
  __shared__ float s_mSk[320];
  __shared__ float s_mgk[320];

  unsigned mask = 0xffffffffu;
  int lane = threadIdx.x & 31;
  int wid = threadIdx.x >> 5;
  float tau_high2 = cap_tau * cap_tau;
  float eff_tau_low = (cap_tau_low > 0.0f) ? cap_tau_low : cap_tau;
  float tau_low2 = eff_tau_low * eff_tau_low;

  if (do_refresh_cap && any_cap) {
    if (threadIdx.x == 0) s_n_act_cap = 0;
    __syncthreads();
    for (int m0 = n_marg; m0 < n_marg + n_pool; m0 += 8) {
      int m = m0 + wid;
      if (m < n_marg + n_pool) {
        SpecMode sm = spec_modes[m];
        float sm_tau2 = (sm.pad <= 3) ? tau_low2 : tau_high2;
        float scan_thresh2 = fminf(sm_tau2 * 0.65f, fmaxf(0.08f, sm_tau2 - 0.15f));
        float c = 0.0f, s = 0.0f;
        for (int i = lane; i < M; i += 32) {
          float ang = 0.0f;
          for (int a = 0; a < d; ++a) {
            if (sm.k[a] != 0) ang += (float)sm.k[a] * rep_pos[a * M + i];
          }
          float sv, cv;
          __sincosf(TWO_PI_DIV_7 * ang, &sv, &cv);
          c += cv;
          s += sv;
        }
        for (int off = 16; off > 0; off >>= 1) {
          c += __shfl_down_sync(mask, c, off);
          s += __shfl_down_sync(mask, s, off);
        }
        if (lane == 0) {
          float Cm = c / (float)M;
          float Sm = s / (float)M;
          float Pm = Cm * Cm + Sm * Sm;
          if (Pm > scan_thresh2) {
            int slot = atomicAdd(&s_n_act_cap, 1);
            if (slot < MAX_CAP_ACT) s_act_idx[slot] = m;
          }
        }
      }
    }
    __syncthreads();
    if (threadIdx.x == 0 && s_n_act_cap > MAX_CAP_ACT) s_n_act_cap = MAX_CAP_ACT;
    __syncthreads();
  }

  int n_marg_act = any_marg ? min(220, n_marg) : 0;
  int n_cap_act = any_cap ? s_n_act_cap : 0;
  int n_tot = n_marg_act + n_cap_act;
  if (n_tot <= 0) return;

  for (int b0 = 0; b0 < n_tot; b0 += 8) {
    int idx_a = b0 + wid;
    if (idx_a < n_tot) {
      int m = (idx_a < n_marg_act) ? idx_a : s_act_idx[idx_a - n_marg_act];
      SpecMode sm = spec_modes[m];
      float c = 0.0f, s = 0.0f;
      for (int i = lane; i < M; i += 32) {
        float ang = 0.0f;
        for (int a = 0; a < d; ++a) {
          if (sm.k[a] != 0) ang += (float)sm.k[a] * rep_pos[a * M + i];
        }
        float sv, cv;
        __sincosf(TWO_PI_DIV_7 * ang, &sv, &cv);
        c += cv;
        s += sv;
      }
      for (int off = 16; off > 0; off >>= 1) {
        c += __shfl_down_sync(mask, c, off);
        s += __shfl_down_sync(mask, s, off);
      }
      if (lane == 0) {
        float Cm = c / (float)M;
        float Sm = s / (float)M;
        float Pm = Cm * Cm + Sm * Sm;
        float gk = 0.0f;
        float sm_tau2 = (sm.pad <= 3) ? tau_low2 : tau_high2;
        if (sm.type == 0) {
          gk = TWO_PI_DIV_7 * marg_w * sm.w;
        } else if (sm.type == 2) {
          gk = TWO_PI_DIV_7 * pure3_w * sm.w;
        } else if (Pm > sm_tau2) {
          gk = 2.0f * TWO_PI_DIV_7 * cap_w * (Pm - sm_tau2);
        }
        s_mCk[idx_a] = Cm;
        s_mSk[idx_a] = Sm;
        s_mgk[idx_a] = gk;
      }
    }
  }
  __syncthreads();

  for (int i = threadIdx.x; i < M; i += blockDim.x) {
    float xi[MAX_D];
    float fi[MAX_D];
    for (int a = 0; a < d; ++a) {
      xi[a] = rep_pos[a * M + i];
      fi[a] = 0.0f;
    }
    for (int idx_a = 0; idx_a < n_tot; ++idx_a) {
      float gk = s_mgk[idx_a];
      if (gk == 0.0f) continue;
      int m = (idx_a < n_marg_act) ? idx_a : s_act_idx[idx_a - n_marg_act];
      SpecMode sm = spec_modes[m];
      float ang = 0.0f;
      for (int a = 0; a < d; ++a) {
        if (sm.k[a] != 0) ang += (float)sm.k[a] * xi[a];
      }
      float sv, cv;
      __sincosf(TWO_PI_DIV_7 * ang, &sv, &cv);
      float fac = gk * (s_mCk[idx_a] * sv - s_mSk[idx_a] * cv);
      for (int a = 0; a < d; ++a) {
        if (sm.k[a] != 0) fi[a] += fac * (float)sm.k[a];
      }
    }
    for (int a = 0; a < d; ++a) {
      rep_frc[a * M + i] += fi[a];
    }
  }
  __syncthreads();
}

// Kernel: Langevin Thermal MD + Gradual Compression (r_start -> r_end) + optional translation-invariant Debye-Waller & Spectral Anti-Condensation
__global__ void langevin_stage_kernel(
    int R, int d, int M, int n_steps,
    float r_start, float r_end, int p_norm,
    float r_tail, float tail_w0, float tail_w1,
    float opt_w0, float opt_w1,
    int n_marg, int n_pool, const SpecMode *__restrict__ spec_modes,
    float marg_w0, float marg_w1, float pure3_w0, float pure3_w1,
    float cap_w0, float cap_w1, float cap_tau, float cap_tau_low,
    float dt, float gamma, float T_min, float T_max, float cool_factor,
    float defect_heat_ratio,
    float *__restrict__ pos,
    float *__restrict__ vel,
    float *__restrict__ frc,
    float *__restrict__ stress,
    ReplicaMetrics *__restrict__ metrics,
    uint64_t *__restrict__ rng_states,
    int island_size, int skip_per_island,
    const int *__restrict__ island_sorted_indices) {
  int global_idx = blockIdx.x;
  if (global_idx >= R) return;
  int rep = (island_sorted_indices != nullptr) ? island_sorted_indices[global_idx] : global_idx;
  if (island_sorted_indices != nullptr && (global_idx % island_size) < skip_per_island) return;

  uint64_t rng = rng_states[rep * blockDim.x + threadIdx.x];

  float *rep_pos = pos + (size_t)rep * d * M;
  float *rep_vel = vel + (size_t)rep * d * M;
  float *rep_frc = frc + (size_t)rep * d * M;
  float *rep_stress = stress + (size_t)rep * M;

  __shared__ float s_Ck[MAX_D];
  __shared__ float s_Sk[MAX_D];

  auto add_dw_forces = [&](float ow) {
    if (ow <= 0.0f) return;
    // Compute C_k = (1/M) sum cos(2*pi*x), S_k = (1/M) sum sin(2*pi*x)
    float my_c[MAX_D], my_s[MAX_D];
    for (int k = 0; k < d; ++k) {
      my_c[k] = 0.0f;
      my_s[k] = 0.0f;
    }
    for (int i = threadIdx.x; i < M; i += blockDim.x) {
      for (int k = 0; k < d; ++k) {
        float ang = 6.28318530718f * rep_pos[k * M + i];
        float sv, cv;
        __sincosf(ang, &sv, &cv);
        my_c[k] += cv;
        my_s[k] += sv;
      }
    }
    __shared__ float s_red[2 * MAX_D * 8];
    unsigned mask = 0xffffffffu;
    int lane = threadIdx.x & 31;
    int wid = threadIdx.x >> 5;
    for (int k = 0; k < d; ++k) {
      float vc = my_c[k], vs = my_s[k];
      for (int off = 16; off > 0; off >>= 1) {
        vc += __shfl_down_sync(mask, vc, off);
        vs += __shfl_down_sync(mask, vs, off);
      }
      if (lane == 0) {
        s_red[k * 8 + wid] = vc;
        s_red[(MAX_D + k) * 8 + wid] = vs;
      }
    }
    __syncthreads();
    if (wid == 0) {
      for (int k = 0; k < d; ++k) {
        float vc = (lane < 8) ? s_red[k * 8 + lane] : 0.0f;
        float vs = (lane < 8) ? s_red[(MAX_D + k) * 8 + lane] : 0.0f;
        for (int off = 4; off > 0; off >>= 1) {
          vc += __shfl_down_sync(mask, vc, off);
          vs += __shfl_down_sync(mask, vs, off);
        }
        if (lane == 0) {
          s_Ck[k] = vc / (float)M;
          s_Sk[k] = vs / (float)M;
        }
      }
    }
    __syncthreads();
    float pref = 6.28318530718f * ow;
    for (int i = threadIdx.x; i < M; i += blockDim.x) {
      for (int k = 0; k < d; ++k) {
        float ang = 6.28318530718f * rep_pos[k * M + i];
        float sv, cv;
        __sincosf(ang, &sv, &cv);
        rep_frc[k * M + i] += pref * (s_Sk[k] * cv - s_Ck[k] * sv);
      }
    }
    __syncthreads();
  };

  // Replica temperature ladder (log-spaced from T_min to T_max)
  float frac_rep = (R > 1) ? ((float)rep / (float)(R - 1)) : 0.0f;
  float T0_rep = (T_min > 0.0f && T_max > T_min)
                     ? T_min * powf(T_max / T_min, frac_rep)
                     : (T_min + (T_max - T_min) * frac_rep);

  float c1 = expf(-gamma * dt);
  float c2_base = sqrtf(fmaxf(0.0f, 1.0f - c1 * c1));

  float last_E = 0.0f, last_min_d = 10.0f;
  int last_ov = 0;

  __shared__ int s_act_idx[MAX_CAP_ACT];
  __shared__ int s_n_act_cap;
  if (threadIdx.x == 0) s_n_act_cap = 0;
  __syncthreads();

  compute_forces_device(rep, d, M, r_start, p_norm, r_tail, tail_w0, pos, frc, stress,
                        last_E, last_min_d, last_ov);
  add_dw_forces(opt_w0);
  add_spectral_forces_device(d, M, rep_pos, rep_frc, n_marg, n_pool, spec_modes,
                             marg_w0, pure3_w0, cap_w0, cap_tau, cap_tau_low, true, s_n_act_cap, s_act_idx);

  for (int step = 0; step < n_steps; ++step) {
    float prog = (n_steps > 1) ? ((float)(step + 1) / (float)n_steps) : 1.0f;
    float r_cur = r_start + (r_end - r_start) * prog;
    float tw_cur = tail_w0 + (tail_w1 - tail_w0) * prog;
    float ow_cur = opt_w0 + (opt_w1 - opt_w0) * prog;
    float mw_cur = marg_w0 + (marg_w1 - marg_w0) * prog;
    float pw_cur = pure3_w0 + (pure3_w1 - pure3_w0) * prog;
    float cw_cur = cap_w0 + (cap_w1 - cap_w0) * prog;
    float T_cur = T0_rep * (1.0f - (1.0f - cool_factor) * prog);
    float sig_bulk = sqrtf(fmaxf(0.0f, T_cur)) * c2_base;

    // BAOAB half-kick + half-drift + OU + half-drift
    for (int i = threadIdx.x; i < M; i += blockDim.x) {
      float si = rep_stress[i];
      float sig_i = sig_bulk;
      if (defect_heat_ratio > 0.0f && si > 0.0f) {
        sig_i *= (1.0f + defect_heat_ratio * fminf(4.0f, sqrtf(si)));
      }
      for (int k = 0; k < d; ++k) {
        int idx = k * M + i;
        float v = rep_vel[idx] + 0.5f * dt * rep_frc[idx];
        float x = wrap7(rep_pos[idx] + 0.5f * dt * v);
        v = c1 * v + sig_i * rand_normal(rng);
        // Clamp velocity to avoid numerical blowup
        v = fmaxf(-12.0f, fminf(12.0f, v));
        x = wrap7(x + 0.5f * dt * v);
        rep_vel[idx] = v;
        rep_pos[idx] = x;
      }
    }
    __syncthreads();

    compute_forces_device(rep, d, M, r_cur, p_norm, r_tail, tw_cur, pos, frc, stress,
                          last_E, last_min_d, last_ov);
    add_dw_forces(ow_cur);
    add_spectral_forces_device(d, M, rep_pos, rep_frc, n_marg, n_pool, spec_modes,
                               mw_cur, pw_cur, cw_cur, cap_tau, cap_tau_low, (step % 25 == 0), s_n_act_cap, s_act_idx);

    for (int i = threadIdx.x; i < M; i += blockDim.x) {
      for (int k = 0; k < d; ++k) {
        int idx = k * M + i;
        float v = rep_vel[idx] + 0.5f * dt * rep_frc[idx];
        rep_vel[idx] = fmaxf(-12.0f, fminf(12.0f, v));
      }
    }
    __syncthreads();
  }

  rng_states[rep * blockDim.x + threadIdx.x] = rng;
  if (threadIdx.x == 0) {
    metrics[rep].energy = last_E;
    metrics[rep].min_dist = last_min_d;
    metrics[rep].ov_pairs = last_ov;
  }
}

// Kernel: Pure FIRE (Fast Inertial Relaxation Engine) with smooth r ramp
__global__ void fire_stage_kernel(
    int R, int d, int M, int n_steps,
    float r_start, float r_end, int p_norm,
    float dt_init, float dt_max, float max_disp,
    float *__restrict__ pos,
    float *__restrict__ vel,
    float *__restrict__ frc,
    float *__restrict__ stress,
    ReplicaMetrics *__restrict__ metrics,
    int reset_fire_state) {
  int rep = blockIdx.x;
  if (rep >= R) return;

  float *rep_pos = pos + (size_t)rep * d * M;
  float *rep_vel = vel + (size_t)rep * d * M;
  float *rep_frc = frc + (size_t)rep * d * M;

  __shared__ float s_dt, s_alpha;
  __shared__ int s_npos;
  if (threadIdx.x == 0) {
    if (reset_fire_state) {
      s_dt = dt_init;
      s_alpha = 0.1f;
      s_npos = 0;
    } else {
      s_dt = fminf(dt_max, fmaxf(1e-4f, metrics[rep].dt));
      s_alpha = metrics[rep].alpha;
      s_npos = metrics[rep].n_pos;
    }
  }
  __syncthreads();

  if (reset_fire_state) {
    for (int i = threadIdx.x; i < M; i += blockDim.x) {
      for (int k = 0; k < d; ++k) {
        rep_vel[k * M + i] = 0.0f;
      }
    }
    __syncthreads();
  }

  float last_E = 0.0f, last_min_d = 10.0f;
  int last_ov = 0;

  compute_forces_device(rep, d, M, r_start, p_norm, 2.0f, 0.0f, pos, frc, stress,
                        last_E, last_min_d, last_ov);

  const float dt_min = 1e-4f;
  for (int step = 0; step < n_steps; ++step) {
    float prog = (n_steps > 1) ? ((float)(step + 1) / (float)n_steps) : 1.0f;
    float r_cur = r_start + (r_end - r_start) * prog;

    // Velocity-Verlet half-kick v += 0.5*dt*f, then FIRE power check & mix
    float dt = s_dt;
    float alpha = s_alpha;

    float thr_P = 0.0f, thr_f2 = 0.0f, thr_v2 = 0.0f;
    for (int i = threadIdx.x; i < M; i += blockDim.x) {
      for (int k = 0; k < d; ++k) {
        int idx = k * M + i;
        float f = rep_frc[idx];
        float v = rep_vel[idx] + 0.5f * dt * f;
        rep_vel[idx] = v;
        thr_P += f * v;
        thr_f2 += f * f;
        thr_v2 += v * v;
      }
    }
    float dummy_min = 10.0f;
    int dummy_int = 0;
    block_reduce_sum_min(thr_P, thr_f2, thr_v2, dummy_min, dummy_int);

    float ratio = (thr_f2 > 1e-24f) ? sqrtf(thr_v2 / thr_f2) : 0.0f;
    bool pos_P = (thr_P > 0.0f);

    if (threadIdx.x == 0) {
      if (pos_P) {
        s_npos++;
        if (s_npos > 5) {
          s_dt = fminf(s_dt * 1.1f, dt_max);
          s_alpha *= 0.99f;
        }
      } else {
        s_npos = 0;
        s_dt = fmaxf(s_dt * 0.5f, dt_min);
        s_alpha = 0.1f;
      }
    }
    __syncthreads();

    float dt_new = s_dt;
    for (int i = threadIdx.x; i < M; i += blockDim.x) {
      for (int k = 0; k < d; ++k) {
        int idx = k * M + i;
        float f = rep_frc[idx];
        float v = pos_P ? ((1.0f - alpha) * rep_vel[idx] + alpha * ratio * f) : 0.0f;
        float dx = dt_new * v;
        if (dx > max_disp) dx = max_disp;
        else if (dx < -max_disp) dx = -max_disp;
        rep_vel[idx] = v;
        rep_pos[idx] = wrap7(rep_pos[idx] + dx);
      }
    }
    __syncthreads();

    compute_forces_device(rep, d, M, r_cur, p_norm, 2.0f, 0.0f, pos, frc, stress,
                          last_E, last_min_d, last_ov);

    for (int i = threadIdx.x; i < M; i += blockDim.x) {
      for (int k = 0; k < d; ++k) {
        int idx = k * M + i;
        rep_vel[idx] += 0.5f * dt_new * rep_frc[idx];
      }
    }
    __syncthreads();
  }

  if (threadIdx.x == 0) {
    metrics[rep].energy = last_E;
    metrics[rep].min_dist = last_min_d;
    metrics[rep].ov_pairs = last_ov;
    metrics[rep].dt = s_dt;
    metrics[rep].alpha = s_alpha;
    metrics[rep].n_pos = s_npos;
  }
}

// Kernel: Combined Void-Relocation (Swap-MD) + Localized Defect-Bubble / Multi-Scale Kick
__global__ void void_relocate_and_kick_kernel(
    int R, int d, int M, float r_eval, int p_eval,
    int n_reloc, float bulk_sigma, float def_sigma,
    float *__restrict__ pos,
    float *__restrict__ vel,
    float *__restrict__ stress,
    uint64_t *__restrict__ rng_states,
    int island_size, int keep_per_island,
    const int *__restrict__ island_sorted_indices) {
  int global_idx = blockIdx.x;
  if (global_idx >= R) return;
  int local_rank = global_idx % island_size;
  int rep = island_sorted_indices[global_idx];

  if (local_rank < keep_per_island) return;

  uint64_t rng = rng_states[rep * blockDim.x + threadIdx.x];
  float *rep_pos = pos + (size_t)rep * d * M;
  float *rep_vel = vel + (size_t)rep * d * M;
  float *rep_stress = stress + (size_t)rep * M;

  __shared__ float s_x[MAX_D * TILE_J];
  __shared__ float s_vals[256];
  __shared__ int s_ids[256];
  __shared__ float s_best_cand[MAX_D];
  __shared__ int s_target_i;
  __shared__ float s_old_e;

  const float eps = 1e-5f;
  const float inv_p = (p_eval > 0) ? (1.0f / (float)p_eval) : 0.0f;
  float frac = (float)(local_rank - keep_per_island) / (float)max(1, island_size - keep_per_island);

  // Step 1: Continuous Void-Relocation for top stressed particles
  for (int rel = 0; rel < n_reloc; ++rel) {
    // Find a high-stress particle (with randomized tie-noise so different replicas pick varied defects)
    float my_max = -1.0f;
    int my_idx = 0;
    for (int i = threadIdx.x; i < M; i += blockDim.x) {
      float val = rep_stress[i] * (0.5f + rand_uniform(rng));
      if (val > my_max) {
        my_max = val;
        my_idx = i;
      }
    }
    s_vals[threadIdx.x] = my_max;
    s_ids[threadIdx.x] = my_idx;
    __syncthreads();
    for (int stride = 128; stride > 0; stride >>= 1) {
      if (threadIdx.x < stride) {
        if (s_vals[threadIdx.x + stride] > s_vals[threadIdx.x]) {
          s_vals[threadIdx.x] = s_vals[threadIdx.x + stride];
          s_ids[threadIdx.x] = s_ids[threadIdx.x + stride];
        }
      }
      __syncthreads();
    }
    if (threadIdx.x == 0) {
      s_target_i = s_ids[0];
      s_old_e = rep_stress[s_target_i];
    }
    __syncthreads();

    int i_bad = s_target_i;
    if (s_old_e <= 1e-11f) break;

    // Each of the 256 threads generates one continuous trial coordinate y in [0, 7)^d:
    //  - tid 0..127:   1-axis continuous slide along a random axis (preserves d-1 crystal axes!)
    //  - tid 128..191: 2-axis continuous slide (preserves d-2 crystal axes!)
    //  - tid 192..223: local d-dim jump
    //  - tid 224..255: full global d-dim jump
    float y[MAX_D];
    for (int k = 0; k < d; ++k) y[k] = rep_pos[k * M + i_bad];
    if (threadIdx.x < 128) {
      int k1 = (int)(xorshift64(rng) % (uint64_t)d);
      y[k1] = 7.0f * rand_uniform(rng);
    } else if (threadIdx.x < 192) {
      int k1 = (int)(xorshift64(rng) % (uint64_t)d);
      int k2 = (k1 + 1 + (int)(xorshift64(rng) % (uint64_t)(d - 1))) % d;
      y[k1] = 7.0f * rand_uniform(rng);
      y[k2] = 7.0f * rand_uniform(rng);
    } else if (threadIdx.x < 224) {
      for (int k = 0; k < d; ++k) {
        y[k] = wrap7(y[k] + 1.2f * rand_normal(rng));
      }
    } else {
      for (int k = 0; k < d; ++k) {
        y[k] = 7.0f * rand_uniform(rng);
      }
    }

    // Evaluate overlap energy of y against all M-1 other particles
    float e_trial = 0.0f;
    for (int j0 = 0; j0 < M; j0 += TILE_J) {
      int tile_n = min(TILE_J, M - j0);
      if (threadIdx.x < tile_n) {
        for (int k = 0; k < d; ++k) {
          s_x[k * TILE_J + threadIdx.x] = rep_pos[k * M + (j0 + threadIdx.x)];
        }
      }
      __syncthreads();
      for (int jj = 0; jj < tile_n; ++jj) {
        int j = j0 + jj;
        if (j == i_bad) continue;
        if (p_eval > 0) {
          float m_s = 0.0f;
          float dk_s[MAX_D];
          for (int k = 0; k < d; ++k) {
            float dk = torus_delta(y[k], s_x[k * TILE_J + jj]);
            float ds = sqrtf(dk * dk + eps * eps);
            dk_s[k] = ds;
            if (ds > m_s) m_s = ds;
          }
          if (m_s < r_eval) {
            float inv_ms = 1.0f / m_s;
            float S = 0.0f;
            for (int k = 0; k < d; ++k) {
              float u = dk_s[k] * inv_ms;
              S += u * fast_pow_int(u, p_eval - 1);
            }
            float dp = m_s * powf(S, inv_p);
            if (dp < r_eval) {
              float gap = r_eval - dp;
              e_trial += 0.5f * gap * gap;
            }
          }
        } else {
          float m_t = 0.0f;
          for (int k = 0; k < d; ++k) {
            float ad = fabsf(torus_delta(y[k], s_x[k * TILE_J + jj]));
            if (ad > m_t) m_t = ad;
          }
          if (m_t < r_eval) {
            float gap = r_eval - m_t;
            e_trial += 0.5f * gap * gap;
          }
        }
      }
      __syncthreads();
    }

    // Also evaluate thread 0 at current position of i_bad? No, compare directly against 2*s_old_e
    // Wait: rep_stress[i_bad] equals sum_{j!=i_bad} E_{i_bad, j} exactly!
    s_vals[threadIdx.x] = e_trial;
    s_ids[threadIdx.x] = threadIdx.x;
    __syncthreads();
    for (int stride = 128; stride > 0; stride >>= 1) {
      if (threadIdx.x < stride) {
        if (s_vals[threadIdx.x + stride] < s_vals[threadIdx.x]) {
          s_vals[threadIdx.x] = s_vals[threadIdx.x + stride];
          s_ids[threadIdx.x] = s_ids[threadIdx.x + stride];
        }
      }
      __syncthreads();
    }
    int best_tid = s_ids[0];
    if (threadIdx.x == best_tid) {
      for (int k = 0; k < d; ++k) s_best_cand[k] = y[k];
    }
    __syncthreads();

    float best_e = s_vals[0];
    // Accept if strictly improving or within mild Metropolis allowance scaled by frac
    float allow = s_old_e * (1.0f + 0.35f * frac) + 0.02f * frac * frac;
    if (best_e < allow) {
      if (threadIdx.x == 0) {
        for (int k = 0; k < d; ++k) {
          rep_pos[k * M + i_bad] = s_best_cand[k];
          rep_vel[k * M + i_bad] = 0.0f;
        }
        rep_stress[i_bad] = best_e;
      }
    }
    __syncthreads();
  }

  // Step 2: Half of kicked replicas get localized defect-bubble kick around worst particle,
  // half get multi-scale stress-weighted kick
  float scale = 0.18f * powf(12.0f, frac);
  bool bubble_mode = ((local_rank & 1) == 1);
  if (threadIdx.x == 0 && bubble_mode) {
    // Pick worst particle from current stress
    int best_i = 0;
    float best_s = -1.0f;
    for (int i = 0; i < M; ++i) {
      if (rep_stress[i] > best_s) {
        best_s = rep_stress[i];
        best_i = i;
      }
    }
    s_target_i = best_i;
    for (int k = 0; k < d; ++k) s_best_cand[k] = rep_pos[k * M + best_i];
  }
  __syncthreads();

  float bubble_rad = 2.6f + 1.2f * frac;
  for (int i = threadIdx.x; i < M; i += blockDim.x) {
    float si = rep_stress[i];
    float sig = 0.0f;
    if (bubble_mode) {
      float m_t = 0.0f;
      for (int k = 0; k < d; ++k) {
        float ad = fabsf(torus_delta(rep_pos[k * M + i], s_best_cand[k]));
        if (ad > m_t) m_t = ad;
      }
      if (m_t < bubble_rad) {
        sig = def_sigma * (0.4f + 1.2f * frac) * (1.0f - 0.5f * (m_t / bubble_rad));
      } else {
        sig = 0.005f; // keep surrounding crystal cold template
      }
    } else {
      sig = bulk_sigma * scale;
      if (si > 1e-10f) {
        sig += def_sigma * scale * fminf(3.0f, 0.4f + 2.0f * sqrtf(si));
      }
    }
    for (int k = 0; k < d; ++k) {
      int idx = k * M + i;
      rep_pos[idx] = wrap7(rep_pos[idx] + sig * rand_normal(rng));
      rep_vel[idx] = 0.0f;
    }
  }
  rng_states[rep * blockDim.x + threadIdx.x] = rng;
}

// ---------------- Host Utilities: Snap & Zero-Float Verifier ----------------
static int cyclic_dist_int(int a, int b) {
  int d = abs(a - b);
  return (d <= 3) ? d : (7 - d);
}

static int count_discrete_edges_int(const std::vector<int> &words, int M, int d) {
  int edges = 0;
  for (int i = 0; i < M; ++i) {
    for (int j = i + 1; j < M; ++j) {
      bool ok = false;
      for (int k = 0; k < d; ++k) {
        if (cyclic_dist_int(words[i * d + k], words[j * d + k]) >= 2) {
          ok = true;
          break;
        }
      }
      if (!ok) edges++;
    }
  }
  return edges;
}

// Multi-shift exact coordinate snapping: floor((x + delta) mod 7)
// Fast incremental sweep-line per coordinate: O(M^2) once per pass, O(deg) per breakpoint
static int multi_shift_snap(const std::vector<float> &cloud_soa, int M, int d,
                            std::vector<int> &best_words,
                            std::vector<double> &best_delta,
                            uint64_t seed = 123456789ULL,
                            int n_starts = 48) {
  std::vector<double> pts(M * d);
  for (int i = 0; i < M; ++i)
    for (int k = 0; k < d; ++k)
      pts[i * d + k] = (double)cloud_soa[k * M + i];

  auto eval_snap = [&](const std::vector<double> &delta, std::vector<int> &out_w) -> int {
    out_w.resize(M * d);
    for (int i = 0; i < M; ++i) {
      for (int k = 0; k < d; ++k) {
        double v = std::fmod(pts[i * d + k] + delta[k], 7.0);
        if (v < 0.0) v += 7.0;
        int iv = (int)std::floor(v);
        if (iv >= 7) iv -= 7;
        if (iv < 0) iv += 7;
        out_w[i * d + k] = iv;
      }
    }
    return count_discrete_edges_int(out_w, M, d);
  };

  int best_edges = M * M;
  best_delta.assign(d, 0.0);
  std::vector<int> cur_w(M * d);

  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> u01(0.0, 1.0);
  std::vector<std::vector<double>> starts;
  starts.push_back(std::vector<double>(d, 0.0));
  starts.push_back(std::vector<double>(d, 0.5));
  for (int s = 0; s < n_starts; ++s) {
    std::vector<double> dl(d);
    for (int k = 0; k < d; ++k) dl[k] = u01(rng);
    starts.push_back(dl);
  }

  std::vector<std::vector<int>> adj(M);
  for (auto delta : starts) {
    int e = eval_snap(delta, cur_w);
    if (e < best_edges) {
      best_edges = e;
      best_words = cur_w;
      best_delta = delta;
      if (best_edges == 0) return 0;
    }

    for (int pass = 0; pass < 2; ++pass) {
      bool improved = false;
      for (int k = 0; k < d; ++k) {
        for (int i = 0; i < M; ++i) adj[i].clear();
        int cur_ke = 0;
        for (int i = 0; i < M; ++i) {
          for (int j = i + 1; j < M; ++j) {
            bool adj_other = true;
            for (int m = 0; m < d; ++m) {
              if (m == k) continue;
              if (cyclic_dist_int(cur_w[i * d + m], cur_w[j * d + m]) >= 2) {
                adj_other = false;
                break;
              }
            }
            if (adj_other) {
              adj[i].push_back(j);
              adj[j].push_back(i);
            }
          }
        }

        // Incremental sweep-line over delta_k in [0, 1):
        // As delta_k increases from 0 -> 1, point i jumps from floor(x_ik) to (floor(x_ik)+1)%7
        // at breakpoint b_i = 1 - frac(x_ik).
        std::vector<std::pair<double, int>> evs;
        evs.reserve(M);
        std::vector<int> coord0(M);
        for (int i = 0; i < M; ++i) {
          double x = pts[i * d + k];
          int fl = ((int)std::floor(x)) % 7;
          if (fl < 0) fl += 7;
          coord0[i] = fl;
          double f = x - std::floor(x);
          double b = 1.0 - f;
          if (b >= 1.0) b -= 1.0;
          evs.push_back({b, i});
        }
        std::sort(evs.begin(), evs.end());

        // Evaluate initial edges at delta_k = 0+epsilon
        std::vector<int> state = coord0;
        int idx_ev = 0;
        while (idx_ev < M && evs[idx_ev].first <= 1e-12) {
          int p = evs[idx_ev].second;
          state[p] = (state[p] + 1) % 7;
          idx_ev++;
        }
        cur_ke = 0;
        for (int i = 0; i < M; ++i) {
          for (int j : adj[i]) {
            if (i < j && cyclic_dist_int(state[i], state[j]) <= 1) cur_ke++;
          }
        }
        int best_k_edges = cur_ke;
        double best_dk = (idx_ev < M) ? (0.5 * evs[idx_ev].first) : 0.5;
        if (best_dk <= 0.0) best_dk = 1e-6;

        while (idx_ev < M) {
          double cur_b = evs[idx_ev].first;
          while (idx_ev < M && evs[idx_ev].first <= cur_b + 1e-12) {
            int p = evs[idx_ev].second;
            int old_v = state[p];
            int new_v = (old_v + 1) % 7;
            for (int q : adj[p]) {
              cur_ke -= (cyclic_dist_int(old_v, state[q]) <= 1) ? 1 : 0;
              cur_ke += (cyclic_dist_int(new_v, state[q]) <= 1) ? 1 : 0;
            }
            state[p] = new_v;
            idx_ev++;
          }
          double next_b = (idx_ev < M) ? evs[idx_ev].first : 1.0;
          if (next_b - cur_b > 1e-11 && cur_ke < best_k_edges) {
            best_k_edges = cur_ke;
            best_dk = 0.5 * (cur_b + next_b);
          }
        }

        // Check if strictly better than current delta[k]
        int old_ke = 0;
        for (int i = 0; i < M; ++i)
          for (int j : adj[i])
            if (i < j && cyclic_dist_int(cur_w[i * d + k], cur_w[j * d + k]) <= 1) old_ke++;

        if (best_k_edges < old_ke) {
          delta[k] = best_dk;
          for (int i = 0; i < M; ++i) {
            double v = std::fmod(pts[i * d + k] + delta[k], 7.0);
            if (v < 0) v += 7.0;
            cur_w[i * d + k] = ((int)std::floor(v)) % 7;
          }
          improved = true;
        }
      }
      int full_e = count_discrete_edges_int(cur_w, M, d);
      if (full_e < best_edges) {
        best_edges = full_e;
        best_words = cur_w;
        best_delta = delta;
        if (best_edges == 0) return 0;
      }
      if (!improved || (M > 1500 && full_e > 80)) break;
    }
  }
  return best_edges;
}

// Compute exact float/double continuous min L_inf distance and overlaps on host
static void host_cont_stats(const std::vector<float> &cloud_soa, int M, int d,
                            double &min_d, int &ov_pairs) {
  min_d = 10.0;
  ov_pairs = 0;
  for (int i = 0; i < M; ++i) {
    for (int j = i + 1; j < M; ++j) {
      double m = 0.0;
      for (int k = 0; k < d; ++k) {
        double dlt = fabs((double)cloud_soa[k * M + i] - (double)cloud_soa[k * M + j]);
        if (dlt > 3.5) dlt = 7.0 - dlt;
        if (dlt > m) m = dlt;
      }
      if (m < min_d) min_d = m;
      if (m < 2.0) ov_pairs++;
    }
  }
}

// Save cloud and/or discrete verified witness
static void save_cloud(const std::string &path, const std::vector<float> &cloud_soa, int M, int d) {
  std::ofstream out(path);
  out << std::setprecision(9);
  for (int i = 0; i < M; ++i) {
    for (int k = 0; k < d; ++k) {
      if (k > 0) out << " ";
      out << cloud_soa[k * M + i];
    }
    out << "\n";
  }
}

static void save_discrete(const std::string &path, const std::vector<int> &words, int M, int d) {
  std::ofstream out(path);
  for (int i = 0; i < M; ++i) {
    for (int k = 0; k < d; ++k) {
      if (k > 0) out << " ";
      out << words[i * d + k];
    }
    out << "\n";
  }
}

static std::vector<float> load_seed_file(const std::string &path, int d) {
  std::ifstream in(path);
  if (!in) {
    fprintf(stderr, "Failed to open seed file: %s\n", path.c_str());
    exit(1);
  }
  std::vector<float> coords;
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream iss(line);
    float val;
    int cnt = 0;
    while (iss >> val) {
      coords.push_back(val);
      cnt++;
    }
    if (cnt > 0 && cnt != d) {
      fprintf(stderr, "Seed row dimension mismatch: got %d expected %d\n", cnt, d);
      exit(1);
    }
  }
  return coords;
}

static void build_spec_modes(int d, int free_axes,
                             std::vector<SpecMode> &modes,
                             int &n_marg, int &n_pool) {
  modes.clear();
  // Lovasz normalized multipliers (theta*lambda_k / 7)
  const float u_mult[4] = {1.0f, 0.8019377f, 0.3568959f, 0.0f};
  int flat_d = std::max(0, d - std::max(0, free_axes));

  // Type 0: 1D {1,2} marginals on non-free axes + all 2D {+-1,+-2} marginals
  for (int a = 0; a < flat_d; ++a) {
    for (int c : {1, 2}) {
      SpecMode sm{};
      sm.k[a] = (int8_t)c;
      sm.w = u_mult[c];
      sm.type = 0;
      modes.push_back(sm);
    }
  }
  for (int a = 0; a < d; ++a) {
    for (int b = a + 1; b < d; ++b) {
      for (int ca : {1, 2}) {
        for (int cb : {-2, -1, 1, 2}) {
          SpecMode sm{};
          sm.k[a] = (int8_t)ca;
          sm.k[b] = (int8_t)cb;
          sm.w = u_mult[ca] * u_mult[std::abs(cb)];
          sm.type = 0;
          modes.push_back(sm);
        }
      }
    }
  }
  // Type 2: Pure 1D k=3 modes on non-free axes (prevents 3^d checkerboard trapping)
  for (int a = 0; a < flat_d; ++a) {
    SpecMode sm{};
    sm.k[a] = 3;
    sm.w = 1.0f;
    sm.type = 2;
    modes.push_back(sm);
  }
  n_marg = (int)modes.size();

  // Type 1: Condensation cap pool (canonical first nonzero > 0)
  // Include all weight 1..3 modes in [-3, 3]^d \ 0, plus balanced higher-weight modes up to 2800 total
  std::vector<int8_t> cur(d, 0);
  auto push_if_canon = [&](const std::vector<int8_t> &v) {
    for (int a = 0; a < d; ++a) {
      if (v[a] != 0) {
        if (v[a] < 0) return;
        break;
      }
    }
    SpecMode sm{};
    uint8_t hw = 0;
    for (int a = 0; a < d; ++a) {
      sm.k[a] = v[a];
      if (v[a] != 0) ++hw;
    }
    sm.w = 1.0f;
    sm.type = 1;
    sm.pad = hw;
    modes.push_back(sm);
  };

  // Weight 1..3 exhaustive
  for (int a = 0; a < d; ++a) {
    for (int ca : {1, 2, 3}) {
      std::fill(cur.begin(), cur.end(), 0);
      cur[a] = (int8_t)ca;
      push_if_canon(cur);
    }
  }
  for (int a = 0; a < d; ++a) {
    for (int b = a + 1; b < d; ++b) {
      for (int ca : {1, 2, 3}) {
        for (int cb : {-3, -2, -1, 1, 2, 3}) {
          std::fill(cur.begin(), cur.end(), 0);
          cur[a] = (int8_t)ca;
          cur[b] = (int8_t)cb;
          push_if_canon(cur);
        }
      }
    }
  }
  for (int a = 0; a < d; ++a) {
    for (int b = a + 1; b < d; ++b) {
      for (int c = b + 1; c < d; ++c) {
        for (int ca : {1, 2, 3}) {
          for (int cb : {-3, -2, -1, 1, 2, 3}) {
            for (int cc : {-3, -2, -1, 1, 2, 3}) {
              if (ca * ca + cb * cb + cc * cc > 14) continue;
              std::fill(cur.begin(), cur.end(), 0);
              cur[a] = (int8_t)ca;
              cur[b] = (int8_t)cb;
              cur[c] = (int8_t)cc;
              push_if_canon(cur);
            }
          }
        }
      }
    }
  }
  // Weight 4 mixed-{1,3} modes (e.g. (0,1,1,3) families & hyperplane trappers) up to cap 3400
  const int vals13[4] = {-3, -1, 1, 3};
  for (int a = 0; a < d && (int)modes.size() < 3400; ++a) {
    for (int b = a + 1; b < d && (int)modes.size() < 3400; ++b) {
      for (int c = b + 1; c < d && (int)modes.size() < 3400; ++c) {
        for (int e = c + 1; e < d && (int)modes.size() < 3400; ++e) {
          for (int ca : {1, 3}) {
            for (int cb : vals13) {
              for (int cc : vals13) {
                for (int ce : vals13) {
                  if ((int)modes.size() >= 3400) break;
                  std::fill(cur.begin(), cur.end(), 0);
                  cur[a] = (int8_t)ca;
                  cur[b] = (int8_t)cb;
                  cur[c] = (int8_t)cc;
                  cur[e] = (int8_t)ce;
                  push_if_canon(cur);
                }
              }
            }
          }
        }
      }
    }
  }
  // Also add full-dim all-+-2 / mixed-3 pattern modes if room
  if (d >= 5 && (int)modes.size() < 3600) {
    std::mt19937_64 prng(1337ULL + d);
    const int vals_all[6] = {-3, -2, -1, 1, 2, 3};
    for (int t = 0; t < 400 && (int)modes.size() < 3600; ++t) {
      for (int a = 0; a < d; ++a) cur[a] = (int8_t)vals_all[prng() % 6];
      push_if_canon(cur);
    }
  }
  n_pool = (int)modes.size() - n_marg;
}

__global__ void eval_forces_only_kernel(
    int R, int d, int M, float r_cut, int p_norm,
    int n_marg, int n_pool, const SpecMode *__restrict__ spec_modes,
    float marg_w, float pure3_w, float cap_w, float cap_tau, float cap_tau_low,
    const float *__restrict__ pos,
    float *__restrict__ frc,
    float *__restrict__ stress,
    ReplicaMetrics *__restrict__ metrics) {
  int rep = blockIdx.x;
  if (rep >= R) return;
  float last_E = 0.0f, last_min_d = 10.0f;
  int last_ov = 0;
  __shared__ int s_act_idx[MAX_CAP_ACT];
  __shared__ int s_n_act_cap;
  if (threadIdx.x == 0) s_n_act_cap = 0;
  __syncthreads();
  compute_forces_device(rep, d, M, r_cut, p_norm, 2.0f, 0.0f, pos, frc, stress,
                        last_E, last_min_d, last_ov);
  add_spectral_forces_device(d, M, pos + (size_t)rep * d * M, frc + (size_t)rep * d * M,
                             n_marg, n_pool, spec_modes,
                             marg_w, pure3_w, cap_w, cap_tau, cap_tau_low, true, s_n_act_cap, s_act_idx);
  if (threadIdx.x == 0) {
    metrics[rep].energy = last_E;
    metrics[rep].min_dist = last_min_d;
    metrics[rep].ov_pairs = last_ov;
  }
}

// Run finite-difference gradient verification on device kernel (pairwise + Type 0/1/2 spectral)
static void run_grad_check(int d) {
  int M = 32;
  std::mt19937_64 rng(42);
  std::uniform_real_distribution<float> u03(0.0f, 3.0f);
  std::vector<float> h_pos(d * M), h_frc(d * M);
  for (int i = 0; i < d * M; ++i) h_pos[i] = u03(rng);

  std::vector<SpecMode> h_spec;
  int n_marg = 0, n_pool = 0;
  build_spec_modes(d, 0, h_spec, n_marg, n_pool);
  // Keep 8 hw<=3 modes + up to 6 hw>=4 modes in pool for deterministic grad check
  std::vector<SpecMode> h_gc(h_spec.begin(), h_spec.begin() + n_marg);
  int n_low_gc = 0, n_high_gc = 0;
  for (int m = n_marg; m < n_marg + n_pool; ++m) {
    if (h_spec[m].pad <= 3 && n_low_gc < 8) {
      h_gc.push_back(h_spec[m]);
      n_low_gc++;
    } else if (h_spec[m].pad >= 4 && n_high_gc < 6) {
      h_gc.push_back(h_spec[m]);
      n_high_gc++;
    }
  }
  h_spec.swap(h_gc);
  int n_pool_gc = (int)h_spec.size() - n_marg;

  float *d_pos, *d_frc, *d_stress;
  ReplicaMetrics *d_met;
  SpecMode *d_spec;
  CUDA_CHECK(cudaMalloc(&d_pos, d * M * sizeof(float)));
  CUDA_CHECK(cudaMalloc(&d_frc, d * M * sizeof(float)));
  CUDA_CHECK(cudaMalloc(&d_stress, M * sizeof(float)));
  CUDA_CHECK(cudaMalloc(&d_met, sizeof(ReplicaMetrics)));
  CUDA_CHECK(cudaMalloc(&d_spec, h_spec.size() * sizeof(SpecMode)));
  CUDA_CHECK(cudaMemcpy(d_spec, h_spec.data(), h_spec.size() * sizeof(SpecMode), cudaMemcpyHostToDevice));

  const float mw_gc = 0.6f, p3_gc = 0.4f, cw_gc = 2.0f, ctau_gc = 0.25f, ctau_low_gc = 0.18f;
  for (int p_test : {6, 16, 64}) {
    CUDA_CHECK(cudaMemcpy(d_pos, h_pos.data(), d * M * sizeof(float), cudaMemcpyHostToDevice));
    eval_forces_only_kernel<<<1, BLOCK_THREADS>>>(
        1, d, M, 2.0f, p_test, n_marg, n_pool_gc, d_spec,
        mw_gc, p3_gc, cw_gc, ctau_gc, ctau_low_gc, d_pos, d_frc, d_stress, d_met);
    CUDA_CHECK(cudaDeviceSynchronize());
    CUDA_CHECK(cudaMemcpy(h_frc.data(), d_frc, d * M * sizeof(float), cudaMemcpyDeviceToHost));

    auto cpu_E = [&](const std::vector<float> &pvec) -> double {
      double E = 0.0;
      const double eps = 1e-5;
      for (int i = 0; i < M; ++i) {
        for (int j = i + 1; j < M; ++j) {
          double s = 0.0;
          for (int k = 0; k < d; ++k) {
            double dk = fabs((double)pvec[k * M + i] - (double)pvec[k * M + j]);
            if (dk > 3.5) dk = 7.0 - dk;
            double ds = sqrt(dk * dk + eps * eps);
            s += pow(ds, (double)p_test);
          }
          double dp = pow(s, 1.0 / (double)p_test);
          if (dp < 2.0) E += 0.5 * (2.0 - dp) * (2.0 - dp);
        }
      }
      double tau_high2 = (double)ctau_gc * (double)ctau_gc;
      double tau_low2 = (double)ctau_low_gc * (double)ctau_low_gc;
      double two_pi_7 = 2.0 * M_PI / 7.0;
      for (size_t m = 0; m < h_spec.size(); ++m) {
        double c = 0.0, s = 0.0;
        for (int i = 0; i < M; ++i) {
          double ang = 0.0;
          for (int a = 0; a < d; ++a) ang += (double)h_spec[m].k[a] * (double)pvec[a * M + i];
          c += cos(two_pi_7 * ang);
          s += sin(two_pi_7 * ang);
        }
        double Cm = c / (double)M, Sm = s / (double)M;
        double Pm = Cm * Cm + Sm * Sm;
        double sm_tau2 = (h_spec[m].pad <= 3) ? tau_low2 : tau_high2;
        if (h_spec[m].type == 0) E += 0.5 * (double)M * (double)mw_gc * (double)h_spec[m].w * Pm;
        else if (h_spec[m].type == 2) E += 0.5 * (double)M * (double)p3_gc * (double)h_spec[m].w * Pm;
        else if (Pm > sm_tau2) E += 0.5 * (double)M * (double)cw_gc * (Pm - sm_tau2) * (Pm - sm_tau2);
      }
      return E;
    };

    double max_err = 0.0;
    double max_f = 0.0;
    double h = 1e-4;
    for (int i = 0; i < 8; ++i) {
      for (int k = 0; k < d; ++k) {
        std::vector<float> p1 = h_pos, p2 = h_pos;
        p1[k * M + i] += (float)h;
        p2[k * M + i] -= (float)h;
        double dh = (double)p1[k * M + i] - (double)p2[k * M + i];
        double fd_f = -(cpu_E(p1) - cpu_E(p2)) / dh;
        double err = fabs(fd_f - (double)h_frc[k * M + i]);
        if (err > max_err) max_err = err;
        if (fabs(fd_f) > max_f) max_f = fabs(fd_f);
      }
    }
    printf("[GRAD CHECK + SPEC] d=%d p=%d max_f=%.4f max_abs_err=%.3e rel=%.3e\n",
           d, p_test, max_f, max_err, max_err / std::max(1.0, max_f));
    fflush(stdout);
  }
  cudaFree(d_pos);
  cudaFree(d_frc);
  cudaFree(d_stress);
  cudaFree(d_met);
  cudaFree(d_spec);
}

int main(int argc, char **argv) {
  int d = 4;
  int M = 108;
  int R = 512;
  std::string mode = "cold"; // cold | warm
  std::string seed_path = "";
  float jitter = 0.25f;
  int anneal_steps = 8000;
  int fire_steps = 4000;
  int bh_cycles = 4;
  float T_min = 0.002f;
  float T_max = 0.12f;
  float gamma = 0.4f;
  float r_start = 1.25f;
  float r_peak = 2.025f;
  float r_end = 2.0002f;
  float def_heat = 2.0f;
  float bh_bulk = 0.03f;
  float bh_def = 0.35f;
  int n_reloc = 12;
  int vol_match = 1;
  float r_tail = 2.55f;
  float tail_w = 0.0f;
  float opt_w = 0.0f;
  float bh_opt_w = 0.0f;
  float marg_w = 0.0f;
  float pure3_w = 0.0f;
  float cap_w = 0.0f;
  float cap_tau = 0.72f;
  float cap_tau_low = -1.0f;
  int spec_free_axes = 0;
  int void_init = 1;
  int n_free_axes = 0;
  float jit_free = -1.0f;
  uint64_t rng_seed = 20261206ULL;
  std::string out_prefix = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/run";
  bool grad_check = false;
  std::string p_sched_str = "6,16,64,0";

  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) {
        fprintf(stderr, "Missing arg for %s\n", a.c_str());
        exit(1);
      }
      return argv[++i];
    };
    if (a == "--dim") d = std::stoi(next());
    else if (a == "--M") M = std::stoi(next());
    else if (a == "--R") R = std::stoi(next());
    else if (a == "--mode") mode = next();
    else if (a == "--seed") seed_path = next();
    else if (a == "--jitter") jitter = std::stof(next());
    else if (a == "--anneal-steps") anneal_steps = std::stoi(next());
    else if (a == "--fire-steps") fire_steps = std::stoi(next());
    else if (a == "--cycles") bh_cycles = std::stoi(next());
    else if (a == "--Tmin") T_min = std::stof(next());
    else if (a == "--Tmax") T_max = std::stof(next());
    else if (a == "--gamma") gamma = std::stof(next());
    else if (a == "--r-start") r_start = std::stof(next());
    else if (a == "--r-peak") r_peak = std::stof(next());
    else if (a == "--r-end") r_end = std::stof(next());
    else if (a == "--def-heat") def_heat = std::stof(next());
    else if (a == "--bh-bulk") bh_bulk = std::stof(next());
    else if (a == "--bh-def") bh_def = std::stof(next());
    else if (a == "--n-reloc") n_reloc = std::stoi(next());
    else if (a == "--vol-match") vol_match = std::stoi(next());
    else if (a == "--r-tail") r_tail = std::stof(next());
    else if (a == "--tail-w") tail_w = std::stof(next());
    else if (a == "--opt-w") opt_w = std::stof(next());
    else if (a == "--bh-opt-w") bh_opt_w = std::stof(next());
    else if (a == "--marg-w") marg_w = std::stof(next());
    else if (a == "--pure3-w") pure3_w = std::stof(next());
    else if (a == "--cap-w") cap_w = std::stof(next());
    else if (a == "--cap-tau") cap_tau = std::stof(next());
    else if (a == "--cap-tau-low") cap_tau_low = std::stof(next());
    else if (a == "--spec-free-axes") spec_free_axes = std::stoi(next());
    else if (a == "--void-init") void_init = std::stoi(next());
    else if (a == "--n-free-axes") n_free_axes = std::stoi(next());
    else if (a == "--jit-free") jit_free = std::stof(next());
    else if (a == "--rng-seed") rng_seed = std::stoull(next());
    else if (a == "--out") out_prefix = next();
    else if (a == "--p-sched") p_sched_str = next();
    else if (a == "--grad-check") grad_check = true;
    else {
      fprintf(stderr, "Unknown arg: %s\n", a.c_str());
      return 1;
    }
  }

  if (d > MAX_D) {
    fprintf(stderr, "d=%d exceeds MAX_D=%d\n", d, MAX_D);
    return 1;
  }

  if (grad_check) {
    run_grad_check(d);
    return 0;
  }

  std::vector<int> p_sched;
  {
    std::stringstream ss(p_sched_str);
    std::string tok;
    while (std::getline(ss, tok, ',')) p_sched.push_back(std::stoi(tok));
  }

  printf("=== C7 Torus MD/FIRE GPU ===\n");
  printf("d=%d M=%d R=%d mode=%s anneal=%d fire=%d cycles=%d T=[%.4f,%.4f] r=[%.3f,%.4f] p_sched=%s spec=(marg=%.3f,p3=%.3f,cap=%.3f@%.2f/%.2f,free=%d)\n",
         d, M, R, mode.c_str(), anneal_steps, fire_steps, bh_cycles,
         T_min, T_max, r_start, r_end, p_sched_str.c_str(),
         marg_w, pure3_w, cap_w, (cap_tau_low > 0.0f ? cap_tau_low : cap_tau), cap_tau, spec_free_axes);
  fflush(stdout);

  size_t total_floats = (size_t)R * d * M;
  std::vector<float> h_pos(total_floats);
  std::vector<float> h_vel(total_floats, 0.0f);

  std::mt19937_64 host_rng(rng_seed);
  std::uniform_real_distribution<float> u07(0.0f, 7.0f);
  std::normal_distribution<float> n01(0.0f, 1.0f);

  if (mode == "warm") {
    if (seed_path.empty()) {
      fprintf(stderr, "Warm mode requires --seed\n");
      return 1;
    }
    std::vector<float> seed_aos = load_seed_file(seed_path, d);
    int M_seed = (int)seed_aos.size() / d;
    float eff_jit_free = (jit_free >= 0.0f) ? jit_free : jitter;
    printf("Loaded seed %s with M_seed=%d (target M=%d, jitter=%.3f, jit_free=%.3f, free_ax=%d, void_init=%d)\n",
           seed_path.c_str(), M_seed, M, jitter, eff_jit_free, n_free_axes, void_init);
    fflush(stdout);
    int flat_d = std::max(0, d - std::max(0, n_free_axes));
    std::vector<float> rep_aos((size_t)M * d);
    for (int rep = 0; rep < R; ++rep) {
      float scale_rep = (rep == 0) ? (0.01f / std::max(0.01f, jitter)) : (0.25f + 1.5f * ((float)rep / (float)std::max(1, R - 1)));
      float rep_jit = (rep == 0) ? 0.01f : (jitter * scale_rep);
      float rep_jfree = (rep == 0) ? ((n_free_axes > 0 && jit_free > 0.0f) ? 0.05f : 0.01f) : (eff_jit_free * scale_rep);

      int n_keep = std::min(M, M_seed);
      for (int i = 0; i < n_keep; ++i) {
        for (int k = 0; k < d; ++k) {
          float s_jit = (k < flat_d) ? rep_jit : rep_jfree;
          float val = seed_aos[i * d + k] + 0.5f + s_jit * n01(host_rng);
          val = std::fmod(val, 7.0f);
          if (val < 0.0f) val += 7.0f;
          rep_aos[i * d + k] = val;
        }
      }
      if (M > M_seed) {
        if (void_init) {
          int n_cand = (M <= 1500) ? 192 : 96;
          float cand[MAX_D];
          for (int i = M_seed; i < M; ++i) {
            float top_d[3] = {-1.0f, -1.0f, -1.0f};
            float top_c[3][MAX_D] = {{0}};
            for (int c = 0; c < n_cand; ++c) {
              if (c < n_cand / 2 || i == 0) {
                for (int k = 0; k < d; ++k) cand[k] = u07(host_rng);
              } else {
                int p = (int)(host_rng() % (uint64_t)i);
                int copy_lim = (n_free_axes > 0) ? flat_d : (d - 1);
                int rand_ax = (n_free_axes > 0) ? -1 : (int)(host_rng() % (uint64_t)d);
                for (int k = 0; k < d; ++k) {
                  bool do_rand = (n_free_axes > 0) ? (k >= copy_lim) : (k == rand_ax);
                  if (do_rand) {
                    cand[k] = u07(host_rng);
                  } else {
                    float v = rep_aos[p * d + k] + 0.15f * n01(host_rng);
                    v = std::fmod(v, 7.0f);
                    if (v < 0.0f) v += 7.0f;
                    cand[k] = v;
                  }
                }
              }
              float min_d_c = 10.0f;
              int start_j = (c * 131) % i;
              for (int step_j = 0; step_j < i; ++step_j) {
                int j = start_j + step_j;
                if (j >= i) j -= i;
                float md = 0.0f;
                for (int k = 0; k < d; ++k) {
                  float dk = std::fabs(cand[k] - rep_aos[j * d + k]);
                  if (dk > 3.5f) dk = 7.0f - dk;
                  if (dk > md) md = dk;
                }
                if (md < min_d_c) {
                  min_d_c = md;
                  if (min_d_c <= top_d[2]) break;
                }
              }
              if (min_d_c > top_d[2]) {
                int pos_ins = (min_d_c > top_d[0]) ? 0 : ((min_d_c > top_d[1]) ? 1 : 2);
                for (int s = 2; s > pos_ins; --s) {
                  top_d[s] = top_d[s - 1];
                  for (int k = 0; k < d; ++k) top_c[s][k] = top_c[s - 1][k];
                }
                top_d[pos_ins] = min_d_c;
                for (int k = 0; k < d; ++k) top_c[pos_ins][k] = cand[k];
              }
            }
            int pick_t = (rep == 0) ? 0 : (int)(host_rng() % 3ULL);
            if (top_d[pick_t] < 0.0f) pick_t = 0;
            for (int k = 0; k < d; ++k) rep_aos[i * d + k] = top_c[pick_t][k];
          }
        } else {
          for (int i = M_seed; i < M; ++i) {
            for (int k = 0; k < d; ++k) rep_aos[i * d + k] = u07(host_rng);
          }
        }
      }
      for (int i = 0; i < M; ++i) {
        for (int k = 0; k < d; ++k) {
          h_pos[(size_t)rep * d * M + k * M + i] = rep_aos[i * d + k];
        }
      }
    }
  } else {
    for (size_t idx = 0; idx < total_floats; ++idx) {
      h_pos[idx] = u07(host_rng);
    }
  }

  std::vector<SpecMode> h_spec;
  int n_marg = 0, n_pool = 0;
  build_spec_modes(d, spec_free_axes, h_spec, n_marg, n_pool);

  std::vector<uint64_t> h_rng((size_t)R * BLOCK_THREADS);
  for (size_t i = 0; i < h_rng.size(); ++i) {
    uint64_t z = rng_seed + 0x9e3779b97f4a7c15ULL * (i + 1);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    h_rng[i] = (z ^ (z >> 31)) | 1ULL;
  }

  float *d_pos, *d_vel, *d_frc, *d_stress;
  ReplicaMetrics *d_met;
  uint64_t *d_rng;
  int *d_sorted_idx;
  SpecMode *d_spec = nullptr;

  CUDA_CHECK(cudaMalloc(&d_pos, total_floats * sizeof(float)));
  CUDA_CHECK(cudaMalloc(&d_vel, total_floats * sizeof(float)));
  CUDA_CHECK(cudaMalloc(&d_frc, total_floats * sizeof(float)));
  CUDA_CHECK(cudaMalloc(&d_stress, (size_t)R * M * sizeof(float)));
  CUDA_CHECK(cudaMalloc(&d_met, (size_t)R * sizeof(ReplicaMetrics)));
  CUDA_CHECK(cudaMalloc(&d_rng, h_rng.size() * sizeof(uint64_t)));
  CUDA_CHECK(cudaMalloc(&d_sorted_idx, R * sizeof(int)));
  if (!h_spec.empty()) {
    CUDA_CHECK(cudaMalloc(&d_spec, h_spec.size() * sizeof(SpecMode)));
    CUDA_CHECK(cudaMemcpy(d_spec, h_spec.data(), h_spec.size() * sizeof(SpecMode), cudaMemcpyHostToDevice));
  }

  CUDA_CHECK(cudaMemcpy(d_pos, h_pos.data(), total_floats * sizeof(float), cudaMemcpyHostToDevice));
  CUDA_CHECK(cudaMemset(d_vel, 0, total_floats * sizeof(float)));
  CUDA_CHECK(cudaMemcpy(d_rng, h_rng.data(), h_rng.size() * sizeof(uint64_t), cudaMemcpyHostToDevice));

  std::vector<ReplicaMetrics> h_met(R);
  std::vector<int> sorted_idx(R);
  auto t0 = std::chrono::steady_clock::now();
  auto last_log = t0;

  double global_best_E = 1e30;
  double global_best_min_d = 0.0;
  int global_best_ov = 1000000000;
  int global_best_edges = 1000000000;
  std::vector<float> best_cloud_soa((size_t)d * M);
  std::vector<int> best_discrete_words;
  std::vector<double> best_delta;

  auto elapsed_s = [&]() -> double {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  };

  auto rank_cmp = [&](int a, int b) {
    bool za = (h_met[a].ov_pairs == 0);
    bool zb = (h_met[b].ov_pairs == 0);
    if (za != zb) return za > zb;
    if (za && zb) return h_met[a].min_dist > h_met[b].min_dist;
    // Combined score: energy + mild min_dist weight to reward closing worst gaps
    double sa = h_met[a].energy + 0.15 * std::max(0.0, 2.0 - (double)h_met[a].min_dist);
    double sb = h_met[b].energy + 0.15 * std::max(0.0, 2.0 - (double)h_met[b].min_dist);
    return sa < sb;
  };

  auto sync_and_evaluate = [&](const char *stage_tag, bool do_snap, bool final_snap) {
    CUDA_CHECK(cudaMemcpy(h_met.data(), d_met, (size_t)R * sizeof(ReplicaMetrics), cudaMemcpyDeviceToHost));
    std::iota(sorted_idx.begin(), sorted_idx.end(), 0);
    std::sort(sorted_idx.begin(), sorted_idx.end(), rank_cmp);

    // Also find highest min_dist replica
    int best_md_rep = 0;
    for (int r = 1; r < R; ++r) {
      if (h_met[r].min_dist > h_met[best_md_rep].min_dist) best_md_rep = r;
    }

    int top_rep = sorted_idx[0];
    double top_min_d = h_met[top_rep].min_dist;
    int top_ov = h_met[top_rep].ov_pairs;
    double top_E = h_met[top_rep].energy;

    int n_zero_ov = 0;
    for (int r = 0; r < R; ++r) {
      if (h_met[r].ov_pairs == 0) n_zero_ov++;
    }

    if (do_snap || final_snap || top_ov <= 30 || top_min_d >= 1.85) {
      int check_k = final_snap
                        ? std::min(R, (M <= 500 ? 24 : (M <= 1500 ? 8 : 4)))
                        : ((top_E < 0.25 || top_ov <= 20) ? std::min(R, (M <= 1500 ? 8 : 4)) : (M <= 1500 ? 3 : 2));
      int n_st = final_snap
                     ? (M <= 500 ? 48 : (M <= 1500 ? 12 : 6))
                     : ((top_ov <= 20) ? (M <= 1500 ? 20 : 8) : (M <= 1500 ? 8 : 4));
      std::vector<int> cands;
      cands.push_back(best_md_rep);
      for (int c = 0; c < check_k; ++c) {
        if (sorted_idx[c] != best_md_rep) cands.push_back(sorted_idx[c]);
      }
      std::vector<float> tmp_cloud((size_t)d * M);
      for (int ci = 0; ci < (int)cands.size(); ++ci) {
        int rep = cands[ci];
        CUDA_CHECK(cudaMemcpy(tmp_cloud.data(), d_pos + (size_t)rep * d * M,
                              (size_t)d * M * sizeof(float), cudaMemcpyDeviceToHost));
        double exact_md = 0.0;
        int exact_ov = 0;
        host_cont_stats(tmp_cloud, M, d, exact_md, exact_ov);
        double rep_E = h_met[rep].energy;

        std::vector<int> w;
        std::vector<double> dl;
        int e = multi_shift_snap(tmp_cloud, M, d, w, dl, rng_seed + ci + 17, n_st);
        if (e < global_best_edges ||
            (e == global_best_edges && exact_md > global_best_min_d)) {
          global_best_edges = e;
          best_discrete_words = w;
          best_delta = dl;
        }
        if (exact_md > global_best_min_d || (exact_ov == 0 && global_best_ov > 0)) {
          global_best_min_d = exact_md;
          global_best_ov = std::min(global_best_ov, exact_ov);
          best_cloud_soa = tmp_cloud;
          save_cloud(out_prefix + "_best_cloud.txt", best_cloud_soa, M, d);
        }
        if (rep_E < global_best_E) {
          global_best_E = rep_E;
          if (exact_ov < global_best_ov) global_best_ov = exact_ov;
          save_cloud(out_prefix + "_bestE_cloud.txt", tmp_cloud, M, d);
        }
        if (e == 0) {
          int verify_e = count_discrete_edges_int(w, M, d);
          if (verify_e == 0) {
            static bool announced_zero = false;
            if (!announced_zero) {
              printf("*** ZERO DISCRETE EDGES WITNESS FOUND (rep=%d min_d=%.6f ov=%d) ***\n",
                     rep, exact_md, exact_ov);
              fflush(stdout);
              announced_zero = true;
            }
            save_discrete(out_prefix + "_ZERO_EDGE_WITNESS.txt", w, M, d);
            save_cloud(out_prefix + "_ZERO_EDGE_CLOUD.txt", tmp_cloud, M, d);
          }
        }
      }
    } else if (top_E < global_best_E || h_met[best_md_rep].min_dist > global_best_min_d) {
      int pick = (h_met[best_md_rep].min_dist > global_best_min_d) ? best_md_rep : top_rep;
      CUDA_CHECK(cudaMemcpy(best_cloud_soa.data(), d_pos + (size_t)pick * d * M,
                            (size_t)d * M * sizeof(float), cudaMemcpyDeviceToHost));
      double exact_md = 0.0;
      int exact_ov = 0;
      host_cont_stats(best_cloud_soa, M, d, exact_md, exact_ov);
      if (exact_md > global_best_min_d) {
        global_best_min_d = exact_md;
        save_cloud(out_prefix + "_best_cloud.txt", best_cloud_soa, M, d);
      }
      if (exact_ov < global_best_ov) global_best_ov = exact_ov;
      if (top_E < global_best_E) global_best_E = top_E;
    }

    printf("[%7.2fs] [%s] top_rep=%d E=%.6f min_d=%.6f (best_rep_d=%.6f) ov=%d (zero_ov=%d/%d) | global_best: min_d=%.6f ov=%d disc_edges=%d\n",
           elapsed_s(), stage_tag, top_rep, top_E, top_min_d, h_met[best_md_rep].min_dist, top_ov, n_zero_ov, R,
           global_best_min_d, global_best_ov, global_best_edges);
    fflush(stdout);
    return (global_best_edges == 0 && global_best_ov == 0);
  };

  int chunk_steps = (M <= 400) ? 2000 : ((M <= 1300) ? 500 : 100);

  // Volume-matched scaling kappa(d, p) = Gamma(1 + d/p)^(1/d) / Gamma(1 + 1/p)
  auto vol_kappa = [&](int p_val) -> float {
    if (!vol_match || p_val <= 0) return 1.0f;
    double g1 = std::tgamma(1.0 + 1.0 / (double)p_val);
    double gd = std::tgamma(1.0 + (double)d / (double)p_val);
    return (float)(std::pow(gd, 1.0 / (double)d) / g1);
  };

  // ---------------- Stage 1: Overpressurized Compression + Isothermal Crystallization + Cooling ----------------
  if (anneal_steps > 0) {
    int p_ann1 = p_sched.front();
    int p_ann2 = (p_sched.size() > 1 && p_sched[1] > 0) ? p_sched[1] : p_ann1;
    int s_comp = anneal_steps * 3 / 10;
    int s_iso  = anneal_steps * 7 / 10;

    for (int s0 = 0; s0 < anneal_steps; ) {
      int st = std::min(chunk_steps, anneal_steps - s0);
      if (s0 < s_comp && s0 + st > s_comp) st = s_comp - s0;
      else if (s0 < s_iso && s0 + st > s_iso) st = s_iso - s0;

      int p_cur = (s0 < s_iso) ? p_ann1 : p_ann2;
      float kap = vol_kappa(p_cur);
      auto r_fn = [&](int step_idx) -> float {
        if (step_idx <= s_comp)
          return r_start + (r_peak * kap - r_start) * ((float)step_idx / (float)std::max(1, s_comp));
        if (step_idx <= s_iso)
          return r_peak * kap;
        float g = (float)(step_idx - s_iso) / (float)std::max(1, anneal_steps - s_iso);
        return (r_peak + (r_end - r_peak) * g) * kap;
      };
      float ra = r_fn(s0);
      float rb = r_fn(s0 + st);

      auto cool_fn = [&](int step_idx) -> float {
        if (step_idx <= s_iso) return 1.0f - 0.15f * ((float)step_idx / (float)std::max(1, s_iso));
        float g = (float)(step_idx - s_iso) / (float)std::max(1, anneal_steps - s_iso);
        return 0.85f * (1.0f - 0.88f * g);
      };
      float cool0 = cool_fn(s0);
      float cool1 = cool_fn(s0 + st);
      float ratio_cool = cool1 / fmaxf(1e-4f, cool0);

      auto tw_fn = [&](int step_idx) -> float {
        if (step_idx >= s_iso) return 0.0f;
        return tail_w * (1.0f - (float)step_idx / (float)std::max(1, s_iso));
      };
      float tw0 = tw_fn(s0);
      float tw1 = tw_fn(s0 + st);

      auto ow_fn = [&](int step_idx) -> float {
        if (step_idx < s_comp) return 0.0f;
        if (step_idx <= s_iso) return opt_w;
        float g = (float)(step_idx - s_iso) / (float)std::max(1, anneal_steps - s_iso);
        return opt_w * (1.0f - g);
      };
      float ow0 = ow_fn(s0);
      float ow1 = ow_fn(s0 + st);

      auto spec_fn = [&](int step_idx, float w_base) -> float {
        if (w_base <= 0.0f) return 0.0f;
        if (step_idx <= s_iso) return w_base;
        float g = (float)(step_idx - s_iso) / (float)std::max(1, anneal_steps - s_iso);
        return w_base * (1.0f - g);
      };
      float mw0 = spec_fn(s0, marg_w), mw1 = spec_fn(s0 + st, marg_w);
      float p3w0 = spec_fn(s0, pure3_w), p3w1 = spec_fn(s0 + st, pure3_w);
      float cw0 = spec_fn(s0, cap_w), cw1 = spec_fn(s0 + st, cap_w);

      langevin_stage_kernel<<<R, BLOCK_THREADS>>>(
          R, d, M, st, ra, rb, p_cur, r_tail, tw0, tw1, ow0, ow1,
          n_marg, n_pool, d_spec, mw0, mw1, p3w0, p3w1, cw0, cw1, cap_tau, cap_tau_low,
          0.03f, gamma, T_min * cool0, T_max * cool0, ratio_cool, def_heat,
          d_pos, d_vel, d_frc, d_stress, d_met, d_rng, R, 0, nullptr);
      CUDA_CHECK(cudaDeviceSynchronize());

      s0 += st;
      auto now = std::chrono::steady_clock::now();
      if (std::chrono::duration<double>(now - last_log).count() >= 10.0 || s0 >= anneal_steps) {
        char tag[64];
        snprintf(tag, sizeof(tag), "Anneal p=%d %d/%d", p_cur, s0, anneal_steps);
        sync_and_evaluate(tag, s0 >= anneal_steps, false);
        last_log = std::chrono::steady_clock::now();
      }
    }
  }

  // ---------------- Stage 2: Soft-Lp -> True-Linf FIRE Ladder ----------------
  auto run_fire_ladder = [&](const char *prefix, int steps_per_p, bool is_final_round, size_t start_pi) {
    for (size_t pi = start_pi; pi < p_sched.size(); ++pi) {
      int p_cur = p_sched[pi];
      float kap = vol_kappa(p_cur);
      float r_targ = r_end * kap;
      float dt_init = (p_cur <= 6) ? 0.04f : ((p_cur == 16) ? 0.025f : ((p_cur == 64) ? 0.012f : 0.008f));
      float dt_max = (p_cur <= 6) ? 0.12f : ((p_cur == 16) ? 0.08f : ((p_cur == 64) ? 0.04f : 0.025f));
      float r0_p = (anneal_steps == 0 && pi == 0) ? r_start : r_targ;
      int n_st = (p_cur == 0) ? (steps_per_p * 3 / 2) : steps_per_p;

      for (int s0 = 0; s0 < n_st; s0 += chunk_steps) {
        int st = std::min(chunk_steps, n_st - s0);
        float f0 = (float)s0 / (float)n_st;
        float f1 = (float)(s0 + st) / (float)n_st;
        float ra = r0_p + (r_targ - r0_p) * f0;
        float rb = r0_p + (r_targ - r0_p) * f1;
        fire_stage_kernel<<<R, BLOCK_THREADS>>>(
            R, d, M, st, ra, rb, p_cur, dt_init, dt_max, 0.18f,
            d_pos, d_vel, d_frc, d_stress, d_met, (s0 == 0 ? 1 : 0));
        CUDA_CHECK(cudaDeviceSynchronize());

        auto now = std::chrono::steady_clock::now();
        bool stage_end = (s0 + st >= n_st);
        bool final_p = (is_final_round && pi + 1 == p_sched.size() && stage_end);
        if (std::chrono::duration<double>(now - last_log).count() >= 10.0 || stage_end) {
          char tag[64];
          snprintf(tag, sizeof(tag), "%s FIRE p=%d %d/%d", prefix, p_cur, s0 + st, n_st);
          bool done = sync_and_evaluate(tag, stage_end, final_p);
          last_log = std::chrono::steady_clock::now();
          if (done) return true;
        }
      }
    }
    return false;
  };

  bool solved = run_fire_ladder("Init", fire_steps, bh_cycles == 0, 0);

  // ---------------- Stage 3: Island-Isolated Swap/Void-Relocation + Defect-Bubble BH + FIRE ----------------
  int n_islands = (R >= 512) ? 16 : ((R >= 128) ? 8 : 1);
  int island_size = R / n_islands;
  for (int cyc = 1; cyc <= bh_cycles && !solved; ++cyc) {
    CUDA_CHECK(cudaMemcpy(h_met.data(), d_met, (size_t)R * sizeof(ReplicaMetrics), cudaMemcpyDeviceToHost));
    std::iota(sorted_idx.begin(), sorted_idx.end(), 0);
    for (int isl = 0; isl < n_islands; ++isl) {
      int b0 = isl * island_size;
      int b1 = (isl + 1 == n_islands) ? R : (b0 + island_size);
      std::sort(sorted_idx.begin() + b0, sorted_idx.begin() + b1, rank_cmp);

      int sz = b1 - b0;
      int n_elite = std::max(1, sz / 8);
      int n_replace = sz / 4;
      for (int r = 0; r < n_replace; ++r) {
        int dst = sorted_idx[b1 - 1 - r];
        int src = sorted_idx[b0 + (r % n_elite)];
        CUDA_CHECK(cudaMemcpy(d_pos + (size_t)dst * d * M, d_pos + (size_t)src * d * M,
                              (size_t)d * M * sizeof(float), cudaMemcpyDeviceToDevice));
        CUDA_CHECK(cudaMemcpy(d_stress + (size_t)dst * M, d_stress + (size_t)src * M,
                              (size_t)M * sizeof(float), cudaMemcpyDeviceToDevice));
      }
    }

    CUDA_CHECK(cudaMemcpy(d_sorted_idx, sorted_idx.data(), R * sizeof(int), cudaMemcpyHostToDevice));
    int keep_per_isl = std::max(2, island_size / 16);
    int p_re = (p_sched.size() > 1 && p_sched[1] > 0) ? p_sched[1] : p_sched.front();
    float r_re = r_end * vol_kappa(p_re);
    void_relocate_and_kick_kernel<<<R, BLOCK_THREADS>>>(
        R, d, M, r_end, 0, n_reloc, bh_bulk, bh_def,
        d_pos, d_vel, d_stress, d_rng, island_size, keep_per_isl, d_sorted_idx);
    CUDA_CHECK(cudaDeviceSynchronize());

    if (anneal_steps > 0) {
      int re_ann = std::max(1500, anneal_steps / 5);
      float r_breathe = 0.92f * r_re;
      for (int s0 = 0; s0 < re_ann; s0 += chunk_steps) {
        int st = std::min(chunk_steps, re_ann - s0);
        float f0 = (float)s0 / (float)re_ann;
        float f1 = (float)(s0 + st) / (float)re_ann;
        float ra = r_breathe + (r_re - r_breathe) * f0;
        float rb = r_breathe + (r_re - r_breathe) * f1;
        float cool0 = 1.0f - 0.85f * f0;
        float cool1 = 1.0f - 0.85f * f1;
        langevin_stage_kernel<<<R, BLOCK_THREADS>>>(
            R, d, M, st, ra, rb, p_re, r_tail, 0.0f, 0.0f,
            bh_opt_w * (1.0f - f0), bh_opt_w * (1.0f - f1),
            n_marg, n_pool, d_spec,
            0.3f * marg_w * (1.0f - f0), 0.3f * marg_w * (1.0f - f1),
            0.3f * pure3_w * (1.0f - f0), 0.3f * pure3_w * (1.0f - f1),
            0.6f * cap_w * (1.0f - f0), 0.6f * cap_w * (1.0f - f1), cap_tau, cap_tau_low,
            0.025f, gamma, T_min * 0.6f * cool0, T_max * 0.8f * cool0,
            cool1 / fmaxf(1e-4f, cool0), def_heat,
            d_pos, d_vel, d_frc, d_stress, d_met, d_rng,
            island_size, keep_per_isl, d_sorted_idx);
        CUDA_CHECK(cudaDeviceSynchronize());
      }
    }

    char prefix[32];
    snprintf(prefix, sizeof(prefix), "BH%d", cyc);
    solved = run_fire_ladder(prefix, std::max(1200, fire_steps / 2), cyc == bh_cycles, 0);
  }

  printf("=== FINAL SUMMARY: d=%d M=%d best_min_d=%.6f best_ov=%d best_disc_edges=%d time=%.2fs ===\n",
         d, M, global_best_min_d, global_best_ov, global_best_edges, elapsed_s());
  if (global_best_edges == 0) {
    printf("SUCCESS! Zero-float standalone check PASSED: d=%d M=%d discrete_edges=0!\n", d, M);
    printf("Best snap delta: [");
    for (int k = 0; k < d; ++k) printf("%s%.6f", k ? ", " : "", best_delta[k]);
    printf("]\n");
  }
  fflush(stdout);

  cudaFree(d_pos);
  cudaFree(d_vel);
  cudaFree(d_frc);
  cudaFree(d_stress);
  cudaFree(d_met);
  cudaFree(d_rng);
  cudaFree(d_sorted_idx);
  if (d_spec) cudaFree(d_spec);
  return 0;
}
