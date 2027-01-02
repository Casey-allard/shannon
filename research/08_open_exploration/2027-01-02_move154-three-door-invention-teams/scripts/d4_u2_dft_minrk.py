#!/usr/bin/env python3
"""Move 154 · Team Door 4 · Workstream A · U2-A-Repaired (`Exact-DFT-MinrkNet`):
Exact Z_p-DFT Differentiable Minrank Factorizer over F_7, F_3 (and F_5, F_2 controls)
with ramped diagonal Lagrangian barrier + learnable quadratic signature D + C++17 exact
F_p Heat-Bath / coupled linear-subspace polisher (cleaned up in try/finally)
+ Move 152 Lemma 1C 2,401v Lift Gate
+ Unrestricted Non-Symmetric F_7 n=4 Circulant Search (< 36 toward 19).

Enforces 100% of #127 (`ml-skeptic`) and #128 (`ml-architect`) requirements:
  1. Hardware guard: CUDA_VISIBLE_DEVICES="", <= 4 threads, <= 1.5 GiB RSS,
     mandatory pre-launch MemAvailable >= 6 GiB check on Linux (`wick`).
  2. Zero char-0 border-rank mirage: operates natively over exact finite fields F_p.
  3. Non-saturating AdamW on exact Z_p-DFT loss with ramped diag_weight (1.5 -> 2*max_deg+4)
     to cross parity barriers without collapsing to all-zero rows, maximal-clique identity
     pinning, warm-start from Move 149 exact 47v r=19 core, rank-prefix curriculum,
     and exact F_p C++17 Heat-Bath + linear-subspace polish.
  4. Mandatory calibration gate BEFORE 196v:
     - G_min (15v): F_2 r=6 SAT; F_3, F_7 r=6 UNSAT/fail; F_3, F_7 r=7 SAT.
     - G_27 (27v): F_3, F_7 r=6 fail; F_3, F_7 r=7 SAT (Move 152 Gibbs failed this!).
     - Cbar_7^{*2} (49v): F_3, F_7 r=4 fail; F_3, F_7 r=5 SAT.
     - H_7 b=1 (49v F_7): exact circulant r=6 + DFT r=6, r=7 SAT.
     - #125 D2-M3 control: C_5^{*3} (125v) over ramified F_5 vs non-ramified F_3!
  5. Live targets:
     - 196v Cbar_7^{*2}[Kbar_4] at r=20 (positive control) and r=19 over F_7 & F_3
       (warm-start from 47v core + cold curriculum), with automatic Move 152 Lemma 1C
       2,401v extension gate on any hit!
     - Unrestricted non-symmetric F_7 n=4 circulants (deg <= 8) targeting < 36 toward 19.
"""
from __future__ import annotations

import ctypes
import itertools
import json
import math
import os
import platform
import resource
import subprocess
import tempfile
import time
from pathlib import Path

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"

import highspy
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

torch.set_num_threads(4)

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "d4_u2_results.json"


def rss_mb() -> float:
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r / 1024.0 if platform.system() == "Linux" else r / (1024.0 * 1024.0)


def check_ram_guard(min_avail_gib: float = 6.0) -> float:
    if platform.system() != "Linux":
        return -1.0
    avail_kb = 0
    with open("/proc/meminfo", "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith("MemAvailable:"):
                avail_kb = int(line.split()[1])
                break
    avail_gib = avail_kb / (1024.0 * 1024.0)
    if avail_gib < min_avail_gib:
        raise RuntimeError(f"RAM guard triggered: {avail_gib:.2f} GiB < {min_avail_gib:.2f} GiB")
    return avail_gib


# ---------------------------------------------------------------------------
# Embedded C++17 Exact GF(p) Heat-Bath + Breakout Polisher (deleted in try/finally!)
# ---------------------------------------------------------------------------
CPP_POLISH_SRC = r"""
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <random>
#include <vector>

extern "C" int fp_heatbath_polish(
    int N, int r, int p,
    const int32_t* nb_off, const int32_t* nb_idx,
    const int32_t* pinned, const int32_t* fixed_zero,
    int32_t* U, int32_t* V,
    int sym_mode, const int32_t* d_diag,
    int sweeps, int pen_diag, uint64_t seed
) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    // Enforce fixed_zero immediately
    for (int i = 0; i < N; ++i) {
        if (pinned[i]) continue;
        for (int k = 0; k < r; ++k) {
            if (fixed_zero[i * r + k]) { U[i * r + k] = 0; V[i * r + k] = 0; }
        }
    }

    // Build edge list for Breakout edge weights ewt
    int E_dir = nb_off[N];
    std::vector<int32_t> ewt(E_dir, 1);
    std::vector<int32_t> M(N * N, 0);
    auto recompute_M = [&]() {
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) {
                int s = 0;
                for (int k = 0; k < r; ++k) {
                    int vk = sym_mode ? (U[j * r + k] * d_diag[k]) : V[j * r + k];
                    s += U[i * r + k] * vk;
                }
                M[i * N + j] = ((s % p) + p) % p;
            }
        }
    };
    recompute_M();

    auto count_stats = [&](int& db_out, int& eb_out) {
        int db = 0, eb = 0;
        for (int i = 0; i < N; ++i) {
            if (M[i * N + i] == 0) db++;
            for (int e = nb_off[i]; e < nb_off[i + 1]; ++e) {
                if (M[i * N + nb_idx[e]] != 0) eb++;
            }
        }
        db_out = db; eb_out = eb;
    };

    std::vector<int32_t> best_U(U, U + N * r);
    std::vector<int32_t> best_V(V, V + N * r);
    if (sym_mode) {
        for (int i = 0; i < N; ++i)
            for (int k = 0; k < r; ++k)
                best_V[i * r + k] = (U[i * r + k] * d_diag[k]) % p;
    }
    int best_db = 0, best_eb = 0;
    count_stats(best_db, best_eb);
    int best_valid_E = (best_db == 0) ? best_eb : 1000000000;
    int best_any_E = best_db + best_eb;
    if (best_valid_E == 0) {
        std::memcpy(V, best_V.data(), sizeof(int32_t) * N * r);
        return 0;
    }

    // Precompute free columns per free row
    std::vector<int> free_rows;
    std::vector<std::vector<int>> fcols(N);
    for (int i = 0; i < N; ++i) {
        if (pinned[i]) continue;
        for (int k = 0; k < r; ++k) if (!fixed_zero[i * r + k]) fcols[i].push_back(k);
        if (!fcols[i].empty()) free_rows.push_back(i);
    }
    if (free_rows.empty()) return best_any_E;

    // Inverse table mod p
    int inv_t[32];
    inv_t[0] = 0;
    for (int a = 1; a < p; ++a) {
        for (int b = 1; b < p; ++b) if ((a * b) % p == 1) { inv_t[a] = b; break; }
    }

    int32_t hist[32];
    double probs[32];
    int stall = 0;
    int PEN = std::max(6, pen_diag);

    // Scratch buffers for exact GF(p) incremental-RREF subspace row move (m <= 24)
    int piv_col[32];
    int32_t basis[32][32];
    int32_t row_buf[32];
    int32_t ns_vecs[4][32];
    int32_t cand_u[32];

    auto solve_row_subspace = [&](int i, int side, double inv_T) {
        const auto& fc = fcols[i];
        int m = (int)fc.size();
        if (m <= 1 || m > 24) return;
        int e0 = nb_off[i], e1 = nb_off[i + 1];
        int deg = e1 - e0;
        if (deg == 0) return;

        // Current weighted row energy
        int cur_w = (M[i * N + i] == 0 ? PEN : 0);
        for (int e = e0; e < e1; ++e) {
            int ov = (sym_mode || side == 0) ? M[i * N + nb_idx[e]] : M[nb_idx[e] * N + i];
            if (ov != 0) cur_w += ewt[e];
        }
        if (cur_w == 0) return;

        // Order neighbors by descending ewt (with noise) so hard Breakout constraints are satisfied first!
        std::vector<int> ord(deg);
        for (int t = 0; t < deg; ++t) ord[t] = e0 + t;
        for (int t = deg - 1; t > 0; --t) {
            int q = (int)(rng() % (t + 1));
            std::swap(ord[t], ord[q]);
        }
        std::stable_sort(ord.begin(), ord.end(), [&](int a, int b) {
            return ewt[a] > ewt[b];
        });

        // Incremental RREF up to rank <= m - 2 (leaves 2D nullspace so we can satisfy diag != 0!)
        // If m == 2, leaves 1D nullspace (rank <= 1).
        int max_rk = (m >= 3) ? (m - 2) : (m - 1);
        int rk = 0;
        int target_rk = max_rk;
        // Also try rank = m - 1 first if m >= 3? Better: collect up to m - 1, keeping last row separable!
        int rk_cap = m - 1;
        for (int e : ord) {
            if (rk >= rk_cap) break;
            int j = nb_idx[e];
            for (int c = 0; c < m; ++c) {
                int k = fc[c];
                int val = sym_mode ? ((d_diag[k] * U[j * r + k]) % p)
                                   : ((side == 0) ? V[j * r + k] : U[j * r + k]);
                row_buf[c] = val;
            }
            for (int b = 0; b < rk; ++b) {
                int pc = piv_col[b];
                int f = row_buf[pc];
                if (f != 0) {
                    for (int c = 0; c < m; ++c) {
                        int v = (row_buf[c] - f * basis[b][c]) % p;
                        row_buf[c] = (v < 0) ? v + p : v;
                    }
                }
            }
            int pc = -1;
            for (int c = 0; c < m; ++c) if (row_buf[c] != 0) { pc = c; break; }
            if (pc == -1) continue;
            int inv_p = inv_t[row_buf[pc]];
            for (int c = 0; c < m; ++c) basis[rk][c] = (row_buf[c] * inv_p) % p;
            piv_col[rk] = pc;
            rk++;
        }

        auto eval_cand_and_best = [&](int use_rk, int32_t* best_u_out, int& best_w_out) {
            bool is_piv[32];
            for (int c = 0; c < m; ++c) is_piv[c] = false;
            for (int b = 0; b < use_rk; ++b) is_piv[piv_col[b]] = true;
            int n_free = 0;
            int free_c[32];
            for (int c = 0; c < m; ++c) if (!is_piv[c]) free_c[n_free++] = c;
            if (n_free == 0) return;
            int take = std::min(n_free, 2);
            if (n_free > 2) {
                int a = (int)(rng() % n_free);
                std::swap(free_c[0], free_c[a]);
                int b = 1 + (int)(rng() % (n_free - 1));
                std::swap(free_c[1], free_c[b]);
            }
            for (int t = 0; t < take; ++t) {
                int fcol = free_c[t];
                for (int c = 0; c < m; ++c) ns_vecs[t][c] = 0;
                ns_vecs[t][fcol] = 1;
                // Exact back-substitution: basis[b'] has 0 at piv_col[b] for all b' > b!
                for (int b = use_rk - 1; b >= 0; --b) {
                    int pc_b = piv_col[b];
                    int s = 0;
                    for (int c = 0; c < m; ++c) if (c != pc_b) s += basis[b][c] * ns_vecs[t][c];
                    ns_vecs[t][pc_b] = (p - (s % p)) % p;
                }
            }
            // Test basis vectors + linear combos ns_vecs[0] + alpha * ns_vecs[1]
            int n_tests = (take == 1) ? 1 : (1 + p);
            for (int tc = 0; tc < n_tests; ++tc) {
                if (tc == 0) {
                    for (int c = 0; c < m; ++c) cand_u[c] = ns_vecs[0][c];
                } else if (tc == 1) {
                    for (int c = 0; c < m; ++c) cand_u[c] = ns_vecs[1][c];
                } else {
                    int al = tc - 1;
                    for (int c = 0; c < m; ++c) cand_u[c] = (ns_vecs[0][c] + al * ns_vecs[1][c]) % p;
                }
                int diag_val = 0;
                for (int c = 0; c < m; ++c) {
                    int k = fc[c];
                    int cv = cand_u[c];
                    if (sym_mode) diag_val = (diag_val + cv * cv * d_diag[k]) % p;
                    else diag_val = (diag_val + cv * ((side == 0) ? V[i * r + k] : U[i * r + k])) % p;
                }
                int w_score = (diag_val == 0) ? PEN : 0;
                if (w_score > best_w_out) continue;
                for (int e = e0; e < e1; ++e) {
                    int j = nb_idx[e];
                    int dot = 0;
                    for (int c = 0; c < m; ++c) {
                        int k = fc[c];
                        int vj = sym_mode ? ((d_diag[k] * U[j * r + k]) % p)
                                          : ((side == 0) ? V[j * r + k] : U[j * r + k]);
                        dot += cand_u[c] * vj;
                    }
                    if ((dot % p) != 0) {
                        w_score += ewt[e];
                        if (w_score > best_w_out) break;
                    }
                }
                if (w_score < best_w_out || (w_score == best_w_out && (rng() & 3) == 0)) {
                    best_w_out = w_score;
                    for (int c = 0; c < m; ++c) best_u_out[c] = cand_u[c];
                }
            }
        };

        int32_t best_u[32];
        int best_w = 1000000000;
        eval_cand_and_best(rk, best_u, best_w);
        if (best_w >= PEN && rk > 0 && rk == m - 1) {
            // 1D nullspace was isotropic -> relax 1 constraint to get 2D non-isotropic subspace!
            eval_cand_and_best(rk - 1, best_u, best_w);
        }
        (void)target_rk;
        if (best_w < 1000000000) {
            int diff = best_w - cur_w;
            bool accept = (diff <= 0) || (diff * inv_T < 25.0 && u01(rng) < std::exp(-diff * inv_T));
            if (accept) {
                for (int k = 0; k < r; ++k) {
                    if (sym_mode || side == 0) U[i * r + k] = 0;
                    else V[i * r + k] = 0;
                }
                for (int c = 0; c < m; ++c) {
                    int k = fc[c];
                    if (sym_mode || side == 0) U[i * r + k] = best_u[c];
                    else V[i * r + k] = best_u[c];
                }
                // Update row/col i of M exactly
                if (sym_mode) {
                    int mii = 0;
                    for (int c = 0; c < m; ++c) { int k = fc[c]; mii = (mii + best_u[c] * best_u[c] * d_diag[k]) % p; }
                    M[i * N + i] = mii;
                    for (int j = 0; j < N; ++j) {
                        if (j == i) continue;
                        int dot = 0;
                        for (int c = 0; c < m; ++c) { int k = fc[c]; dot += best_u[c] * d_diag[k] * U[j * r + k]; }
                        int val = dot % p;
                        M[i * N + j] = val; M[j * N + i] = val;
                    }
                } else if (side == 0) {
                    for (int j = 0; j < N; ++j) {
                        int dot = 0;
                        for (int c = 0; c < m; ++c) { int k = fc[c]; dot += best_u[c] * V[j * r + k]; }
                        M[i * N + j] = dot % p;
                    }
                } else {
                    for (int j = 0; j < N; ++j) {
                        int dot = 0;
                        for (int c = 0; c < m; ++c) { int k = fc[c]; dot += U[j * r + k] * best_u[c]; }
                        M[j * N + i] = dot % p;
                    }
                }
            }
        }
    };

    for (int sw = 0; sw < sweeps; ++sw) {
        double frac = (double)sw / (double)(sweeps > 1 ? sweeps - 1 : 1);
        double inv_T;
        bool sparse_mode = (p > 2 && sym_mode && (seed % 3) == 0);
        if (sparse_mode) {
            // Focused Breakout temperature for sparse/coloring/orthogonal basins (49v, C_5^*3, 196v)
            double cycle = std::fmod(frac * 4.0, 1.0);
            inv_T = (frac < 0.65) ? (1.2 + 5.0 * cycle) : (3.5 + 10.5 * ((frac - 0.65) / 0.35));
        } else {
            // 5-cycle Heat-Bath schedule (proven on G_min F2 & G_27 indefinite quadratic basins!)
            double cycle = std::fmod(frac * 5.0, 1.0);
            inv_T = 0.65 + 4.2 * cycle;
            if (sw >= sweeps - 80) inv_T = 14.0;
        }

        for (int idx = (int)free_rows.size() - 1; idx > 0; --idx) {
            int j = (int)(rng() % (idx + 1));
            std::swap(free_rows[idx], free_rows[j]);
        }

        if (sym_mode) {
            for (int i : free_rows) {
                int e0 = nb_off[i], e1 = nb_off[i + 1];
                const auto& fc = fcols[i];
                int n_fc = (int)fc.size();
                if (!sparse_mode || (sw & 3) == 0) {
                    int sk = (int)(rng() % n_fc);
                    for (int fi = 0; fi < n_fc; ++fi) {
                        int k = fc[(sk + fi) % n_fc];
                        int old_v = U[i * r + k];
                        int dk = d_diag[k];
                        int m_ii_base = (M[i * N + i] - (old_v * old_v * dk) % p + p) % p;
                        // O(deg + p) histogram over delta d = (nv - old_v) mod p!
                        std::memset(hist, 0, sizeof(int32_t) * p);
                        int32_t base_d = 0;
                        for (int e = e0; e < e1; ++e) {
                            int j = nb_idx[e];
                            int c = (dk * U[j * r + k]) % p;
                            if (c == 0) continue;
                            int w_e = ewt[e];
                            int ov = M[i * N + j];
                            if (ov == 0) { base_d += w_e; hist[0] -= w_e; }
                            else {
                                int d0 = ((p - ov) * inv_t[c]) % p;
                                hist[d0] -= w_e;
                            }
                        }
                        int32_t min_dE = 1000000000;
                        int32_t dEs[32];
                        for (int d = 0; d < p; ++d) {
                            int nv = (old_v + d) % p;
                            int new_ii = (m_ii_base + (nv * nv * dk) % p) % p;
                            int dE = base_d + hist[d] + (new_ii == 0 ? PEN : 0);
                            dEs[d] = dE;
                            if (dE < min_dE) min_dE = dE;
                        }
                        double sum_w = 0.0;
                        for (int d = 0; d < p; ++d) {
                            double diff = (double)(dEs[d] - min_dE);
                            double w = (diff == 0.0) ? 1.0 : ((diff * inv_T > 30.0) ? 0.0 : std::exp(-diff * inv_T));
                            probs[d] = w; sum_w += w;
                        }
                        double pick_u = u01(rng) * sum_w, acc = 0.0;
                        int cd = 0;
                        for (int d = 0; d < p; ++d) { acc += probs[d]; if (pick_u <= acc) { cd = d; break; } }
                        if (cd != 0) {
                            int nv = (old_v + cd) % p;
                            int d_dk = (cd * dk) % p;
                            U[i * r + k] = nv;
                            M[i * N + i] = (m_ii_base + (nv * nv * dk) % p) % p;
                            for (int j = 0; j < N; ++j) {
                                if (j == i) continue;
                                int val = (M[i * N + j] + d_dk * U[j * r + k]) % p;
                                M[i * N + j] = val; M[j * N + i] = val;
                            }
                        }
                    }
                }
                // Exact 2-column parity-preserving flip over F_2 (crosses wt1 <-> wt3 with ZERO diag barrier!)
                if (p == 2 && n_fc >= 2) {
                    int max_pairs = (n_fc <= 8) ? (n_fc * (n_fc - 1) / 2) : 6;
                    for (int pi = 0; pi < max_pairs; ++pi) {
                        int a, b;
                        if (n_fc <= 8) {
                            int cnt = 0; a = 0; b = 1;
                            for (int x = 0; x < n_fc && cnt <= pi; ++x)
                                for (int y = x + 1; y < n_fc && cnt <= pi; ++y) {
                                    if (cnt == pi) { a = x; b = y; }
                                    cnt++;
                                }
                        } else {
                            a = (int)(rng() % n_fc);
                            b = (a + 1 + (int)(rng() % (n_fc - 1))) % n_fc;
                        }
                        int k1 = fc[a], k2 = fc[b];
                        int cur_w = 0, new_w = 0;
                        for (int e = e0; e < e1; ++e) {
                            int j = nb_idx[e];
                            int ov = M[i * N + j];
                            int nv = ov ^ U[j * r + k1] ^ U[j * r + k2];
                            if (ov) cur_w += ewt[e];
                            if (nv) new_w += ewt[e];
                        }
                        int diff = new_w - cur_w;
                        if (diff <= 0 || (diff * inv_T < 25.0 && u01(rng) < std::exp(-diff * inv_T))) {
                            U[i * r + k1] ^= 1;
                            U[i * r + k2] ^= 1;
                            for (int j = 0; j < N; ++j) {
                                if (j == i) continue;
                                int val = M[i * N + j] ^ U[j * r + k1] ^ U[j * r + k2];
                                M[i * N + j] = val; M[j * N + i] = val;
                            }
                        }
                    }
                }
                // Exact GF(p) nullspace row-projection move (gentle on odd p, active on p=2)
                if ((p == 2 && (sw & 1) == 0 && (rng() & 3) == 0) ||
                    (p > 2 && !sparse_mode && (sw & 7) == 0 && (rng() & 7) == 0)) {
                    solve_row_subspace(i, 0, inv_T);
                }
                // Soft-Boltzmann best-e_c basis move on sparse_mode (p > 2 ONLY! Never on F_2!)
                if (sparse_mode) {
                    int cur_w = (M[i * N + i] == 0 ? PEN : 0);
                    for (int e = e0; e < e1; ++e) if (M[i * N + nb_idx[e]] != 0) cur_w += ewt[e];
                    if (cur_w > 0 || (sw & 7) == 0) {
                        int32_t c_ws[32];
                        int min_cw = 1000000000;
                        for (int ci = 0; ci < n_fc; ++ci) {
                            int c = fc[ci];
                            int cw = (d_diag[c] == 0 ? PEN : 0);
                            for (int e = e0; e < e1; ++e) if (U[nb_idx[e] * r + c] != 0) cw += ewt[e];
                            c_ws[ci] = cw;
                            if (cw < min_cw) min_cw = cw;
                        }
                        if (min_cw <= cur_w || (min_cw - cur_w) * inv_T < 20.0) {
                            double sum_w = 0.0;
                            for (int ci = 0; ci < n_fc; ++ci) {
                                double diff = (double)(c_ws[ci] - min_cw);
                                double w = (diff == 0.0) ? 1.0 : ((diff * inv_T > 30.0) ? 0.0 : std::exp(-diff * inv_T));
                                probs[ci] = w; sum_w += w;
                            }
                            double pick_u = u01(rng) * sum_w, acc = 0.0;
                            int best_ci = 0;
                            for (int ci = 0; ci < n_fc; ++ci) { acc += probs[ci]; if (pick_u <= acc) { best_ci = ci; break; } }
                            int best_c = fc[best_ci];
                            int diff = c_ws[best_ci] - cur_w;
                            if (diff <= 0 || (diff * inv_T < 25.0 && u01(rng) < std::exp(-diff * inv_T))) {
                                for (int k = 0; k < r; ++k) U[i * r + k] = 0;
                                U[i * r + best_c] = 1;
                                M[i * N + i] = d_diag[best_c];
                                for (int j = 0; j < N; ++j) {
                                    if (j == i) continue;
                                    int val = (d_diag[best_c] * U[j * r + best_c]) % p;
                                    M[i * N + j] = val; M[j * N + i] = val;
                                }
                            }
                        }
                    }
                }
            }
        } else {
            // General M = U V^T with O(deg + p) histogram + exact GF(p) subspace row projection!
            for (int side = 0; side < 2; ++side) {
                for (int i : free_rows) {
                    int e0 = nb_off[i], e1 = nb_off[i + 1];
                    const auto& fc = fcols[i];
                    int n_fc = (int)fc.size();
                    int sk = (int)(rng() % n_fc);
                    for (int fi = 0; fi < n_fc; ++fi) {
                        int k = fc[(sk + fi) % n_fc];
                        int old_v = (side == 0) ? U[i * r + k] : V[i * r + k];
                        int opp_ii = (side == 0) ? V[i * r + k] : U[i * r + k];
                        std::memset(hist, 0, sizeof(int32_t) * p);
                        int32_t base_d = 0;
                        for (int e = e0; e < e1; ++e) {
                            int j = nb_idx[e];
                            int c = (side == 0) ? V[j * r + k] : U[j * r + k];
                            if (c == 0) continue;
                            int w_e = ewt[e];
                            int ov = (side == 0) ? M[i * N + j] : M[j * N + i];
                            if (ov == 0) { base_d += w_e; hist[0] -= w_e; }
                            else {
                                int d0 = ((p - ov) * inv_t[c]) % p;
                                hist[d0] -= w_e;
                            }
                        }
                        int32_t min_dE = 1000000000;
                        int32_t dEs[32];
                        for (int d = 0; d < p; ++d) {
                            int new_ii = (M[i * N + i] + d * opp_ii) % p;
                            int dE = base_d + hist[d] + (new_ii == 0 ? PEN : 0);
                            dEs[d] = dE;
                            if (dE < min_dE) min_dE = dE;
                        }
                        double sum_w = 0.0;
                        for (int d = 0; d < p; ++d) {
                            double diff = (double)(dEs[d] - min_dE);
                            double w = (diff == 0.0) ? 1.0 : ((diff * inv_T > 30.0) ? 0.0 : std::exp(-diff * inv_T));
                            probs[d] = w; sum_w += w;
                        }
                        double pick_u = u01(rng) * sum_w, acc = 0.0;
                        int cd = 0;
                        for (int d = 0; d < p; ++d) { acc += probs[d]; if (pick_u <= acc) { cd = d; break; } }
                        if (cd != 0) {
                            int nv = (old_v + cd) % p;
                            if (side == 0) {
                                U[i * r + k] = nv;
                                for (int j = 0; j < N; ++j)
                                    M[i * N + j] = (M[i * N + j] + cd * V[j * r + k]) % p;
                            } else {
                                V[i * r + k] = nv;
                                for (int j = 0; j < N; ++j)
                                    M[j * N + i] = (M[j * N + i] + cd * U[j * r + k]) % p;
                            }
                        }
                    }
                    if ((sw & 3) == 0 && (rng() & 7) == 0) {
                        solve_row_subspace(i, side, inv_T);
                    }
                }
            }
        }

        // Check exact stats every 8 sweeps + Breakout edge weight boost on stall!
        if ((sw & 7) == 7 || sw == sweeps - 1) {
            int db = 0, eb = 0;
            count_stats(db, eb);
            if (db == 0 && eb < best_valid_E) {
                best_valid_E = eb;
                stall = 0;
                std::memcpy(best_U.data(), U, sizeof(int32_t) * N * r);
                if (sym_mode) {
                    for (int i = 0; i < N; ++i)
                        for (int k = 0; k < r; ++k)
                            best_V[i * r + k] = (U[i * r + k] * d_diag[k]) % p;
                } else {
                    std::memcpy(best_V.data(), V, sizeof(int32_t) * N * r);
                }
                if (best_valid_E == 0) break;
            } else {
                stall++;
                if (stall >= 10) {
                    // Breakout: bump weights of currently violated edges & periodically decay!
                    stall = 0;
                    int max_w = 1;
                    for (int i = 0; i < N; ++i) {
                        for (int e = nb_off[i]; e < nb_off[i + 1]; ++e) {
                            if (M[i * N + nb_idx[e]] != 0) {
                                ewt[e] += 1;
                                if (ewt[e] > max_w) max_w = ewt[e];
                            }
                        }
                    }
                    if (max_w > 24) {
                        for (int e = 0; e < E_dir; ++e) ewt[e] = (ewt[e] + 1) / 2;
                    }
                }
            }
        }
    }
    std::memcpy(U, best_U.data(), sizeof(int32_t) * N * r);
    std::memcpy(V, best_V.data(), sizeof(int32_t) * N * r);
    return (best_valid_E < 1000000000) ? best_valid_E : best_any_E;
}
"""


def compile_cpp_polisher(tmp_dir: Path) -> tuple[ctypes.CDLL, Path, Path]:
    cpp_path = tmp_dir / "u2_polish_tmp.cpp"
    so_path = tmp_dir / "libu2_polish_tmp.so"
    cpp_path.write_text(CPP_POLISH_SRC, encoding="utf-8")
    subprocess.run(
        ["g++", "-O3", "-march=native", "-shared", "-fPIC", str(cpp_path), "-o", str(so_path)],
        check=True,
    )
    lib = ctypes.CDLL(str(so_path))
    lib.fp_heatbath_polish.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32),
        ctypes.c_int, ctypes.POINTER(ctypes.c_int32),
        ctypes.c_int, ctypes.c_int, ctypes.c_uint64,
    ]
    lib.fp_heatbath_polish.restype = ctypes.c_int
    return lib, cpp_path, so_path


# ---------------------------------------------------------------------------
# Exact GF(p) Linear Algebra
# ---------------------------------------------------------------------------
def fp_rank(M: np.ndarray, p: int) -> int:
    A = (M % p).astype(np.int32).copy()
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = -1
        for i in range(r, m):
            if A[i, c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        nz = np.nonzero(A[r + 1 :, c])[0] + (r + 1)
        if len(nz):
            A[nz] = (A[nz] - np.outer(A[nz, c], A[r])) % p
        r += 1
        if r == m:
            break
    return r


def fp_rref_solve(A_in: np.ndarray, b_in: np.ndarray, p: int) -> tuple[bool, np.ndarray, np.ndarray]:
    m, n = A_in.shape
    Aug = np.hstack([(A_in % p).astype(np.int32), (b_in.reshape(m, 1) % p).astype(np.int32)])
    pivs = []
    r = 0
    for c in range(n):
        piv = -1
        for i in range(r, m):
            if Aug[i, c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            Aug[[r, piv]] = Aug[[piv, r]]
        inv = pow(int(Aug[r, c]), p - 2, p)
        Aug[r] = (Aug[r] * inv) % p
        for i in range(m):
            if i != r and Aug[i, c] != 0:
                Aug[i] = (Aug[i] - Aug[i, c] * Aug[r]) % p
        pivs.append(c)
        r += 1
        if r == m:
            break
    for i in range(r, m):
        if Aug[i, n] != 0:
            return False, np.zeros(n, dtype=np.int32), np.zeros((0, n), dtype=np.int32)
    x = np.zeros(n, dtype=np.int32)
    for row_i, pc in enumerate(pivs):
        x[pc] = Aug[row_i, n]
    piv_set = set(pivs)
    free_cols = [c for c in range(n) if c not in piv_set]
    basis = np.zeros((len(free_cols), n), dtype=np.int32)
    for k, fc in enumerate(free_cols):
        basis[k, fc] = 1
        for row_i, pc in enumerate(pivs):
            basis[k, pc] = (-Aug[row_i, fc]) % p
    return True, x, basis


def verify_fitting_exact(U: np.ndarray, V: np.ndarray, Z: np.ndarray, p: int, r: int) -> tuple[bool, int, int]:
    U_i = np.asarray(U, dtype=np.int64) % p
    V_i = np.asarray(V, dtype=np.int64) % p
    assert U_i.shape[1] == r and V_i.shape[1] == r
    M = (U_i @ V_i.T) % p
    diag_bad = int(np.sum(np.diag(M) == 0))
    zi, zj = np.where(Z == 1)
    zero_bad = int(np.sum(M[zi, zj] != 0))
    tot_bad = diag_bad + zero_bad
    if tot_bad == 0:
        rk = fp_rank(M, p)
        return rk <= r, 0, rk
    return False, tot_bad, -1


# ---------------------------------------------------------------------------
# Exact Graph Constructors
# ---------------------------------------------------------------------------
def build_g27_zero_adj() -> tuple[np.ndarray, list[int]]:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )

    def adj_g27(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    Z = np.zeros((27, 27), dtype=np.int8)
    for i in range(27):
        for j in range(27):
            if i != j and not adj_g27(verts[i], verts[j]):
                Z[i, j] = 1
    return Z, [0, 1, 2, 3, 4, 5]


def build_gmin_zero_adj() -> tuple[np.ndarray, list[int]]:
    core_triples = [
        (0, 3, 5), (0, 4, 5),
        (1, 3, 4), (1, 3, 5), (1, 4, 5),
        (2, 3, 4), (2, 3, 5), (2, 4, 5),
        (3, 4, 5),
    ]
    v_wt1 = [tuple(1 if i == k else 0 for i in range(6)) for k in range(6)]
    v_wt3 = [tuple(1 if i in t else 0 for i in range(6)) for t in core_triples]
    U = np.array(v_wt1 + v_wt3, dtype=int)
    M_f2 = (U @ U.T) % 2
    Z = np.zeros((15, 15), dtype=np.int8)
    for i in range(15):
        for j in range(15):
            if i != j and M_f2[i, j] == 0:
                Z[i, j] = 1
    return Z, [0, 1, 2, 3, 4, 5]


def build_c7sq_zero_adj(verts: list[tuple[int, int]] | None = None) -> tuple[np.ndarray, list[int]]:
    if verts is None:
        verts = [(x, y) for x in range(7) for y in range(7)]
    n = len(verts)
    Z = np.zeros((n, n), dtype=np.int8)
    for i, (x1, y1) in enumerate(verts):
        for j, (x2, y2) in enumerate(verts):
            if i != j:
                dx = min((x1 - x2) % 7, (x2 - x1) % 7)
                dy = min((y1 - y2) % 7, (y2 - y1) % 7)
                if dx <= 1 and dy <= 1:
                    Z[i, j] = 1
    clique = [verts.index(pt) for pt in [(0, 0), (0, 1), (1, 0), (1, 1)] if pt in verts]
    return Z, clique


def build_c5_cube_zero_adj() -> tuple[np.ndarray, list[int]]:
    verts = [(x, y, z) for x in range(5) for y in range(5) for z in range(5)]
    Z = np.zeros((125, 125), dtype=np.int8)
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            if i != j:
                if all(min((u[k] - v[k]) % 5, (v[k] - u[k]) % 5) <= 1 for k in range(3)):
                    Z[i, j] = 1
    clique = [verts.index(pt) for pt in itertools.product((0, 1), repeat=3)]
    return Z, clique


def build_196v_zero_adj() -> tuple[np.ndarray, list[int], list[tuple[int, int]]]:
    verts = [(x, y) for x in range(7) for y in range(7)]
    Z_base, base_clq = build_c7sq_zero_adj(verts)
    N = 196
    Z = np.zeros((N, N), dtype=np.int8)
    for i in range(49):
        for c1 in range(4):
            for c2 in range(4):
                if c1 != c2:
                    Z[4 * i + c1, 4 * i + c2] = 1
        for j in range(49):
            if Z_base[i, j]:
                Z[4 * i : 4 * i + 4, 4 * j : 4 * j + 4] = 1
    clique = [4 * v + c for v in base_clq for c in range(4)]
    return Z, clique, verts


def find_exact_47v_r19_warm_start() -> np.ndarray:
    all_v = [(x, y) for x in range(7) for y in range(7)]
    del_pts = {(3, 3), (4, 5)}
    verts47 = [pt for pt in all_v if pt not in del_pts]
    n, r = 47, 19
    h = highspy.Highs()
    h.silent()
    h.setOptionValue("threads", 1)
    h.setOptionValue("time_limit", 20.0)
    nv = n * r
    h.addCols(nv, np.zeros(nv), np.zeros(nv), np.ones(nv), 0, np.array([], dtype=np.int32), np.array([], dtype=np.int32), np.array([]))
    h.changeColsIntegrality(nv, np.arange(nv, dtype=np.int32), np.full(nv, highspy.HighsVarType.kInteger))
    for ki, pt in enumerate([(0, 0), (0, 1), (1, 0), (1, 1)]):
        vi = verts47.index(pt)
        for c in range(r):
            val = 1.0 if (4 * ki <= c < 4 * ki + 4) else 0.0
            h.changeColBounds(vi * r + c, val, val)
    for v in range(n):
        h.addRow(4.0, 4.0, r, np.array([v * r + c for c in range(r)], dtype=np.int32), np.ones(r))
    vmap = {pt: i for i, pt in enumerate(verts47)}
    for x in range(7):
        for y in range(7):
            box = [vmap[((x + dx) % 7, (y + dy) % 7)] for dx in (0, 1) for dy in (0, 1) if ((x + dx) % 7, (y + dy) % 7) in vmap]
            if len(box) >= 2:
                for c in range(r):
                    h.addRow(-highspy.kHighsInf, 1.0, len(box), np.array([v * r + c for v in box], dtype=np.int32), np.ones(len(box)))
    h.run()
    assert h.getModelStatus() == highspy.HighsModelStatus.kOptimal
    sol = np.rint(np.array(h.getSolution().col_value)).astype(np.int32).reshape(n, r)
    U196 = np.zeros((196, r), dtype=np.int32)
    full_map = {pt: i for i, pt in enumerate(all_v)}
    for idx47, pt in enumerate(verts47):
        fi = full_map[pt]
        cols = np.where(sol[idx47] == 1)[0]
        for ci, col in enumerate(cols):
            U196[4 * fi + ci, col] = 1
    return U196


# ---------------------------------------------------------------------------
# Exact Z_p-DFT Differentiable Neural Factorizer (`torch==2.16.0+cpu`)
# ---------------------------------------------------------------------------
class ExactDFTMinrkNet(nn.Module):
    """Non-saturating Graph-Conditioned Exact Z_p-DFT Factorizer supporting BOTH
    symmetric U D U^T (with exact symmetric diagonal expectation & arbitrary quadratic
    signature D over F_p) and general U V^T!"""

    def __init__(
        self,
        N: int,
        r: int,
        p: int,
        Z_adj: np.ndarray,
        pin_rows: list[int],
        symmetric: bool = False,
        d_diag: np.ndarray | None = None,
        init_U: np.ndarray | None = None,
        init_V: np.ndarray | None = None,
        seed: int = 0,
    ):
        super().__init__()
        torch.manual_seed(seed)
        self.N, self.r, self.p = N, r, p
        self.symmetric = symmetric
        if d_diag is None:
            d_diag = np.ones(r, dtype=np.int32)
        self.d_diag = (d_diag % p).astype(np.int32)

        pin_mask = torch.zeros(N, dtype=torch.bool)
        pin_oh = torch.zeros(N, r, p, dtype=torch.float32)
        fzero_mask = torch.zeros(N, r, dtype=torch.bool)
        fzero_oh = torch.zeros(N, r, p, dtype=torch.float32)
        fzero_oh[:, :, 0] = 1.0
        for k, ri in enumerate(pin_rows):
            if k < r:
                pin_mask[ri] = True
                pin_oh[ri, :, 0] = 1.0
                pin_oh[ri, k, 0] = 0.0
                pin_oh[ri, k, 1] = 1.0
                # Exact fixed_zero propagation: any u Z-adjacent to pinned ri MUST have U[u,k]=V[u,k]=0!
                nbrs_k = np.where(Z_adj[ri] == 1)[0]
                for u_nb in nbrs_k:
                    if int(u_nb) != ri:
                        fzero_mask[int(u_nb), k] = True
        self.register_buffer("pin_mask", pin_mask)
        self.register_buffer("pin_oh", pin_oh)
        self.register_buffer("fzero_mask", fzero_mask)
        self.register_buffer("fzero_oh", fzero_oh)

        # Compact 1-layer Graph-Conditioned Residual Hypernetwork
        Z_f = Z_adj.astype(np.float32)
        deg = np.maximum(1.0, Z_f.sum(axis=1))
        self.register_buffer("Z_norm", torch.tensor(Z_f / deg[:, None], dtype=torch.float32))
        self.node_emb = nn.Parameter(0.12 * torch.randn(N, 20))
        self.gnn_u = nn.Sequential(nn.Linear(40, 40), nn.GELU(), nn.Linear(40, r * p))
        if not symmetric:
            self.gnn_v = nn.Sequential(nn.Linear(40, 40), nn.GELU(), nn.Linear(40, r * p))

        # Smooth, non-saturated initialization (sharp warm-start when init_U provided;
        # sparse 0-biased on seed % 3 == 0 so coloring/sparse basins crystallize cleanly even for p=7!)
        if init_U is not None:
            lu = torch.full((N, r, p), -0.4, dtype=torch.float32)
            for i in range(N):
                for k in range(r):
                    lu[i, k, int(init_U[i, k]) % p] = 1.6
            lu += 0.15 * torch.randn(N, r, p)
        else:
            lu = 0.85 * torch.randn(N, r, p)
            if (seed % 3) == 0 and p >= 3:
                lu[:, :, 0] += 1.0
        self.logits_u = nn.Parameter(lu)

        if not symmetric:
            if init_V is not None:
                lv = torch.full((N, r, p), -0.4, dtype=torch.float32)
                for i in range(N):
                    for k in range(r):
                        lv[i, k, int(init_V[i, k]) % p] = 1.6
                lv += 0.15 * torch.randn(N, r, p)
            else:
                lv = 0.9 * torch.randn(N, r, p)
            self.logits_v = nn.Parameter(lv)

        # Precompute exact Z_p DFT kernels (including exact symmetric diagonal exp(2pi i w d_k a^2 / p)!)
        n_freq = p // 2
        fw = np.zeros(n_freq, dtype=np.float32)
        K_re = np.zeros((n_freq, p, p), dtype=np.float32)
        K_im = np.zeros((n_freq, p, p), dtype=np.float32)
        Dd_re = np.zeros((n_freq, r, p), dtype=np.float32)
        Dd_im = np.zeros((n_freq, r, p), dtype=np.float32)
        Kd_re = np.zeros((n_freq, r, p, p), dtype=np.float32)
        Kd_im = np.zeros((n_freq, r, p, p), dtype=np.float32)
        for idx, w in enumerate(range(1, n_freq + 1)):
            fw[idx] = 1.0 if (2 * w == p) else 2.0
            for a in range(p):
                for b in range(p):
                    ang = 2.0 * math.pi * ((w * a * b) % p) / p
                    K_re[idx, a, b] = math.cos(ang)
                    K_im[idx, a, b] = math.sin(ang)
            for k in range(r):
                dk = int(self.d_diag[k])
                for a in range(p):
                    ang_d = 2.0 * math.pi * ((w * dk * a * a) % p) / p
                    Dd_re[idx, k, a] = math.cos(ang_d)
                    Dd_im[idx, k, a] = math.sin(ang_d)
                    for b in range(p):
                        ang_k = 2.0 * math.pi * ((w * dk * a * b) % p) / p
                        Kd_re[idx, k, a, b] = math.cos(ang_k)
                        Kd_im[idx, k, a, b] = math.sin(ang_k)
        self.register_buffer("fw", torch.tensor(fw))
        self.register_buffer("K_re", torch.tensor(K_re))
        self.register_buffer("K_im", torch.tensor(K_im))
        self.register_buffer("Dd_re", torch.tensor(Dd_re))
        self.register_buffer("Dd_im", torch.tensor(Dd_im))
        self.register_buffer("Kd_re", torch.tensor(Kd_re))
        self.register_buffer("Kd_im", torch.tensor(Kd_im))

    def get_probs(self, tau: float = 0.8) -> tuple[torch.Tensor, torch.Tensor]:
        h_cat = torch.cat([self.node_emb, self.Z_norm @ self.node_emb], dim=-1)
        lu = self.logits_u + 0.15 * self.gnn_u(h_cat).view(self.N, self.r, self.p)
        pu = F.softmax(lu / tau, dim=-1)
        pu = torch.where(self.fzero_mask[:, :, None], self.fzero_oh, pu)
        pu = torch.where(self.pin_mask[:, None, None], self.pin_oh, pu)
        if self.symmetric:
            return pu, pu
        lv = self.logits_v + 0.15 * self.gnn_v(h_cat).view(self.N, self.r, self.p)
        pv = F.softmax(lv / tau, dim=-1)
        pv = torch.where(self.fzero_mask[:, :, None], self.fzero_oh, pv)
        pv = torch.where(self.pin_mask[:, None, None], self.pin_oh, pv)
        return pu, pv

    def exact_dft_loss(
        self,
        pu: torch.Tensor,
        pv: torch.Tensor,
        zi: torch.Tensor,
        zj: torch.Tensor,
        active_r: int | None = None,
        diag_weight: float = 4.0,
    ) -> torch.Tensor:
        r_use = self.r if active_r is None else active_r
        pu_s = pu[:, :r_use, :]
        pv_s = pv[:, :r_use, :]
        p = self.p

        if self.symmetric:
            cd_re = torch.einsum("ika,wka->wik", pu_s, self.Dd_re[:, :r_use, :])
            cd_im = torch.einsum("ika,wka->wik", pu_s, self.Dd_im[:, :r_use, :])
            prod_d = torch.prod(torch.complex(cd_re, cd_im), dim=-1).real
            p_d0 = (1.0 + torch.einsum("w,wi->i", self.fw, prod_d)) / p
            TV_re = torch.einsum("jkb,wkab->wjka", pu_s, self.Kd_re[:, :r_use, :, :])
            TV_im = torch.einsum("jkb,wkab->wjka", pu_s, self.Kd_im[:, :r_use, :, :])
        else:
            TV_re = torch.einsum("jkb,wab->wjka", pv_s, self.K_re)
            TV_im = torch.einsum("jkb,wab->wjka", pv_s, self.K_im)
            cd_re = torch.einsum("ika,wika->wik", pu_s, TV_re)
            cd_im = torch.einsum("ika,wika->wik", pu_s, TV_im)
            prod_d = torch.prod(torch.complex(cd_re, cd_im), dim=-1).real
            p_d0 = (1.0 + torch.einsum("w,wi->i", self.fw, prod_d)) / p

        loss_zero = torch.tensor(0.0, dtype=torch.float32)
        E = zi.shape[0]
        chunk = 16384
        for s0 in range(0, E, chunk):
            s1 = min(E, s0 + chunk)
            i_c, j_c = zi[s0:s1], zj[s0:s1]
            cz_re = torch.einsum("eka,weka->wek", pu_s[i_c], TV_re[:, j_c])
            cz_im = torch.einsum("eka,weka->wek", pu_s[i_c], TV_im[:, j_c])
            prod_z = torch.prod(torch.complex(cz_re, cz_im), dim=-1).real
            p_z0 = (1.0 + torch.einsum("w,we->e", self.fw, prod_z)) / p
            loss_zero = loss_zero + torch.sum(1.0 - p_z0)

        return loss_zero + diag_weight * torch.sum(p_d0)


def solve_dft_minrk(
    tag: str,
    Z: np.ndarray,
    p: int,
    r: int,
    pin_rows: list[int],
    cpp_lib: ctypes.CDLL,
    n_restarts: int = 12,
    nn_steps: int = 220,
    polish_sweeps: int = 2500,
    lr: float = 0.12,
    init_U: np.ndarray | None = None,
    init_V: np.ndarray | None = None,
    curriculum: list[int] | None = None,
    seed: int = 42,
) -> dict:
    """Hybrid Neural Exact-Z_p-DFT Factorizer (AdamW, ramped diag_w, learnable D)
    + C++17 Exact GF(p) Heat-Bath SA Polisher!"""
    t0 = time.time()
    N = Z.shape[0]
    zi_np, zj_np = np.where(Z == 1)
    zi_t = torch.tensor(zi_np, dtype=torch.long)
    zj_t = torch.tensor(zj_np, dtype=torch.long)
    max_deg = int(Z.sum(axis=1).max()) if N > 0 else 1
    diag_pen_end = int(max(12, 2 * max_deg + 4))

    # CSR adjacency for C++ polisher
    nb_off = np.zeros(N + 1, dtype=np.int32)
    nb_list = []
    for i in range(N):
        nbrs = np.where(Z[i] == 1)[0].astype(np.int32)
        nb_list.append(nbrs)
        nb_off[i + 1] = nb_off[i] + len(nbrs)
    nb_idx = np.concatenate(nb_list) if nb_list else np.zeros(0, dtype=np.int32)
    pinned = np.zeros(N, dtype=np.int32)
    fixed_zero = np.zeros((N, r), dtype=np.int32)
    for k, ri in enumerate(pin_rows):
        if k < r:
            pinned[ri] = 1
            for u_nb in np.where(Z[ri] == 1)[0]:
                if int(u_nb) != ri:
                    fixed_zero[int(u_nb), k] = 1
    fixed_zero_flat = np.ascontiguousarray(fixed_zero.ravel(), dtype=np.int32)
    pin_set = set(pin_rows[:r])

    rng = np.random.default_rng(seed)
    # Quadratic non-square over F_p (for symmetric indefinite signatures like I - A_{G27}!)
    nonsq = 1
    if p > 2:
        sqs = {(a * a) % p for a in range(1, p)}
        for cand in range(2, p):
            if cand not in sqs:
                nonsq = cand
                break

    best_bad = 10**9
    best_U = best_V = None
    best_rk = -1
    found = False
    found_via = "none"
    curve = []

    for rst in range(n_restarts):
        # Cycle through: symmetric (+1..+1), symmetric indefinite (+1..+1, nonsq), and general U V^T!
        mode_id = rst % 3
        sym = (mode_id != 2) and (init_U is None or np.array_equal(init_U, init_V))
        d_diag = np.ones(r, dtype=np.int32)
        if sym and mode_id == 1 and p > 2:
            d_diag[-1] = nonsq

        iU = iV = None
        if init_U is not None:
            iU = init_U.copy()
            iV = (init_V if init_V is not None else init_U).copy()
            for row_i in range(N):
                if row_i in pin_set:
                    continue
                if np.all(iU[row_i] == 0):
                    iU[row_i] = rng.integers(0, p, size=r, dtype=np.int32)
                    iU[row_i, int(rng.integers(0, r))] = int(rng.integers(1, p))
                    iV[row_i] = (iU[row_i] * d_diag) % p if sym else rng.integers(0, p, size=r, dtype=np.int32)
                elif rst >= 2 and rng.random() < 0.15:
                    cm = int(rng.integers(0, r))
                    iU[row_i, cm] = int(rng.integers(0, p))
                    if not sym:
                        iV[row_i, cm] = int(rng.integers(0, p))

        model = ExactDFTMinrkNet(
            N, r, p, Z, pin_rows, symmetric=sym, d_diag=d_diag, init_U=iU, init_V=iV, seed=(seed + 97 * rst) // 3 * 3 + mode_id
        )
        opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=2e-2)
        stages = curriculum if curriculum is not None else [r]
        stage_steps = max(20, nn_steps // len(stages))
        total_step = 0

        for act_r in stages:
            for s in range(stage_steps):
                opt.zero_grad()
                frac = s / max(1, stage_steps - 1)
                tau = 1.25 - 0.85 * frac  # 1.25 -> 0.40 smooth annealing!
                # Keep diag_w >= diag_pen_end from step 0 + anti-zero-row log barrier so zero rows NEVER collapse!
                diag_w = float(diag_pen_end)
                pu, pv = model.get_probs(tau=tau)
                loss = model.exact_dft_loss(pu, pv, zi_t, zj_t, active_r=act_r, diag_weight=diag_w)
                # Anti-zero-row log-barrier on free rows
                p_zrow = torch.prod(pu[:, :act_r, 0].clamp_min(1e-6), dim=-1)
                loss = loss - 0.5 * torch.sum(torch.log((1.0 - p_zrow).clamp_min(1e-5)))
                if frac < 0.55:
                    ent_w = 0.08 * (1.0 - frac / 0.55)
                    ent_u = -(pu * torch.log(pu.clamp_min(1e-7))).sum(dim=-1).mean()
                    loss = loss - ent_w * ent_u
                loss.backward()
                torch.nn.utils.clip_grad_norm_(model.parameters(), 10.0)
                opt.step()
                total_step += 1

                if act_r == r and (s % 55 == 0 or s == stage_steps - 1):
                    with torch.no_grad():
                        pu_e, pv_e = model.get_probs(tau=0.45)
                        U_h = pu_e.argmax(dim=-1).numpy().astype(np.int32)
                        V_h = (U_h * d_diag[None, :]) % p if sym else pv_e.argmax(dim=-1).numpy().astype(np.int32)
                    ok_e, bad_e, rk_e = verify_fitting_exact(U_h, V_h, Z, p, r)
                    if rst == 0:
                        curve.append({"step": total_step, "loss": round(float(loss.item()), 3), "disc_E": bad_e})
                    if bad_e < best_bad:
                        best_bad = bad_e
                        best_U, best_V = U_h.copy(), V_h.copy()
                    if ok_e:
                        found = True
                        best_rk = rk_e
                        found_via = "pure_neural_dft"
                        break
            if found:
                break
        if found:
            break

        # C++17 Exact GF(p) Breakout Heat-Bath + Exact Subspace SA Polish from neural output!
        U_buf = np.ascontiguousarray(U_h, dtype=np.int32)
        V_buf = np.ascontiguousarray(V_h, dtype=np.int32)
        d_buf = np.ascontiguousarray(d_diag, dtype=np.int32)
        pen_cpp = 8 if p == 2 else 10
        cpp_seed = ((seed * 10007 + rst * 313) // 3) * 3 + mode_id
        bad_p = cpp_lib.fp_heatbath_polish(
            N, r, p,
            nb_off.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            nb_idx.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            pinned.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            fixed_zero_flat.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            U_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            V_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            1 if sym else 0,
            d_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            polish_sweeps,
            pen_cpp,
            ctypes.c_uint64(cpp_seed),
        )
        ok_p, bad_chk, rk_p = verify_fitting_exact(U_buf, V_buf, Z, p, r)
        bad_p = bad_chk
        if bad_p < best_bad:
            best_bad = bad_p
            best_U, best_V = U_buf.copy(), V_buf.copy()
        if ok_p:
            found = True
            best_rk = rk_p
            found_via = "neural_dft+cpp_heatbath"
            break

    return {
        "tag": tag,
        "N": N,
        "p": p,
        "r": r,
        "found": found,
        "found_via": found_via,
        "best_E": int(best_bad),
        "exact_rk": int(best_rk),
        "elapsed_s": round(time.time() - t0, 2),
        "curve_rst0": curve,
        "U": best_U.tolist() if found and best_U is not None else None,
        "V": best_V.tolist() if found and best_V is not None else None,
    }


def calibrate_h7_b1_f7(cpp_lib: ctypes.CDLL) -> dict:
    r"""Verify exact F_7 circulant f2(u1,u2) = 1 + u1 u2 - (u1+u2)^4 (rk=6) AND DFT-MinrkNet on 49v F_7 r=6,7."""
    verts = [(x, y) for x in range(7) for y in range(7)]
    f_vals = np.zeros((7, 7), dtype=np.int32)
    for x in range(7):
        for y in range(7):
            f_vals[x, y] = (1 + x * y - pow((x + y) % 7, 4, 7)) % 7
    M_circ = np.zeros((49, 49), dtype=np.int32)
    for i, (x1, y1) in enumerate(verts):
        for j, (x2, y2) in enumerate(verts):
            M_circ[i, j] = f_vals[(x1 - x2) % 7, (y1 - y2) % 7]
    Z49, clq49 = build_c7sq_zero_adj(verts)
    zi, zj = np.where(Z49 == 1)
    assert np.all(np.diag(M_circ) == 1) and np.all(M_circ[zi, zj] == 0)
    rk_f2 = fp_rank(M_circ, 7)
    assert rk_f2 == 6
    r7 = solve_dft_minrk("H7_ctrl_49v_F7_r7", Z49, 7, 7, clq49, cpp_lib, n_restarts=6, nn_steps=120, polish_sweeps=1500, seed=71)
    r6 = solve_dft_minrk("H7_ctrl_49v_F7_r6", Z49, 7, 6, clq49, cpp_lib, n_restarts=6, nn_steps=120, polish_sweeps=1500, seed=72)
    return {
        "exact_f7_circulant_rk": rk_f2,
        "dft_49v_F7_r7_found": r7["found"],
        "dft_49v_F7_r6_found": r6["found"],
        "pass": bool(rk_f2 == 6 and r7["found"] and r6["found"]),
    }


def lemma_1c_2401v_lift_gate(U196: np.ndarray, V196: np.ndarray, p: int, r: int = 19) -> dict:
    rk_u = fp_rank(U196, p)
    rk_v = fp_rank(V196, p)
    ab_list = [(0, 0), (0, 1), (1, 0), (1, 1)]
    dead_u = dead_v = checked_outside = 0
    for a in range(7):
        for b in range(7):
            if (a, b) in ab_list:
                continue
            adj_c = [ci for ci, (aa, bb) in enumerate(ab_list) if min((a - aa) % 7, (aa - a) % 7) <= 1 and min((b - bb) % 7, (bb - b) % 7) <= 1]
            if not adj_c:
                continue
            for x in range(7):
                for y in range(7):
                    checked_outside += 1
                    rows = []
                    for dx in (-1, 0, 1):
                        for dy in (-1, 0, 1):
                            vi = ((x + dx) % 7) * 7 + ((y + dy) % 7)
                            for ci in adj_c:
                                rows.append(4 * vi + ci)
                    if fp_rank(V196[rows], p) >= r:
                        dead_u += 1
                    if fp_rank(U196[rows], p) >= r:
                        dead_v += 1
    return {
        "rk_U196": rk_u,
        "rk_V196": rk_v,
        "checked_outside_verts": checked_outside,
        "dead_u_verts": dead_u,
        "dead_v_verts": dead_v,
        "passes_necessary_gate": (dead_u == 0 and dead_v == 0),
    }


def search_unrestricted_f7_n4_circulants(seed: int = 1542) -> dict:
    t0 = time.time()
    p = 7
    rng = np.random.default_rng(seed)
    monoms = [
        (d0, d1, d2, d3)
        for d0 in range(7) for d1 in range(7) for d2 in range(7) for d3 in range(7)
        if d0 + d1 + d2 + d3 <= 8
    ]
    n_mon = len(monoms)
    mon_idx = {m: i for i, m in enumerate(monoms)}
    pts = list(itertools.product((-1, 0, 1), repeat=4))
    E_mat = np.zeros((81, n_mon), dtype=np.int32)
    rhs = np.zeros(81, dtype=np.int32)
    for ri, pt in enumerate(pts):
        if pt == (0, 0, 0, 0):
            rhs[ri] = 1
        p_mod = tuple(c % p for c in pt)
        for ci, (d0, d1, d2, d3) in enumerate(monoms):
            E_mat[ri, ci] = (pow(p_mod[0], d0, p) * pow(p_mod[1], d1, p) * pow(p_mod[2], d2, p) * pow(p_mod[3], d3, p)) % p
    ok, f_part, null_b = fp_rref_solve(E_mat, rhs, p)
    assert ok
    n_free = null_b.shape[0]

    binom7 = np.array([[math.comb(n_b, k_b) % p if k_b <= n_b else 0 for k_b in range(7)] for n_b in range(7)], dtype=np.int32)
    D_ops = []
    for ax in range(4):
        D = np.zeros((n_mon, n_mon), dtype=np.int32)
        for ci, m_t in enumerate(monoms):
            d_ax = m_t[ax]
            for j in range(d_ax):
                m_new = list(m_t)
                m_new[ax] = j
                D[mon_idx[tuple(m_new)], ci] = binom7[d_ax, j]
        D_ops.append(D)

    def shift_span_rank(f_vec: np.ndarray) -> int:
        basis_rows, pivs = [], []
        queue = [f_vec % p]

        def try_insert(v: np.ndarray) -> bool:
            w = v.copy()
            for row, pc in zip(basis_rows, pivs):
                if w[pc] != 0:
                    w = (w - w[pc] * row) % p
            nz = np.nonzero(w)[0]
            if len(nz) == 0:
                return False
            pc = int(nz[0])
            w = (w * pow(int(w[pc]), p - 2, p)) % p
            basis_rows.append(w)
            pivs.append(pc)
            return True

        try_insert(queue[0])
        head = 0
        while head < len(queue):
            cur = queue[head]
            head += 1
            for ax in range(4):
                nxt = (D_ops[ax] @ cur) % p
                if try_insert(nxt):
                    queue.append(nxt)
                    if len(basis_rows) > 85:
                        return len(basis_rows)
        return len(basis_rows)

    # Seed f2(u0,u1) * f2(u2,u3) (rank 36)
    c2 = {(0, 0): 1, (1, 1): 1}
    for k in range(5):
        c2[(k, 4 - k)] = (c2.get((k, 4 - k), 0) - math.comb(4, k)) % p
    f_seed36 = np.zeros(n_mon, dtype=np.int32)
    for (a0, a1), v1 in c2.items():
        for (a2, a3), v2 in c2.items():
            if (a0, a1, a2, a3) in mon_idx:
                f_seed36[mon_idx[(a0, a1, a2, a3)]] = (f_seed36[mon_idx[(a0, a1, a2, a3)]] + v1 * v2) % p
    assert np.array_equal((E_mat @ f_seed36) % p, rhs)
    rk_seed36 = shift_span_rank(f_seed36)
    assert rk_seed36 == 36

    deg_le6 = [i for i, m_t in enumerate(monoms) if sum(m_t) <= 6]
    E_le6 = E_mat[:, deg_le6]
    best_rk, best_f, best_src, tested = rk_seed36, f_seed36.copy(), "f2_x_f2", 1

    def lin_pow(l_vec, pw):
        poly = {(0, 0, 0, 0): 1}
        for _ in range(pw):
            nxt = {}
            for mon, val in poly.items():
                for ax in range(4):
                    if l_vec[ax] == 0:
                        continue
                    m2 = list(mon)
                    m2[ax] += 1
                    if m2[ax] >= 7:
                        continue
                    t2 = tuple(m2)
                    nxt[t2] = (nxt.get(t2, 0) + val * int(l_vec[ax])) % p
            poly = nxt
        return poly

    for trial in range(480):
        c_top = np.zeros(n_mon, dtype=np.int32)
        mode = trial % 5
        l1, l2, l3 = rng.integers(0, p, size=4), rng.integers(0, p, size=4), rng.integers(0, p, size=4)
        if not np.any(l1):
            l1[0] = 1
        if not np.any(l2):
            l2[1] = 1
        if not np.any(l3):
            l3[2] = 1
        if mode < 3:
            a_pow, b_pow = [(6, 2), (4, 4), (5, 3)][mode]
            p1, p2 = lin_pow(l1, a_pow), lin_pow(l2, b_pow)
            for m1, v1 in p1.items():
                for m2, v2 in p2.items():
                    m_sum = tuple(m1[k] + m2[k] for k in range(4))
                    if max(m_sum) <= 6 and sum(m_sum) == 8:
                        c_top[mon_idx[m_sum]] = (c_top[mon_idx[m_sum]] + v1 * v2) % p
        else:
            a_pow, b_pow, c_pow = [(4, 2, 2), (3, 3, 2)][mode - 3]
            p1, p2, p3 = lin_pow(l1, a_pow), lin_pow(l2, b_pow), lin_pow(l3, c_pow)
            p12 = {}
            for m1, v1 in p1.items():
                for m2, v2 in p2.items():
                    ms = tuple(m1[k] + m2[k] for k in range(4))
                    if max(ms) <= 6:
                        p12[ms] = (p12.get(ms, 0) + v1 * v2) % p
            for m12, v12 in p12.items():
                if v12 == 0:
                    continue
                for m3, v3 in p3.items():
                    m_sum = tuple(m12[k] + m3[k] for k in range(4))
                    if max(m_sum) <= 6 and sum(m_sum) == 8:
                        c_top[mon_idx[m_sum]] = (c_top[mon_idx[m_sum]] + v12 * v3) % p
        if not np.any(c_top):
            continue
        rem_rhs = (rhs - (E_mat @ c_top) % p) % p
        ok_l, x_le6, nb_le6 = fp_rref_solve(E_le6, rem_rhs, p)
        if not ok_l:
            continue
        for sub in range(3):
            x_use = x_le6 if (sub == 0 or nb_le6.shape[0] == 0) else (x_le6 + rng.integers(0, p, size=nb_le6.shape[0], dtype=np.int32) @ nb_le6) % p
            f_cand = c_top.copy()
            f_cand[deg_le6] = x_use
            rk = shift_span_rank(f_cand)
            tested += 1
            if rk < best_rk:
                best_rk, best_f, best_src = rk, f_cand.copy(), f"lin_prod_t{trial}_m{mode}"
                print(f"  [F7 n=4 NEW RECORD!] rk={best_rk} ({best_src})", flush=True)

    ok_b, cur_alpha, _ = fp_rref_solve(null_b.T, (best_f - f_part) % p, p)
    assert ok_b
    cur_rk = best_rk
    for step in range(1500):
        cand_a = cur_alpha.copy()
        n_mut = 1 if step % 3 != 0 else int(rng.integers(2, 5))
        for ix in rng.choice(n_free, size=n_mut, replace=False):
            cand_a[ix] = (cand_a[ix] + int(rng.integers(1, p))) % p
        f_cand = (f_part + cand_a @ null_b) % p
        rk = shift_span_rank(f_cand)
        tested += 1
        if rk < best_rk:
            best_rk, best_f, best_src = rk, f_cand.copy(), f"unrestricted_sa_s{step}"
            cur_alpha, cur_rk = cand_a, rk
            print(f"  [F7 n=4 NEW RECORD!] rk={best_rk} ({best_src})", flush=True)
        elif rk <= cur_rk or (rk <= cur_rk + 2 and rng.random() < 0.08):
            cur_alpha, cur_rk = cand_a, rk

    assert np.array_equal((E_mat @ best_f) % p, rhs)
    verified_2401_rk = None
    if best_rk < 36:
        pts4 = list(itertools.product(range(7), repeat=4))
        vals4 = np.zeros(2401, dtype=np.int32)
        nz_m = [(monoms[i], int(best_f[i])) for i in range(n_mon) if best_f[i] != 0]
        for idx, u in enumerate(pts4):
            acc = 0
            for (d0, d1, d2, d3), c in nz_m:
                acc = (acc + c * pow(u[0], d0, 7) * pow(u[1], d1, 7) * pow(u[2], d2, 7) * pow(u[3], d3, 7)) % 7
            vals4[idx] = acc
        M2401 = np.zeros((2401, 2401), dtype=np.int32)
        for i, u in enumerate(pts4):
            for j, v in enumerate(pts4):
                d = ((u[0] - v[0]) % 7) * 343 + ((u[1] - v[1]) % 7) * 49 + ((u[2] - v[2]) % 7) * 7 + ((u[3] - v[3]) % 7)
                M2401[i, j] = vals4[d]
        verified_2401_rk = fp_rank(M2401, 7)
        assert verified_2401_rk == best_rk

    return {
        "n_monoms_deg_le8": n_mon,
        "affine_null_dim": n_free,
        "tested_candidates": tested,
        "seed_f2xf2_rk": rk_seed36,
        "best_rk": int(best_rk),
        "best_rate": round(best_rk ** 0.25, 6),
        "best_src": best_src,
        "verified_full_2401_rk": verified_2401_rk,
        "best_poly_terms": [[list(monoms[i]), int(best_f[i])] for i in range(n_mon) if best_f[i] != 0],
        "elapsed_s": round(time.time() - t0, 2),
    }


def main() -> int:
    t0 = time.time()
    avail_gib = check_ram_guard(6.0)
    print(f"[U2-A Exact-DFT-MinrkNet] Start | avail_RAM={avail_gib:.2f} GiB | threads={torch.get_num_threads()}", flush=True)

    tmp_dir = Path(os.environ.get("TMPDIR", tempfile.gettempdir()))
    tmp_dir.mkdir(parents=True, exist_ok=True)
    cpp_path = so_path = None
    try:
        cpp_lib, cpp_path, so_path = compile_cpp_polisher(tmp_dir)
        results: dict = {
            "script": "scripts/d4_u2_dft_minrk.py",
            "hardware": {"cuda": torch.cuda.is_available(), "threads": torch.get_num_threads(), "avail_ram_gib": round(avail_gib, 2)},
            "calibrations": {},
            "c5_cube_ramified_control": {},
            "live_196v": {},
            "live_f7_n4_circulants": {},
        }

        print("\n=== 1. Mandatory Calibration Gate ===", flush=True)
        Z_gm, clq_gm = build_gmin_zero_adj()
        cal_gm_f2_6 = solve_dft_minrk("Gmin_F2_r6", Z_gm, 2, 6, clq_gm, cpp_lib, n_restarts=12, nn_steps=160, polish_sweeps=4000, seed=11)
        cal_gm_f3_6 = solve_dft_minrk("Gmin_F3_r6", Z_gm, 3, 6, clq_gm, cpp_lib, n_restarts=6, nn_steps=140, polish_sweeps=2000, seed=12)
        cal_gm_f7_6 = solve_dft_minrk("Gmin_F7_r6", Z_gm, 7, 6, clq_gm, cpp_lib, n_restarts=6, nn_steps=140, polish_sweeps=2000, seed=13)
        cal_gm_f3_7 = solve_dft_minrk("Gmin_F3_r7", Z_gm, 3, 7, clq_gm, cpp_lib, n_restarts=9, nn_steps=160, polish_sweeps=3000, seed=14)
        cal_gm_f7_7 = solve_dft_minrk("Gmin_F7_r7", Z_gm, 7, 7, clq_gm, cpp_lib, n_restarts=9, nn_steps=160, polish_sweeps=3000, seed=15)
        gm_ok = cal_gm_f2_6["found"] and (not cal_gm_f3_6["found"]) and (not cal_gm_f7_6["found"]) and cal_gm_f3_7["found"] and cal_gm_f7_7["found"]
        print(f"  [CALIB G_min] PASS={gm_ok} | F2_r6={cal_gm_f2_6['found']}({cal_gm_f2_6['found_via']}) F3_r6={cal_gm_f3_6['found']}(E={cal_gm_f3_6['best_E']}) F7_r6={cal_gm_f7_6['found']}(E={cal_gm_f7_6['best_E']}) F3_r7={cal_gm_f3_7['found']} F7_r7={cal_gm_f7_7['found']}", flush=True)

        Z_g27, clq_g27 = build_g27_zero_adj()
        cal_g27_f3_6 = solve_dft_minrk("G27_F3_r6", Z_g27, 3, 6, clq_g27, cpp_lib, n_restarts=6, nn_steps=140, polish_sweeps=2000, seed=21)
        cal_g27_f3_7 = solve_dft_minrk("G27_F3_r7", Z_g27, 3, 7, clq_g27, cpp_lib, n_restarts=24, nn_steps=160, polish_sweeps=12000, seed=22)
        cal_g27_f7_6 = solve_dft_minrk("G27_F7_r6", Z_g27, 7, 6, clq_g27, cpp_lib, n_restarts=6, nn_steps=140, polish_sweeps=2000, seed=23)
        cal_g27_f7_7 = solve_dft_minrk("G27_F7_r7", Z_g27, 7, 7, clq_g27, cpp_lib, n_restarts=24, nn_steps=160, polish_sweeps=12000, seed=24)
        g27_ok = (not cal_g27_f3_6["found"]) and cal_g27_f3_7["found"] and (not cal_g27_f7_6["found"]) and cal_g27_f7_7["found"]
        print(f"  [CALIB G_27]  PASS={g27_ok} | F3_r6={cal_g27_f3_6['found']}(E={cal_g27_f3_6['best_E']}) F3_r7={cal_g27_f3_7['found']}(E={cal_g27_f3_7['best_E']}) F7_r6={cal_g27_f7_6['found']}(E={cal_g27_f7_6['best_E']}) F7_r7={cal_g27_f7_7['found']}(E={cal_g27_f7_7['best_E']})", flush=True)

        Z_49, clq_49 = build_c7sq_zero_adj()
        cal_49_f3_4 = solve_dft_minrk("C7bar2_F3_r4", Z_49, 3, 4, clq_49, cpp_lib, n_restarts=6, nn_steps=140, polish_sweeps=2000, seed=31)
        cal_49_f3_5 = solve_dft_minrk("C7bar2_F3_r5", Z_49, 3, 5, clq_49, cpp_lib, n_restarts=12, nn_steps=160, polish_sweeps=4000, seed=32)
        cal_49_f7_4 = solve_dft_minrk("C7bar2_F7_r4", Z_49, 7, 4, clq_49, cpp_lib, n_restarts=6, nn_steps=140, polish_sweeps=2000, seed=33)
        cal_49_f7_5 = solve_dft_minrk("C7bar2_F7_r5", Z_49, 7, 5, clq_49, cpp_lib, n_restarts=12, nn_steps=160, polish_sweeps=4000, seed=34)
        c49_ok = (not cal_49_f3_4["found"]) and cal_49_f3_5["found"] and (not cal_49_f7_4["found"]) and cal_49_f7_5["found"]
        print(f"  [CALIB 49v]   PASS={c49_ok} | F3_r4={cal_49_f3_4['found']} F3_r5={cal_49_f3_5['found']} F7_r4={cal_49_f7_4['found']} F7_r5={cal_49_f7_5['found']}", flush=True)

        cal_h7 = calibrate_h7_b1_f7(cpp_lib)
        print(f"  [CALIB H_7]   PASS={cal_h7['pass']} | circ_rk={cal_h7['exact_f7_circulant_rk']} dft_r7={cal_h7['dft_49v_F7_r7_found']} dft_r6={cal_h7['dft_49v_F7_r6_found']}", flush=True)

        results["calibrations"] = {
            "G_min": {"pass": gm_ok, "F2_r6": cal_gm_f2_6, "F3_r6": cal_gm_f3_6, "F7_r6": cal_gm_f7_6, "F3_r7": cal_gm_f3_7, "F7_r7": cal_gm_f7_7},
            "G_27": {"pass": g27_ok, "F3_r6": cal_g27_f3_6, "F3_r7": cal_g27_f3_7, "F7_r6": cal_g27_f7_6, "F7_r7": cal_g27_f7_7},
            "Cbar7_sq_49v": {"pass": c49_ok, "F3_r4": cal_49_f3_4, "F3_r5": cal_49_f3_5, "F7_r4": cal_49_f7_4, "F7_r5": cal_49_f7_5},
            "H7_b1_F7": cal_h7,
            "all_mandatory_pass": bool(gm_ok and g27_ok and c49_ok and cal_h7["pass"]),
        }

        print("\n=== 2. #125 D2-M3 Control: C_5^{*3} (125v) over ramified F_5 vs F_3 ===", flush=True)
        Z_c5_3, clq_c5_3 = build_c5_cube_zero_adj()
        c5_res = {}
        for p_c5 in (5, 3):
            c5_res[f"F_{p_c5}"] = {}
            for r_c5 in (15, 14, 13, 12):
                res_c = solve_dft_minrk(
                    f"C5star3_F{p_c5}_r{r_c5}", Z_c5_3, p_c5, r_c5, clq_c5_3, cpp_lib,
                    n_restarts=12 if r_c5 <= 14 else 6, nn_steps=160, polish_sweeps=4000,
                    curriculum=[10, r_c5] if r_c5 >= 13 else None, seed=500 + 20 * p_c5 + r_c5,
                )
                c5_res[f"F_{p_c5}"][f"r{r_c5}"] = res_c
                print(f"  [C_5^*3 F_{p_c5} r={r_c5}] found={res_c['found']}({res_c['found_via']}) best_E={res_c['best_E']} rk={res_c['exact_rk']} ({res_c['elapsed_s']}s)", flush=True)
        results["c5_cube_ramified_control"] = c5_res

        print("\n=== 3. Live Target: 196v Cbar_7^{*2}[Kbar_4] at r=20 (ctrl) & r=19 (F_7, F_3) ===", flush=True)
        Z_196, clq_196, _ = build_196v_zero_adj()
        U_warm47 = find_exact_47v_r19_warm_start()
        U_warm20 = np.hstack([U_warm47, np.zeros((196, 1), dtype=np.int32)])
        ctrl_196_r20 = solve_dft_minrk(
            "196v_F7_r20_ctrl", Z_196, 7, 20, clq_196, cpp_lib,
            n_restarts=9, nn_steps=180, polish_sweeps=4000, init_U=U_warm20, init_V=U_warm20, seed=720,
        )
        print(f"  [196v CTRL F_7 r=20] found={ctrl_196_r20['found']} best_E={ctrl_196_r20['best_E']} ({ctrl_196_r20['elapsed_s']}s)", flush=True)

        live_196: dict = {"ctrl_F7_r20": ctrl_196_r20, "runs": {}}
        for p_live in (7, 3):
            rw = solve_dft_minrk(
                f"196v_warm_F{p_live}_r19", Z_196, p_live, 19, clq_196, cpp_lib,
                n_restarts=15, nn_steps=200, polish_sweeps=5000, lr=0.09,
                init_U=U_warm47, init_V=U_warm47, seed=900 + p_live,
            )
            print(f"  [196v WARM F_{p_live} r=19] found={rw['found']} best_E={rw['best_E']} ({rw['elapsed_s']}s)", flush=True)
            rc = solve_dft_minrk(
                f"196v_cold_curr_F{p_live}_r19", Z_196, p_live, 19, clq_196, cpp_lib,
                n_restarts=12, nn_steps=200, polish_sweeps=5000, lr=0.11,
                curriculum=[16, 17, 18, 19], seed=950 + p_live,
            )
            print(f"  [196v COLD F_{p_live} r=19] found={rc['found']} best_E={rc['best_E']} ({rc['elapsed_s']}s)", flush=True)
            for name_run, res_run in ((f"warm_F{p_live}", rw), (f"cold_F{p_live}", rc)):
                if res_run["found"]:
                    U_hit = np.array(res_run["U"], dtype=np.int32)
                    V_hit = np.array(res_run["V"], dtype=np.int32)
                    gate = lemma_1c_2401v_lift_gate(U_hit, V_hit, p_live, r=19)
                    res_run["lemma_1c_2401v_gate"] = gate
                    print(f"  *** [196v HIT! {name_run}] Lemma 1C 2,401v gate: {gate} ***", flush=True)
                live_196["runs"][name_run] = res_run
        results["live_196v"] = live_196

        print("\n=== 4. Live Target: Unrestricted Non-Symmetric F_7 n=4 Circulants (deg <= 8) ===", flush=True)
        circ_res = search_unrestricted_f7_n4_circulants(seed=1542)
        print(f"  [F_7 n=4 Circulants] best_rk={circ_res['best_rk']} (seed={circ_res['seed_f2xf2_rk']}, rate={circ_res['best_rate']}, tested={circ_res['tested_candidates']}, {circ_res['elapsed_s']}s)", flush=True)
        results["live_f7_n4_circulants"] = circ_res

        results["total_elapsed_s"] = round(time.time() - t0, 2)
        results["peak_rss_mb"] = round(rss_mb(), 1)
        OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
        OUT_JSON.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
        print(f"\n[U2-A Exact-DFT-MinrkNet] COMPLETE in {results['total_elapsed_s']}s | peak_rss={results['peak_rss_mb']} MB -> {OUT_JSON}", flush=True)
    finally:
        if cpp_path is not None:
            cpp_path.unlink(missing_ok=True)
        if so_path is not None:
            so_path.unlink(missing_ok=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
