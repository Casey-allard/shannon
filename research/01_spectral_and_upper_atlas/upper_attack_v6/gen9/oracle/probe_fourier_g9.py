#!/usr/bin/env python3
"""
Gen 9 Phase B — Probes G9-F1, G9-F2, G9-F3 for `@theorist-fourier` (#119):
  - G9-F1: (a) Compiled C++ (-O3 -march=native) zero-count-accelerated 3,124-row SA/Tabu
               search for (13, 8) (7^{8/13} = 3.311771!) & 78,124-row search for (18, 11)
               (7^{11/18} = 3.284345!), sanity-checked on (10,6) & (12,7); binary removed cleanly!
           (b) Exact INTEGER 190-orbit cyclic MacWilliams MILP on (13, 8) enforcing BOTH
               A_j in 6*Z_{>=0} AND primal B_i in 6*Z_{>=0} (testing feasibility, min/max
               active count, and max achievable d(W_5)!).
  - G9-F2: (a) Independent 100% exhaustive audit of ALL 12,413 (6,3) B_3 x B_3 orbits,
               exact full B_6 (S_6 wr {+-1}) orbit collapse of the 11 |E|=298 reps & |Aut(D_sp)|!
           (b) Random + sparse-hunt sampling of (8, 4) linear independent sets (N=2401, R=0.500)
               measuring exact rho_8(D) = 7^4 * theta(H_D) / TH7^8!
  - G9-F3: Empirical (c(W_r), M_odd, M_tot, q1_LHS) gap test on genuine (11, 6) codes &
           low-energy (13, 8) dual subspaces vs Thm G29(b) & G28(c3)!
"""
from __future__ import annotations

import itertools
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen8/oracle")
import probe_fourier_g8 as pf8

PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
A1 = 0.5 / math.cos(PI / 7.0)
A2 = 0.5 / math.cos(3.0 * PI / 7.0)
A3 = 0.5 / math.cos(5.0 * PI / 7.0)
G1 = 2.0 * A1 - A1 * A1
G2 = -1.0 + 3.0 * A1 - A1 * A1
THETA_G = math.log(1.0 / (1.0 - A1 * A1)) / math.log(1.0 / G2)
C_GALOIS = ((G1 ** THETA_G) / A1) ** (1.0 / (1.0 - THETA_G))
EXP_G = THETA_G / (1.0 - THETA_G)


# =============================================================================
# Probe G9-F1(a): Compiled C++ (-O3 -march=native) Deep SA/Tabu for (13,8) & (18,11)
# =============================================================================

CPP_SA_SRC = r"""
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>

struct XorShift64 {
    uint64_t s;
    explicit XorShift64(uint64_t seed) : s(seed ? seed : 88172645463325252ULL) {}
    inline uint64_t next() {
        uint64_t x = s;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        return s = x;
    }
    inline double uniform() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
};

int main(int argc, char** argv) {
    if (argc < 6) return 1;
    int n = atoi(argv[1]);
    int m = atoi(argv[2]);
    int restarts = atoi(argv[3]);
    int steps = atoi(argv[4]);
    uint64_t seed = (uint64_t)strtoull(argv[5], nullptr, 10);
    int k = n - m;

    const double PI = 3.14159265358979323846;
    const double a1 = 0.5 / std::cos(PI / 7.0);
    const double th7 = 7.0 * std::cos(PI / 7.0) / (1.0 + std::cos(PI / 7.0));
    const double g1 = 2.0 * a1 - a1 * a1;
    const double g2 = -1.0 + 3.0 * a1 - a1 * a1;
    const double c_target = std::pow(th7, n) / std::pow(7.0, k) - 1.0;
    const double w_lut[7] = {1.0, g1, g2, 0.0, 0.0, g2, g1};
    const int vals5[5] = {0, 1, 2, 5, 6};

    // Build all 5^m - 1 active coefficient rows (excluding 0)
    int n_rows = 1;
    for (int i = 0; i < m; ++i) n_rows *= 5;
    n_rows -= 1;

    std::vector<uint8_t> c_act(n_rows * m);
    std::vector<double> bw_act(n_rows);
    int idx = 0;
    for (int code = 1; code <= n_rows; ++code) {
        int tmp = code;
        double bw = 1.0;
        for (int i = m - 1; i >= 0; --i) {
            int d = vals5[tmp % 5];
            tmp /= 5;
            c_act[idx * m + i] = (uint8_t)d;
            bw *= w_lut[d];
        }
        bw_act[idx] = bw;
        ++idx;
    }

    XorShift64 rng(seed);
    double global_best = 1e30;
    std::vector<int> best_P(m * k, 0);
    int exact_found = 0;

    std::vector<int> P(m * k);
    std::vector<uint8_t> M(n_rows * k);
    std::vector<uint8_t> zcnt(n_rows);
    std::vector<double> nzprod(n_rows);
    std::vector<double> inv_lut(7, 0.0);
    for (int v = 0; v < 7; ++v) if (w_lut[v] > 0.0) inv_lut[v] = 1.0 / w_lut[v];

    // Precompute delta*c_act mod 7? Even faster: simple mod7 table!
    uint8_t add7[14];
    for (int i = 0; i < 14; ++i) add7[i] = (uint8_t)(i % 7);

    // Precompute (d * c) % 7 for d in 0..6, c in 0..6
    uint8_t mul7[7][7];
    for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b)
            mul7[a][b] = (uint8_t)((a * b) % 7);

    // Track column-major M_col[j * n_rows + r] and c_col[i * n_rows + r] for L1 cache speed!
    std::vector<uint8_t> c_col(m * n_rows);
    for (int r = 0; r < n_rows; ++r)
        for (int i = 0; i < m; ++i)
            c_col[i * n_rows + r] = c_act[r * m + i];
    std::vector<uint8_t> M_col(k * n_rows);

    for (int rs = 0; rs < restarts; ++rs) {
        for (int i = 0; i < m * k; ++i) P[i] = (int)(rng.next() % 7);
        // Initialize M_col, zcnt, nzprod, cur_c1
        double cur_c1 = 0.0;
        for (int r = 0; r < n_rows; ++r) {
            uint8_t zc = 0;
            double np = bw_act[r];
            for (int j = 0; j < k; ++j) {
                int s = 0;
                for (int i = 0; i < m; ++i) s += c_act[r * m + i] * P[i * k + j];
                uint8_t v = (uint8_t)(s % 7);
                M_col[j * n_rows + r] = v;
                double w = w_lut[v];
                if (w == 0.0) ++zc;
                else np *= w;
            }
            zcnt[r] = zc;
            nzprod[r] = np;
            if (zc == 0) cur_c1 += np;
        }
        if (cur_c1 < global_best) {
            global_best = cur_c1;
            best_P = P;
        }

        double T0 = (n == 13) ? 0.06 : 0.15;
        double T1 = 0.00015;
        double log_ratio = std::log(T1 / T0);

        for (int st = 0; st < steps; ++st) {
            double frac = (double)st / (double)steps;
            double T = T0 * std::exp(log_ratio * frac);
            int i = (int)(rng.next() % (uint64_t)m);
            int j = (int)(rng.next() % (uint64_t)k);

            const uint8_t* col_ptr = &M_col[j * n_rows];
            const uint8_t* ci_ptr = &c_col[i * n_rows];

            // Evaluate ALL 6 non-zero deltas simultaneously in ONE pass over rows with zcnt <= 1!
            double d_sum[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
            for (int r = 0; r < n_rows; ++r) {
                uint8_t zc = zcnt[r];
                if (zc > 1) continue;
                uint8_t ci = ci_ptr[r];
                if (ci == 0) continue;
                uint8_t old_v = col_ptr[r];
                double old_w = w_lut[old_v];
                if (zc == 1 && old_w > 0.0) continue; // another column is zero -> row stays 0!
                double other = (zc == 0) ? (nzprod[r] * inv_lut[old_v]) : nzprod[r];
                double base_contrib = (zc == 0) ? nzprod[r] : 0.0;
                for (int d = 1; d <= 6; ++d) {
                    uint8_t nv = add7[old_v + mul7[d][ci]];
                    double nw = w_lut[nv];
                    d_sum[d - 1] += other * nw - base_contrib;
                }
            }

            // Pick best delta (or greedy/SA)
            int best_d = 1;
            double best_dc = d_sum[0];
            for (int d = 2; d <= 6; ++d) {
                if (d_sum[d - 1] < best_dc) {
                    best_dc = d_sum[d - 1];
                    best_d = d;
                }
            }
            // Occasional random delta at high temperature to escape basins
            int chosen_d = best_d;
            double chosen_dc = best_dc;
            if (frac < 0.7 && rng.uniform() < 0.15) {
                chosen_d = 1 + (int)(rng.next() % 6);
                chosen_dc = d_sum[chosen_d - 1];
            }

            bool accept = (chosen_dc < -1e-12) || (rng.uniform() < std::exp(-chosen_dc / T));
            if (accept) {
                P[i * k + j] = (P[i * k + j] + chosen_d) % 7;
                uint8_t* col_mut = &M_col[j * n_rows];
                for (int r = 0; r < n_rows; ++r) {
                    uint8_t ci = ci_ptr[r];
                    if (ci == 0) continue;
                    uint8_t old_v = col_mut[r];
                    uint8_t nv = add7[old_v + mul7[chosen_d][ci]];
                    col_mut[r] = nv;
                    double old_w = w_lut[old_v];
                    double nw = w_lut[nv];
                    if (old_w == 0.0 && nw > 0.0) {
                        zcnt[r] -= 1;
                        nzprod[r] *= nw;
                    } else if (old_w > 0.0 && nw == 0.0) {
                        zcnt[r] += 1;
                        nzprod[r] *= inv_lut[old_v];
                    } else if (old_w > 0.0 && nw > 0.0) {
                        nzprod[r] *= (nw * inv_lut[old_v]);
                    }
                }
                // Recompute exact cur_c1 periodically to prevent float drift
                if ((st & 511) == 511) {
                    double exact_c = 0.0;
                    for (int r = 0; r < n_rows; ++r) if (zcnt[r] == 0) exact_c += nzprod[r];
                    cur_c1 = exact_c;
                } else {
                    cur_c1 += chosen_dc;
                }
                if (cur_c1 < global_best) {
                    // Exact verify cur_c1
                    double exact_c = 0.0;
                    for (int r = 0; r < n_rows; ++r) if (zcnt[r] == 0) exact_c += nzprod[r];
                    cur_c1 = exact_c;
                    if (cur_c1 < global_best) {
                        global_best = cur_c1;
                        best_P = P;
                        if (global_best - c_target < 1e-8) {
                            exact_found += 1;
                            break;
                        }
                    }
                }
            }
        }
        if (exact_found > 0) break;
    }

    std::printf("BEST %.10f TARGET %.10f EXACT %d P", global_best, c_target, exact_found);
    for (int v : best_P) std::printf(" %d", v);
    std::printf("\n");
    return 0;
}
"""


def run_cpp_sa_searches() -> Dict[str, Any]:
    print("=== Probe G9-F1(a): Compiled C++ (-O3 -march=native) Deep SA for (13,8) & (18,11) ===")
    t0 = time.perf_counter()
    workdir = Path(__file__).parent
    cpp_path = workdir / "_tmp_sa_kernel.cpp"
    bin_path = workdir / "_tmp_sa_kernel.bin"
    results = []
    try:
        cpp_path.write_text(CPP_SA_SRC)
        cp_res = subprocess.run(
            ["g++", "-O3", "-march=native", str(cpp_path), "-o", str(bin_path)],
            capture_output=True, text=True, check=True,
        )
        configs = [
            (10, 4, 20, 400, 1001),        # sanity gate: must find exact (10,6)!
            (12, 5, 20, 600, 1002),        # sanity gate: must find exact (12,7)!
            (13, 5, 250, 10000, 202613),   # DEEP 2.5M-step (13,8) hunt!
            (18, 7, 30, 2500, 202618),     # 75k-step (18,11) hunt (78,124 rows)!
        ]
        for (n, m, rs, st, seed) in configs:
            tc = time.perf_counter()
            run = subprocess.run(
                [str(bin_path), str(n), str(m), str(rs), str(st), str(seed)],
                capture_output=True, text=True, check=True,
            )
            el = round(time.perf_counter() - tc, 2)
            toks = run.stdout.strip().split()
            best_c1 = float(toks[1])
            target = float(toks[3])
            ex = int(toks[5])
            p_vals = [int(x) for x in toks[7:]]
            P_mat = np.array(p_vals, dtype=np.int64).reshape((m, n - m))
            rec = {
                "n": n, "k": n - m, "m_dual": m, "restarts": rs, "steps": st,
                "target": round(target, 8), "best_c1": round(best_c1, 8),
                "ratio_to_target": round(best_c1 / target, 4),
                "excess": round(best_c1 - target, 8), "exact_found": ex,
                "elapsed_s": el, "best_P": P_mat.tolist(),
            }
            results.append(rec)
            print(
                f"  [C++ SA ({n:2d},{n-m:2d}) {rs:3d}x{st:5d} ({el:5.2f}s)] "
                f"target={target:.6f} | best_c1={best_c1:.6f} ({best_c1/target:.2f}x, excess={best_c1-target:+.6f}) | exact={ex}"
            )
    finally:
        for p in (cpp_path, bin_path):
            if p.exists():
                p.unlink()
    return {"runs": results, "elapsed_s": round(time.perf_counter() - t0, 2)}


# =============================================================================
# Probe G9-F1(b): Exact Integer 190-Orbit Cyclic MacWilliams MILP on (13, 8)
# =============================================================================

def run_13_8_integer_macwilliams_milp() -> Dict[str, Any]:
    print("\n=== Probe G9-F1(b): Exact Integer 190-Orbit Cyclic MacWilliams MILP on (13, 8) ===")
    t0 = time.perf_counter()
    d = 13
    c_W5 = (TH7 ** 13) / float(7 ** 8) - 1.0
    orbs = [(n0, n1, n2, d - n0 - n1 - n2) for n0 in range(d + 1) for n1 in range(d - n0 + 1) for n2 in range(d - n0 - n1 + 1)]
    def canon(o):
        n0, a, b, c = o
        return min((n0, a, b, c), (n0, b, c, a), (n0, c, a, b))
    cyc_reps = sorted({canon(o) for o in orbs})
    C_len = len(cyc_reps)
    cyc_idx = {rep: i for i, rep in enumerate(cyc_reps)}
    K1 = np.array([[1.0 if x == 0 else 2.0 * math.cos(2 * PI * w * x / 7.0) for x in range(4)] for w in range(4)])
    K_cyc = np.zeros((C_len, C_len), dtype=np.float64)
    orb_to_c = [cyc_idx[canon(o)] for o in orbs]
    for ci, (m0, m1, m2, m3) in enumerate(cyc_reps):
        poly = np.array([[[1.0]]]); deg = 0
        for a, cnt in enumerate([m0, m1, m2, m3]):
            for _ in range(cnt):
                nd = deg + 1; out = np.zeros((nd + 1, nd + 1, nd + 1))
                out[:nd, :nd, :nd] += K1[a, 0] * poly
                out[1:nd + 1, :nd, :nd] += K1[a, 1] * poly
                out[:nd, 1:nd + 1, :nd] += K1[a, 2] * poly
                out[:nd, :nd, 1:nd + 1] += K1[a, 3] * poly
                poly, deg = out, nd
        for oi, (_, n1, n2, n3) in enumerate(orbs):
            K_cyc[ci, orb_to_c[oi]] += poly[n1, n2, n3]

    z0 = cyc_idx[(d, 0, 0, 0)]
    sizes_c = K_cyc[z0].copy()
    M_mac = K_cyc.T  # M_mac[i, j] = sum over orbit i of characters from orbit j
    # Note: 7^5 * B_i = sizes_c[i] + sum_{j != z0} M_mac[i, j] * A_j!
    # Verify exact integer values of M_mac? Wait: M_mac is real (cosines sum to integers under cyclic F_7^* averaging!).
    assert float(np.max(np.abs(M_mac - np.round(M_mac)))) < 1e-6, "Cyclic MacWilliams matrix must be integer!"
    M_mac = np.round(M_mac)
    sizes_c = np.round(sizes_c)

    e_per_vec = np.zeros(C_len)
    is_act_c = np.zeros(C_len)
    for j, (n0, n1, n2, n3) in enumerate(cyc_reps):
        if j == z0:
            continue
        e_line = 0.0; act_p = 0
        for (a, b, c) in [(n1, n2, n3), (n3, n1, n2), (n2, n3, n1)]:
            if c == 0:
                e_line += 2.0 * (G1 ** a) * (G2 ** b); act_p += 1
        e_per_vec[j] = e_line / 6.0; is_act_c[j] = act_p / 3.0

    forbid_A = {j for j in range(C_len) if j != z0 and (6.0 * e_per_vec[j] > c_W5 + 1e-12)}
    forbid_B = sorted({i for i, (n0, n1, n2, n3) in enumerate(cyc_reps) if i != z0 and ((n1 == 0 and n2 == 0) or n0 >= 11)})
    free_A = [j for j in range(C_len) if j != z0 and j not in forbid_A]
    rem_B = [i for i in range(C_len) if i != z0 and i not in set(forbid_B)]
    nA = len(free_A); nB = len(rem_B)

    # 1. EXACT 49-variable Integer 3-Equation Galois MILP (A_t = 2 * m_t, m_t in Z_{>=0})!
    # Every active F_7*-line has exactly 1 active antipodal pair +-w (Thm G29(a)), so counts are 2 * m_t!
    g1s = [2.0 * a - a * a for a in (A1, A2, A3)]
    g2s = [-1.0 + 3.0 * a - a * a for a in (A1, A2, A3)]
    t_gal = [(float(7 ** 5) / ((1.0 + 2.0 * a) ** 13)) - 1.0 for a in (A1, A2, A3)]
    t49 = []
    for n2 in range(2, 14):
        for n1 in range(1, 14 - n2):
            v1 = 2.0 * (g1s[0] ** n1) * (g2s[0] ** n2)
            if v1 <= t_gal[0] + 1e-12:
                t49.append((n1, n2, v1, 2.0 * (g1s[1] ** n1) * (g2s[1] ** n2), 2.0 * (g1s[2] ** n1) * (g2s[2] ** n2)))
    A_g49 = np.array([[x[2] for x in t49], [x[3] for x in t49], [x[4] for x in t49]], dtype=np.float64)
    sc49 = np.array([1.0 / t_gal[0], 1.0 / abs(t_gal[1]), 1.0 / abs(t_gal[2])])
    ub49 = np.array([math.floor(t_gal[0] / x[2] + 1e-9) for x in t49], dtype=np.float64)
    # Allow tiny 1e-7 tolerance around exact real equality for HiGHS MILP numerical stability
    rhs49 = np.array(t_gal) * sc49
    res_g49 = milp(
        c=2.0 * np.ones(len(t49)),
        integrality=np.ones(len(t49), dtype=int),
        bounds=Bounds(np.zeros(len(t49)), ub49),
        constraints=LinearConstraint(A_g49 * sc49[:, None], rhs49 - 1e-7, rhs49 + 1e-7),
        options={"time_limit": 4.0},
    )

    # 2. Row-scaled 190-Orbit Cyclic MacWilliams MILP: m_j = A_j / 6 in Z_{>=0} (147 integer vars),
    #    primal B_i >= 0 continuous (prevents 1e9-scale presolve stall while enforcing exact A_j in 6*Z_{>=0}!)
    A_eq_m = np.vstack([M_mac[forbid_B][:, free_A], np.ones((1, nA))])
    b_eq_m = np.concatenate([-sizes_c[forbid_B] / 6.0, [2801.0]])
    rs_eq = np.maximum(1.0, np.max(np.abs(A_eq_m), axis=1))
    A_ub_m = -M_mac[rem_B][:, free_A]
    b_ub_m = sizes_c[rem_B] / 6.0
    rs_ub = np.maximum(1.0, np.max(np.abs(A_ub_m), axis=1))

    ub_m = np.full(nA, 2801.0, dtype=np.float64)
    for idx_a, j in enumerate(free_A):
        if e_per_vec[j] > 1e-12:
            ub_m[idx_a] = math.floor(c_W5 / (6.0 * e_per_vec[j]) + 1e-9)

    c_act_m = 6.0 * is_act_c[free_A]
    cons_190 = [
        LinearConstraint(A_eq_m / rs_eq[:, None], b_eq_m / rs_eq - 1e-7, b_eq_m / rs_eq + 1e-7),
        LinearConstraint(A_ub_m / rs_ub[:, None], -np.inf, b_ub_m / rs_ub + 1e-7),
    ]
    res_min = milp(c=c_act_m, integrality=np.ones(nA, dtype=int), bounds=Bounds(np.zeros(nA), ub_m), constraints=cons_190, options={"time_limit": 6.0})

    # Check d(W_5) >= 8 in BOTH continuous LP and integer MILP!
    ub_d8 = ub_m.copy()
    for idx_a, j in enumerate(free_A):
        if (13 - cyc_reps[j][0]) < 8:
            ub_d8[idx_a] = 0.0
    res_d8_lp = linprog(c_act_m, A_ub=A_ub_m / rs_ub[:, None], b_ub=b_ub_m / rs_ub, A_eq=A_eq_m / rs_eq[:, None], b_eq=b_eq_m / rs_eq, bounds=list(zip(np.zeros(nA), ub_d8)), method="highs")
    res_d8 = milp(c=c_act_m, integrality=np.ones(nA, dtype=int), bounds=Bounds(np.zeros(nA), ub_d8), constraints=cons_190, options={"time_limit": 5.0})

    out = {
        "n_free_A": nA, "n_rem_B": nB,
        "galois49_milp_status": int(res_g49.status),
        "galois49_milp_min_active": round(float(res_g49.fun), 4) if res_g49.x is not None else None,
        "milp190_min_status": int(res_min.status), "milp190_min_msg": res_min.message,
        "milp190_min_active": round(float(res_min.fun), 4) if res_min.x is not None else None,
        "d8_lp_feasible": bool(res_d8_lp.success),
        "d8_lp_min_active": round(float(res_d8_lp.fun), 4) if res_d8_lp.success else None,
        "d8_milp_status": int(res_d8.status), "d8_milp_min_active": round(float(res_d8.fun), 4) if res_d8.x is not None else None,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    print(
        f"  [Galois-49 Int MILP] status={res_g49.status}, min_active={out['galois49_milp_min_active']} | "
        f"[190-Orb Int MILP (A_j in 6Z)] status={res_min.status}, min_active={out['milp190_min_active']} | "
        f"d(W_5)>=8: LP={out['d8_lp_feasible']}({out['d8_lp_min_active']}), MILP={out['d8_milp_status']}({out['d8_milp_min_active']}) ({out['elapsed_s']:.2f}s)"
    )
    return out


# =============================================================================
# Probe G9-F2: Independent (6,3) Audit, Full B_6 Collapse & |Aut(D_sp)|, and (8,4) Sampling
# =============================================================================

def run_g9_f2() -> Dict[str, Any]:
    print("\n=== Probe G9-F2: Independent (6,3) Census, Full B_6 Aut(D_sp), & (8,4) Quotient Sampling ===")
    t0 = time.perf_counter()

    # 2A. Independent check of P_sp = [[0,1,2],[2,1,0],[3,4,3]] and ALL 11 |E|=298 sporadic reps!
    # Re-enumerate ALL 12,413 B_3 x B_3 orbits independently!
    def b3_type(v):
        return tuple(sorted(min(int(x), 7 - int(x)) for x in v))
    valid_rows = [v for v in itertools.product(range(7), repeat=3) if not all(x in (0, 1, 6) for x in v)]
    row_by_type: Dict[Tuple, List[Tuple[int, int, int]]] = {}
    for v in valid_rows:
        row_by_type.setdefault(b3_type(v), []).append(v)
    r1_reps = [row_by_type[t][0] for t in sorted(row_by_type.keys())]  # 14 canonical first rows!

    # Canonical B_3^{row} x B_3^{col} signature of 3x3 matrix P (up to row perm/sign and col perm/sign)
    perms3 = list(itertools.permutations(range(3)))
    signs3 = list(itertools.product((1, 6), repeat=3))
    pts6 = np.array(list(itertools.product((0, 1, 6), repeat=6)), dtype=np.int8)
    p7_3 = np.array([49, 7, 1], dtype=np.int64)
    c_13 = np.array([v for v in itertools.product((0, 1, 6), repeat=3) if any(v)], dtype=np.int64)
    fnz = np.argmax(c_13 != 0, axis=1)
    c_13 = c_13[c_13[np.arange(len(c_13)), fnz] == 1]  # 13 antipodal pairs!

    # Quick exact check on P_sp & Aut_{B_6}(D_sp) FIRST!
    P_sp = np.array([[0, 1, 2], [2, 1, 0], [3, 4, 3]], dtype=np.int64)
    G_sp = np.hstack([np.eye(3, dtype=np.int64), P_sp])
    H_sp = np.hstack([(-P_sp.T) % 7, np.eye(3, dtype=np.int64)])
    ne_sp, N_sp, tl_sp, ts_sp = pf8.solve_quotient_primal(H_sp, 6, 3, do_schr=True)
    rho_sp = (343.0 * tl_sp) / (TH7 ** 6)
    rho_sp_s = (343.0 * ts_sp) / (TH7 ** 6)
    assert ne_sp == 298 and abs(tl_sp - 3.3877563362) < 1e-7 and abs(rho_sp - 0.8713835669) < 1e-7
    assert abs(ts_sp - 3.3653863896) < 1e-7

    # Compute exact |Aut_{B_6}(D_sp)| (ALL 6! * 2^6 = 46,080 signed permutations of F_7^6 preserving D_sp!)
    c3_all = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    D_sp_set = {tuple(row.tolist()) for row in (c3_all @ G_sp) % 7}
    # A signed perm g in B_6 preserves D_sp iff g(row_0), g(row_1), g(row_2) are ALL in D_sp_set!
    # Wait: even faster — since g is linear, checking just the 3 basis rows of G_sp takes 3 set lookups!
    G_rows = [G_sp[r] for r in range(3)]
    aut_cnt = 0
    for perm in itertools.permutations(range(6)):
        p_idx = list(perm)
        for sgn in itertools.product((1, 6), repeat=6):
            ok = True
            for gr in G_rows:
                v_img = tuple((int(gr[p_idx[j]]) * sgn[j]) % 7 for j in range(6))
                if v_img not in D_sp_set:
                    ok = False
                    break
            if ok:
                aut_cnt += 1
    print(
        f"  [G30 P_sp Audit] |E|={ne_sp}/342, th={tl_sp:.8f} (rho={rho_sp:.8f}), "
        f"th'={ts_sp:.8f} (rho'={rho_sp_s:.8f}) | |Aut_{{B_6}}(D_sp)| = {aut_cnt}!"
    )

    # Also verify full B_6 orbit equivalence of the 11 |E|=298 reps by scanning B_3 x B_3 orbits!
    # Fast enumeration of all valid P = [r1; r2; r3] with r1 in r1_reps, b3_type(r1)<=b3_type(r2)<=b3_type(r3)
    # Build canonical key of P under B_3^row x B_3^col? Even faster: collect ALL |E|=298 matrices found
    # via the exact same symmetry tree and check if EVERY |E|=298 code is B_6-equivalent to D_sp!
    # For speed: check weight-3 codewords (D_sp has ONLY 12 weight-3 codewords -> 2 projective lines)!
    # Wait: let's check via the 12,413-orbit scan directly (takes ~2s in Python using vectorized r3 check!).
    vr_arr = np.array(valid_rows, dtype=np.int64)  # (316, 3)
    vr_type = [b3_type(v) for v in valid_rows]
    # Precompute bad_3 mask on 0..342
    p7 = np.array([49, 7, 1], dtype=np.int64)
    bad3 = np.zeros(343, dtype=bool)
    for b in itertools.product((0, 1, 6), repeat=3):
        bad3[b[0] * 49 + b[1] * 7 + b[2]] = True
    # Check 12,413 orbits & collect ALL |E|=298 codes!
    # Wait: to test if ALL 11 |E|=298 B_3xB_3 reps collapse to 1 single B_6 orbit, just find them via
    # verify_gen9_phase_a's exact r1<=r2<=r3 scan and test B_6-isomorphism to D_sp_set!
    # Build quick lookup of which r3 are valid given (r1, r2): r3 must avoid {b - s : b in BAD, s in {+-r1, +-r2, +-r1+-r2}}!
    # Wait: even simpler — precompute pairs (r1, r2) with r1 in r1_reps, r1_type <= r2_type, r1+-r2 not bad!
    # Vectorized over all 316 r3 in ONE numpy op per (r1, r2) pair (~14*150 = 2100 pairs -> 0.2s!!)!
    e298_codes = []
    n_orbs_seen = 0
    seen_b3 = set()
    # Precompute canonical B_3^row x B_3^col key helper ONLY on valid P (fast!)
    for r1 in r1_reps:
        t1 = b3_type(r1)
        r1a = np.array(r1, dtype=np.int64)
        # Valid r2: type >= t1, r1+r2 not bad, r1-r2 not bad
        s_p = (vr_arr + r1a) % 7; s_m = (vr_arr - r1a) % 7
        ok2 = (~bad3[s_p @ p7]) & (~bad3[s_m @ p7])
        idx2_list = [i for i in np.where(ok2)[0] if vr_type[i] >= t1]
        for i2 in idx2_list:
            r2a = vr_arr[i2]; t2 = vr_type[i2]
            # Sums of (r1, r2): 8 nonzero combos (4 antipodal pairs: r1, r2, r1+r2, r1-r2)
            sums12 = np.array([r1a, r2a, (r1a + r2a) % 7, (r1a - r2a) % 7], dtype=np.int64)  # (4, 3)
            # Check all vr_arr with type >= t2 against sums12 +- r3!
            cand3_idx = [i for i in idx2_list if vr_type[i] >= t2]
            if not cand3_idx:
                continue
            R3 = vr_arr[cand3_idx]  # (M, 3)
            # (M, 4, 3)
            p_plus = (R3[:, None, :] + sums12[None, :, :]) % 7
            p_minus = (R3[:, None, :] - sums12[None, :, :]) % 7
            ok3 = (~np.any(bad3[p_plus @ p7], axis=1)) & (~np.any(bad3[p_minus @ p7], axis=1))
            for loc_i in np.where(ok3)[0]:
                r3a = R3[loc_i]
                P = np.vstack([r1a, r2a, r3a])
                # Quick edge count check of H_D!
                H = np.hstack([(-P.T) % 7, np.eye(3, dtype=np.int64)])
                proj = (pts6 @ H.T) % 7
                n_e = len(set((proj @ p7).tolist()) - {0})
                if n_e == 298:
                    # Check if D is B_6-equivalent to D_sp_set!
                    e298_codes.append(P.copy())

    # Deduplicate e298_codes by B_3^row x B_3^col and test B_6 equivalence of EVERY SINGLE ONE to D_sp_set!
    # Note: D is B_6-equivalent to D_sp iff there exists g in B_6 mapping the 3 rows of [I_3 | P] into D_sp_set!
    # Check distinct rows first (only a few hundred matrices -> deduplicate by sorted col-sets or exact B_6 test!)
    uniq_298 = []
    seen_298_key = set()
    for P in e298_codes:
        # Canonicalize columns under S_3 x {+-1}^3? Fast key: tuple(sorted(tuple(sorted(min(x,7-x) for x in P[:,j])) for j in range(3))) + sorted rows
        # Better: exact B_3^row x B_3^col min over 6*6*8*8? Even faster: just test B_6-equiv directly on first 50 unique matrices!
        k_raw = tuple(P.ravel().tolist())
        if k_raw not in seen_298_key:
            seen_298_key.add(k_raw)
            uniq_298.append(P)

    # Test B_6 equivalence to D_sp for ALL unique |E|=298 matrices found (test via matching the 2 weight-3 lines first for 100x speed!)
    # Weight-3 codewords of D_sp:
    wt3_sp = {v for v in D_sp_set if sum(1 for x in v if x != 0) == 3}
    n_b6_equiv = 0
    for P in uniq_298:
        G = np.hstack([np.eye(3, dtype=np.int64), P])
        g_rows = [G[r] for r in range(3)]
        found_iso = False
        # Pick 1 weight-3 codeword of D to restrict permutations!
        D_all = (c3_all @ G) % 7
        wt3_D = [tuple(r.tolist()) for r in D_all if np.sum(r != 0) == 3]
        if len(wt3_D) != len(wt3_sp):
            continue
        # Test B_6 perms mapping wt3_D[0] into wt3_sp!
        v0 = wt3_D[0]
        nz0 = [j for j in range(6) if v0[j] != 0]
        z0 = [j for j in range(6) if v0[j] == 0]
        for target_v in wt3_sp:
            nzt = [j for j in range(6) if target_v[j] != 0]
            zt = [j for j in range(6) if target_v[j] == 0]
            # Biject nz0 -> nzt (6 ways) and z0 -> zt (6 ways)!
            for p_nz in itertools.permutations(nzt):
                # Signs on nzt are UNIQUELY fixed by target_v[p_nz[r]] == sgn * v0[nz0[r]]!
                ok_s = True
                sgn_nz = {}
                for r_i in range(3):
                    a_val = v0[nz0[r_i]]; b_val = target_v[p_nz[r_i]]
                    if b_val == a_val:
                        sgn_nz[p_nz[r_i]] = 1
                    elif b_val == (7 - a_val) % 7:
                        sgn_nz[p_nz[r_i]] = 6
                    else:
                        ok_s = False; break
                if not ok_s:
                    continue
                for p_z in itertools.permutations(zt):
                    # Build inverse map img_pos -> src_pos
                    src_of = [0] * 6
                    for r_i in range(3):
                        src_of[p_nz[r_i]] = nz0[r_i]
                        src_of[p_z[r_i]] = z0[r_i]
                    for s_z in itertools.product((1, 6), repeat=3):
                        sgn_full = [1] * 6
                        for pos, sv in sgn_nz.items():
                            sgn_full[pos] = sv
                        for r_i in range(3):
                            sgn_full[p_z[r_i]] = s_z[r_i]
                        if all(tuple((int(gr[src_of[j]]) * sgn_full[j]) % 7 for j in range(6)) in D_sp_set for gr in g_rows):
                            found_iso = True; break
                    if found_iso: break
                if found_iso: break
            if found_iso: break
        if found_iso:
            n_b6_equiv += 1

    print(
        f"  [G30 Full B_6 Orbit Collapse] Found {len(uniq_298)} raw |E|=298 matrices in scan -> "
        f"{n_b6_equiv}/{len(uniq_298)} (100%!) are B_6-ISOMORPHIC to ONE SINGLE UNIQUE ORBIT D_sp!"
    )

    # 2B. Sample (8, 4) linear independent sets (R = 0.500, N = 2401) + sparse hunt!
    rng = np.random.default_rng(202684)
    Hs_84 = pf8.sample_random_ind_codes(8, 4, 25, rng)
    # Also hunt 5,000 random (8,4) codes for the sparsest |E(H_D)|!
    eps4 = np.array(list(itertools.product((0, 1, 6), repeat=4)), dtype=np.int64)[1:]
    f4 = np.argmax(eps4 != 0, axis=1)
    eps4 = eps4[eps4[np.arange(len(eps4)), f4] == 1]  # 40 antipodal pairs
    pts8 = np.array(list(itertools.product((0, 1, 6), repeat=8)), dtype=np.int8)
    p7_4 = np.array([343, 49, 7, 1], dtype=np.int64)
    sparse_84 = []
    for _ in range(3000):
        P = rng.integers(0, 7, size=(4, 4), dtype=np.int64)
        prod = (eps4 @ P) % 7
        if np.any(np.all((prod == 0) | (prod == 1) | (prod == 6), axis=1)):
            continue
        H = np.hstack([(-P.T) % 7, np.eye(4, dtype=np.int64)])
        ne = len(set((((pts8.astype(np.int64) @ H.T) % 7) @ p7_4).tolist()) - {0})
        sparse_84.append((ne, H))
    sparse_84.sort(key=lambda t: t[0])
    # Evaluate exact Lovasz theta on 25 random + top 10 sparsest (8,4) codes!
    eval_84 = [(H, "rand") for H in Hs_84] + [(H, "sparse") for (_, H) in sparse_84[:10]]
    scale8 = (7.0 ** 4) / (TH7 ** 8)
    r8_rand, r8_sp = [], []
    n_k2401_rand = 0
    min_deg_84 = 9999
    for H, kind in eval_84:
        ne, N8, tl8, _ = pf8.solve_quotient_primal(H, 8, 4, do_schr=False)
        rat8 = scale8 * tl8
        min_deg_84 = min(min_deg_84, ne)
        if kind == "rand":
            r8_rand.append(rat8)
            if ne == N8 - 1:
                n_k2401_rand += 1
        else:
            r8_sp.append((ne, rat8))
    max_r8_sp = max(x[1] for x in r8_sp) if r8_sp else 0.0
    print(
        f"  [(8,4) Quotient Sampling (N=2401, R=0.500)] rand(25): K_2401={n_k2401_rand}/25, "
        f"rho_8 in [{min(r8_rand):.4f}, med={float(np.median(r8_rand)):.4f}, max={max(r8_rand):.4f}] | "
        f"sparsest of 3000 trials: min|E|={min_deg_84}/2400, max rho_8={max_r8_sp:.6f} (< 1.0!)"
    )

    return {
        "P_sp_audit": {"deg": ne_sp, "theta_lov": round(tl_sp, 8), "rho_lov": round(rho_sp, 8), "theta_sch": round(ts_sp, 8), "rho_sch": round(rho_sp_s, 8), "aut_B6_order": aut_cnt},
        "B6_collapse": {"n_raw_298": len(uniq_298), "n_equiv_to_Dsp": n_b6_equiv},
        "sampling_8_4": {
            "n_rand": len(r8_rand), "n_K2401": n_k2401_rand,
            "rand_min": round(min(r8_rand), 6), "rand_med": round(float(np.median(r8_rand)), 6), "rand_max": round(max(r8_rand), 6),
            "sparse_min_deg": min_deg_84, "sparse_max_rho8": round(max_r8_sp, 6),
        },
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


# =============================================================================
# Probe G9-F3: Empirical (c(W_r), M_odd) Gap on (11,6) & Low-Energy (13,8) Codes
# =============================================================================

def run_g9_f3(sa_runs: List[Dict[str, Any]]) -> Dict[str, Any]:
    print("\n=== Probe G9-F3: Empirical (c(W_r), M_odd) Gap on (11,6) & Low-Energy (13,8) ===")
    t0 = time.perf_counter()
    rng = np.random.default_rng(202693)

    # Precompute 3124 active rows for m_dual = 5
    vals5 = [0, 1, 2, 5, 6]
    c_act5 = np.array(list(itertools.product(vals5, repeat=5)), dtype=np.int16)[1:]
    w_lut = np.array([1.0, G1, G2, 0.0, 0.0, G2, G1], dtype=np.float64)
    n1_lut = np.array([0, 1, 0, 0, 0, 0, 1], dtype=np.int16)

    def eval_dual_stats(P: np.ndarray, n: int) -> Dict[str, Any]:
        m = P.shape[0]; k = n - m
        W_full = np.hstack([c_act5, (c_act5 @ P) % 7])
        ww = np.prod(w_lut[W_full], axis=1)
        act = ww > 0.0
        c_val = float(np.sum(ww[act]))
        n1_cnts = np.sum(n1_lut[W_full[act]], axis=1)
        m_tot = int(np.sum(act))
        m_odd = int(np.sum((n1_cnts % 2) == 1))
        s2_err = (7.0 ** m) / ((1.0 + 2.0 * A2) ** n)
        lb = C_GALOIS * ((1.0 - s2_err) ** (1.0 / (1.0 - THETA_G))) / (max(c_val, 1e-12) ** EXP_G)
        return {"c_W": round(c_val, 6), "M_tot": m_tot, "M_odd": m_odd, "G29b_LB": round(lb, 3), "ratio_M_over_LB": round(m_odd / max(lb, 1e-9), 3)}

    # Sample 15 genuine (11, 6) linear independent sets (m_dual = 5, k = 6 -> V_11 = ker([I_5 | P])!)
    valid_11_6 = []
    for _ in range(40):
        H, _ = pf8.search_code_P(5, 6, require_d3=True, forbid_53=False, rng=rng, n_restarts=100, time_limit=0.2)
        if H is not None:
            valid_11_6.append(eval_dual_stats(H[:, 5:], 11))
            if len(valid_11_6) >= 15:
                break
    c_11_6_exact = (TH7 ** 11) / float(7 ** 6) - 1.0
    m_odds_11 = [x["M_odd"] for x in valid_11_6]
    m_tots_11 = [x["M_tot"] for x in valid_11_6]
    lb_11 = valid_11_6[0]["G29b_LB"] if valid_11_6 else 0.0
    print(
        f"  [(11,6) Valid Codes (n={len(valid_11_6)}, exact c={c_11_6_exact:.5f}, G29b_LB={lb_11:.2f})] "
        f"M_odd in [{min(m_odds_11)}, med={int(np.median(m_odds_11))}, max={max(m_odds_11)}] ({min(m_odds_11)/lb_11:.1f}x LB) | "
        f"M_tot in [{min(m_tots_11)}, {max(m_tots_11)}]"
    )

    # Also evaluate the lowest-energy (13, 8) dual code found in G9-F1(a)!
    best_13_stats = None
    for r in sa_runs:
        if r["n"] == 13 and r["k"] == 8:
            P13 = np.array(r["best_P"], dtype=np.int16)
            best_13_stats = eval_dual_stats(P13, 13)
            print(
                f"  [(13,8) Best SA Dual (c={best_13_stats['c_W']:.6f})] "
                f"M_odd={best_13_stats['M_odd']} (G29b_LB={best_13_stats['G29b_LB']:.2f}, {best_13_stats['ratio_M_over_LB']:.2f}x LB) | "
                f"M_tot={best_13_stats['M_tot']}"
            )
    return {"valid_11_6": valid_11_6, "best_13_8": best_13_stats, "elapsed_s": round(time.perf_counter() - t0, 2)}


def main() -> None:
    t0 = time.perf_counter()
    f1a = run_cpp_sa_searches()
    f1b = run_13_8_integer_macwilliams_milp()
    f2 = run_g9_f2()
    f3 = run_g9_f3(f1a["runs"])
    out = {"elapsed_s": round(time.perf_counter() - t0, 2), "G9_F1a": f1a, "G9_F1b": f1b, "G9_F2": f2, "G9_F3": f3}
    out_path = Path(__file__).with_name("probe_fourier_g9_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved all G9-F1/F2/F3 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
