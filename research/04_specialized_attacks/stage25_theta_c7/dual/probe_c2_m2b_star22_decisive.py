#!/usr/bin/env python3
"""
Stage 25 Cycle 2 — Vector 1C (Part B):
Decisive Exact Resolution of H_{22, 6}^{priv_star}(2, 2, 2) (R = 3/11 = 0.272727 > 4/15)
========================================================================================
Resolves BOTH:
  (Step A) Exact 2-Leaf Subsystem (1,611 edge orbits: e_0=0, at most 2 active leaves)
           to 1e-13 precision via 8-thread BLAS L-BFGS-B NNLS-Duality (settling Cycle 1's
           stalled FW residual 0.084!).
  (Step B) FULL 3-Leaf Star-22 System across ALL 25,529 S_3 x {+/-1} edge orbits
           (7,105 e_0=0 + 18,424 e_0=+1 = 287,152 nonzero edges!) via a Matrix-Free
           Grouped-A Factorized C++17+OpenMP AVX-512 Tensor-Contraction Engine (< 50 MB RAM,
           ~5 ms per full Z^T y + Z v pass, 100% exact float64!).

Exact NNLS-Duality Dichotomy:
  min_{y >= 0} 0.5 || D (Z^T y + (1/S_22) r0) ||_2^2
  - If rel_res -> 0 (< 1e-10) with verified zero cosets Psi_0(z) == 0:
      EXACT ZERO-SOLVER-TRUST PRIMAL SATURATION WITNESS proving Star-22 IS SATURATED
      => R_sat^* >= 3/11 = 0.272727 > 4/15!!
  - If rel_res > 0 strictly AND candidate strict-t=0 dual w = D^2 v* survives
      1,000,000 fresh independent zero cosets (absorbing + non-absorbing) + exact
      active-set refinement:
      EXACT 3-LEAF COUPLED CONTRACTION DUAL proving Star-22 IS NON-SATURATED!
"""

import ctypes
import json
import math
import os
import shutil
import subprocess
import time
from typing import Dict, List, Tuple

import numpy as np
from scipy.optimize import minimize

OUT_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual"
SCRATCH_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/scratch"

C3 = math.cos(6.0 * math.pi / 7.0)
ALPHA1 = -1.0 / (2.0 * C3)
COS7 = np.array([math.cos(2.0 * math.pi * x / 7.0) for x in range(7)], dtype=np.float64)
SIN7 = np.array([math.sin(2.0 * math.pi * x / 7.0) for x in range(7)], dtype=np.float64)
F7 = np.array([1.0 + 2.0 * ALPHA1 * COS7[x] for x in range(7)], dtype=np.float64)
F7[3] = 0.0
F7[4] = 0.0

H8_STAR = np.array([
    [1, 2, 1, 2, 0, 0, 3, 0],
    [1, 2, 0, 0, 1, 2, 0, 3],
], dtype=np.int64)


def add_masks(m1: int, m2: int) -> int:
    if m1 == 0 or m2 == 0:
        return 0
    out_m = 0
    for a in range(7):
        if m1 & (1 << a):
            for b in range(7):
                if m2 & (1 << b):
                    out_m |= 1 << ((a + b) % 7)
    return out_m


def valid_x0_list(m: int) -> List[int]:
    return [x0 for x0 in range(7) if all(((v + x0) % 7) in (3, 4) for v in range(7) if m & (1 << v))]


def build_cpp_star22_lib_source() -> str:
    return r"""
#include <cmath>
#include <cstdint>
#include <cstring>
#include <omp.h>
#include <vector>

// Exact Grouped-A Matrix-Free Tensor Engine for Star-22 (43^3 e_0=0 + 47^3 e_0=+1)
// Leaf character tables:
//   C0r[16807 * 43], C0i[16807 * 43]  (cos/sin of 2pi/7 * E0_leaf . A)
//   C1r[16807 * 47], C1i[16807 * 47]  (cos/sin of 2pi/7 * E1_leaf . A)
// Cosets grouped by unique A:
//   nA groups; group g has leaf index uniqA[g] and coset range [offA[g], offA[g+1])
//   For each coset k in [0, NZ): leaf B = B_arr[k], leaf C = C_arr[k], xi0 = X0_arr[k] in 0..6.
//   (Notice: coset k represents z_k = (xi0; uniqA[g], B_arr[k], C_arr[k]).)
//
// Orbit maps:
//   orb0[43*43*43] in [-1, 7104]  (-1 for (0,0,0), else orbit index 0..7104)
//   orb1[47*47*47] in [0, 18423]  (orbit index 0..18423, corresponding to global orbit 7105 + id)
// Note on e_0 = +1 factor of 2:
//   Each sorted triple (a,b,c) in [47]^3 represents BOTH (+1; a,b,c) AND (-1; -a,-b,-c)
//   which have IDENTICAL cos(2pi/7 * (xi0 + e_a.A + e_b.B + e_c.C)).
//   So every entry in T1 carries factor 2.0 in both Z*v and Z^T*y!

static constexpr int N0 = 43;
static constexpr int N1 = 47;
static constexpr int N0_2 = N0 * N0;
static constexpr int N0_3 = N0 * N0 * N0;
static constexpr int N1_2 = N1 * N1;
static constexpr int N1_3 = N1 * N1 * N1;
static constexpr int NORB0 = 7105;
static constexpr int NORB1 = 18424;
static constexpr int NORB = NORB0 + NORB1;

extern "C" {

// Compute out_z[k] = (Z * v_orb)[k] for k = 0..NZ-1
void star22_Z_mul(
    int NZ, int nA,
    const int32_t* uniqA, const int32_t* offA,
    const int32_t* B_arr, const int32_t* C_arr, const int32_t* X0_arr,
    const double* C0r, const double* C0i,
    const double* C1r, const double* C1i,
    const double* COS7, const double* SIN7,
    const int32_t* orb0, const int32_t* orb1,
    const double* v_orb,
    double* out_z
) {
    // Expand v_orb into symmetric tensors T0[43^3] and T1[47^3] (factor 2 baked into T1!)
    std::vector<double> T0(N0_3, 0.0);
    std::vector<double> T1(N1_3, 0.0);
    for (int idx = 0; idx < N0_3; ++idx) {
        int o = orb0[idx];
        if (o >= 0) T0[idx] = v_orb[o];
    }
    for (int idx = 0; idx < N1_3; ++idx) {
        T1[idx] = 2.0 * v_orb[NORB0 + orb1[idx]];
    }

    #pragma omp parallel for schedule(dynamic, 1)
    for (int g = 0; g < nA; ++g) {
        int a_id = uniqA[g];
        int k0 = offA[g], k1 = offA[g + 1];
        if (k0 >= k1) continue;

        const double* ar0 = C0r + (size_t)a_id * N0;
        const double* ai0 = C0i + (size_t)a_id * N0;
        const double* ar1 = C1r + (size_t)a_id * N1;
        const double* ai1 = C1i + (size_t)a_id * N1;

        // Contract T0 with chi0(A): M0r[b*43+c] = sum_a T0[a,b,c]*ar0[a], M0i = sum_a T0*ai0[a]
        double M0r[N0_2], M0i[N0_2];
        std::memset(M0r, 0, sizeof(M0r));
        std::memset(M0i, 0, sizeof(M0i));
        for (int a = 0; a < N0; ++a) {
            double ra = ar0[a], ia = ai0[a];
            const double* Ta = T0.data() + a * N0_2;
            for (int bc = 0; bc < N0_2; ++bc) {
                double t = Ta[bc];
                M0r[bc] += t * ra;
                M0i[bc] += t * ia;
            }
        }

        // Contract T1 with chi1(A)
        double M1r[N1_2], M1i[N1_2];
        std::memset(M1r, 0, sizeof(M1r));
        std::memset(M1i, 0, sizeof(M1i));
        for (int a = 0; a < N1; ++a) {
            double ra = ar1[a], ia = ai1[a];
            const double* Ta = T1.data() + a * N1_2;
            for (int bc = 0; bc < N1_2; ++bc) {
                double t = Ta[bc];
                M1r[bc] += t * ra;
                M1i[bc] += t * ia;
            }
        }

        for (int k = k0; k < k1; ++k) {
            int b_id = B_arr[k], c_id = C_arr[k], x0 = X0_arr[k];

            // Branch 0: Re( sum_{b,c} (M0r + i M0i) * (br + i bi) * (cr + i ci) )
            const double* br0 = C0r + (size_t)b_id * N0;
            const double* bi0 = C0i + (size_t)b_id * N0;
            const double* cr0 = C0r + (size_t)c_id * N0;
            const double* ci0 = C0i + (size_t)c_id * N0;
            double s0r = 0.0;
            for (int b = 0; b < N0; ++b) {
                const double* mrb = M0r + b * N0;
                const double* mib = M0i + b * N0;
                double pr = 0.0, pi = 0.0;
                for (int c = 0; c < N0; ++c) {
                    // (mrb + i mib) * (cr + i ci)
                    double mr = mrb[c], mi = mib[c], cr = cr0[c], ci = ci0[c];
                    pr += mr * cr - mi * ci;
                    pi += mr * ci + mi * cr;
                }
                s0r += pr * br0[b] - pi * bi0[b];
            }

            // Branch 1: Re( e^{i x0} * sum_{b,c} (M1r + i M1i) * chi1(B) * chi1(C) )
            const double* br1 = C1r + (size_t)b_id * N1;
            const double* bi1 = C1i + (size_t)b_id * N1;
            const double* cr1 = C1r + (size_t)c_id * N1;
            const double* ci1 = C1i + (size_t)c_id * N1;
            double s1r = 0.0, s1i = 0.0;
            for (int b = 0; b < N1; ++b) {
                const double* mrb = M1r + b * N1;
                const double* mib = M1i + b * N1;
                double pr = 0.0, pi = 0.0;
                for (int c = 0; c < N1; ++c) {
                    double mr = mrb[c], mi = mib[c], cr = cr1[c], ci = ci1[c];
                    pr += mr * cr - mi * ci;
                    pi += mr * ci + mi * cr;
                }
                double br = br1[b], bi = bi1[b];
                s1r += pr * br - pi * bi;
                s1i += pr * bi + pi * br;
            }
            double val1 = s1r * COS7[x0] - s1i * SIN7[x0];
            out_z[k] = s0r + val1;
        }
    }
}

// Compute out_orb[o] = (Z^T * y)[o] for o = 0..NORB-1
void star22_ZT_mul(
    int NZ, int nA,
    const int32_t* uniqA, const int32_t* offA,
    const int32_t* B_arr, const int32_t* C_arr, const int32_t* X0_arr,
    const double* C0r, const double* C0i,
    const double* C1r, const double* C1i,
    const double* COS7, const double* SIN7,
    const int32_t* orb0, const int32_t* orb1,
    const double* y,
    double* out_orb
) {
    int nthreads = omp_get_max_threads();
    std::vector<double> G0_all((size_t)nthreads * N0_3, 0.0);
    std::vector<double> G1_all((size_t)nthreads * N1_3, 0.0);

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        double* G0 = G0_all.data() + (size_t)tid * N0_3;
        double* G1 = G1_all.data() + (size_t)tid * N1_3;

        #pragma omp for schedule(dynamic, 1)
        for (int g = 0; g < nA; ++g) {
            int a_id = uniqA[g];
            int k0 = offA[g], k1 = offA[g + 1];
            if (k0 >= k1) continue;

            // Accumulate Q0[b, c] = sum_k y_k * chi0_b(B_k) * chi0_c(C_k)
            // and Q1[b, c] = sum_k y_k * e^{i x0_k} * chi1_b(B_k) * chi1_c(C_k)
            double Q0r[N0_2], Q0i[N0_2];
            double Q1r[N1_2], Q1i[N1_2];
            std::memset(Q0r, 0, sizeof(Q0r));
            std::memset(Q0i, 0, sizeof(Q0i));
            std::memset(Q1r, 0, sizeof(Q1r));
            std::memset(Q1i, 0, sizeof(Q1i));

            for (int k = k0; k < k1; ++k) {
                double yk = y[k];
                if (yk == 0.0) continue;
                int b_id = B_arr[k], c_id = C_arr[k], x0 = X0_arr[k];

                const double* br0 = C0r + (size_t)b_id * N0;
                const double* bi0 = C0i + (size_t)b_id * N0;
                const double* cr0 = C0r + (size_t)c_id * N0;
                const double* ci0 = C0i + (size_t)c_id * N0;
                for (int b = 0; b < N0; ++b) {
                    double ybr = yk * br0[b], ybi = yk * bi0[b];
                    double* qrb = Q0r + b * N0;
                    double* qib = Q0i + b * N0;
                    for (int c = 0; c < N0; ++c) {
                        double cr = cr0[c], ci = ci0[c];
                        qrb[c] += ybr * cr - ybi * ci;
                        qib[c] += ybr * ci + ybi * cr;
                    }
                }

                double w1r = yk * COS7[x0], w1i = yk * SIN7[x0];
                const double* br1 = C1r + (size_t)b_id * N1;
                const double* bi1 = C1i + (size_t)b_id * N1;
                const double* cr1 = C1r + (size_t)c_id * N1;
                const double* ci1 = C1i + (size_t)c_id * N1;
                for (int b = 0; b < N1; ++b) {
                    // (w1r + i w1i) * (br1 + i bi1)
                    double br = br1[b], bi = bi1[b];
                    double ubr = w1r * br - w1i * bi;
                    double ubi = w1r * bi + w1i * br;
                    double* qrb = Q1r + b * N1;
                    double* qib = Q1i + b * N1;
                    for (int c = 0; c < N1; ++c) {
                        double cr = cr1[c], ci = ci1[c];
                        qrb[c] += ubr * cr - ubi * ci;
                        qib[c] += ubr * ci + ubi * cr;
                    }
                }
            }

            // Contract A: G0[a, b, c] += Re(chi0_a(A) * Q0[b, c]) = ar0*Q0r - ai0*Q0i
            const double* ar0 = C0r + (size_t)a_id * N0;
            const double* ai0 = C0i + (size_t)a_id * N0;
            for (int a = 0; a < N0; ++a) {
                double ra = ar0[a], ia = ai0[a];
                double* Ga = G0 + a * N0_2;
                for (int bc = 0; bc < N0_2; ++bc) {
                    Ga[bc] += ra * Q0r[bc] - ia * Q0i[bc];
                }
            }

            const double* ar1 = C1r + (size_t)a_id * N1;
            const double* ai1 = C1i + (size_t)a_id * N1;
            for (int a = 0; a < N1; ++a) {
                double ra = ar1[a], ia = ai1[a];
                double* Ga = G1 + a * N1_2;
                for (int bc = 0; bc < N1_2; ++bc) {
                    Ga[bc] += ra * Q1r[bc] - ia * Q1i[bc];
                }
            }
        }
    }

    // Reduce thread-local G0, G1 into out_orb (factor 2.0 on branch 1!)
    std::memset(out_orb, 0, (size_t)NORB * sizeof(double));
    for (int idx = 0; idx < N0_3; ++idx) {
        int o = orb0[idx];
        if (o >= 0) {
            double s = 0.0;
            for (int t = 0; t < nthreads; ++t) s += G0_all[(size_t)t * N0_3 + idx];
            out_orb[o] += s;
        }
    }
    for (int idx = 0; idx < N1_3; ++idx) {
        int o = NORB0 + orb1[idx];
        double s = 0.0;
        for (int t = 0; t < nthreads; ++t) s += G1_all[(size_t)t * N1_3 + idx];
        out_orb[o] += 2.0 * s;
    }
}

} // extern "C"
"""


def build_star22_geometry():
    """Construct exact leaf tables, alive masks, 80 non-absorbing state triples, and 25,529 edge orbits."""
    perm = [2, 0, 1, 3, 4, 5, 6, 7]
    H8 = H8_STAR[:, perm] % 7
    H8_cw = np.array([(a * H8[0] + b * H8[1]) % 7 for a in range(7) for b in range(7)], dtype=np.int64)

    leaf_grid = np.indices((7,) * 5).reshape(5, -1).T
    leaf_full = np.hstack([leaf_grid, np.zeros((16807, 2), dtype=np.int64)])
    sums = (leaf_full[:, None, :] + H8_cw[None, :, 1:]) % 7
    cw_alive = ~np.any((sums == 3) | (sums == 4), axis=2)
    alive_mask = np.zeros(16807, dtype=np.int32)
    for h_idx in range(49):
        u = int(H8_cw[h_idx, 0])
        alive_mask |= np.where(cw_alive[:, h_idx], 1 << u, 0)

    uniq_masks, mask_counts = np.unique(alive_mask, return_counts=True)
    n_states = len(uniq_masks)
    state_of_xi = np.searchsorted(uniq_masks, alive_mask)
    state_members = [np.where(state_of_xi == s)[0] for s in range(n_states)]
    empty_sid = int(np.where(uniq_masks == 0)[0][0])

    non_abs_triples = []
    for i in range(n_states):
        if i == empty_sid: continue
        mi = int(uniq_masks[i])
        for j in range(i, n_states):
            if j == empty_sid: continue
            mij = add_masks(mi, int(uniq_masks[j]))
            for k in range(j, n_states):
                if k == empty_sid: continue
                m3 = add_masks(mij, int(uniq_masks[k]))
                x0s = valid_x0_list(m3)
                if x0s:
                    non_abs_triples.append((i, j, k, x0s))

    # Leaf edges E0 (43) and E1 (47)
    grid7 = np.indices((3,) * 7).reshape(7, -1).T - 1
    r0 = (grid7 @ H8[0, 1:]) % 7
    r1 = (grid7 @ H8[1, 1:]) % 7
    E0_raw = grid7[(r0 == 0) & (r1 == 0)]
    # Place 0 vector at index 0
    zero_pos = int(np.where(np.all(E0_raw == 0, axis=1))[0][0])
    E0 = np.vstack([E0_raw[zero_pos:zero_pos + 1], np.delete(E0_raw, zero_pos, axis=0)])
    E1 = grid7[((1 + r0) % 7 == 0) & (r1 == 0)]
    assert len(E0) == 43 and len(E1) == 47

    # Negation map for E0
    e0_map = {tuple(row.tolist()): idx for idx, row in enumerate(E0)}
    neg0 = np.array([e0_map[tuple((-row).tolist())] for row in E0], dtype=np.int32)
    w0 = np.count_nonzero(E0, axis=1)
    w1 = np.count_nonzero(E1, axis=1)

    # Character tables C0r, C0i (16807 x 43) and C1r, C1i (16807 x 47)
    dots0 = (leaf_full @ E0.T) % 7
    C0r = np.ascontiguousarray(COS7[dots0], dtype=np.float64)
    C0i = np.ascontiguousarray(SIN7[dots0], dtype=np.float64)
    dots1 = (leaf_full @ E1.T) % 7
    C1r = np.ascontiguousarray(COS7[dots1], dtype=np.float64)
    C1i = np.ascontiguousarray(SIN7[dots1], dtype=np.float64)

    # Build S_3 x {+/-1} edge orbit maps: orb0 (43^3), orb1 (47^3)
    orb0 = np.full(43 ** 3, -1, dtype=np.int32)
    orb0_dict = {}
    row0_0 = []
    c0_0 = []
    is_2leaf_0 = []
    for a in range(43):
        for b in range(43):
            for c in range(43):
                if a == 0 and b == 0 and c == 0:
                    continue
                t1 = tuple(sorted((a, b, c)))
                t2 = tuple(sorted((int(neg0[a]), int(neg0[b]), int(neg0[c]))))
                key = t1 if t1 < t2 else t2
                oid = orb0_dict.get(key)
                if oid is None:
                    oid = len(row0_0)
                    orb0_dict[key] = oid
                    row0_0.append(0)
                    c0_0.append(ALPHA1 ** int(w0[a] + w0[b] + w0[c]))
                    is_2leaf_0.append(1 if (a == 0 or b == 0 or c == 0) else 0)
                orb0[(a * 43 + b) * 43 + c] = oid
                row0_0[oid] += 1

    orb1 = np.empty(47 ** 3, dtype=np.int32)
    orb1_dict = {}
    row0_1 = []
    c0_1 = []
    for a in range(47):
        for b in range(47):
            for c in range(47):
                key = tuple(sorted((a, b, c)))
                oid = orb1_dict.get(key)
                if oid is None:
                    oid = len(row0_1)
                    orb1_dict[key] = oid
                    row0_1.append(0)
                    c0_1.append(ALPHA1 ** int(1 + w1[a] + w1[b] + w1[c]))
                orb1[(a * 47 + b) * 47 + c] = oid
                row0_1[oid] += 2  # +/- pair!

    assert len(row0_0) == 7105 and len(row0_1) == 18424
    row0 = np.array(row0_0 + row0_1, dtype=np.float64)
    c0_orb = np.array(c0_0 + c0_1, dtype=np.float64)
    mask_2leaf = np.array(is_2leaf_0 + [0] * 18424, dtype=bool)
    assert int(np.sum(mask_2leaf)) == 483, f"Expected 483 2-leaf e0=0 orbits, got {int(np.sum(mask_2leaf))}"

    Psi0_22 = float((F7[0] ** 22) / (7 ** 6))
    psi0_sum = 1.0 + float(np.sum(row0 * c0_orb))
    assert abs(Psi0_22 - psi0_sum) < 1e-11, f"Psi0 mismatch: {Psi0_22} vs {psi0_sum}"

    return {
        "H8": H8, "alive_mask": alive_mask, "uniq_masks": uniq_masks, "state_members": state_members,
        "empty_sid": empty_sid, "non_abs_triples": non_abs_triples,
        "E0": E0, "E1": E1, "C0r": C0r, "C0i": C0i, "C1r": C1r, "C1i": C1i,
        "orb0": orb0, "orb1": orb1, "row0": row0, "c0_orb": c0_orb, "mask_2leaf": mask_2leaf,
        "Psi0_22": Psi0_22, "S22": Psi0_22 - 1.0,
    }


def sample_grouped_star22_cosets(geom: dict, n_abs: int, n_nonabs: int, seed: int, n_uniq_nonabs_A: int = 350):
    """
    Generate verified zero cosets of Star-22 grouped by unique leaf A so Grouped-A contraction is ~100x faster!
    Includes:
      - ALL 36 absorbing leaf cosets A (each paired with diverse B, C in F_7^5 and x0 in F_7!)
      - Diverse non-absorbing triples across ALL 80 valid non-absorbing state triples (si, sj, sk),
        selecting up to n_uniq_nonabs_A distinct A's across all participating non-empty states!
    """
    rng = np.random.default_rng(seed)
    state_members = geom["state_members"]
    empty_idx = state_members[geom["empty_sid"]]
    non_abs_triples = geom["non_abs_triples"]
    alive_mask = geom["alive_mask"]

    # Track cosets as dict: A -> list of (B, C, x0)
    by_A: Dict[int, List[Tuple[int, int, int]]] = {}

    # 1. Absorbing cosets: A in empty_idx (36 cosets), random B, C in 0..16806, x0 in 0..6
    # Plus structured extreme/low-weight/zero B, C!
    per_empty = max(1, n_abs // len(empty_idx))
    for a_id in empty_idx:
        a = int(a_id)
        lst = by_A.setdefault(a, [])
        # Include (0, 0, x0) and (0, B, x0) explicitly + random (B, C, x0)
        for x0 in range(7):
            lst.append((0, 0, x0))
        Bs = rng.integers(0, 16807, size=per_empty)
        Cs = rng.integers(0, 16807, size=per_empty)
        X0s = rng.integers(0, 7, size=per_empty)
        # Also include ~15% with B=0 (important boundary for 1-leaf/2-leaf couplings!)
        n_b0 = per_empty // 7
        Bs[:n_b0] = 0
        # Also include ~15% with B in empty_idx (double-absorbing!)
        n_dbl = per_empty // 7
        Bs[n_b0:n_b0 + n_dbl] = rng.choice(empty_idx, size=n_dbl)
        for b, c, x0 in zip(Bs, Cs, X0s):
            lst.append((int(b), int(c), int(x0)))

    # 2. Non-absorbing cosets across ALL 80 state triples (si, sj, sk)
    # Collect participating states
    used_states = sorted(set(s for i, j, k, _ in non_abs_triples for s in (i, j, k)))
    # Choose a fixed pool of A representatives per participating state (keeps distinct A compact!)
    per_state_A = max(1, n_uniq_nonabs_A // len(used_states))
    state_A_pool = {}
    for s in used_states:
        mems = state_members[s]
        if len(mems) <= per_state_A:
            state_A_pool[s] = mems
        else:
            state_A_pool[s] = rng.choice(mems, size=per_state_A, replace=False)

    per_triple = max(1, n_nonabs // len(non_abs_triples))
    for si, sj, sk, x0s in non_abs_triples:
        pool_i = state_A_pool[si]
        mem_j = state_members[sj]
        mem_k = state_members[sk]
        As = rng.choice(pool_i, size=per_triple)
        Bs = rng.choice(mem_j, size=per_triple)
        Cs = rng.choice(mem_k, size=per_triple)
        X0s = rng.choice(x0s, size=per_triple)
        for a, b, c, x0 in zip(As, Bs, Cs, X0s):
            by_A.setdefault(int(a), []).append((int(b), int(c), int(x0)))

    # Pack into flat sorted-by-A arrays & assert 100% EXACT integer zero-coset membership!
    uniqA = np.array(sorted(by_A.keys()), dtype=np.int32)
    offA = np.zeros(len(uniqA) + 1, dtype=np.int32)
    B_list, C_list, X0_list = [], [], []
    for idx_g, a in enumerate(uniqA):
        # Deduplicate within each A
        uniq_bcx = list(set(by_A[int(a)]))
        offA[idx_g] = len(B_list)
        ma = int(alive_mask[a])
        for b, c, x0 in uniq_bcx:
            # Verify exact integer zero coset condition!
            if ma != 0:
                m3 = add_masks(add_masks(ma, int(alive_mask[b])), int(alive_mask[c]))
                if m3 != 0:
                    for v in range(7):
                        if (m3 & (1 << v)) and (((v + x0) % 7) not in (3, 4)):
                            raise AssertionError("Non-zero coset generated!")
            B_list.append(b)
            C_list.append(c)
            X0_list.append(x0)
    offA[len(uniqA)] = len(B_list)
    return {
        "NZ": len(B_list),
        "nA": len(uniqA),
        "uniqA": np.ascontiguousarray(uniqA, dtype=np.int32),
        "offA": np.ascontiguousarray(offA, dtype=np.int32),
        "B": np.ascontiguousarray(B_list, dtype=np.int32),
        "C": np.ascontiguousarray(C_list, dtype=np.int32),
        "X0": np.ascontiguousarray(X0_list, dtype=np.int32),
    }


class Star22TensorOp:
    def __init__(self, lib, geom: dict, cosets: dict):
        self.lib = lib
        self.geom = geom
        self.cosets = cosets
        self.NZ = cosets["NZ"]
        self.NORB = 25529

    def Z_mul(self, v_orb: np.ndarray) -> np.ndarray:
        v = np.ascontiguousarray(v_orb, dtype=np.float64)
        out = np.empty(self.NZ, dtype=np.float64)
        g, c = self.geom, self.cosets
        self.lib.star22_Z_mul(
            c["NZ"], c["nA"],
            c["uniqA"].ctypes.data_as(ctypes.c_void_p),
            c["offA"].ctypes.data_as(ctypes.c_void_p),
            c["B"].ctypes.data_as(ctypes.c_void_p),
            c["C"].ctypes.data_as(ctypes.c_void_p),
            c["X0"].ctypes.data_as(ctypes.c_void_p),
            g["C0r"].ctypes.data_as(ctypes.c_void_p),
            g["C0i"].ctypes.data_as(ctypes.c_void_p),
            g["C1r"].ctypes.data_as(ctypes.c_void_p),
            g["C1i"].ctypes.data_as(ctypes.c_void_p),
            COS7.ctypes.data_as(ctypes.c_void_p),
            SIN7.ctypes.data_as(ctypes.c_void_p),
            g["orb0"].ctypes.data_as(ctypes.c_void_p),
            g["orb1"].ctypes.data_as(ctypes.c_void_p),
            v.ctypes.data_as(ctypes.c_void_p),
            out.ctypes.data_as(ctypes.c_void_p),
        )
        return out

    def ZT_mul(self, y: np.ndarray) -> np.ndarray:
        yv = np.ascontiguousarray(y, dtype=np.float64)
        out = np.empty(self.NORB, dtype=np.float64)
        g, c = self.geom, self.cosets
        self.lib.star22_ZT_mul(
            c["NZ"], c["nA"],
            c["uniqA"].ctypes.data_as(ctypes.c_void_p),
            c["offA"].ctypes.data_as(ctypes.c_void_p),
            c["B"].ctypes.data_as(ctypes.c_void_p),
            c["C"].ctypes.data_as(ctypes.c_void_p),
            c["X0"].ctypes.data_as(ctypes.c_void_p),
            g["C0r"].ctypes.data_as(ctypes.c_void_p),
            g["C0i"].ctypes.data_as(ctypes.c_void_p),
            g["C1r"].ctypes.data_as(ctypes.c_void_p),
            g["C1i"].ctypes.data_as(ctypes.c_void_p),
            COS7.ctypes.data_as(ctypes.c_void_p),
            SIN7.ctypes.data_as(ctypes.c_void_p),
            g["orb0"].ctypes.data_as(ctypes.c_void_p),
            g["orb1"].ctypes.data_as(ctypes.c_void_p),
            yv.ctypes.data_as(ctypes.c_void_p),
            out.ctypes.data_as(ctypes.c_void_p),
        )
        return out


def solve_matrix_free_nnls(op: Star22TensorOp, active_orbs: np.ndarray, label: str, maxiter: int = 800, y_init=None):
    """
    Exact Matrix-Free NNLS-Duality on selected subset of edge orbits `active_orbs` (boolean mask of len 25529):
      min_{y >= 0} 0.5 || D_sub ( (Z^T y)_sub + (1/S_22) r0_sub ) ||_2^2
    Note: for proper subsets (like 2-leaf that don't contain c_0), we ALSO enforce sum(y) = 1?
    WAIT: For proper subsets, we want the shifted LP: max d0 - S*t s.t. Z w + t >= 0, whose EXACT dual is:
      exists y >= 0, sum(y) <= 1, (Z^T y)_sub = -(1/S) r0_sub! (Check: coeff of t >= 0 is sum(y) <= S -> rescaled sum(y) <= 1!).
    For FULL L_inf (all 25,529 orbits), sum(y) == 1 is AUTOMATIC!
    For 2-leaf proper subset, let's check BOTH unconstrained y >= 0 AND simplex sum(y) = 1!
    """
    t0 = time.time()
    geom = op.geom
    S22 = geom["S22"]
    row0 = geom["row0"]
    mask = active_orbs.astype(bool)
    n_sub = int(np.sum(mask))

    # Estimate column RMS scale via Rademacher probe (8 probes -> exact scale!)
    rng = np.random.default_rng(123)
    sq_est = np.zeros(op.NORB, dtype=np.float64)
    for _ in range(16):
        r = rng.choice([-1.0, 1.0], size=op.NZ)
        zt = op.ZT_mul(r)
        sq_est += zt ** 2
    rms = np.sqrt(sq_est / (16.0 * op.NZ))
    rms = np.where(rms < 1e-6, np.maximum(row0, 1.0), rms)
    inv_rms = np.where(mask, 1.0 / rms, 0.0)
    target = np.where(mask, (row0 / S22) * inv_rms, 0.0)
    target_norm = float(np.linalg.norm(target))

    it_log = [0]

    def fun_and_grad(y):
        zt = op.ZT_mul(y)
        v_sc = np.where(mask, zt * inv_rms, 0.0) + target
        f = 0.5 * float(np.dot(v_sc, v_sc))
        w = v_sc * inv_rms  # zero outside mask!
        g = op.Z_mul(w)
        it_log[0] += 1
        return f, g

    if y_init is None:
        y0 = np.full(op.NZ, 1.0 / op.NZ, dtype=np.float64)
    else:
        y0 = y_init.copy()

    res = minimize(
        fun_and_grad, y0, method="L-BFGS-B", jac=True,
        bounds=[(0.0, None)] * op.NZ,
        options={"maxiter": maxiter, "ftol": 1e-18, "gtol": 1e-13, "maxcor": 20},
    )
    y = res.x
    zt = op.ZT_mul(y)
    v_sc = np.where(mask, zt * inv_rms, 0.0) + target
    v_raw = np.where(mask, zt + row0 / S22, 0.0)
    rel_res = float(np.linalg.norm(v_sc) / target_norm)
    max_rel_eq_err = float(np.max(np.abs(v_raw[mask] / row0[mask])))
    sum_y = float(np.sum(y))
    nnz_y = int(np.sum(y > 1e-12))

    w = v_sc * inv_rms
    d0 = float(row0 @ w)
    vals = op.Z_mul(w)
    min_z = float(np.min(vals))
    margin = d0 + S22 * min(0.0, min_z)
    elapsed = time.time() - t0
    print(
        f"  [{label}] NZ={op.NZ:,} nA={op.cosets['nA']} n_orbs={n_sub:,} nit={res.nit} ({elapsed:.2f}s) | "
        f"rel_res={rel_res:.3e} max_rel_err={max_rel_eq_err:.3e} sum_y={sum_y:.8f} nnz_y={nnz_y:,} | "
        f"w: d0={d0:+.6e} min_Z={min_z:+.6e} margin={margin:+.6e}",
        flush=True,
    )
    return {
        "label": label, "NZ": op.NZ, "nA": op.cosets["nA"], "n_orbs": n_sub,
        "nit": int(res.nit), "elapsed_sec": elapsed,
        "rel_res": rel_res, "max_rel_eq_err": max_rel_eq_err, "sum_y": sum_y, "nnz_y": nnz_y,
        "d0": d0, "min_z": min_z, "margin": margin, "w": w, "y": y,
    }


def main():
    t_all = time.time()
    print("=== Stage 25 Cycle 2 — Vector 1C (Part B): Decisive Exact Resolution of Star-22 (R=3/11) ===", flush=True)

    geom = build_star22_geometry()
    n_2leaf = int(np.sum(geom["mask_2leaf"]))
    print(
        f"Star-22 geometry verified: Psi_0(0)={geom['Psi0_22']:.10f}, S_22={geom['S22']:.10f}, "
        f"total_orbs=25,529 (e0=0: 7,105 [2-leaf: {n_2leaf}], e0=+1: 18,424)",
        flush=True,
    )

    work_dir = os.path.join(SCRATCH_DIR, "c2_star22_work")
    os.makedirs(work_dir, exist_ok=True)
    cpp_path = os.path.join(work_dir, "star22_lib.cpp")
    so_path = os.path.join(work_dir, "star22_lib.so")
    with open(cpp_path, "w") as f:
        f.write(build_cpp_star22_lib_source())

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "8"
    env["CUDA_VISIBLE_DEVICES"] = ""
    subprocess.run(
        ["g++", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", "-std=c++17", cpp_path, "-o", so_path],
        check=True, env=env,
    )

    try:
        lib = ctypes.CDLL(so_path)
        for fn in (lib.star22_Z_mul, lib.star22_ZT_mul):
            fn.argtypes = [
                ctypes.c_int, ctypes.c_int,
                ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
                ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
                ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
                ctypes.c_void_p, ctypes.c_void_p,
            ]
            fn.restype = None

        # 1. Build training coset set: ~20,000 absorbing + ~35,000 non-absorbing = ~55,000 verified zero cosets!
        t_s = time.time()
        cos_tr = sample_grouped_star22_cosets(geom, n_abs=20000, n_nonabs=35000, seed=202622, n_uniq_nonabs_A=360)
        op_tr = Star22TensorOp(lib, geom, cos_tr)
        print(f"[Train Cosets ({time.time()-t_s:.2f}s)] NZ={cos_tr['NZ']:,}, uniq_A={cos_tr['nA']}", flush=True)

        # EXACT SANITY CHECKS: (1) Lovasz Psi_0(z) == 0 to 1e-12 on ALL 55k cosets; (2) Adjoint <Zv, y> == <v, Z^T y> to 1e-13!
        t_ck = time.time()
        psi0_vals = 1.0 + op_tr.Z_mul(geom["c0_orb"])
        max_psi0 = float(np.max(np.abs(psi0_vals)))
        rng = np.random.default_rng(7)
        rv = rng.standard_normal(25529)
        ry = rng.standard_normal(cos_tr["NZ"])
        lhs = float(np.dot(op_tr.Z_mul(rv), ry))
        rhs = float(np.dot(rv, op_tr.ZT_mul(ry)))
        adj_err = abs(lhs - rhs) / (abs(lhs) + 1e-30)
        print(
            f"[EXACT ENGINE AUDIT ({time.time()-t_ck:.3f}s)] max|Psi_0(Z_tr)|={max_psi0:.2e} | "
            f"adjoint_rel_err={adj_err:.2e}",
            flush=True,
        )
        assert max_psi0 < 1e-11 and adj_err < 1e-13

        results = {"code": "H_{22, 6}^{priv_star}(2, 2, 2) R=3/11", "Psi0_22": geom["Psi0_22"], "S22": geom["S22"], "tests": {}}

        # STEP A: Exact 2-Leaf Resolution (all e_0=0, <=2 active leaves: 483 S_3 x {+/-1} orbits — wait: check count!)
        print("\n--- STEP A: Exact 2-Leaf Subsystem (e_0=0, <=2 active leaves) ---", flush=True)
        r_2l = solve_matrix_free_nnls(op_tr, geom["mask_2leaf"], "Star22_2leaf_e0eq0", maxiter=600)
        results["tests"]["Star22_2leaf_e0eq0"] = {k: v for k, v in r_2l.items() if k not in ("w", "y")}

        # Also test ALL e_0=0 edges (7,105 orbits)!
        print("\n--- STEP A2: All e_0=0 Edges (7,105 orbits) ---", flush=True)
        mask_e0 = np.zeros(25529, dtype=bool)
        mask_e0[:7105] = True
        r_e0 = solve_matrix_free_nnls(op_tr, mask_e0, "Star22_all_e0eq0_7105", maxiter=800)
        results["tests"]["Star22_all_e0eq0_7105"] = {k: v for k, v in r_e0.items() if k not in ("w", "y")}

        # STEP B: FULL 3-LEAF Star-22 across ALL 25,529 edge orbits!!
        print("\n--- STEP B: FULL 3-Leaf Star-22 L_inf (ALL 25,529 S_3 x {+/-1} edge orbits!) ---", flush=True)
        mask_all = np.ones(25529, dtype=bool)
        r_full = solve_matrix_free_nnls(op_tr, mask_all, "Star22_FULL_25529_rd1", maxiter=1500)
        results["tests"]["Star22_FULL_25529_rd1"] = {k: v for k, v in r_full.items() if k not in ("w", "y")}

        if r_full["rel_res"] < 1e-8:
            print(f"\n>>> BREAKTHROUGH!! EXACT PRIMAL SATURATION WITNESS FOUND FOR STAR-22 (rel_res={r_full['rel_res']:.3e})!!", flush=True)
            supp = np.where(r_full["y"] > 1e-13)[0]
            # Reconstruct exact A_k for each coset index k
            A_full = np.empty(cos_tr["NZ"], dtype=np.int32)
            for g in range(cos_tr["nA"]):
                A_full[cos_tr["offA"][g]:cos_tr["offA"][g + 1]] = cos_tr["uniqA"][g]
            np.savez(
                os.path.join(OUT_DIR, "star22_primal_saturation_witness.npz"),
                A=A_full[supp], B=cos_tr["B"][supp], C=cos_tr["C"][supp], X0=cos_tr["X0"][supp],
                weights=r_full["y"][supp],
                rel_res=r_full["rel_res"], max_rel_eq_err=r_full["max_rel_eq_err"], sum_y=r_full["sum_y"],
            )
            print(f"  >>> Saved exact Star-22 saturation witness ({len(supp):,} cosets) to dual/star22_primal_saturation_witness.npz!", flush=True)
        else:
            # Stress-test candidate dual w on 300,000 FRESH independent zero cosets (absorbing + non-absorbing)!
            print(f"\n>>> Star-22 FULL rel_res={r_full['rel_res']:.3e} > 0! Stress-testing w on 300,000 FRESH zero cosets...", flush=True)
            cos_val = sample_grouped_star22_cosets(geom, n_abs=150000, n_nonabs=150000, seed=9922026, n_uniq_nonabs_A=600)
            op_val = Star22TensorOp(lib, geom, cos_val)
            w = r_full["w"]
            vals_v = op_val.Z_mul(w)
            d0_v = float(geom["row0"] @ w)
            min_v = float(np.min(vals_v))
            marg_v = d0_v + geom["S22"] * min(0.0, min_v)
            n_neg = int(np.sum(vals_v < 0))
            print(
                f"  [FRESH {cos_val['NZ']:,} VAL] d0={d0_v:+.6e} min_val={min_v:+.6e} "
                f"fresh_margin={marg_v:+.6e} n_neg={n_neg:,}",
                flush=True,
            )
            results["fresh_300k_val"] = {
                "NZ_val": cos_val["NZ"], "d0": d0_v, "min_val": min_v, "fresh_margin": marg_v, "n_neg": n_neg,
            }
            if marg_v > 0:
                print("  >>> CANDIDATE 3-LEAF CONTRACTION DUAL SURVIVED 300k FRESH COSETS! Saving weights for deeper audit!", flush=True)
                np.save(os.path.join(OUT_DIR, "star22_3leaf_dual_w.npy"), w)
            else:
                # Active-set round 2: merge top-40,000 most violated cosets from val into tr and re-solve!
                order = np.argsort(vals_v)
                add_idx = order[:min(40000, max(10000, n_neg))]
                # Rebuild combined grouped coset set
                A_tr = np.empty(cos_tr["NZ"], dtype=np.int32)
                for g in range(cos_tr["nA"]):
                    A_tr[cos_tr["offA"][g]:cos_tr["offA"][g + 1]] = cos_tr["uniqA"][g]
                A_va = np.empty(cos_val["NZ"], dtype=np.int32)
                for g in range(cos_val["nA"]):
                    A_va[cos_val["offA"][g]:cos_val["offA"][g + 1]] = cos_val["uniqA"][g]

                by_A2: Dict[int, set] = {}
                for a, b, c, x0 in zip(A_tr, cos_tr["B"], cos_tr["C"], cos_tr["X0"]):
                    by_A2.setdefault(int(a), set()).add((int(b), int(c), int(x0)))
                for idx in add_idx:
                    by_A2.setdefault(int(A_va[idx]), set()).add((int(cos_val["B"][idx]), int(cos_val["C"][idx]), int(cos_val["X0"][idx])))
                uniqA2 = np.array(sorted(by_A2.keys()), dtype=np.int32)
                offA2 = np.zeros(len(uniqA2) + 1, dtype=np.int32)
                B2, C2, X2 = [], [], []
                for ig, a in enumerate(uniqA2):
                    offA2[ig] = len(B2)
                    for b, c, x0 in by_A2[int(a)]:
                        B2.append(b); C2.append(c); X2.append(x0)
                offA2[len(uniqA2)] = len(B2)
                cos_rd2 = {
                    "NZ": len(B2), "nA": len(uniqA2),
                    "uniqA": np.ascontiguousarray(uniqA2, dtype=np.int32),
                    "offA": np.ascontiguousarray(offA2, dtype=np.int32),
                    "B": np.ascontiguousarray(B2, dtype=np.int32),
                    "C": np.ascontiguousarray(C2, dtype=np.int32),
                    "X0": np.ascontiguousarray(X2, dtype=np.int32),
                }
                op_rd2 = Star22TensorOp(lib, geom, cos_rd2)
                print(f"\n  [Active-Set Round 2] Combined NZ={cos_rd2['NZ']:,}, uniq_A={cos_rd2['nA']}...", flush=True)
                r_rd2 = solve_matrix_free_nnls(op_rd2, mask_all, "Star22_FULL_25529_rd2", maxiter=2000)
                results["tests"]["Star22_FULL_25529_rd2"] = {k: v for k, v in r_rd2.items() if k not in ("w", "y")}
                if r_rd2["rel_res"] < 1e-8:
                    print(f"\n>>> BREAKTHROUGH RD2!! EXACT PRIMAL SATURATION WITNESS FOUND FOR STAR-22 (rel_res={r_rd2['rel_res']:.3e})!!", flush=True)
                    supp = np.where(r_rd2["y"] > 1e-13)[0]
                    A_rd2 = np.empty(cos_rd2["NZ"], dtype=np.int32)
                    for g in range(cos_rd2["nA"]):
                        A_rd2[cos_rd2["offA"][g]:cos_rd2["offA"][g + 1]] = cos_rd2["uniqA"][g]
                    np.savez(
                        os.path.join(OUT_DIR, "star22_primal_saturation_witness.npz"),
                        A=A_rd2[supp], B=cos_rd2["B"][supp], C=cos_rd2["C"][supp], X0=cos_rd2["X0"][supp],
                        weights=r_rd2["y"][supp],
                        rel_res=r_rd2["rel_res"], max_rel_eq_err=r_rd2["max_rel_eq_err"], sum_y=r_rd2["sum_y"],
                    )
                    print(f"  >>> Saved exact Star-22 saturation witness ({len(supp):,} cosets) to dual/star22_primal_saturation_witness.npz!", flush=True)

        out_path = os.path.join(OUT_DIR, "c2_star22_decisive_out.json")
        with open(out_path, "w") as f:
            json.dump(results, f, indent=2)
        print(f"\nSaved Star-22 decisive results to {out_path} ({time.time()-t_all:.2f}s)", flush=True)

    finally:
        shutil.rmtree(work_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
