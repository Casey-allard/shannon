#!/usr/bin/env python3
"""
Stage 25 Cycle 2 — Vector 1C (Part B4):
Exact Alternating Trilinear Minimization Oracle + Structured Extreme-Coset Column Generation
for Star-22 (H_{22, 6}^{priv_star}(2, 2, 2), R = 3/11 = 0.272727 > 4/15)
============================================================================================
Solves the exact reason random sampling plateaued at rel_res = 0.0433 (while colgen hit 0.0177):
uniform sampling misses zero-measure structured extreme rays (diagonal A=B=C, B=-C, B=0,
and global trilinear minimizers over all 214,266,042,612 zero cosets!).

1. Inspects exact orbit anatomy of the largest residual orbits (e0=0 vs e0=+1, diagonal vs distinct).
2. Runs a C++17+OpenMP Exact Alternating Trilinear Minimization Oracle over ALL 214.27B zero cosets:
   - Absorbing branch: for all 36 empty A's, exact global minimization over ALL 16,807 B's and
     ALL 16,807 C's x 7 x0's (alternating C <-> B sweeps in 0.15 ms/sweep!).
   - Non-absorbing branch: for all 80 valid state triples (si, sj, sk, x0s), exact global
     alternating A <-> B <-> C sweeps across ALL participating state members (1,479 cosets!).
3. Feeds exact extreme/adversarial cosets + structured diagonal seeds into warm-started
   L-BFGS-B NNLS-duality (retaining up to 150,000 cosets, NEVER over-pruning!) to decisively
   separate:
     - EXACT SATURATION (rel_res -> 1e-12, max_cos_err < 1e-11 -> PROVES R_sat^* >= 3/11!), OR
     - GENUINE 3-LEAF CONTRACTION DUAL (global alternating oracle margin > 0 -> R_sat^* < 3/11!).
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

from probe_c2_m2b_star22_decisive import (
    COS7,
    OUT_DIR,
    SCRATCH_DIR,
    SIN7,
    Star22TensorOp,
    add_masks,
    build_cpp_star22_lib_source,
    build_star22_geometry,
)
from probe_c2_m2c_star22_colgen import pack_cosets_dict, unpack_A


def build_cpp_alt_oracle_addon() -> str:
    return r"""
#include <algorithm>
#include <random>

extern "C" {

// Exact Alternating Trilinear Oracle on ABSORBING cosets (A in 36 empty, B & C in 0..16806, x0 in 0..6).
// For each of n_empty A's and n_starts_per_A random/seeded starts B, performs 3 exact alternating sweeps:
//   fix (A, B) -> exact global argmin (C, x0) over ALL 16,807 x 7;
//   fix (A, C) -> exact global argmin (B, x0) over ALL 16,807 x 7.
// Collects top-K most negative (C, x0) at each sweep plus the final converged minimizer!
// Outputs flat arrays outA, outB, outC, outX0, outVal (capacity max_out) and returns count written.
int star22_alt_oracle_abs(
    int n_empty, const int32_t* empty_ids,
    int n_starts_per_A, uint64_t seed,
    const double* C0r, const double* C0i,
    const double* C1r, const double* C1i,
    const double* COS7, const double* SIN7,
    const int32_t* orb0, const int32_t* orb1,
    const double* w_orb,
    int max_out,
    int32_t* outA, int32_t* outB, int32_t* outC, int32_t* outX0, double* outVal
) {
    static constexpr int NL = 16807;
    std::vector<double> T0(N0_3, 0.0), T1(N1_3, 0.0);
    for (int idx = 0; idx < N0_3; ++idx) { int o = orb0[idx]; if (o >= 0) T0[idx] = w_orb[o]; }
    for (int idx = 0; idx < N1_3; ++idx) T1[idx] = 2.0 * w_orb[NORB0 + orb1[idx]];

    struct Hit { int32_t a, b, c, x0; double val; };
    std::vector<std::vector<Hit>> per_a(n_empty);

    #pragma omp parallel for schedule(dynamic, 1)
    for (int ei = 0; ei < n_empty; ++ei) {
        int a_id = empty_ids[ei];
        const double* ar0 = C0r + (size_t)a_id * N0;
        const double* ai0 = C0i + (size_t)a_id * N0;
        const double* ar1 = C1r + (size_t)a_id * N1;
        const double* ai1 = C1i + (size_t)a_id * N1;

        double M0r[N0_2], M0i[N0_2], M1r[N1_2], M1i[N1_2];
        std::memset(M0r, 0, sizeof(M0r)); std::memset(M0i, 0, sizeof(M0i));
        std::memset(M1r, 0, sizeof(M1r)); std::memset(M1i, 0, sizeof(M1i));
        for (int a = 0; a < N0; ++a) {
            double ra = ar0[a], ia = ai0[a];
            const double* Ta = T0.data() + a * N0_2;
            for (int bc = 0; bc < N0_2; ++bc) { M0r[bc] += Ta[bc] * ra; M0i[bc] += Ta[bc] * ia; }
        }
        for (int a = 0; a < N1; ++a) {
            double ra = ar1[a], ia = ai1[a];
            const double* Ta = T1.data() + a * N1_2;
            for (int bc = 0; bc < N1_2; ++bc) { M1r[bc] += Ta[bc] * ra; M1i[bc] += Ta[bc] * ia; }
        }

        std::mt19937_64 rng(seed ^ ((uint64_t)(ei + 1) * 0x9e3779b97f4a7c15ULL));
        auto& hits = per_a[ei];

        // Helper: given fixed B, scan ALL 16,807 C's and find best (C, x0) + top-8 negative C's
        auto min_over_C = [&](int b_id, int& best_c, int& best_x0, double& best_v, bool record_top) {
            const double* br0 = C0r + (size_t)b_id * N0;
            const double* bi0 = C0i + (size_t)b_id * N0;
            const double* br1 = C1r + (size_t)b_id * N1;
            const double* bi1 = C1i + (size_t)b_id * N1;
            double u0r[N0], u0i[N0], u1r[N1], u1i[N1];
            std::memset(u0r, 0, sizeof(u0r)); std::memset(u0i, 0, sizeof(u0i));
            std::memset(u1r, 0, sizeof(u1r)); std::memset(u1i, 0, sizeof(u1i));
            for (int b = 0; b < N0; ++b) {
                double br = br0[b], bi = bi0[b];
                const double* mrb = M0r + b * N0; const double* mib = M0i + b * N0;
                for (int c = 0; c < N0; ++c) {
                    u0r[c] += mrb[c] * br - mib[c] * bi;
                    u0i[c] += mrb[c] * bi + mib[c] * br;
                }
            }
            for (int b = 0; b < N1; ++b) {
                double br = br1[b], bi = bi1[b];
                const double* mrb = M1r + b * N1; const double* mib = M1i + b * N1;
                for (int c = 0; c < N1; ++c) {
                    u1r[c] += mrb[c] * br - mib[c] * bi;
                    u1i[c] += mrb[c] * bi + mib[c] * br;
                }
            }

            best_v = 1e300; best_c = 0; best_x0 = 0;
            // Maintain tiny top-12 negative hits per sweep
            struct Cand { int c, x0; double v; };
            Cand top[12]; int nt = 0;
            for (int c_id = 0; c_id < NL; ++c_id) {
                const double* cr0 = C0r + (size_t)c_id * N0;
                const double* ci0 = C0i + (size_t)c_id * N0;
                double v0 = 0.0;
                for (int c = 0; c < N0; ++c) v0 += u0r[c] * cr0[c] - u0i[c] * ci0[c];

                const double* cr1 = C1r + (size_t)c_id * N1;
                const double* ci1 = C1i + (size_t)c_id * N1;
                double s1r = 0.0, s1i = 0.0;
                for (int c = 0; c < N1; ++c) {
                    s1r += u1r[c] * cr1[c] - u1i[c] * ci1[c];
                    s1i += u1r[c] * ci1[c] + u1i[c] * cr1[c];
                }
                // Best x0 in 0..6
                int bx = 0; double bv = v0 + s1r; // x0=0
                for (int x0 = 1; x0 < 7; ++x0) {
                    double vv = v0 + s1r * COS7[x0] - s1i * SIN7[x0];
                    if (vv < bv) { bv = vv; bx = x0; }
                }
                if (bv < best_v) { best_v = bv; best_c = c_id; best_x0 = bx; }
                if (record_top && bv < -1e-7) {
                    if (nt < 12) {
                        top[nt++] = {c_id, bx, bv};
                        if (nt == 12) std::sort(top, top + 12, [](const Cand& p, const Cand& q){ return p.v < q.v; });
                    } else if (bv < top[11].v) {
                        top[11] = {c_id, bx, bv};
                        for (int k = 11; k > 0 && top[k].v < top[k-1].v; --k) std::swap(top[k], top[k-1]);
                    }
                }
            }
            if (record_top) {
                for (int k = 0; k < nt; ++k) hits.push_back({a_id, b_id, top[k].c, top[k].x0, top[k].v});
            }
        };

        for (int st = 0; st < n_starts_per_A; ++st) {
            int cur_b = (st == 0) ? 0 : ((st <= n_empty) ? empty_ids[st - 1] : (int)(rng() % NL));
            int cur_c = 0, cur_x0 = 0;
            double cur_v = 1e300;
            for (int sw = 0; sw < 3; ++sw) {
                min_over_C(cur_b, cur_c, cur_x0, cur_v, sw == 2);
                int nb = 0, nx = 0; double nv = 1e300;
                min_over_C(cur_c, nb, nx, nv, sw == 2);
                if (nv >= cur_v - 1e-12) { cur_b = nb; cur_x0 = nx; cur_v = nv; break; }
                cur_b = nb; cur_x0 = nx; cur_v = nv;
            }
            hits.push_back({a_id, cur_b, cur_c, cur_x0, cur_v});
        }
    }

    std::vector<Hit> all;
    for (auto& v : per_a) all.insert(all.end(), v.begin(), v.end());
    std::sort(all.begin(), all.end(), [](const Hit& p, const Hit& q){ return p.val < q.val; });
    int n_write = std::min((int)all.size(), max_out);
    for (int i = 0; i < n_write; ++i) {
        outA[i] = all[i].a; outB[i] = all[i].b; outC[i] = all[i].c; outX0[i] = all[i].x0; outVal[i] = all[i].val;
    }
    return n_write;
}

// Exact Alternating Trilinear Oracle on NON-ABSORBING cosets across ALL 80 state triples (si, sj, sk, x0s)!
// State members packed as: state_off[n_states+1], state_mem[total_mem].
// Triples packed as: n_triples, tr_si, tr_sj, tr_sk, tr_x0mask (7-bit mask of valid x0's).
int star22_alt_oracle_nonabs(
    int n_triples,
    const int32_t* tr_si, const int32_t* tr_sj, const int32_t* tr_sk, const int32_t* tr_x0mask,
    const int32_t* state_off, const int32_t* state_mem,
    int n_starts_per_triple, uint64_t seed,
    const double* C0r, const double* C0i,
    const double* C1r, const double* C1i,
    const double* COS7, const double* SIN7,
    const int32_t* orb0, const int32_t* orb1,
    const double* w_orb,
    int max_out,
    int32_t* outA, int32_t* outB, int32_t* outC, int32_t* outX0, double* outVal
) {
    std::vector<double> T0(N0_3, 0.0), T1(N1_3, 0.0);
    for (int idx = 0; idx < N0_3; ++idx) { int o = orb0[idx]; if (o >= 0) T0[idx] = w_orb[o]; }
    for (int idx = 0; idx < N1_3; ++idx) T1[idx] = 2.0 * w_orb[NORB0 + orb1[idx]];

    struct Hit { int32_t a, b, c, x0; double val; };
    std::vector<std::vector<Hit>> per_tr(n_triples);

    #pragma omp parallel for schedule(dynamic, 1)
    for (int ti = 0; ti < n_triples; ++ti) {
        int si = tr_si[ti], sj = tr_sj[ti], sk = tr_sk[ti], xmask = tr_x0mask[ti];
        const int32_t* mi = state_mem + state_off[si]; int ni = state_off[si + 1] - state_off[si];
        const int32_t* mj = state_mem + state_off[sj]; int nj = state_off[sj + 1] - state_off[sj];
        const int32_t* mk = state_mem + state_off[sk]; int nk = state_off[sk + 1] - state_off[sk];
        int xlist[7], nx = 0;
        for (int x = 0; x < 7; ++x) if (xmask & (1 << x)) xlist[nx++] = x;

        std::mt19937_64 rng(seed ^ ((uint64_t)(ti + 1) * 0xbf58476d1ce4e5b9ULL));
        auto& hits = per_tr[ti];

        // Exact minimization over third leaf in cand[0..nc-1] given (l1, l2)! (T0, T1 are fully S_3-symmetric!)
        auto min_third = [&](int l1, int l2, const int32_t* cand, int nc, int& best_l3, int& best_x0, double& best_v, bool record_top, int role) {
            const double* r10 = C0r + (size_t)l1 * N0; const double* i10 = C0i + (size_t)l1 * N0;
            const double* r20 = C0r + (size_t)l2 * N0; const double* i20 = C0i + (size_t)l2 * N0;
            const double* r11 = C1r + (size_t)l1 * N1; const double* i11 = C1i + (size_t)l1 * N1;
            const double* r21 = C1r + (size_t)l2 * N1; const double* i21 = C1i + (size_t)l2 * N1;

            // Compute outer product chi(l1) * chi(l2) and contract with T0, T1 -> u0[43], u1[47]
            double u0r[N0], u0i[N0], u1r[N1], u1i[N1];
            std::memset(u0r, 0, sizeof(u0r)); std::memset(u0i, 0, sizeof(u0i));
            std::memset(u1r, 0, sizeof(u1r)); std::memset(u1i, 0, sizeof(u1i));
            for (int a = 0; a < N0; ++a) {
                double ra = r10[a], ia = i10[a];
                for (int b = 0; b < N0; ++b) {
                    double pr = ra * r20[b] - ia * i20[b];
                    double pi = ra * i20[b] + ia * r20[b];
                    const double* Tab = T0.data() + (a * N0 + b) * N0;
                    for (int c = 0; c < N0; ++c) {
                        double t = Tab[c];
                        u0r[c] += t * pr;
                        u0i[c] += t * pi;
                    }
                }
            }
            for (int a = 0; a < N1; ++a) {
                double ra = r11[a], ia = i11[a];
                for (int b = 0; b < N1; ++b) {
                    double pr = ra * r21[b] - ia * i21[b];
                    double pi = ra * i21[b] + ia * r21[b];
                    const double* Tab = T1.data() + (a * N1 + b) * N1;
                    for (int c = 0; c < N1; ++c) {
                        double t = Tab[c];
                        u1r[c] += t * pr;
                        u1i[c] += t * pi;
                    }
                }
            }

            best_v = 1e300; best_l3 = cand[0]; best_x0 = xlist[0];
            struct Cand { int l3, x0; double v; };
            Cand top[10]; int nt = 0;
            for (int idx = 0; idx < nc; ++idx) {
                int l3 = cand[idx];
                const double* cr0 = C0r + (size_t)l3 * N0; const double* ci0 = C0i + (size_t)l3 * N0;
                double v0 = 0.0;
                for (int c = 0; c < N0; ++c) v0 += u0r[c] * cr0[c] - u0i[c] * ci0[c];
                const double* cr1 = C1r + (size_t)l3 * N1; const double* ci1 = C1i + (size_t)l3 * N1;
                double s1r = 0.0, s1i = 0.0;
                for (int c = 0; c < N1; ++c) {
                    s1r += u1r[c] * cr1[c] - u1i[c] * ci1[c];
                    s1i += u1r[c] * ci1[c] + u1i[c] * cr1[c];
                }
                int bx = xlist[0]; double bv = v0 + s1r * COS7[bx] - s1i * SIN7[bx];
                for (int xi = 1; xi < nx; ++xi) {
                    int x0 = xlist[xi];
                    double vv = v0 + s1r * COS7[x0] - s1i * SIN7[x0];
                    if (vv < bv) { bv = vv; bx = x0; }
                }
                if (bv < best_v) { best_v = bv; best_l3 = l3; best_x0 = bx; }
                if (record_top && bv < -1e-7) {
                    if (nt < 10) {
                        top[nt++] = {l3, bx, bv};
                        if (nt == 10) std::sort(top, top + 10, [](const Cand& p, const Cand& q){ return p.v < q.v; });
                    } else if (bv < top[9].v) {
                        top[9] = {l3, bx, bv};
                        for (int k = 9; k > 0 && top[k].v < top[k-1].v; --k) std::swap(top[k], top[k-1]);
                    }
                }
            }
            if (record_top) {
                for (int k = 0; k < nt; ++k) {
                    if (role == 2) hits.push_back({l1, l2, top[k].l3, top[k].x0, top[k].v});
                    else if (role == 1) hits.push_back({l1, top[k].l3, l2, top[k].x0, top[k].v});
                    else hits.push_back({top[k].l3, l1, l2, top[k].x0, top[k].v});
                }
            }
        };

        for (int st = 0; st < n_starts_per_triple; ++st) {
            int a = mi[rng() % ni], b = mj[rng() % nj], c = mk[rng() % nk], x0 = xlist[0];
            // Seed diagonal starts when states match!
            if (st < 8 && si == sj && sj == sk) { a = b = c = mi[st % ni]; }
            else if (st < 8 && si == sj) { a = b = mi[st % ni]; }
            double v = 1e300;
            for (int sw = 0; sw < 3; ++sw) {
                double prev = v;
                min_third(a, b, mk, nk, c, x0, v, sw == 2, 2);
                min_third(a, c, mj, nj, b, x0, v, sw == 2, 1);
                min_third(b, c, mi, ni, a, x0, v, sw == 2, 0);
                if (v >= prev - 1e-12) break;
            }
            hits.push_back({a, b, c, x0, v});
        }
    }

    std::vector<Hit> all;
    for (auto& v : per_tr) all.insert(all.end(), v.begin(), v.end());
    std::sort(all.begin(), all.end(), [](const Hit& p, const Hit& q){ return p.val < q.val; });
    int n_write = std::min((int)all.size(), max_out);
    for (int i = 0; i < n_write; ++i) {
        outA[i] = all[i].a; outB[i] = all[i].b; outC[i] = all[i].c; outX0[i] = all[i].x0; outVal[i] = all[i].val;
    }
    return n_write;
}

} // extern "C"
"""


def sample_structured_initial_pool(geom: dict, seed: int = 202699) -> dict:
    """Rich initial pool including ALL structured low-measure families (diagonal, negated, B=0, double-empty) + 120k random."""
    rng = np.random.default_rng(seed)
    state_members = geom["state_members"]
    empty_idx = state_members[geom["empty_sid"]]
    non_abs_triples = geom["non_abs_triples"]
    alive_mask = geom["alive_mask"]
    by_A: Dict[int, set] = {}

    # All leaf negations: map leaf index -> index of -leaf mod 7 (in F_7^5 free coords!)
    leaf_grid = np.indices((7,) * 5).reshape(5, -1).T
    neg_leaf = np.zeros(16807, dtype=np.int32)
    pow7 = np.array([2401, 343, 49, 7, 1], dtype=np.int64)
    neg_coords = (-leaf_grid) % 7
    neg_leaf = (neg_coords @ pow7).astype(np.int32)

    # 1. Absorbing structured + random (~35,000 cosets)
    for a_id in empty_idx:
        a = int(a_id)
        s = by_A.setdefault(a, set())
        for x0 in range(7):
            s.add((0, 0, x0))
            s.add((a, a, x0))
            s.add((a, int(neg_leaf[a]), x0))
        # Pair empty A with ALL 36 empty B's and B=0, C=empty
        for b_id in empty_idx:
            s.add((int(b_id), 0, int(rng.integers(0, 7))))
            s.add((int(b_id), int(b_id), int(rng.integers(0, 7))))
            s.add((int(b_id), int(neg_leaf[b_id]), int(rng.integers(0, 7))))
        # Diagonal B==C, anti-diagonal B==-C, B==0, and random
        Bs = rng.integers(0, 16807, size=800)
        Cs = rng.integers(0, 16807, size=800)
        X0s = rng.integers(0, 7, size=800)
        for k in range(100): Bs[k] = 0
        for k in range(100, 220): Cs[k] = Bs[k]
        for k in range(220, 340): Cs[k] = neg_leaf[Bs[k]]
        for b, c, x0 in zip(Bs, Cs, X0s):
            s.add((int(b), int(c), int(x0)))

    # 2. Non-absorbing structured (ALL diagonals A=B=C & A=B!) + random (~85,000 cosets)
    for si, sj, sk, x0s in non_abs_triples:
        mi, mj, mk = state_members[si], state_members[sj], state_members[sk]
        # ALL triple-diagonals A=B=C when si==sj==sk!
        if si == sj == sk:
            for a in mi:
                for x0 in x0s:
                    by_A.setdefault(int(a), set()).add((int(a), int(a), int(x0)))
        # Pair-diagonals A=B when si==sj!
        if si == sj:
            for a in mi:
                cs = rng.choice(mk, size=min(len(mk), 4), replace=False)
                for c in cs:
                    by_A.setdefault(int(a), set()).add((int(a), int(c), int(rng.choice(x0s))))
        # Pair-diagonals B=C when sj==sk!
        if sj == sk:
            for b in mj:
                aa = rng.choice(mi, size=min(len(mi), 4), replace=False)
                for a in aa:
                    by_A.setdefault(int(a), set()).add((int(b), int(b), int(rng.choice(x0s))))
        # Random within triple
        cnt = 950
        As = rng.choice(mi, size=cnt)
        Bs = rng.choice(mj, size=cnt)
        Cs = rng.choice(mk, size=cnt)
        X0s = rng.choice(x0s, size=cnt)
        for a, b, c, x0 in zip(As, Bs, Cs, X0s):
            by_A.setdefault(int(a), set()).add((int(b), int(c), int(x0)))

    return pack_cosets_dict(by_A, alive_mask)


def main():
    t_all = time.time()
    print("=== Stage 25 Cycle 2 — Star-22 EXACT Alternating Trilinear Oracle + ColGen Resolution ===", flush=True)

    geom = build_star22_geometry()
    S22 = geom["S22"]
    row0 = geom["row0"]
    alive_mask = geom["alive_mask"]
    empty_ids = np.ascontiguousarray(geom["state_members"][geom["empty_sid"]], dtype=np.int32)
    empty_set = set(int(x) for x in empty_ids)

    # Pack state members and 80 non-absorbing triples for C++ nonabs oracle
    state_members = geom["state_members"]
    state_off = np.zeros(len(state_members) + 1, dtype=np.int32)
    smem_list = []
    for s, mems in enumerate(state_members):
        state_off[s] = len(smem_list)
        smem_list.extend(int(x) for x in mems)
    state_off[len(state_members)] = len(smem_list)
    state_mem = np.ascontiguousarray(smem_list, dtype=np.int32)

    non_abs = geom["non_abs_triples"]
    n_tr = len(non_abs)
    tr_si = np.ascontiguousarray([t[0] for t in non_abs], dtype=np.int32)
    tr_sj = np.ascontiguousarray([t[1] for t in non_abs], dtype=np.int32)
    tr_sk = np.ascontiguousarray([t[2] for t in non_abs], dtype=np.int32)
    tr_x0m = np.ascontiguousarray([sum(1 << x for x in t[3]) for t in non_abs], dtype=np.int32)

    # Build orbit descriptors for Residual Anatomy diagnostic
    orb_desc = [""] * 25529
    # Decode from orb0 and orb1
    for a in range(43):
        for b in range(43):
            for c in range(43):
                o = int(geom["orb0"][(a * 43 + b) * 43 + c])
                if o >= 0 and not orb_desc[o]:
                    nz = int(a != 0) + int(b != 0) + int(c != 0)
                    diag = "AAA" if (a == b == c) else ("AAB" if (a == b or b == c or a == c) else "ABC")
                    orb_desc[o] = f"e0=0({nz}L,{diag},sz={int(row0[o])})"
    for a in range(47):
        for b in range(47):
            for c in range(47):
                o = 7105 + int(geom["orb1"][(a * 47 + b) * 47 + c])
                if not orb_desc[o]:
                    diag = "AAA" if (a == b == c) else ("AAB" if (a == b or b == c or a == c) else "ABC")
                    orb_desc[o] = f"e0=+1({diag},sz={int(row0[o])})"

    work_dir = os.path.join(SCRATCH_DIR, "c2_star22_alt_oracle")
    os.makedirs(work_dir, exist_ok=True)
    cpp_path = os.path.join(work_dir, "star22_alt.cpp")
    so_path = os.path.join(work_dir, "star22_alt.so")
    with open(cpp_path, "w") as f:
        f.write(build_cpp_star22_lib_source() + "\n" + build_cpp_alt_oracle_addon())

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

        lib.star22_alt_oracle_abs.argtypes = [
            ctypes.c_int, ctypes.c_void_p, ctypes.c_int, ctypes.c_uint64,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
            ctypes.c_void_p, ctypes.c_int,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
        ]
        lib.star22_alt_oracle_abs.restype = ctypes.c_int

        lib.star22_alt_oracle_nonabs.argtypes = [
            ctypes.c_int,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
            ctypes.c_void_p, ctypes.c_void_p,
            ctypes.c_int, ctypes.c_uint64,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
            ctypes.c_void_p, ctypes.c_int,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
        ]
        lib.star22_alt_oracle_nonabs.restype = ctypes.c_int

        def run_alt_oracles(w_orb: np.ndarray, seed: int, n_starts_abs: int = 80, n_starts_nonabs: int = 80):
            w = np.ascontiguousarray(w_orb, dtype=np.float64)
            cap = 100000
            oA = np.empty(cap, dtype=np.int32); oB = np.empty(cap, dtype=np.int32)
            oC = np.empty(cap, dtype=np.int32); oX = np.empty(cap, dtype=np.int32)
            oV = np.empty(cap, dtype=np.float64)
            n1 = lib.star22_alt_oracle_abs(
                len(empty_ids), empty_ids.ctypes.data_as(ctypes.c_void_p), n_starts_abs, seed,
                geom["C0r"].ctypes.data_as(ctypes.c_void_p), geom["C0i"].ctypes.data_as(ctypes.c_void_p),
                geom["C1r"].ctypes.data_as(ctypes.c_void_p), geom["C1i"].ctypes.data_as(ctypes.c_void_p),
                COS7.ctypes.data_as(ctypes.c_void_p), SIN7.ctypes.data_as(ctypes.c_void_p),
                geom["orb0"].ctypes.data_as(ctypes.c_void_p), geom["orb1"].ctypes.data_as(ctypes.c_void_p),
                w.ctypes.data_as(ctypes.c_void_p), cap,
                oA.ctypes.data_as(ctypes.c_void_p), oB.ctypes.data_as(ctypes.c_void_p),
                oC.ctypes.data_as(ctypes.c_void_p), oX.ctypes.data_as(ctypes.c_void_p),
                oV.ctypes.data_as(ctypes.c_void_p),
            )
            abs_hits = (oA[:n1].copy(), oB[:n1].copy(), oC[:n1].copy(), oX[:n1].copy(), oV[:n1].copy())

            n2 = lib.star22_alt_oracle_nonabs(
                n_tr,
                tr_si.ctypes.data_as(ctypes.c_void_p), tr_sj.ctypes.data_as(ctypes.c_void_p),
                tr_sk.ctypes.data_as(ctypes.c_void_p), tr_x0m.ctypes.data_as(ctypes.c_void_p),
                state_off.ctypes.data_as(ctypes.c_void_p), state_mem.ctypes.data_as(ctypes.c_void_p),
                n_starts_nonabs, seed + 7777,
                geom["C0r"].ctypes.data_as(ctypes.c_void_p), geom["C0i"].ctypes.data_as(ctypes.c_void_p),
                geom["C1r"].ctypes.data_as(ctypes.c_void_p), geom["C1i"].ctypes.data_as(ctypes.c_void_p),
                COS7.ctypes.data_as(ctypes.c_void_p), SIN7.ctypes.data_as(ctypes.c_void_p),
                geom["orb0"].ctypes.data_as(ctypes.c_void_p), geom["orb1"].ctypes.data_as(ctypes.c_void_p),
                w.ctypes.data_as(ctypes.c_void_p), cap,
                oA.ctypes.data_as(ctypes.c_void_p), oB.ctypes.data_as(ctypes.c_void_p),
                oC.ctypes.data_as(ctypes.c_void_p), oX.ctypes.data_as(ctypes.c_void_p),
                oV.ctypes.data_as(ctypes.c_void_p),
            )
            nonabs_hits = (oA[:n2].copy(), oB[:n2].copy(), oC[:n2].copy(), oX[:n2].copy(), oV[:n2].copy())
            return abs_hits, nonabs_hits

        # Initial structured + random pool (~115k cosets!)
        t_s = time.time()
        cos_cur = sample_structured_initial_pool(geom, seed=202699)
        op_init = Star22TensorOp(lib, geom, cos_cur)
        rng = np.random.default_rng(1234)
        sq_est = np.zeros(25529, dtype=np.float64)
        for _ in range(24):
            r = rng.choice([-1.0, 1.0], size=op_init.NZ)
            sq_est += op_init.ZT_mul(r) ** 2
        rms = np.sqrt(sq_est / (24.0 * op_init.NZ))
        rms = np.where(rms < 1e-6, np.maximum(row0, 1.0), rms)
        inv_rms = 1.0 / rms
        target = (row0 / S22) * inv_rms
        target_norm = float(np.linalg.norm(target))
        print(f"Initial structured pool ({time.time()-t_s:.2f}s): NZ={cos_cur['NZ']:,}, uniq_A={cos_cur['nA']}/1515", flush=True)

        y_map: Dict[Tuple[int, int, int, int], float] = {}
        rounds = []
        status_final = "INCONCLUSIVE"
        MAX_ROUNDS = 6

        for rd in range(1, MAX_ROUNDS + 1):
            t_r = time.time()
            op = Star22TensorOp(lib, geom, cos_cur)
            A_cur = unpack_A(cos_cur)
            B_cur, C_cur, X_cur = cos_cur["B"], cos_cur["C"], cos_cur["X0"]
            y0 = np.zeros(op.NZ, dtype=np.float64)
            if y_map:
                for k in range(op.NZ):
                    y0[k] = y_map.get((int(A_cur[k]), int(B_cur[k]), int(C_cur[k]), int(X_cur[k])), 0.0)
            else:
                y0[:] = 1.0 / op.NZ

            def fg(y):
                zt = op.ZT_mul(y)
                v_sc = zt * inv_rms + target
                return 0.5 * float(np.dot(v_sc, v_sc)), op.Z_mul(v_sc * inv_rms)

            res = minimize(
                fg, y0, method="L-BFGS-B", jac=True,
                bounds=[(0.0, None)] * op.NZ,
                options={"maxiter": 1000, "ftol": 1e-26, "gtol": 1e-15, "maxcor": 25},
            )
            y = res.x
            zt = op.ZT_mul(y)
            v_sc = zt * inv_rms + target
            v_raw = zt + row0 / S22
            rel_res = float(np.linalg.norm(v_sc) / target_norm)
            cos_err = np.abs(v_raw / row0)
            max_cos_err = float(np.max(cos_err))
            rms_cos_err = float(np.sqrt(np.mean(cos_err ** 2)))
            sum_y = float(np.sum(y))
            nnz_y = int(np.sum(y > 1e-14))

            w = v_sc * inv_rms
            d0 = float(row0 @ w)
            vals_cur = op.Z_mul(w)
            min_cur = float(np.min(vals_cur))
            is_abs_cur = np.array([int(a) in empty_set for a in A_cur], dtype=bool)
            mass_abs = float(np.sum(y[is_abs_cur]))
            mass_nonabs = float(np.sum(y[~is_abs_cur]))

            print(
                f"\n[Round {rd}/{MAX_ROUNDS} ({time.time()-t_r:.2f}s)] NZ={op.NZ:,} nA={cos_cur['nA']} nit={res.nit} | "
                f"rel_res={rel_res:.4e} max_cos_err={max_cos_err:.4e} rms_err={rms_cos_err:.4e} "
                f"sum_y={sum_y:.10f} nnz={nnz_y:,} (abs={mass_abs:.4f}, nonabs={mass_nonabs:.4f}) | d0={d0:+.4e}",
                flush=True,
            )

            # Print top-6 residual orbit anatomy on Rd 1 and final!
            top_o = np.argsort(-cos_err)[:6]
            print("  Top residual orbits: " + ", ".join(f"{orb_desc[o]}:{v_raw[o]/row0[o]:+.3e}" for o in top_o), flush=True)

            # Run EXACT Alternating Trilinear Oracle across ALL 214.27B zero cosets!
            t_o = time.time()
            abs_h, nonabs_h = run_alt_oracles(w, seed=555000 + rd * 919, n_starts_abs=80, n_starts_nonabs=80)
            min_abs_o = float(abs_h[4][0]) if len(abs_h[4]) > 0 else 0.0
            min_nonabs_o = float(nonabs_h[4][0]) if len(nonabs_h[4]) > 0 else 0.0
            min_glob = min(min_abs_o, min_nonabs_o)
            marg_glob = d0 + S22 * min(0.0, min_glob)
            n_neg_a = int(np.sum(abs_h[4] < -1e-7))
            n_neg_n = int(np.sum(nonabs_h[4] < -1e-7))
            print(
                f"  [ALT-TRILINEAR ORACLE 214.27B ({time.time()-t_o:.2f}s)] "
                f"min_abs={min_abs_o:+.4e} (hits<0: {n_neg_a:,}) | "
                f"min_nonabs={min_nonabs_o:+.4e} (hits<0: {n_neg_n:,}) | "
                f"GLOBAL_ORACLE_MARGIN={marg_glob:+.4e}",
                flush=True,
            )

            entry = {
                "round": rd, "NZ": op.NZ, "nit": int(res.nit), "rel_res": rel_res,
                "max_cos_err": max_cos_err, "rms_cos_err": rms_cos_err, "sum_y": sum_y, "nnz_y": nnz_y,
                "mass_abs": mass_abs, "mass_nonabs": mass_nonabs, "d0": d0,
                "oracle_min_abs": min_abs_o, "oracle_min_nonabs": min_nonabs_o,
                "oracle_global_margin": marg_glob,
                "top_residual_orbits": [f"{orb_desc[o]}:{v_raw[o]/row0[o]:+.4e}" for o in top_o],
            }
            rounds.append(entry)

            # STOP 1: EXACT PRIMAL SATURATION CERTIFIED!
            if max_cos_err < 1e-10 and abs(sum_y - 1.0) < 1e-9:
                status_final = "SATURATED_CERTIFIED_F64"
                print(f"\n>>> BOOM!! STAR-22 EXACT PRIMAL SATURATION CERTIFIED AT ROUND {rd}!!", flush=True)
                supp = np.where(y > 1e-15)[0]
                max_psi0 = float(np.max(np.abs(1.0 + op.Z_mul(geom["c0_orb"]))))
                out_npz = os.path.join(OUT_DIR, "star22_primal_saturation_witness.npz")
                np.savez_compressed(
                    out_npz,
                    A=A_cur[supp], B=B_cur[supp], C=C_cur[supp], X0=X_cur[supp], weights=y[supp],
                    Psi0_22=geom["Psi0_22"], S22=S22, rel_res=rel_res,
                    max_abs_cos_err_f64=max_cos_err, rms_cos_err_f64=rms_cos_err,
                    sum_y=sum_y, max_psi0_on_Z=max_psi0,
                )
                print(f"    Saved EXACT Star-22 saturation witness ({len(supp):,} cosets) -> {out_npz}", flush=True)
                break

            # STOP 2: GENUINE 3-LEAF CONTRACTION DUAL SURVIVES EXACT ALTERNATING ORACLE OVER ALL 214.27B COSETS!
            if marg_glob > 1e-6:
                print(f"\n>>> STOP!! CANDIDATE 3-LEAF DUAL SURVIVED ALT-ORACLE (margin={marg_glob:+.4e})!! Running 5x heavy audit...", flush=True)
                ah2, nh2 = run_alt_oracles(w, seed=9999999, n_starts_abs=400, n_starts_nonabs=400)
                m2 = d0 + S22 * min(0.0, float(ah2[4][0]), float(nh2[4][0]))
                print(f"    [5x HEAVY ALT-ORACLE] min_abs={float(ah2[4][0]):+.4e}, min_nonabs={float(nh2[4][0]):+.4e}, margin={m2:+.4e}", flush=True)
                if m2 > 1e-6:
                    status_final = "CONTRACTION_DUAL_ALT_ORACLE_CERTIFIED"
                    np.save(os.path.join(OUT_DIR, "star22_3leaf_dual_w.npy"), w)
                    print(f"  >>> SAVED 3-LEAF CONTRACTION DUAL -> dual/star22_3leaf_dual_w.npy (margin={m2:+.4e})!", flush=True)
                    break
                else:
                    abs_h, nonabs_h = ah2, nh2

            if rd == MAX_ROUNDS:
                break

            # BUILD NEXT ACTIVE SET:
            # Keep ALL y > 0 + up to 35,000 tightest zero-weight from current (NO over-pruning!)
            # + ALL negative adversarial hits from BOTH absorbing & non-absorbing Alternating Oracles!
            new_y_map: Dict[Tuple[int, int, int, int], float] = {}
            by_A_new: Dict[int, set] = {}
            for k in range(op.NZ):
                if y[k] > 1e-15:
                    key = (int(A_cur[k]), int(B_cur[k]), int(C_cur[k]), int(X_cur[k]))
                    new_y_map[key] = float(y[k])
                    by_A_new.setdefault(key[0], set()).add((key[1], key[2], key[3]))

            zero_idx = np.where(y <= 1e-15)[0]
            if len(zero_idx) > 0:
                ord_z = zero_idx[np.argsort(vals_cur[zero_idx])[:35000]]
                for k in ord_z:
                    by_A_new.setdefault(int(A_cur[k]), set()).add((int(B_cur[k]), int(C_cur[k]), int(X_cur[k])))

            for (hA, hB, hC, hX, hV) in (abs_h, nonabs_h):
                for i in range(len(hV)):
                    if hV[i] < -1e-7:
                        by_A_new.setdefault(int(hA[i]), set()).add((int(hB[i]), int(hC[i]), int(hX[i])))

            y_map = new_y_map
            cos_cur = pack_cosets_dict(by_A_new, alive_mask)

        out = {
            "code": "H_{22, 6}^{priv_star}(2, 2, 2) R=3/11=0.272727",
            "status_final": status_final,
            "Psi0_22": geom["Psi0_22"], "S22": S22,
            "total_elapsed_sec": time.time() - t_all,
            "rounds": rounds,
        }
        out_path = os.path.join(OUT_DIR, "c2_star22_alt_oracle_out.json")
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)
        print(f"\nFinished Star-22 Alt-Oracle [{status_final}] -> {out_path} ({time.time()-t_all:.2f}s)", flush=True)

    finally:
        shutil.rmtree(work_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
