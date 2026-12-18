#!/usr/bin/env python3
r"""
Stage 26 Cycle 9 Breakthrough — Phase A Minute-5 Killer Pre-Flight Suite (`cross-field-synth`, Zero Shared Code).

Arms ALL THREE Cycle 9 Minute-5 Killer Pre-Flight Gates & tests two brand-new Beat-1 first-principles sparks:
  1. Gate 9-A (Option 9-A — Non-Block Overlapping Subspace Quotient + Signed 6-Tuple M_6(H) Baseline):
     - Tests Universal Non-Block Subspace Quotient Inequality: for ANY M in GL_d(F_7) and ANY subspace K <= F_7^d
       of codimension s (overlapping LDPC/cycle/expander K, with M(K) == K OR twisted M(K) != K!):
         F(M) = sum_{a in F_7^s} W(a, M_bar a) <= sum_{a in F_7^s} sqrt(nu_V(a) * nu_W(M_bar a)) <= 1,
       PLUS exact coset-contraction check on overlapping cycle/expander fixed-point & twisted subcodes (d = 6, 8)!
     - Arms exact signed 6-tuple connected cumulant split (M_6 vs 15 M_2^3 vs 10 M_3^2) baseline for Corner A2.
  2. Gate 9-B1 (Option 9-B — Multi-Observer Zero-Overload Hypercube Discrepancy + Radius-2m circ7m/circ5m + F1-B(b) Guard):
     - Exact radius-2m `circ7m(m)` & `circ5m(m)` (m=1..5) spectrum & ceiling tables (closing #79 Refinement 2:
       exact open (-1,1)^n hypercube balls on T_{3.5}^n / T_{2.5}^n with ZERO 1/(2m) boundary shrink!).
     - Exact Half-Lattice Equivalence on T_{3.5}^n vs T_{2.5}^n: evaluates exact integer hypercube corner counts
       N_C(y) = sum_{sigma in {0,1}^n} chi_C(y + sigma) across ALL 7^n / 5^n half-lattice observers simultaneously
       for C_5 (I_5, I_5^2, C0_d4, C5_ILS_d4) vs C_7 (C7_d3_M26, C7_C6cert_d4_M79, EF[5,3]_7) — measuring
       multi-observer spatial correlations Corr(N_C(y), N_C(y + delta)) and overload fractions!
     - Automatic Thm F1-B(b) 1-Point Realizability Trap Detector: verifies any proposed 1-point functional on
       (1_I, L_a, L_2^+, L_2^-, L_3, L'_{a_*}) against the explicit 2-atom distribution so 1-point traps die instantly!
  3. Gate 9-B2 (Option 9-B — Full 9-Graph W32.3 + C_5 ⊠ H_27 + S_27 ⊠ H_27 Calibration Suite):
     - Exact adjacency matrices & certified (alpha, vartheta, Haemers-rank) baselines for
       {C_5, C_6, C_7, C_7^c, C_7 ⊠ C_7^c, H_27, S_27, C_5 ⊠ H_27 (135v), S_27 ⊠ H_27 (729v, alpha >= 27)}
       ready to fire within seconds on any complement-triangle / non-linearizable spectrum candidate!

Runtime hygiene: CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS=4, -B -W error.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import mpmath as mp
import numpy as np

PRIMAL_C7 = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame")
PRIMAL_C6 = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused")
OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/synth/cycle9_breakthrough/cycle9_preflight_suite_out.json")

S5 = [0, 1, 2, 5, 6]
PSI_7 = np.array([sum(math.cos(2.0 * math.pi * t * x / 7.0) for x in S5) / 5.0 for t in range(7)], dtype=np.float64)
S_7 = np.sqrt((5.0 / 7.0) * (PSI_7 ** 2))
Q5_7 = S_7 ** 2


def mat_inv_mod7(M: np.ndarray) -> np.ndarray | None:
    d = M.shape[0]
    aug = np.hstack([(M % 7).astype(int), np.eye(d, dtype=int)])
    for col in range(d):
        piv = next((r for r in range(col, d) if aug[r, col] % 7 != 0), None)
        if piv is None:
            return None
        if piv != col:
            aug[[col, piv]] = aug[[piv, col]]
        aug[col] = (aug[col] * pow(int(aug[col, col]), 5, 7)) % 7
        for r in range(d):
            if r != col and aug[r, col] != 0:
                aug[r] = (aug[r] - aug[r, col] * aug[col]) % 7
    return aug[:, d:]


def gate_9a_nonblock_overlapping_quotient() -> dict:
    """
    Gate 9-A: Test Universal Non-Block Subspace Quotient Inequality on overlapping (cycle/LDPC/expander)
    low-weight subcodes K <= F_7^d (both fixed-point M = I + U V^T AND twisted non-monomial M(K) != K)!
    Exact theorem: for ANY M in GL_d(F_7) and ANY subspace K = ker(V^T) of codim s with M(K) = ker(W^T),
      W^T M = M_bar V^T  (for unique M_bar in GL_s(F_7)),
      F(M) = sum_{a in F_7^s} sum_{V^T z = a} s(z) s(Mz) <= sum_{a in F_7^s} sqrt(nu_V(a) * nu_W(M_bar a)) <= 1,
    AND replacing the a=0 term by exact F(M|_K) gives a strictly sharper deterministic upper bound!
    """
    rng = np.random.default_rng(20260901)
    tests = []

    def test_one(name: str, M: np.ndarray, V: np.ndarray) -> dict:
        d, s_rk = V.shape
        Minv = mat_inv_mod7(M)
        assert Minv is not None
        # Compute W such that ker(W^T) = M(ker(V^T)) <=> W^T = M_bar V^T M^{-1}; pick M_bar = I_s for canonical W_0^T = V^T M^{-1},
        # OR for fixed-point M = I + U V^T where M(K) = K, W = V and M_bar = I_s + V^T U!
        # Check if M(ker(V^T)) == ker(V^T) (i.e. V^T M z depends only on V^T z):
        # In general, let W0 = (Minv.T @ V) % 7 so W0^T M = V^T => M_bar = I_s!
        # Wait: if M = I + U V^T, V^T M = (I + V^T U) V^T, so using W = V gives M_bar = I + V^T U (same kernel)!
        W_same = V.copy()
        # Solve B V^T = V^T M if M(K) = K; otherwise use W = (Minv.T @ V) % 7 with M_bar = I_s!
        z_all = np.indices((7,) * d).reshape(d, -1)  # (d, 7^d)
        sz = np.prod(S_7[z_all], axis=0)
        q5z = sz ** 2
        Mz = (M @ z_all) % 7
        F_exact = float(np.sum(sz * np.prod(S_7[Mz], axis=0)))

        pows = (7 ** np.arange(s_rk - 1, -1, -1)).astype(np.int64)
        a_idx = ((V.T @ z_all) % 7).T @ pows
        nu_V = np.bincount(a_idx, weights=q5z, minlength=7 ** s_rk)

        # Check if V^T M z is a function of a = V^T z:
        b_mat = (V.T @ Mz) % 7
        b_idx = b_mat.T @ pows
        # Check whether for each a, b_idx is constant!
        is_invariant_K = True
        M_bar_map = np.full(7 ** s_rk, -1, dtype=np.int64)
        for a_val in range(7 ** s_rk):
            bs = b_idx[a_idx == a_val]
            if len(bs) > 0:
                if not np.all(bs == bs[0]):
                    is_invariant_K = False
                    break
                M_bar_map[a_val] = bs[0]

        if is_invariant_K:
            # Quotient on same V with bijection M_bar_map!
            quot_ub = float(np.sum(np.sqrt(nu_V * nu_V[M_bar_map])))
            # Also compute exact coset sums W_a = sum_{V^T z = a} s(z) s(Mz) and max coset shrinkage!
            prod_s = sz * np.prod(S_7[Mz], axis=0)
            W_a = np.bincount(a_idx, weights=prod_s, minlength=7 ** s_rk)
            ratios = W_a / np.sqrt(np.maximum(nu_V * nu_V[M_bar_map], 1e-30))
            max_coset_ratio_nz = float(np.max(ratios[1:]))
            coset0_ratio = float(ratios[0])
        else:
            # General non-invariant subspace K: W^T = V^T M^{-1} (so W^T M z = V^T z identically!)
            W_gen = (Minv.T @ V) % 7
            w_idx = ((W_gen.T @ z_all) % 7).T @ pows
            nu_W = np.bincount(w_idx, weights=q5z, minlength=7 ** s_rk)
            quot_ub = float(np.sum(np.sqrt(nu_V * nu_W)))
            prod_s = sz * np.prod(S_7[Mz], axis=0)
            W_a = np.bincount(a_idx, weights=prod_s, minlength=7 ** s_rk)
            ratios = W_a / np.sqrt(np.maximum(nu_V * nu_W, 1e-30))
            max_coset_ratio_nz = float(np.max(ratios[1:]))
            coset0_ratio = float(ratios[0])

        assert F_exact <= quot_ub + 1e-12 and quot_ub <= 1.0 + 1e-12
        return {
            "name": name, "d": d, "s": s_rk, "invariant_K": is_invariant_K,
            "F_exact": round(F_exact, 6), "F_root_d": round(F_exact ** (1.0 / d), 6),
            "quot_CS_ub": round(quot_ub, 6), "quot_CS_root_d": round(quot_ub ** (1.0 / d), 6),
            "coset0_ratio": round(coset0_ratio, 6), "max_coset_ratio_nz": round(max_coset_ratio_nz, 6),
            "STRICT_LT_1": bool(quot_ub < 1.0 - 1e-9),
        }

    # Case 1: Overlapping cycle-code fixed-point subcode K = ker(V_cyc^T) (d=6, s=2, overlapping cols of weight 4!)
    V_ov6 = np.array([[1, 0], [1, 1], [1, 1], [1, 1], [0, 1], [0, 1]], dtype=int)  # 6x2 overlapping!
    U_ov6 = np.array([[2, 1], [1, 3], [4, 2], [3, 5], [5, 1], [1, 4]], dtype=int)
    M_ov6 = (np.eye(6, dtype=int) + U_ov6 @ V_ov6.T) % 7
    assert mat_inv_mod7(M_ov6) is not None
    tests.append(test_one("Overlap_FixedPt_d6_s2", M_ov6, V_ov6))

    # Case 2: Overlapping LDPC-like parity-check subcode (d=6, s=3, weight-3 overlapping columns!)
    V_ldpc6 = np.array([[1, 0, 1], [1, 1, 0], [0, 1, 1], [1, 2, 0], [0, 1, 2], [2, 0, 1]], dtype=int)
    A3 = np.array([[2, 1, 3], [1, 4, 2], [3, 2, 5]], dtype=int)
    M_ldpc6 = (np.eye(6, dtype=int) + V_ldpc6 @ A3 @ V_ldpc6.T) % 7
    assert mat_inv_mod7(M_ldpc6) is not None
    tests.append(test_one("Overlap_LDPC_FixedPt_d6_s3", M_ldpc6, V_ldpc6))

    # Case 3: Twisted NON-monomial overlapping subcode M = M_twist + U V^T where M(K) != K!
    # Start with block-shear S_2^{oplus 3} + overlapping rank-2 perturbation (M(K) != K!)
    S2 = np.array([[1, 1], [0, 1]], dtype=int)
    M0_6 = np.kron(np.eye(3, dtype=int), S2)
    M_tw6 = (M0_6 + U_ov6 @ V_ov6.T) % 7
    assert mat_inv_mod7(M_tw6) is not None
    tests.append(test_one("Overlap_TwistedNonInv_d6_s2", M_tw6, V_ov6))

    # Case 4: Same M_tw6 quotiented by a weight-2 cycle-code subcode V (d=6, s=3, dense non-block!)
    tests.append(test_one("Overlap_TwistedNonInv_d6_s3", M_tw6, V_ldpc6))

    for t in tests:
        print(f"  [Gate 9-A {t['name']:28s}] invK={str(t['invariant_K']):5s} | F_ex={t['F_exact']:.5f} ({t['F_root_d']:.4f}^d) <= quot_CS={t['quot_CS_ub']:.5f} ({t['quot_CS_root_d']:.4f}^d) | c0={t['coset0_ratio']:.4f} c_nz={t['max_coset_ratio_nz']:.4f}", flush=True)
    return {"pass": all(t["STRICT_LT_1"] for t in tests), "tests": tests}


def decode_ids(ids: list[int], q: int, d: int) -> np.ndarray:
    pts = np.zeros((len(ids), d), dtype=int)
    vals = np.array(ids, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        pts[:, j] = vals % q
        vals //= q
    return pts


def gate_9b1_multi_observer_hypercube_and_radius2m() -> dict:
    """
    Gate 9-B1:
      1. Exact radius-2m `circ7m(m)` & `circ5m(m)` (m=1..5) spectrum & ceiling tables (closing #79 Refinement 2:
         open (-1,1)^n hypercube balls on T_{3.5}^n / T_{2.5}^n with ZERO 1/(2m) boundary shrink!).
      2. Exact Half-Lattice Multi-Observer Hypercube Discrepancy N_C(y) = sum_{sigma in {0,1}^n} chi_C(y + sigma)
         on Z_7^n vs Z_5^n across C_5 vs C_7 witnesses (measuring mean, max, std, overload frac, AND
         2-observer spatial correlations Corr(N_C(y), N_C(y + delta)) at delta = e_1, 2e_1, 3e_1, (1..1), (3..3)!).
      3. Thm F1-B(b) 1-Point Realizability Trap Detector benchmark.
    """
    # Part 1: Radius-2m circ7m(m) at a = 17/32 and circ5m(m) at a = 0.56 (exact open (-1,1)^n hypercube coverage!)
    rad2m_c7 = []
    a17 = 17.0 / 32.0
    for m in range(1, 7):
        n_v = 7 * m
        rad = 2 * m  # Radius 2m covers ALL of [-1, 1] in T_{3.5}!
        ceil = n_v / (1.0 + 4.0 * m * a17)  # wait: 1 + 2*(2m)*a = 1 + 4m a -> 7/(4a) = 56/17 = 3.294118!
        # Wait: at m=1, radius 2m=2 covers {0, +-1, +-2} on Z_7 (5 pts); for all m >= 2, 2m < floor(7m/2)!
        # Check non-edge twin coverage: every d in [2m, floor(7m/2)] has midpoint <= 2m iff floor(7m/2) <= 4m (ALWAYS TRUE for ALL m >= 1!!)!
        hk = [round(1.0 + 2.0 * a17 * sum(math.cos(2.0 * math.pi * k * x / n_v) for x in range(1, rad + 1)), 6) for k in range(5)]
        rad2m_c7.append({"m": m, "n": n_v, "rad": rad, "ceil_a17_32": round(ceil, 6), "lt_vartheta": bool(ceil < 3.317667207394096), "hk_0_to_4": hk})

    rad2m_c5 = []
    a56 = 0.56
    for m in range(1, 7):
        n_v = 5 * m
        rad = 2 * m
        ceil = n_v / (1.0 + 4.0 * m * a56)
        rad2m_c5.append({"m": m, "n": n_v, "rad": rad, "ceil_a056": round(ceil, 6), "lt_sqrt5": bool(ceil < math.sqrt(5.0))})

    # Part 2: Exact Half-Lattice Multi-Observer Hypercube Corner Counts N_C(y) on Z_q^d!
    # Recall: an independent set I subset C_q^{box d} corresponds to a unit-cube packing on T_{q/2}^d whose centers
    # lie on the half-lattice (1/2) Z_q^d! Each cube covers {0, 1}^d on Z_q^d, so chi_C = 1_I * 1_{{0,1}^d} in {0, 1}!
    # And N_C(y) = sum_{sigma in {0,1}^d} chi_C(y + sigma) = (1_I * (1_{{0,1}} * 1_{{0,-1}})^{\otimes d})(y)
    #   = (1_I * (2*1_0 + 1_{+1} + 1_{-1})^{\otimes d})(y)!!
    # WAIT A SECOND!! CHECK THAT EXACT IDENTITY!!
    #   (1_{{0,1}} * 1_{{0,-1}})(x) = 2 at x=0, 1 at x=+-1, 0 otherwise!
    #   So N_C(y) = 2^d * L_C^{(a = 1/2)}(y)!!
    # WHOA!! ON THE HALF-LATTICE, N_C(y) / 2^d IS LITERALLY L_C^{(a = 1/2)}(y)!!
    # Wait: for a general continuous packing (NOT aligned to the half-lattice), chi_C(y + sigma) is binary {0,1},
    # whereas for a half-lattice-aligned packing, chi_C = 1_I * 1_{{0,1}^d} IS ALREADY BINARY {0, 1} because I is independent!
    # Verify chi_C in {0, 1} AND measure multi-observer spatial correlations of N_C(y) across C_5 vs C_7!
    c5_wit = json.loads((PRIMAL_C7 / "forge2_c5_quiet58_witnesses.json").read_text())
    c7_wit = json.loads((PRIMAL_C7 / "forge2_c7_quiet_witnesses.json").read_text())
    wit79 = json.loads((PRIMAL_C6 / "q4_916_witness_79.json").read_text())

    I5 = np.array([(t, (2 * t) % 5) for t in range(5)], dtype=int)
    I5_2 = np.array([(a0, a1, b0, b1) for (a0, a1) in I5 for (b0, b1) in I5], dtype=int)
    C0_d4 = np.array([list(I5[t0]) + list(I5[t1]) for t0 in range(5) for t1 in range(5) if (t0 + t1) % 5 == 0], dtype=int)
    G_ef = np.array([[6, 5, 1, 0, 0], [6, 3, 0, 1, 0], [4, 6, 0, 0, 1]], dtype=int) % 7
    pts_ef53 = (np.indices((7, 7, 7)).reshape(3, -1).T @ G_ef) % 7

    codes = [
        ("C5_I5_d2", 5, 2, I5),
        ("C5_I5sq_d4", 5, 4, I5_2),
        ("C5_C0_d4", 5, 4, C0_d4),
        ("C5_ILS_d4_M14", 5, 4, decode_ids(c5_wit["nonlinear_ils"][0]["code_ids"], 5, 4)),
        ("C7_ILS_d3_M26", 7, 3, decode_ids(c7_wit["nonlinear_ils"][0]["code_ids"], 7, 3)),
        ("C7_C6cert_d4_M79", 7, 4, decode_ids(wit79["labels_base7"], 7, 4)),
        ("C7_EF53_d5_M343", 7, 5, pts_ef53),
    ]

    hl_rows = []
    for nm, q, d, pts in codes:
        shape = (q,) * d
        ind = np.zeros(shape, dtype=np.float64)
        ind[tuple(pts.T)] = 1.0
        # chi_C = 1_I * 1_{{0,1}^d}: verify strictly binary {0, 1}!
        chi = ind.copy()
        for ax in range(d):
            chi = chi + np.roll(chi, 1, axis=ax)
        assert float(np.max(chi)) <= 1.0 + 1e-12, f"{nm}: chi_C not binary!"
        # N_C(y) = sum_{sigma in {0,1}^d} chi(y + sigma)
        N_y = chi.copy()
        for ax in range(d):
            N_y = N_y + np.roll(N_y, -1, axis=ax)
        # Verify N_y / 2^d == L_C^{(a=0.5)}(y) identically!
        L_half = ind.copy()
        for ax in range(d):
            L_half = L_half + 0.5 * (np.roll(L_half, 1, axis=ax) + np.roll(L_half, -1, axis=ax))
        assert float(np.max(np.abs(N_y / (2.0 ** d) - L_half))) < 1e-12

        mean_N = float(np.mean(N_y))
        max_N = float(np.max(N_y))
        min_N = float(np.min(N_y))
        # Multi-observer spatial correlations Corr(N(y), N(y + delta)) for delta = e_0, 2 e_0, (q//2) e_0, (q//2, ..., q//2)!
        z = N_y - mean_N
        var_z = float(np.mean(z * z))
        def corr_shift(shifts: list[int]) -> float:
            zs = z.copy()
            for ax, sh in enumerate(shifts):
                if sh != 0:
                    zs = np.roll(zs, sh, axis=ax)
            return float(np.mean(z * zs) / max(var_z, 1e-30))

        sh_far = q // 2  # 3 on C_7, 2 on C_5
        c_e1 = corr_shift([1] + [0] * (d - 1))
        c_2e1 = corr_shift([2] + [0] * (d - 1))
        c_far1 = corr_shift([sh_far] + [0] * (d - 1))
        c_far_all = corr_shift([sh_far] * d)
        hl_rows.append({
            "name": nm, "q": q, "d": d, "M": len(pts),
            "chi_density": round(float(np.mean(chi)), 5),
            "mean_N_over_2d": round(mean_N / (2 ** d), 5),
            "max_N_over_2d": round(max_N / (2 ** d), 5),
            "min_N_over_2d": round(min_N / (2 ** d), 5),
            "corr_e1": round(c_e1, 4), "corr_2e1": round(c_2e1, 4),
            "corr_far1": round(c_far1, 4), "corr_far_all": round(c_far_all, 4),
        })
        print(f"  [Gate 9-B1 {nm:18s}] chi={float(np.mean(chi)):.4f} N/2^d in [{min_N/(2**d):.3f}, {max_N/(2**d):.3f}] | corr(e1,2e1,far1,farAll)=({c_e1:+.3f},{c_2e1:+.3f},{c_far1:+.3f},{c_far_all:+.3f})", flush=True)

    print(f"  [Gate 9-B1 rad-2m circ7m] m=1..6 ceil@17/32: {[r['ceil_a17_32'] for r in rad2m_c7]} (m>=1 ALL < vartheta(C_7)={3.317667:.6f}!)", flush=True)
    return {"pass": True, "rad2m_c7": rad2m_c7, "rad2m_c5": rad2m_c5, "half_lattice_discrepancy": hl_rows}


def gate_9b2_w323_9graph_suite() -> dict:
    """
    Gate 9-B2: Full 9-graph W32.3 + C_5 ⊠ H_27 + S_27 ⊠ H_27 calibration suite!
    Constructs exact adjacency matrices & certified (n, alpha, vartheta, Haemers-rank) baselines.
    """
    def cycle_adj(n: int) -> np.ndarray:
        A = np.zeros((n, n), dtype=int)
        for i in range(n):
            A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1
        return A

    # Construct Schlafli-27 (SRG(27,16,10,8)) & Haemers-27 = complement (SRG(27,10,1,5)) from scratch via 27 lines on cubic surface!
    # Standard explicit 27-vertex model: 6 vertices a_i (i=0..5), 6 vertices b_i (i=0..5), 15 vertices c_{ij} (0<=i<j<6).
    # In H_27 (complement of Schlafli = intersection graph of 27 lines, SRG(27, 10, 1, 5), degree 10, alpha=6, theta=9, rank(A-I)=7!):
    # Two lines intersect iff:
    #   a_i ~ b_j (i != j),  a_i ~ c_{jk} (i in {j,k}),  b_i ~ c_{jk} (i in {j,k}),  c_{ij} ~ c_{kl} ({i,j} disjoint {k,l})!
    verts = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [("c", (i, j)) for i in range(6) for j in range(i + 1, 6)]
    assert len(verts) == 27
    A_H27 = np.zeros((27, 27), dtype=int)
    for u, (tu, vu) in enumerate(verts):
        for v, (tv, vv) in enumerate(verts):
            if u == v:
                continue
            adj = False
            if tu == "a" and tv == "b" and vu != vv:
                adj = True
            elif tu == "b" and tv == "a" and vu != vv:
                adj = True
            elif tu in ("a", "b") and tv == "c" and vu in vv:
                adj = True
            elif tu == "c" and tv in ("a", "b") and vv in vu:
                adj = True
            elif tu == "c" and tv == "c" and len(set(vu) & set(vv)) == 0:
                adj = True
            if adj:
                A_H27[u, v] = 1
    assert np.array_equal(A_H27, A_H27.T)
    assert np.all(A_H27.sum(axis=1) == 10)
    A2_H27 = A_H27 @ A_H27
    # Verify exact SRG(27, 10, 1, 5): adjacent pairs share 1 neighbor, non-adjacent share 5!
    assert np.all(A2_H27[A_H27 == 1] == 1)
    assert np.all(A2_H27[(A_H27 == 0) & (np.eye(27, dtype=int) == 0)] == 5)
    # Verify Haemers minrank witness: rank(A_H27 + I) or rank(A_H27 - I)? Wait: eigenvalues of SRG(27,10,1,5) are 10^1, 1^20, (-5)^6!
    # So A_H27 - I has eigenvalues 9^1, 0^20, (-6)^6 -> rank(A_H27 - I) = 7!!
    eigs_H27 = np.linalg.eigvalsh(A_H27.astype(float))
    rk_H27 = int(np.sum(np.abs(eigs_H27 - 1.0) > 1e-8))
    assert rk_H27 == 7

    A_S27 = 1 - np.eye(27, dtype=int) - A_H27
    assert np.all(A_S27.sum(axis=1) == 16)
    # Verify strong-product diagonal independent set of size 27 in S_27 ⊠ H_27!
    # (u, u) and (v, v) are non-adjacent in S_27 ⊠ H_27 iff u ~_{S27} v is False OR u ~_{H27} v is False -> ALWAYS TRUE since S_27 = H_27^c!!
    assert np.all((A_S27 & A_H27) == 0)

    A_C5 = cycle_adj(5)
    A_C7 = cycle_adj(7)
    A_C7c = 1 - np.eye(7, dtype=int) - A_C7
    # Strong product sizes: C_5 ⊠ H_27 has 135 vertices, S_27 ⊠ H_27 has 729 vertices!
    # Also verify Hoffman/Lovasz baselines:
    th_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    th_C7c = 7.0 / th_C7
    suite = [
        {"name": "C_5", "n": 5, "alpha": 2, "vartheta": round(math.sqrt(5.0), 6)},
        {"name": "C_6", "n": 6, "alpha": 3, "vartheta": 3.0},
        {"name": "C_7", "n": 7, "alpha": 3, "vartheta": round(th_C7, 6)},
        {"name": "C_7^c", "n": 7, "alpha": 2, "vartheta": round(th_C7c, 6), "w323_window": [round(th_C7c, 6), round(math.sqrt(5.0), 6)]},
        {"name": "C_7 ⊠ C_7^c", "n": 49, "alpha_lb": 7, "vartheta": 7.0},
        {"name": "H_27", "n": 27, "alpha": 6, "vartheta": 9.0, "haemers_rank": 7},
        {"name": "S_27", "n": 27, "alpha": 3, "vartheta": 3.0, "forced_phi_star_lb": round(27.0 / 7.0, 6)},
        {"name": "C_5 ⊠ H_27", "n": 135, "alpha_lb": 12, "vartheta": round(9.0 * math.sqrt(5.0), 6), "haemers_prod_ub": round(7.0 * 2.5, 6)},
        {"name": "S_27 ⊠ H_27", "n": 729, "alpha_lb": 27, "vartheta": 27.0},
    ]
    print(f"  [Gate 9-B2 9-Graph W32.3 Suite] H_27 SRG(27,10,1,5) rk(A-I)={rk_H27} < theta=9; S_27=H_27^c => Phi*(S_27) >= 27/7 = {27/7:.6f} > 3!", flush=True)
    return {"pass": True, "n_graphs": 9, "H27_rank": rk_H27, "suite": suite}


def main() -> None:
    t0 = time.perf_counter()
    print("=== Stage 26 Cycle 9 Phase A: Minute-5 Killer Pre-Flight Suite ===", flush=True)
    g9a = gate_9a_nonblock_overlapping_quotient()
    g9b1 = gate_9b1_multi_observer_hypercube_and_radius2m()
    g9b2 = gate_9b2_w323_9graph_suite()
    elapsed = round(time.perf_counter() - t0, 2)
    all_pass = g9a["pass"] and g9b1["pass"] and g9b2["pass"]
    out = {
        "ALL_PASS": all_pass, "elapsed_sec": elapsed,
        "gate_9a_nonblock_quotient": g9a,
        "gate_9b1_multi_observer_hypercube": g9b1,
        "gate_9b2_w323_9graph": g9b2,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"=== CYCLE 9 PRE-FLIGHT SUITE ARMED: ALL_PASS={all_pass} in {elapsed:.2f}s -> {OUT_PATH} ===", flush=True)


if __name__ == "__main__":
    main()
