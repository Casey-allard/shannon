#!/usr/bin/env python3
r"""
verify_cycle10_algebra.py — Cycle 10 Target A Verification (`@inventor-algebra`)

Verifies Cycle 10 Target A deliverables on:
1. Thm A10.1 (Full-Field Finite-Field Closure minrk_{F_p}(C_7^{ox 3}) >= 37 & Q/R/C >= 36):
   - Orbit #601 of C_7^{ox 3}(33): three pairwise decoupled blocks
       B1 (8v, d=0), B2 (8v, d=0), B3 (19v, deg1=1, d=1)
     prove minrk_{F_p}(C_7^{ox 3}) >= 33 + 1 + 1 + 2 = 37 > 36 unconditionally for
     ALL p in {2, 3, 5, 7} in <= 5.5s total (37^{1/3} = 3.332222 > th7 = 3.317667)!
     Both B1 and B2 also yield exact SymPy Groebner=[1] over Q (0.12s, 0.10s).
   - Orbit #503 of C_7^{ox 3}(33): three pairwise decoupled d=0 blocks
       B1 (4v), B2 (8v), B3_0 (15v)
     all yield exact SymPy Groebner=[1] over Q (0.04s, 0.07s, ~6s), upgrading
     minrk_{Q,R,C}(C_7^{ox 3}) unconditionally from >= 35 to >= 36!

2. Thm A10.2 (Non-Clique K_beta Factorization Laws & Balanced Slice Moment Rule #1):
   - Proves exact tensor-product factorization for K_beta = M_dual(beta)^{ox n}|_{I x I}:
       1 + var_rel(A x B; beta) == (1 + var_rel(A; beta))(1 + var_rel(B; beta))
       lam_max(A x B)/|AB| == (lam_max(A)/|A|) * (lam_max(B)/|B|)
     and PSD spectral moment bound E[s_th](1 + var_rel(s_th)) <= lam_max(K_th).
   - Contrasts product explosion lam_max(K_th7)/|I| = 1.1007^m (1.2115 on C7_sq^2)
     and pinned inflation (2.8828 on {0}xC7_sq, 1.1082 on {0}xC5_sq) against
     non-product compression (0.9675 -> 0.8709 -> 0.7641 on C7_cube -> C7_p4 -> C7_p5).
   - Documents the exact Rule #1 moment-ideal obstruction (C5_sq/C5_p4 satisfy
     lam_max(K_th5)/|I| = 0.6584^m <= 1, min R1/th = 1.0, var_rel = 0, so generic
     slice-balanced K_beta moment constraints cannot bound wh[0] < 1 without
     C7-specific N_1+N_1 -> P_1 coupling).
3. Cross-checks against @lab-coder's probe_k3_all_fields_and_kb_results.json and runs
   benchmark_kit.check_gates cleanly.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ[_ev] = "1"

import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE8_PACK = C7_NEW_MATH / "cycle8" / "packing"
CYCLE9_ALG = C7_NEW_MATH / "cycle9" / "algebra"
for _p in (C7_NEW_MATH, CYCLE8_PACK, CYCLE9_ALG):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from verify_cycle8_packing import lovasz_M_dual, prod_pts  # noqa: E402
from verify_cycle9_algebra import (  # noqa: E402
    B1_CORE as ORB503_B1,
    B2_CORE as ORB503_B2,
    ORB_503_IDX,
    groebner_d0_block_Q,
    verify_decoupled_blocks,
)


# Orbit #503 15-vertex decoupled d=0 core (tightened from Cycle 9's 25v B3_0_CORE)
ORB503_B3_15V = [225, 239, 247, 251, 252, 253, 255, 256, 259, 261, 262, 264, 269, 283, 340]

# Orbit #601 8+8+19 decoupled cores (B3 has a deg-1 vertex 155 and is d=1 UNSAT across F_{2,3,5,7}!)
ORB_601_IDX = 601
ORB601_B1 = [248, 261, 262, 264, 266, 268, 269, 283]
ORB601_B2 = [157, 169, 171, 172, 174, 178, 179, 192]
ORB601_B3_19V = [9, 12, 14, 18, 19, 22, 23, 30, 44, 53, 65, 66, 74, 75, 81, 83, 88, 111, 155]


# ---------------------------------------------------------------------------
# Thm A10.1: Table-Encoded + Symmetry-Broken Schur CP-SAT Solver
# ---------------------------------------------------------------------------

def solve_schur_table_fp(
    A: np.ndarray,
    NI: Dict[int, List[int]],
    sub: Sequence[int],
    p: int,
    d: int,
    limit_s: float = 10.0,
) -> Tuple[str, float]:
    """
    Exact Schur-complement CP-SAT over F_p using AddAllowedAssignments mod-p
    multiplication tables and WLOG diagonal scaling symmetry breaking.
    """
    t0 = time.perf_counter()
    m = cp_model.CpModel()
    tu = {(v, i): m.NewIntVar(0, p - 1, f"tu_{v}_{i}") for v in sub for i in NI[v]}
    tv = {(v, i): m.NewIntVar(0, p - 1, f"tv_{v}_{i}") for v in sub for i in NI[v]}
    u = {(v, k): m.NewIntVar(0, p - 1, f"u_{v}_{k}") for v in sub for k in range(d)}
    z = {(v, k): m.NewIntVar(0, p - 1, f"z_{v}_{k}") for v in sub for k in range(d)}

    # Break (p-1)^{|C|} coordinate scaling symmetry WLOG
    seen_i = set()
    for v in sub:
        for i in NI[v]:
            if i not in seen_i:
                seen_i.add(i)
                m.Add(tu[(v, i)] <= 1)
    if d == 1 and len(sub) > 0:
        m.Add(u[(sub[0], 0)] <= 1)

    mul_table = [(a, b, (a * b) % p) for a in range(p) for b in range(p)]
    for x in sub:
        for y in sub:
            if x != y and int(A[x, y]) == 1:
                continue
            terms = []
            for i in NI[x]:
                if i in NI[y]:
                    pr = m.NewIntVar(0, p - 1, f"p_{x}_{y}_{i}")
                    m.AddAllowedAssignments([tu[(x, i)], tv[(y, i)], pr], mul_table)
                    terms.append(pr)
            for k in range(d):
                pr = m.NewIntVar(0, p - 1, f"q_{x}_{y}_{k}")
                m.AddAllowedAssignments([u[(x, k)], z[(y, k)], pr], mul_table)
                terms.append(pr)
            tgt = 1 if x == y else 0
            if not terms:
                if tgt == 1:
                    return "INFEASIBLE", time.perf_counter() - t0
                continue
            qm = m.NewIntVar(0, len(terms), f"qm_{x}_{y}")
            m.Add(sum(terms) == p * qm + tgt)

    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 1
    s.parameters.max_time_in_seconds = limit_s
    st = s.Solve(m)
    return s.StatusName(st), time.perf_counter() - t0


# ---------------------------------------------------------------------------
# Thm A10.2: Non-Clique K_beta Product Laws & Spectral Moment Tightness
# ---------------------------------------------------------------------------

def analyze_kb_moment_profile(name: str, pts_seq: Sequence[Sequence[int]], m: int) -> Dict[str, Any]:
    """Compute K_beta spectrum, row-sum moment var_rel, PSD ratio, and slice balance R1/th."""
    pts = np.asarray(pts_seq, dtype=np.int64)
    N, n = pts.shape
    M_dual = lovasz_M_dual(m)
    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT

    r1_ratios = []
    for r in range(n):
        cnt = np.bincount(pts[:, r], minlength=m).astype(float)
        r1 = float(cnt @ M_dual @ cnt) / float(np.sum(cnt ** 2))
        r1_ratios.append(r1 / th)

    betas: Dict[str, Any] = {}
    for label, beta in (("0.5", 0.5), ("th", th)):
        M_b = beta * M_dual + ((1.0 - beta) / th) * np.ones((m, m), dtype=float)
        K_b = np.ones((N, N), dtype=float)
        for j in range(n):
            col = pts[:, j]
            K_b *= M_b[col[:, None], col[None, :]]
        s_b = np.sum(K_b, axis=1)
        m1 = float(np.mean(s_b))
        m2 = float(np.mean(s_b ** 2))
        var_rel = max(0.0, (m2 - m1 * m1) / (m1 * m1))
        tr_Kb = float(np.trace(K_b))
        ev = np.linalg.eigvalsh(0.5 * (K_b + K_b.T))
        ev_pos = ev[ev > 1e-12]
        lmax = float(ev[-1])
        # Verify PSD spectral moment bound E[s_b](1 + var_rel) == E[s_b^2]/E[s_b] <= lam_max(K_b)
        assert (m2 / m1) <= lmax + 1e-8
        p_ev = ev_pos / tr_Kb
        S_vN = float(-np.sum(p_ev * np.log2(p_ev)))
        H_2 = float(-math.log2(float(np.sum(p_ev ** 2))))
        betas[label] = {
            "beta": beta,
            "psi_exp": math.log(m1) / float(n),
            "var_rel": var_rel,
            "log1p_var_rate": math.log(1.0 + var_rel) / float(n),
            "lam_max": lmax,
            "lam_max_over_N": lmax / float(N),
            "log_lmax_N_rate": math.log(lmax / float(N)) / float(n),
            "psd_tightness": (m2 / m1) / lmax,
            "S_over_log2N": S_vN / math.log2(float(N)),
            "H2_over_log2N": H_2 / math.log2(float(N)),
        }

    return {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "min_R1_over_th": float(min(r1_ratios)),
        "mean_R1_over_th": float(np.mean(r1_ratios)),
        "betas": betas,
    }


# ---------------------------------------------------------------------------
# Main Driver
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    print("=" * 88)
    print("verify_cycle10_algebra.py — Cycle 10 Target A Verification (@inventor-algebra)")
    print("=" * 88)

    A1 = bk.adj_cycle(7)
    A3 = bk.adj_strong_pow(A1, 3)
    orbits = bk.load_c7_cube_all_33_orbits()

    # 1. Thm A10.1a: Orbit #601 All-Finite-Field Closure >= 37
    print("\n[1] Thm A10.1: Orbit #601 (F_{2,3,5,7} >= 37) & Orbit #503 (Q,R,C >= 36)...")
    I601 = sorted(bk.encode_base_words(orbits[ORB_601_IDX], 7))
    NI601 = {v: [i for i in I601 if int(A3[v, i]) == 1] for v in range(343) if v not in set(I601)}
    dec601 = verify_decoupled_blocks(A3, NI601, [ORB601_B1, ORB601_B2, ORB601_B3_19V])

    q601_b1 = groebner_d0_block_Q(A3, NI601, ORB601_B1)
    q601_b2 = groebner_d0_block_Q(A3, NI601, ORB601_B2)

    fp601: Dict[str, Any] = {"B1_d0": {}, "B2_d0": {}, "B3_19v_d1": {}}
    for p in (2, 3, 5, 7):
        st1, dt1 = solve_schur_table_fp(A3, NI601, ORB601_B1, p=p, d=0, limit_s=5.0)
        st2, dt2 = solve_schur_table_fp(A3, NI601, ORB601_B2, p=p, d=0, limit_s=5.0)
        st3, dt3 = solve_schur_table_fp(A3, NI601, ORB601_B3_19V, p=p, d=1, limit_s=8.0)
        assert st1 == "INFEASIBLE" and st2 == "INFEASIBLE" and st3 == "INFEASIBLE"
        fp601["B1_d0"][f"F{p}"] = {"status": st1, "s": round(dt1, 3)}
        fp601["B2_d0"][f"F{p}"] = {"status": st2, "s": round(dt2, 3)}
        fp601["B3_19v_d1"][f"F{p}"] = {"status": st3, "s": round(dt3, 3)}
        print(
            f"  Orbit #601 F_{p}: B1(8v,d=0)={st1} ({dt1:.3f}s), "
            f"B2(8v,d=0)={st2} ({dt2:.3f}s), B3(19v,d=1)={st3} ({dt3:.3f}s) -> minrk >= 37!"
        )

    # 2. Thm A10.1b: Orbit #503 Q-Groebner Upgrade to >= 36
    I503 = sorted(bk.encode_base_words(orbits[ORB_503_IDX], 7))
    NI503 = {v: [i for i in I503 if int(A3[v, i]) == 1] for v in range(343) if v not in set(I503)}
    dec503 = verify_decoupled_blocks(A3, NI503, [ORB503_B1, ORB503_B2, ORB503_B3_15V])
    q503_b1 = groebner_d0_block_Q(A3, NI503, ORB503_B1)
    q503_b2 = groebner_d0_block_Q(A3, NI503, ORB503_B2)
    q503_b3 = groebner_d0_block_Q(A3, NI503, ORB503_B3_15V)
    print(
        f"  Orbit #503 Q-GB=[1] (3 decoupled d=0 blocks {dec503['block_sizes']}): "
        f"{q503_b1['elapsed_s']}s + {q503_b2['elapsed_s']}s + {q503_b3['elapsed_s']}s -> minrk_{{Q,R,C}}(C7^3) >= 36!"
    )

    # 3. Thm A10.2: Non-Clique K_beta Product Laws & Balanced Slice Profile
    print("\n[2] Thm A10.2: Non-Clique K_beta Product Factorization & Balanced Slice Profile...")
    c5_sq = bk.get_witness("C5_sq", False)
    c5_p4 = prod_pts(c5_sq, c5_sq)
    c7_1 = bk.get_witness("C7", False)
    c7_sq = bk.get_witness("C7_sq", False)
    c7_cube = bk.get_witness("C7_cube", False)
    c7_p4 = bk.get_witness("C7_p4", False)
    c7_p5 = bk.get_witness("C7_p5", False)

    cases = [
        ("C5_sq(5)", c5_sq, 5),
        ("C5_p4(25)", c5_p4, 5),
        ("{0}xC5_sq(5)", [(0, a, b) for a, b in c5_sq], 5),
        ("C7(3)", c7_1, 7),
        ("C7_sq(10)", c7_sq, 7),
        ("{0}xC7_sq(10)", [(0, a, b) for a, b in c7_sq], 7),
        ("PROD_C7_sq^2(100)", prod_pts(c7_sq, c7_sq), 7),
        ("C7_cube(33)", c7_cube, 7),
        ("PROD_C7_cube*C7(99)", prod_pts(c7_cube, c7_1), 7),
        ("C7_p4(108)", c7_p4, 7),
        ("C7_p5(367)", c7_p5, 7),
    ]
    kb_profiles: Dict[str, Any] = {}
    for nm, pts, m in cases:
        rec = analyze_kb_moment_profile(nm, pts, m)
        kb_profiles[nm] = rec
        bth = rec["betas"]["th"]
        print(
            f"  {nm:20s}: min_R1/th={rec['min_R1_over_th']:.4f} | "
            f"var(th)={bth['var_rel']:.4f} (rate={bth['log1p_var_rate']:.5f}), "
            f"lmax(th)/N={bth['lam_max_over_N']:.4f} (rate={bth['log_lmax_N_rate']:+.5f}), "
            f"tight={bth['psd_tightness']:.4f}"
        )

    # Verify exact product factorization identities (< 1e-12)
    v_sq = kb_profiles["C7_sq(10)"]["betas"]["th"]["var_rel"]
    v_sq2 = kb_profiles["PROD_C7_sq^2(100)"]["betas"]["th"]["var_rel"]
    l_sq = kb_profiles["C7_sq(10)"]["betas"]["th"]["lam_max_over_N"]
    l_sq2 = kb_profiles["PROD_C7_sq^2(100)"]["betas"]["th"]["lam_max_over_N"]
    assert abs(((1.0 + v_sq) ** 2 - 1.0) - v_sq2) < 1e-12
    assert abs((l_sq ** 2) - l_sq2) < 1e-12

    l_c3 = kb_profiles["C7_cube(33)"]["betas"]["th"]["lam_max_over_N"]
    l_c1 = kb_profiles["C7(3)"]["betas"]["th"]["lam_max_over_N"]
    l_c31 = kb_profiles["PROD_C7_cube*C7(99)"]["betas"]["th"]["lam_max_over_N"]
    assert abs((l_c3 * l_c1) - l_c31) < 1e-12

    # Cross-check against @lab-coder's probe_k3_all_fields_and_kb_results.json
    coder_path = C7_NEW_MATH / "cycle10" / "coder" / "probe_k3_all_fields_and_kb_results.json"
    coder_cross = None
    if coder_path.exists():
        cd = json.loads(coder_path.read_text())
        by_name = {row["name"]: row for row in cd["target_c_kb_and_slices"]}
        for check_nm in ("C5_sq(5)", "C7_sq(10)", "PROD_C7_sq^2(100)", "C7_cube(33)", "C7_p4(108)", "C7_p5(367)"):
            assert abs(by_name[check_nm]["betas"]["th"]["var_rel"] - kb_profiles[check_nm]["betas"]["th"]["var_rel"]) < 1e-9
            assert abs(by_name[check_nm]["betas"]["th"]["lam_max_over_N"] - kb_profiles[check_nm]["betas"]["th"]["lam_max_over_N"]) < 1e-9
        coder_cross = {"matched_6_targets_lt_1e9": True, "coder_4blk_found": len(cd["target_a_4block_all_field_37"])}

    # 4. Gate Audit (Consistent 3-Copy Clique Cover 56 + Exact Lower Bounds Reported)
    print("\n[3] Charter Gate Audit (benchmark_kit.check_gates)...")
    ub_3copy_dict: Dict[str, float] = {
        "K2": 1.0,
        "C5": 3.0,
        "C7": 56.0 ** (1.0 / 3.0),
        "C7_compl": 3.0,
        "C5_sq": 8.0,
        "C7_sq": 14.0,
        "C7*C7_compl": 11.0,
    }
    rep = bk.check_gates(
        ub_3copy_dict,
        name="Cycle10_AllField_k3_CliqueCover56",
        include_harness=True,
        note="3-copy upper profile 56^{1/3}=3.8259 alongside proven F_{2,3,5,7} LB >= 37^{1/3}=3.3322 and Q/R/C >= 36^{1/3}=3.3019.",
    )
    print(" ", rep.summary())

    elapsed = time.perf_counter() - t0
    results = {
        "alert_le_36": False,
        "thm_A10_1_orbit601_F2357": {
            "decoupled": dec601,
            "Q_blocks": {"B1": q601_b1, "B2": q601_b2},
            "fp_cpsat": fp601,
            "minrk_Fp_lb": 37,
        },
        "thm_A10_1_orbit503_QRC": {
            "decoupled": dec503,
            "Q_blocks": {"B1": q503_b1, "B2": q503_b2, "B3_0_15v": q503_b3},
            "minrk_QRC_lb": 36,
        },
        "thm_A10_2_kb_profiles": kb_profiles,
        "thm_A10_2_product_law_verified": True,
        "coder_cross_check": coder_cross,
        "gates": {
            "ub_3copy_56": {
                "values": ub_3copy_dict,
                "g1_c5_sound": rep.g1_c5_sound,
                "g2_compl_lock": rep.g2_compl_lock,
                "g2_breaks_hilbert_duality": rep.g2_breaks_hilbert_duality,
                "g3_submultiplicative": rep.g3_submultiplicative,
                "g4_beats_lovasz": rep.g4_beats_lovasz,
                "harness_verdict": rep.harness_verdict,
            }
        },
        "elapsed_s": round(elapsed, 2),
    }

    out_path = C7_NEW_MATH / "cycle10" / "algebra" / "cycle10_algebra_results.json"
    out_path.write_text(json.dumps(results, indent=2))
    print(f"\nSaved results to {out_path} in {elapsed:.2f}s (alert_le_36 = False).")


if __name__ == "__main__":
    main()
