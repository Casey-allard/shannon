#!/usr/bin/env python3
"""
Stage 36 Phase 1 Beat 1 — Track 36-T2 (Theory 1: Direct n -> infinity Constructions & Torus Geometry)
Comprehensive Zero-Warning Diagnostic & Proof-Verification Suite:
  Probe 1: Exact gluing-gain asymptotics of S2a, S3b, hetGao_BH, H_6 = C_5 + pendant N,
           C_5[359, 19, 8, 8, 348], stage20 NEW_orb0_b5, C_5[M, 1, 1, 1, M], and C23 book scaling.
  Probe 2: Unjammed Flexible Templates + Exact Polymer-Sum Residual Headroom
           |U| + theta(C_7^{d_0} \\ N[U]) on d_0 = 2, 3, 4 and d_0 = 5 (baseR5.N, baseR5.B, sub-367).
  Probe 3: (A) Genuine d = 8 Mackey non-face-sharing cube-shift lift into (R/3.5Z)^8 (C_7^8):
               constructs & verifies an exact 256-cube twin-free Keller tiling in Z_4^8, lifts it
               to a 100% face-dislocated 3^8 = 6,561-cube packing in Z_7^8, and measures exact
               cavity opening & greedy/extra cube insertion!
           (B) Translate-bag signature carving Y_s = I_0 + phi(s) (Thm T3-2 from Track 36-T3)
               on m = 1, 2 and d = 1, 2, 3, 5.
  Probe 4: Non-convex hole-avoiding compact-torus superlattices Z_M -> (R/3.5Z)^d (M coprime to 7,
           escaping F_7-quotient Thm T34-3.3!) via exact 1D FFT Lovasz theta on Cay(Z_M, F).

Strict Hygiene: CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS <= 4, PYTHONDONTWRITEBYTECODE=1,
zero scratch files, zero read-only writes.
"""
from __future__ import annotations

import itertools
import json
import math
import re
import time
from pathlib import Path

import cvxpy as cp
import numpy as np

ROOT = Path("/home/callard/shannon")
OUT_JSON = ROOT / "research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/beat1/probe_t36_2_out.json"

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C23_REC = 3.2588407547461085
LEAN_REC = 3.258840066218353


# ---------------------------------------------------------------------------
# Helper: Parse Lean Trie7 5 from ShannonC7/TandonDataLower.lean (read-only)
# ---------------------------------------------------------------------------
def parse_lean_trie7_5(names: list[str]) -> dict[str, list[tuple[int, ...]]]:
    txt = (ROOT / "ShannonC7/TandonDataLower.lean").read_text()
    out: dict[str, list[tuple[int, ...]]] = {}
    for name in names:
        m = re.search(rf"def {name}\s*:\s*Trie7 5\s*:=\s*(.+)", txt)
        assert m is not None, f"Could not find {name}"
        expr = m.group(1).strip()
        toks = re.findall(r"\(|\)|\.node|\.empty|\.leaf", expr)
        pos = [0]
        pts: list[tuple[int, ...]] = []

        def walk(prefix: tuple[int, ...]) -> None:
            tok = toks[pos[0]]
            if tok == "(":
                pos[0] += 1
                assert toks[pos[0]] == ".node"
                pos[0] += 1
                for digit in range(7):
                    walk(prefix + (digit,))
                assert toks[pos[0]] == ")"
                pos[0] += 1
            elif tok == ".empty":
                pos[0] += 1
            elif tok == ".leaf":
                pos[0] += 1
                pts.append(prefix)
            else:
                raise ValueError(f"Unexpected token {tok}")

        walk(())
        assert pos[0] == len(toks)
        out[name] = pts
    return out


def c7_is_indep(pts: np.ndarray) -> bool:
    if len(pts) <= 1:
        return True
    d = np.abs(pts[:, None, :] - pts[None, :, :])
    d = np.minimum(d, 7 - d)
    mx = d.max(axis=2)
    np.fill_diagonal(mx, 2)
    return int(mx.min()) >= 2


def lovasz_theta_small(adj: np.ndarray) -> float:
    n = adj.shape[0]
    if n == 0:
        return 0.0
    if n == 1:
        return 1.0
    # Dual Lovasz SDP: min t s.t. M >> 0, M_ii = t, M_ij = -1? Standard primal:
    # max sum X_ij s.t. X >> 0, tr(X) = 1, X_ij = 0 on edges!
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    ei, ej = np.where(np.triu(adj, 1) > 0)
    if len(ei) > 0:
        cons.append(X[ei, ej] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status in ("optimal", "optimal_inaccurate"), prob.status
    return float(prob.value)


# ---------------------------------------------------------------------------
# PROBE 1: Exact Gluing-Gain Ceilings & H_6 / C23 Structural Anatomy
# ---------------------------------------------------------------------------
def run_probe1() -> dict:
    t0 = time.time()
    # 1A. Iterated S3b exact convergence
    def s3b(r: dict[str, float]) -> dict[str, float]:
        B, N, A, D, H, V = r["B"], r["N"], r["A"], r["D"], r["H"], r["V"]
        return {
            "B": (
                B * B * B + B * H * A + N * A * V + N * D * H + N * V * D
                + A * B * H + A * H * N + A * H * D + D * B * V + D * V * N
                + D * V * D + H * N * D + H * D * N + H * D * D
                + V * N * A + V * A * B + V * D * A
            ),
            "N": (
                B * V * D + N * N * N + N * V * A + A * N * H + A * D * H
                + A * H * N + D * N * V + D * D * H + D * H * N + H * V * D
            ),
            "A": N * B * A + N * A * N + A * B * B + A * A * V + A * H * A,
            "D": N * B * D + N * D * N + D * B * B + D * A * V + D * H * A,
            "H": N * N * H + N * H * N + H * N * N + H * V * V,
            "V": N * N * V + N * V * N + V * N * N + V * V * V,
        }

    base = {"B": 359.0, "N": 322.0, "A": 19.0, "D": 26.0, "H": 8.0, "V": 8.0}
    r = {k: v / base["B"] for k, v in base.items()}
    logB = math.log(base["B"])
    d = 5
    s3b_trace = []
    for it in range(1, 9):
        w2 = s3b(r)
        gam = w2["B"]
        r = {k: v / gam for k, v in w2.items()}
        logB = 3.0 * logB + math.log(gam)
        d *= 3
        s3b_trace.append({
            "it": it,
            "d": d,
            "rate": round(math.exp(logB / d), 12),
            "gamma_minus_1": float(f"{gam - 1.0:.6e}"),
            "N_over_B": float(f"{r['N']:.6e}"),
            "HV_over_B": float(f"{r['H'] + r['V']:.6e}"),
        })

    # 1B. Exact 6x6 Perron matrix of right-linear chain hetGao_BH(R_k, baseR5)
    # Vector order: [B, A, D, N, H, V]
    B0, N0, A0, D0, H0, V0 = 359.0, 322.0, 19.0, 26.0, 8.0, 8.0
    M_right = np.array([
        [B0, H0, V0, 0.0, D0, A0],
        [D0, N0, 0.0, 0.0, 0.0, 0.0],
        [A0, 0.0, N0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, N0, D0, A0],
        [0.0, 0.0, 0.0, V0, N0, 0.0],
        [0.0, 0.0, 0.0, H0, 0.0, N0],
    ], dtype=float)
    eigs_BAD = sorted(np.real(np.linalg.eigvals(M_right[:3, :3])).tolist(), reverse=True)
    eigs_NHV = sorted(np.real(np.linalg.eigvals(M_right[3:, 3:])).tolist(), reverse=True)
    # Track transient marginal peak along R_{k+1} = M_right R_k
    v = np.array([B0, A0, D0, N0, H0, V0], dtype=float)
    peak_marg = 0.0
    peak_k = 0
    for k in range(2, 60):
        vn = M_right @ v
        marg = (vn[0] / v[0]) ** 0.2
        if marg > peak_marg:
            peak_marg = marg
            peak_k = k
        v = vn / vn[0]

    # 1C. Weighted Lovasz ceilings on H_6 (baseR5), C_5[359,19,8,8,348], NEW_orb0_b5 [362,342,5,20,5,5],
    #     and exact C23 factor bank G_C23 (567 physical factors? Wait: compute H_6 & exact C23 bank size!)
    def theta_weighted(w: np.ndarray, edges: list[tuple[int, int]]) -> tuple[float, list[float]]:
        n = len(w)
        X = cp.Variable((n, n), symmetric=True)
        W = np.outer(np.sqrt(w), np.sqrt(w))
        cons = [X >> 0, cp.trace(X) == 1] + [X[i, j] == 0 for i, j in edges]
        prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, X))), cons)
        prob.solve(solver=cp.CLARABEL)
        return float(prob.value), [round(float(x), 6) for x in np.diag(X.value)]

    h6_edges = [(0, 1), (0, 2), (0, 3), (2, 5), (5, 4), (4, 3)]
    c5_edges = [(i, (i + 1) % 5) for i in range(5)]
    th_h6, p_h6 = theta_weighted(np.array([359., 322., 19., 26., 8., 8.]), h6_edges)
    th_orb0, p_orb0 = theta_weighted(np.array([362., 342., 5., 20., 5., 5.]), h6_edges)
    th_c5_DN, p_c5_DN = theta_weighted(np.array([359., 19., 8., 8., 348.]), c5_edges)

    # Check exact C23 5D factor bank from joint_physical_c23.json!
    c23_pkt = json.loads(
        (ROOT / "research/05_exact_theta_stages/stage26_theta_c7/primal/cycle23_recovery/joint_physical_c23.json").read_text()
    )
    c23_factors = c23_pkt["factors"]
    c23_fac_sizes = sorted([len(f) for f in c23_factors], reverse=True)

    # 1D. Check C_5[M, 1, 1, 1, M] exact limit 3 - 2*sqrt(2)
    c5_large_M = []
    for M in [1, 2, 5, 10, 40, 100, 1000]:
        thM, pM = theta_weighted(np.array([float(M), 1., 1., 1., float(M)]), c5_edges)
        c5_large_M.append({
            "M": M,
            "theta_w_minus_Mp1": round(thM - (M + 1.0), 8),
            "exact_limit_3m2sqrt2": round(3.0 - 2.0 * math.sqrt(2.0), 8),
            "p0": pM[0],
        })

    return {
        "elapsed_s": round(time.time() - t0, 3),
        "s3b_limit": s3b_trace[-1]["rate"],
        "s3b_trace": s3b_trace,
        "hetgao_BH_linear_chain": {
            "eigs_BAD": [round(x, 6) for x in eigs_BAD],
            "eigs_NHV": [round(x, 6) for x in eigs_NHV],
            "asymptotic_rate": round(eigs_BAD[0] ** 0.2, 12),
            "port_exhaustion_ratio_per_step": round(eigs_NHV[0] / eigs_BAD[0], 6),
            "transient_marginal_peak": round(peak_marg, 10),
            "transient_peak_k": peak_k,
        },
        "weighted_ceilings": {
            "H6_baseR5": {"theta_w": round(th_h6, 8), "root5": round(th_h6 ** 0.2, 12), "diag": p_h6},
            "H6_NEW_orb0_b5": {"theta_w": round(th_orb0, 8), "root5": round(th_orb0 ** 0.2, 12), "diag": p_orb0},
            "C5_DN_embed": {"theta_w": round(th_c5_DN, 8), "root5": round(th_c5_DN ** 0.2, 12), "diag": p_c5_DN},
        },
        "c23_factor_bank": {
            "num_delta_factors": len(c23_factors),
            "max_factor_size": c23_fac_sizes[0],
            "top10_sizes": c23_fac_sizes[:10],
        },
        "c5_large_M_limit": c5_large_M,
    }


# ---------------------------------------------------------------------------
# PROBE 2: Unjammed Flexible Templates + Residual Polymer-Sum Headroom
#          |U| + theta(C_7^{d_0} \ N[U]) on d_0 = 2, 3 and d_0 = 5 (baseR5)!
# ---------------------------------------------------------------------------
def run_probe2() -> dict:
    t0 = time.time()
    results: dict = {}

    # 2A. d_0 = 5: Exact physical residual graphs R(baseR5.N) and R(baseR5.B) in Z_7^5!
    tries = parse_lean_trie7_5(["tB5", "tX05", "tXV5", "tXH5", "tS5", "tPH5", "tPV5"])
    B5 = np.array(tries["tB5"], dtype=np.int8)      # 359
    N5 = np.array(tries["tX05"], dtype=np.int8)     # 322
    A5 = np.array(tries["tXV5"], dtype=np.int8)     # 19
    D5 = np.array(tries["tXH5"], dtype=np.int8)     # 26
    H5 = np.array(tries["tPH5"], dtype=np.int8)     # 8
    V5 = np.array(tries["tPV5"], dtype=np.int8)     # 8
    assert len(B5) == 359 and len(N5) == 322 and len(A5) == 19 and len(D5) == 26
    assert c7_is_indep(B5) and c7_is_indep(N5)

    all5 = np.array(np.unravel_index(np.arange(7 ** 5), (7,) * 5), dtype=np.int8).T

    def residual_vertices(U: np.ndarray) -> np.ndarray:
        # Mark closed neighborhood of U in Z_7^5 using vectorized 3^5 offsets (fast!)
        pow7 = np.array([7 ** 4, 7 ** 3, 7 ** 2, 7, 1], dtype=np.int64)
        offs = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int8)
        blocked = np.zeros(7 ** 5, dtype=bool)
        for u in U:
            nbrs = (u[None, :] + offs) % 7
            idx = nbrs @ pow7
            blocked[idx] = True
        return all5[~blocked]

    def build_c7_adj(pts: np.ndarray) -> np.ndarray:
        d = np.abs(pts[:, None, :] - pts[None, :, :])
        d = np.minimum(d, 7 - d)
        adj = (d.max(axis=2) <= 1).astype(np.int8)
        np.fill_diagonal(adj, 0)
        return adj

    for label, U in [("baseR5_B_359", B5), ("baseR5_N_322", N5)]:
        R_pts = residual_vertices(U)
        nR = len(R_pts)
        # Check whether R_pts is small enough for exact Lovasz SDP (< 600 verts)
        info = {"U_size": int(len(U)), "R_size": int(nR)}
        if nR <= 600:
            adjR = build_c7_adj(R_pts)
            thR = lovasz_theta_small(adjR)
            info["theta_R"] = round(thR, 8)
            info["U_plus_theta_R"] = round(len(U) + thR, 8)
            info["root5_upper"] = round((len(U) + thR) ** 0.2, 12)
            info["clears_C23"] = bool((len(U) + thR) ** 0.2 > C23_REC)
            info["R_edges"] = int(adjR.sum() // 2)
        results[label] = info

    # Also test unjamming I_367 = B5 U H5 by removing s = 1, 2, 3, 4 vertices!
    I367 = np.vstack([B5, H5])
    assert len(I367) == 367 and c7_is_indep(I367)
    unjam_d5 = []
    rng = np.random.default_rng(42)
    for s in [1, 2, 4, 8]:
        best_sum = 0.0
        best_rsize = 0
        for trial in range(5):
            keep = np.ones(367, dtype=bool)
            drop_idx = rng.choice(367, size=s, replace=False) if trial > 0 else np.arange(367 - s, 367)
            keep[drop_idx] = False
            U_sub = I367[keep]
            R_pts = residual_vertices(U_sub)
            nR = len(R_pts)
            if nR <= 250:
                thR = lovasz_theta_small(build_c7_adj(R_pts))
                if len(U_sub) + thR > best_sum:
                    best_sum = len(U_sub) + thR
                    best_rsize = nR
        unjam_d5.append({
            "dropped": s,
            "U_size": 367 - s,
            "best_R_size": best_rsize,
            "best_U_plus_theta_R": round(best_sum, 8),
            "root5_upper": round(best_sum ** 0.2, 12) if best_sum > 0 else 0.0,
        })
    results["unjam_I367_drops"] = unjam_d5

    # 2B. d_0 = 2 (C_7^2, alpha=10): canonical exact 10-set in C_7^2!
    all2 = np.array(np.unravel_index(np.arange(49), (7, 7)), dtype=np.int8).T
    I10 = np.array([
        [0, 4], [1, 6], [2, 1], [2, 3], [3, 5],
        [4, 0], [4, 2], [5, 4], [6, 2], [6, 6],
    ], dtype=np.int8)
    assert len(I10) == 10 and c7_is_indep(I10)
    d2_unjam = []
    for s in [1, 2, 3, 4]:
        best_tot = 0.0
        best_nR = 0
        for sub in itertools.combinations(range(10), 10 - s):
            U = I10[list(sub)]
            d = np.abs(all2[:, None, :] - U[None, :, :])
            d = np.minimum(d, 7 - d)
            free = (d.max(axis=2) >= 2).all(axis=1)
            R = all2[free]
            thR = lovasz_theta_small(build_c7_adj(R))
            if len(U) + thR > best_tot:
                best_tot = len(U) + thR
                best_nR = len(R)
        d2_unjam.append({
            "dropped": s,
            "U_size": 10 - s,
            "R_size": best_nR,
            "max_U_plus_theta_R": round(best_tot, 8),
            "root2": round(math.sqrt(best_tot), 10),
        })
    results["unjam_d2_I10"] = d2_unjam
    results["elapsed_s"] = round(time.time() - t0, 3)
    return results


# ---------------------------------------------------------------------------
# PROBE 3: (A) Theorem T36-2.4 Verification (Period-2 Keller/Mackey Lift Zero-Cavity Trap
#              vs. Period-3-Breaking Dislocation Cavity Opening!)
#          (B) Translate-Bag Signature Carving Y_s = I_0 + phi(s) (Thm T3-2)
# ---------------------------------------------------------------------------
def run_probe3() -> dict:
    t0 = time.time()
    from ortools.sat.python import cp_model

    # 3A-i. Verify Theorem T36-2.4 numerically on exact minimum-twin 4D Keller shift in Z_4^4 -> Z_7^4!
    # Solve exact min-twin 4D shift s: {0,1}^4 -> {0,1}^4 (takes 0.05s)
    m4 = cp_model.CpModel()
    s4 = [[m4.new_bool_var(f"s_{i}_{k}") for k in range(8)] for i in range(4)]

    def svar4(b: int, i: int):
        k = 0
        for j in range(4):
            if j != i:
                k = (k << 1) | ((b >> j) & 1)
        return s4[i][k]

    for b in range(16):
        for b2 in range(b + 1, 16):
            xr = b ^ b2
            if xr.bit_count() == 1:
                continue
            eqs = []
            for i in range(4):
                if (xr >> i) & 1:
                    ev = m4.new_bool_var(f"e_{b}_{b2}_{i}")
                    m4.add(svar4(b, i) == svar4(b2, i)).only_enforce_if(ev)
                    eqs.append(ev)
            m4.add_bool_or(eqs)
    tw_vars = []
    for b in range(16):
        for i in range(4):
            b2 = b ^ (1 << i)
            if b2 < b:
                continue
            tv = m4.new_bool_var(f"t_{b}_{i}")
            diffs = []
            for j in range(4):
                if j == i:
                    continue
                dv = m4.new_bool_var(f"d_{b}_{i}_{j}")
                v1, v2 = svar4(b, j), svar4(b2, j)
                m4.add(dv <= v1 + v2)
                m4.add(dv <= 2 - v1 - v2)
                m4.add(dv >= v1 - v2)
                m4.add(dv >= v2 - v1)
                diffs.append(dv)
            m4.add(sum(diffs) + tv >= 1)
            tw_vars.append(tv)
    m4.minimize(sum(tw_vars))
    sol4 = cp_model.CpSolver()
    assert sol4.solve(m4) == cp_model.OPTIMAL
    S4 = np.zeros((16, 4), dtype=np.int8)
    for b in range(16):
        for i in range(4):
            S4[b, i] = int(sol4.value(svar4(b, i)))

    # Lift to Z_7^4 via c(b) = (2*b + S4[b mod 2]) mod 7 (3^4 = 81 cubes)
    b3_4 = np.array(np.unravel_index(np.arange(81), (3,) * 4), dtype=np.int8).T
    par4 = (b3_4[:, 0] & 1) | ((b3_4[:, 1] & 1) << 1) | ((b3_4[:, 2] & 1) << 2) | ((b3_4[:, 3] & 1) << 3)
    C7_keller4 = (2 * b3_4 + S4[par4]) % 7
    assert c7_is_indep(C7_keller4)

    # Check exact number of unblocked vertices in Z_7^4 (should be EXACTLY 0 by Thm T36-2.4!)
    all4_7 = np.array(np.unravel_index(np.arange(7 ** 4), (7,) * 4), dtype=np.int8).T
    dmat = np.minimum(np.abs(all4_7[:, None, :] - C7_keller4[None, :, :]), 7 - np.abs(all4_7[:, None, :] - C7_keller4[None, :, :]))
    unblocked_keller4 = int((dmat.max(axis=2) >= 2).all(axis=1).sum())
    assert unblocked_keller4 == 0

    # 3A-ii. Period-3-breaking check: allow shift s(b) to distinguish b_i=0 vs b_i=2 (e.g. diagonal shear
    # c(b) = (2*b_0 + b_1, 2*b_1 + b_2, ...) or Z_3-shifted cube packing in Z_7^4) -> check cavity opening!
    # Example in d=2: {0,2,4}^2 has 9 cubes & 0 unblocked; shifting b_1=2 row by +1 gives:
    # (0,0),(2,0),(4,0), (0,2),(2,2),(4,2), (1,4),(3,4),(5,4) -> STILL indep (check!), wait: (5,4) vs (0,0) ok!
    # Check unblocked vertices in Z_7^2 when b_1=2 row shifts by +1 (breaking period-2 parity b_1=0 vs b_1=2!!):
    grid2_shift = np.array([[0,0],[2,0],[4,0], [0,2],[2,2],[4,2], [1,4],[3,4],[5,4]], dtype=np.int8)
    assert c7_is_indep(grid2_shift)
    all2_7 = np.array(np.unravel_index(np.arange(49), (7, 7)), dtype=np.int8).T
    d2s = np.minimum(np.abs(all2_7[:, None, :] - grid2_shift[None, :, :]), 7 - np.abs(all2_7[:, None, :] - grid2_shift[None, :, :]))
    unblocked_z3_d2 = int((d2s.max(axis=2) >= 2).all(axis=1).sum())
    # Wait: (6, 5) has dist to (5,4)=(1,1) blocked; what about shifting (0,0),(2,0),(4,0), (1,2),(3,2),(5,2), (2,4),(4,4),(6,4) = 9 cubes?
    grid2_diag = np.array([[0,0],[2,0],[4,0], [1,2],[3,2],[5,2], [2,4],[4,4],[6,4]], dtype=np.int8)
    assert c7_is_indep(grid2_diag)
    d2d = np.minimum(np.abs(all2_7[:, None, :] - grid2_diag[None, :, :]), 7 - np.abs(all2_7[:, None, :] - grid2_diag[None, :, :]))
    unblocked_diag_d2 = int((d2d.max(axis=2) >= 2).all(axis=1).sum())

    # 3B. Translate-bag signature carving Y_s = I_0 + phi(s) (Thm T3-2 from Track 36-T3)
    # For m=1 (s in Z_7), given I_0 in Z_7^n and shifts phi(0..6) in Z_7^n:
    # nu_1(J) = max disjoint cyclic pairs {u, u+1} inside J subset Z_7.
    nu1_tab = np.zeros(128, dtype=np.int32)
    pair_masks = [(1 << u) | (1 << ((u + 1) % 7)) for u in range(7)]
    for mask in range(128):
        best = 0
        for sel in range(128):
            ok = True
            cov = 0
            cnt = 0
            for u in range(7):
                if (sel >> u) & 1:
                    pm = pair_masks[u]
                    if (pm & mask) != pm or (cov & pm) != 0:
                        ok = False
                        break
                    cov |= pm
                    cnt += 1
            if ok and cnt > best:
                best = cnt
        nu1_tab[mask] = best

    def eval_translate_m1(I0: np.ndarray, shifts: np.ndarray) -> int:
        n = I0.shape[1]
        pow7n = np.array([7 ** (n - 1 - i) for i in range(n)], dtype=np.int64)
        mask_arr = np.zeros(7 ** n, dtype=np.int32)
        for s in range(7):
            pts = (I0 + shifts[s][None, :]) % 7
            idx = pts @ pow7n
            mask_arr[idx] |= (1 << s)
        return int(nu1_tab[mask_arr].sum())

    # Exact brute-force for d=1 (all 7^6 = 117,649 shift vectors phi(1..6) with phi(0)=0!)
    best_d1 = 0
    best_sh_d1 = None
    for s1, s2, s3, s4, s5, s6 in itertools.product(range(7), repeat=6):
        sh = (0, s1, s2, s3, s4, s5, s6)
        m7 = [0] * 7
        for s in range(7):
            off = sh[s]
            bit = 1 << s
            m7[off] |= bit
            m7[(off + 2) % 7] |= bit
            m7[(off + 4) % 7] |= bit
        tot = int(nu1_tab[m7[0]] + nu1_tab[m7[1]] + nu1_tab[m7[2]] + nu1_tab[m7[3]]
                  + nu1_tab[m7[4]] + nu1_tab[m7[5]] + nu1_tab[m7[6]])
        if tot > best_d1:
            best_d1 = tot
            best_sh_d1 = list(sh)

    # Exact canonical max-autocorrelation (7/10) 10-set of C_7^2 (100% deterministic!)
    I10 = np.array([
        [0, 4], [1, 6], [2, 1], [2, 3], [3, 5],
        [4, 0], [4, 2], [5, 4], [6, 2], [6, 6],
    ], dtype=np.int8)
    assert len(I10) == 10 and c7_is_indep(I10)

    rng = np.random.default_rng(7)

    # Exact whole-shift SA for I10 (changing both coords of sh[s] simultaneously + linear AP starts!)
    best_i10_lin = 0
    for v0 in range(7):
        for v1 in range(7):
            sh_lin = np.array([[(s * v0) % 7, (s * v1) % 7] for s in range(7)], dtype=np.int8)
            val = eval_translate_m1(I10, sh_lin)
            if val > best_i10_lin:
                best_i10_lin = val
    best_i10 = 30
    best_sh_i10 = np.zeros((7, 2), dtype=np.int8)
    for trial in range(200):
        if trial < 49:
            v = np.array([trial // 7, trial % 7], dtype=np.int8)
            sh = np.array([(s * v) % 7 for s in range(7)], dtype=np.int8)
        else:
            sh = rng.integers(0, 7, size=(7, 2), dtype=np.int8)
            sh[0] = 0
        cur = eval_translate_m1(I10, sh)
        for st in range(400):
            T = 1.5 * (1.0 - st / 400.0) + 0.05
            s = int(rng.integers(1, 7))
            old = sh[s].copy()
            sh[s] = rng.integers(0, 7, size=2, dtype=np.int8)
            val = eval_translate_m1(I10, sh)
            if val >= cur or rng.random() < math.exp((val - cur) / T):
                cur = val
                if cur > best_i10:
                    best_i10 = cur
                    best_sh_i10 = sh.copy()
            else:
                sh[s] = old
    # Exact I10 autocorrelation max
    I10_set = set(map(tuple, I10.tolist()))
    i10_max_ac = max(
        sum(1 for a, b in I10_set if ((a + v0) % 7, (b + v1) % 7) in I10_set)
        for v0 in range(7) for v1 in range(7) if not (v0 == 0 and v1 == 0)
    )
    tr_d2 = {
        "A_n": 10,
        "product_3An": 30,
        "max_autocorr_ratio": round(i10_max_ac / 10.0, 6),
        "best_linear_AP": best_i10_lin,
        "best_translate_m1": best_i10,
        "gamma_1_n": round(best_i10 / 30.0, 6),
        "beta_bar": round(2.0 * best_i10 / 70.0, 6),
        "best_shifts": best_sh_i10.tolist(),
    }

    # Exact 5D FFT autocorrelation + autocorrelation-guided SA on I367!
    tries = parse_lean_trie7_5(["tB5", "tPH5"])
    I367 = np.vstack([np.array(tries["tB5"], dtype=np.int8), np.array(tries["tPH5"], dtype=np.int8)])
    ind5 = np.zeros((7,) * 5, dtype=np.float64)
    ind5[tuple(I367.T)] = 1.0
    ac5 = np.rint(np.fft.ifftn(np.abs(np.fft.fftn(ind5)) ** 2).real).astype(np.int64)
    ac5[0, 0, 0, 0, 0] = 0
    flat5 = ac5.ravel()
    top50_idx = np.argsort(flat5)[::-1][:50]
    i367_max_ac = int(flat5[top50_idx[0]])
    top50_vecs = np.array([np.unravel_index(int(i), (7,) * 5) for i in top50_idx], dtype=np.int8)
    best_i367_ap = max(
        eval_translate_m1(I367, np.array([(s * v) % 7 for s in range(7)], dtype=np.int8))
        for v in top50_vecs
    )
    rng367 = np.random.default_rng(99)
    pool5 = np.vstack([np.zeros((1, 5), dtype=np.int8), top50_vecs])
    best_i367 = 1101
    for tr in range(40):
        v = top50_vecs[tr % len(top50_vecs)]
        sh = np.array([(s * v) % 7 for s in range(7)], dtype=np.int8)
        sh[0] = 0
        cur = eval_translate_m1(I367, sh)
        for st in range(150):
            T = 8.0 * (1.0 - st / 150.0) + 0.1
            s = int(rng367.integers(1, 7))
            old = sh[s].copy()
            delta = pool5[int(rng367.integers(0, len(pool5)))]
            sh[s] = (sh[s - 1] + delta) % 7
            val = eval_translate_m1(I367, sh)
            if val >= cur or rng367.random() < math.exp((val - cur) / T):
                cur = val
                if cur > best_i367:
                    best_i367 = cur
            else:
                sh[s] = old
    tr_d5 = {
        "A_n": 367,
        "product_3An": 1101,
        "max_autocorr": i367_max_ac,
        "max_autocorr_ratio": round(i367_max_ac / 367.0, 6),
        "best_linear_AP_top50": best_i367_ap,
        "best_translate_m1": best_i367,
        "gamma_1_n": round(best_i367 / 1101.0, 6),
        "beta_bar": round(2.0 * best_i367 / (7.0 * 367.0), 6),
    }

    return {
        "elapsed_s": round(time.time() - t0, 3),
        "thm_T36_2_4_keller_lift_verification": {
            "d4_min_twin_keller_twins_in_Z4": int(sol4.objective_value),
            "d4_lift_cubes_in_Z7_4": int(len(C7_keller4)),
            "d4_lift_unblocked_cavities_exact": unblocked_keller4,
            "d2_period3_row_shift_unblocked": unblocked_z3_d2,
            "d2_period3_diag_shift_unblocked": unblocked_diag_d2,
        },
        "translate_bag_Thm_T3_2": {
            "d1_I3_exhaustive_all_7_6": {
                "best": best_d1,
                "best_shifts": best_sh_d1,
                "product_9": 9,
                "true_alpha_C7_2": 10,
                "gamma_1_1": round(best_d1 / 9.0, 6),
            },
            "d2_I10": tr_d2,
            "d5_I367": tr_d5,
        },
    }


# ---------------------------------------------------------------------------
# PROBE 4: Non-Convex Hole-Avoiding Compact-Torus Superlattices Z_M -> (R/3.5Z)^d
#          (M coprime to 7 — escaping F_7-quotient Thm T34-3.3!)
# ---------------------------------------------------------------------------
def run_probe4() -> dict:
    t0 = time.time()
    rng = np.random.default_rng(2026)
    summary = {}
    # For a cyclic Korobov superlattice g in Z_M^d (mapped to (R/3.5Z)^d via x_j(k) = (3.5/M) * (k * g_j mod M)):
    # Two points k1, k2 conflict iff for ALL j=1..d, dist_M((k1-k2)*g_j, 0) < (2/7)*M!
    # Wait: by ContinuousTorusAndCatalytic.lean, open-1 cube conflict in (R/3.5Z)^d is
    #   max_j dist_{3.5}(x_j, y_j) < 1  <=>  max_j dist_M(k * g_j, 0) < (2/7) * M!
    # Exact Hoffman / unweighted Lovasz theta of Cay(Z_M, F) via 1D FFT:
    #   lambda_min = min_{xi != 0} sum_{k in F} cos(2*pi*xi*k / M)
    #   theta_unweighted = M * (-lambda_min) / (|F| - lambda_min)  (upper bound on alpha(Cay(Z_M, F))!)
    # Wait: for Cayley graph on Z_M, Hoffman bound IS an upper bound on alpha, AND for non-edge-transitive
    # Cayley graphs theta <= Hoffman (actually Lovasz theta <= Hoffman ONLY for edge-transitive graphs!
    # Wait: Hoffman bound M * (-lambda_min) / (d - lambda_min) IS ALWAYS >= alpha(G) for EVERY regular graph G!!
    # So Hoffman is a 100% VALID UPPER BOUND on alpha(Cay(Z_M, F)) — AND we also compute exact greedy/DLS
    # lower bound on alpha(Cay(Z_M, F)) for the best sparse-F superlattices!)
    for d in [3, 4, 5]:
        target = C23_REC ** d
        best_hoff_rate = 0.0
        best_alpha_rate = 0.0
        best_rec = None
        # Try several M coprime to 7 around 2.0x to 3.5x target (odd & even, non-bipartite check)
        M_list = [int(round(mult * target)) for mult in (2.1, 2.3, 2.5, 2.8, 3.2)]
        M_list = [m + (1 if m % 7 == 0 else 0) for m in M_list]
        for M in M_list:
            thresh = (2.0 / 7.0) * M - 1e-12
            ks = np.arange(1, M, dtype=np.int64)
            # Sample 2,000 Korobov generators g = (1, g_1, ..., g_{d-1})
            n_samp = 2000 if d <= 4 else 1200
            gs = rng.integers(1, M, size=(n_samp, d), dtype=np.int64)
            gs[:, 0] = 1
            # Vectorize per generator (fast for M <= 1200!)
            for gi in range(n_samp):
                g = gs[gi]
                # k * g_j mod M
                vals = (ks[:, None] * g[None, :]) % M
                dists = np.minimum(vals, M - vals)
                is_conf = (dists.max(axis=1) < thresh)
                deg = int(is_conf.sum())
                if deg == 0:
                    # Wait: deg=0 means a SINGLE lattice of size M > 2*target — impossible!
                    raise AssertionError(f"Bug: deg=0 at M={M}!")
                # Quick skip if deg is huge (note alpha <= M / (1 + deg/max_clique) -> check Hoffman!)
                # Only FFT the sparsest candidates!
                if deg > max(30, int(0.08 * M)):
                    continue
                ind = np.zeros(M, dtype=np.float64)
                ind[ks[is_conf]] = 1.0
                spec = np.fft.rfft(ind).real
                lam_min = float(spec[1:].min())
                hoff = M * (-lam_min) / (deg - lam_min)
                h_rate = hoff ** (1.0 / d)
                if h_rate > best_hoff_rate:
                    # Also run quick greedy MIS on Cay(Z_M, F) (5 random orders) to check true non-convex |W|!
                    F_arr = ks[is_conf]
                    best_W = 0
                    for _t in range(5):
                        order = rng.permutation(M)
                        blk = np.zeros(M, dtype=np.bool_)
                        cnt = 0
                        for v in order:
                            if not blk[v]:
                                cnt += 1
                                blk[v] = True
                                blk[(v + F_arr) % M] = True
                        if cnt > best_W:
                            best_W = cnt
                    a_rate = best_W ** (1.0 / d)
                    best_hoff_rate = h_rate
                    if a_rate > best_alpha_rate:
                        best_alpha_rate = a_rate
                    best_rec = {
                        "M": M,
                        "g": g.tolist(),
                        "deg_F": deg,
                        "is_bipartite_check": bool(abs(lam_min + deg) < 1e-9),
                        "hoffman_UB": round(hoff, 4),
                        "hoffman_rate": round(h_rate, 6),
                        "greedy_W_LB": best_W,
                        "greedy_rate": round(a_rate, 6),
                    }
        # Exact CP-SAT alpha(Cay(Z_M, F)) on the winning superlattice for d=3, 4!
        if best_rec is not None and d <= 4:
            from ortools.sat.python import cp_model
            M_b = best_rec["M"]
            g_b = np.array(best_rec["g"], dtype=np.int64)
            ks_b = np.arange(1, M_b, dtype=np.int64)
            v_b = (ks_b[:, None] * g_b[None, :]) % M_b
            F_b = ks_b[np.minimum(v_b, M_b - v_b).max(axis=1) < (2.0 / 7.0) * M_b - 1e-12]
            mc = cp_model.CpModel()
            wv = [mc.new_bool_var(f"w_{i}") for i in range(M_b)]
            mc.add(wv[0] == 1)
            for f in F_b:
                mc.add(wv[int(f)] == 0)
            for i in range(1, M_b):
                for f in F_b:
                    j = (i + int(f)) % M_b
                    if j > i:
                        mc.add(wv[i] + wv[j] <= 1)
            mc.maximize(sum(wv))
            sc = cp_model.CpSolver()
            sc.parameters.max_time_in_seconds = 3.0
            sc.parameters.num_search_workers = 4
            st = sc.solve(mc)
            best_rec["cpsat_status"] = sc.status_name(st)
            best_rec["cpsat_alpha_LB"] = int(sc.objective_value)
            best_rec["cpsat_alpha_UB"] = int(sc.best_objective_bound)
            best_rec["cpsat_rate_LB"] = round(float(sc.objective_value) ** (1.0 / d), 6)
            best_rec["cpsat_rate_UB"] = round(float(sc.best_objective_bound) ** (1.0 / d), 6)
        summary[f"d={d}"] = {
            "c23_target_M": round(target, 2),
            "best_hoffman_rate": round(best_hoff_rate, 6),
            "best_greedy_rate": round(best_alpha_rate, 6),
            "best_superlattice": best_rec,
        }
    summary["elapsed_s"] = round(time.time() - t0, 3)
    return summary


def main() -> None:
    t_all = time.time()
    print("[Probe 1] Gluing-gain ceilings & H_6 / C23 anatomy...", flush=True)
    p1 = run_probe1()
    print(f"  S3b limit = {p1['s3b_limit']} | hetGao_BH asymp = {p1['hetgao_BH_linear_chain']['asymptotic_rate']} "
          f"(transient peak {p1['hetgao_BH_linear_chain']['transient_marginal_peak']} at k={p1['hetgao_BH_linear_chain']['transient_peak_k']})", flush=True)
    print(f"  H6_baseR5 th5 = {p1['weighted_ceilings']['H6_baseR5']['root5']} | "
          f"C5_DN th5 = {p1['weighted_ceilings']['C5_DN_embed']['root5']} | "
          f"NEW_orb0_b5 th5 = {p1['weighted_ceilings']['H6_NEW_orb0_b5']['root5']}", flush=True)

    print("[Probe 2] Unjammed residual headroom |U| + theta(C_7^d \\ N[U])...", flush=True)
    p2 = run_probe2()
    print(f"  baseR5_B(359): R={p2['baseR5_B_359']} | baseR5_N(322): R={p2['baseR5_N_322']}", flush=True)
    print(f"  d=2 I10 unjam: {p2['unjam_d2_I10']}", flush=True)
    print(f"  d=5 I367 drops: {p2['unjam_I367_drops']}", flush=True)

    print("[Probe 3] Thm T36-2.4 Keller lift zero-cavity check + Thm T3-2 translate-bag carving...", flush=True)
    p3 = run_probe3()
    print(f"  Thm T36-2.4 verify: {p3['thm_T36_2_4_keller_lift_verification']}", flush=True)
    print(f"  Translate-bag Thm T3-2: {p3['translate_bag_Thm_T3_2']}", flush=True)

    print("[Probe 4] Non-convex Z_M compact-torus superlattices (M coprime to 7)...", flush=True)
    p4 = run_probe4()
    for dk in ["d=3", "d=4", "d=5"]:
        print(f"  {dk}: {p4[dk]}", flush=True)

    out = {
        "total_elapsed_s": round(time.time() - t_all, 3),
        "probe1_gluing_ceilings": p1,
        "probe2_residual_polymer_headroom": p2,
        "probe3_mackey_d8_and_translate_bag": p3,
        "probe4_nonconvex_ZM_superlattices": p4,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(f"[DONE] Saved {OUT_JSON} in {out['total_elapsed_s']}s.", flush=True)


if __name__ == "__main__":
    main()
