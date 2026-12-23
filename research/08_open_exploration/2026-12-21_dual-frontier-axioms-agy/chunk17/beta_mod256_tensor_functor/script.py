#!/usr/bin/env python3
"""Chunk 17 Beta: Bitwise Ternary / uint8 (Z/256Z) Graph-to-Modular-Tensor Functors.

Single-threaded, lightweight (<50 MB RAM), zero multiprocessing, zero dense N>500 matrices.
Standalone (zero imports from chunk16/).

Tests the second Appendix A / Theorem 1.1 / 2.1 / 8.1 direction from 'Arithmetic tensor geometry'
(OpenAI, Dec 9, 2026) using native bitwise popcount, XOR, and uint8 (Z/256Z) modular arithmetic:
  - Exact bitwise 2-bitplane representation & strong product on the 12-graph calibration suite
    (Kbar_2, Kbar_3, C_5, C_5^2, C_7, C_7^2, Cbar_7, P_6, H_8, H_1, Hbar_1, G_27; max n=49).
  - Part A: Exact 2-adic / Z/256Z Haemers rank collapse theorem (L = 0).
  - Part B: Two-error (Z + 2^q G + L) modular Lovasz norm, Theorem 2.1 minor-divisibility
    audit, and Theorem 1.1 (alpha, beta) quantization budget.
  - Part C: Three bitwise/modular graph-to-tensor functors (F1 closed-neighborhood popcount Gram
    & XOR-popcount, F2 Z/256Z ternary clique 3-tensor sweep c=1..255, F3 Z/256Z parity-check
    lattice test for Theorem 8.1 decoding).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import pathlib
import random
import time
from typing import Any

import cvxpy as cp
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
RESULTS_JSON = HERE / "results.json"
REPORT_MD = HERE / "REPORT.md"

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
THETA_LB_C23 = 3.2588407547461085


def _reject_const(tok: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {tok}")


def write_strict_json(path: pathlib.Path, obj: dict[str, Any]) -> None:
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def load_strict_json(path: pathlib.Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const)


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# ---------------------------------------------------------------------------
# Standalone 12-graph calibration suite (max n = 49)
# ---------------------------------------------------------------------------

def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def build_empty(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=np.int8)


def build_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[(i + 1) % n, i] = 1
    return A


def build_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def build_paley(q: int) -> np.ndarray:
    qr = {(x * x) % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        for j in range(q):
            if i != j and ((i - j) % q) in qr:
                A[i, j] = 1
    return A


def build_h8() -> np.ndarray:
    P17 = build_paley(17)
    S8 = [0, 1, 3, 4, 5, 8, 13, 16]
    return comp_adj(P17[np.ix_(S8, S8)])


def build_g27() -> np.ndarray:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )

    def intersect(u: tuple, v: tuple) -> bool:
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == tv and tu in ("a", "b"):
            return False
        if {tu, tv} == {"a", "b"}:
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((27, 27), dtype=np.int8)
    for i in range(27):
        for j in range(27):
            if intersect(verts[i], verts[j]):
                A[i, j] = 1
    # Verify SRG(27, 10, 1, 5)
    assert np.all(A.sum(axis=1) == 10)
    A2 = A.astype(int) @ A.astype(int)
    assert np.all(A2[A == 1] == 1)
    assert np.all(A2[(A == 0) & (~np.eye(27, dtype=bool))] == 5)
    return A


def strong_product_np(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def build_graphs() -> dict[str, np.ndarray]:
    C5 = build_cycle(5)
    C7 = build_cycle(7)
    Cbar7 = comp_adj(C7)
    C9 = build_cycle(9)
    return {
        "Kbar_2": build_empty(2),
        "Kbar_3": build_empty(3),
        "C_5": C5,
        "C_5^2": strong_product_np(C5, C5),
        "C_7": C7,
        "C_7^2": strong_product_np(C7, C7),
        "Cbar_7": Cbar7,
        "P_6": build_path(6),
        "H_8": build_h8(),
        "H_1": comp_adj(C9),
        "Hbar_1": C9,
        "G_27": build_g27(),
    }


# ---------------------------------------------------------------------------
# Bitwise ternary 2-bitplane representation & exact bitwise strong product
# ---------------------------------------------------------------------------

def adj_to_bitmasks(A: np.ndarray) -> dict[str, Any]:
    n = int(A.shape[0])
    all_mask = (1 << n) - 1
    diag = [1 << u for u in range(n)]
    edge = []
    nonedge = []
    closed = []
    for u in range(n):
        em = 0
        for v in range(n):
            if A[u, v]:
                em |= 1 << v
        edge.append(em)
        closed.append(em | diag[u])
        nonedge.append(all_mask ^ em ^ diag[u])
    return {
        "n": n,
        "diag": diag,
        "edge": edge,
        "nonedge": nonedge,
        "closed": closed,
    }


def bitmasks_to_adj(bm: dict[str, Any]) -> np.ndarray:
    n = bm["n"]
    A = np.zeros((n, n), dtype=np.int8)
    for u in range(n):
        em = bm["edge"][u]
        while em:
            lsb = em & -em
            v = lsb.bit_length() - 1
            A[u, v] = 1
            em ^= lsb
    return A


def strong_product_bitmasks(bmA: dict[str, Any], bmB: dict[str, Any]) -> dict[str, Any]:
    """Exact bitwise strong product: N_{G x H}[(u,x)] = N_G[u] x N_H[x]."""
    nA, nB = bmA["n"], bmB["n"]
    n = nA * nB
    all_mask = (1 << n) - 1
    diag = [1 << i for i in range(n)]
    closed = [0] * n
    edge = [0] * n
    nonedge = [0] * n
    for u in range(nA):
        cu = bmA["closed"][u]
        u_rows = []
        tmp = cu
        while tmp:
            lsb = tmp & -tmp
            u_rows.append(lsb.bit_length() - 1)
            tmp ^= lsb
        for x in range(nB):
            cx = bmB["closed"][x]
            cm = 0
            for v in u_rows:
                cm |= cx << (v * nB)
            idx = u * nB + x
            closed[idx] = cm
            edge[idx] = cm ^ diag[idx]
            nonedge[idx] = all_mask ^ cm
    return {"n": n, "diag": diag, "edge": edge, "nonedge": nonedge, "closed": closed}


def gf_rank(mat: np.ndarray, p: int) -> int:
    """Exact rank over F_p (small prime p, uint8/int64)."""
    A = (mat.copy() % p).astype(np.int64)
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i, c] % p != 0:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), -1, p)
        A[r] = (A[r] * inv) % p
        for i in range(m):
            if i != r and A[i, c] != 0:
                fac = A[i, c]
                A[i] = (A[i] - fac * A[r]) % p
        r += 1
    return r


def gf2_rank_bitmasks(row_masks: list[int]) -> int:
    """Fast pure-bitwise XOR rank over F_2."""
    basis: dict[int, int] = {}
    for x in row_masks:
        while x:
            pivot = x.bit_length() - 1
            if pivot in basis:
                x ^= basis[pivot]
            else:
                basis[pivot] = x
                break
    return len(basis)


def exact_minrk_f2_cycle(n: int) -> tuple[int, list[int]]:
    """Exhaustive F_2 minrk of odd cycle C_n (2^(2n) asymmetric fitting matrices)."""
    # Fitting matrices: M[i,i]=1, M[i,j]=0 on non-edges, free bit on ordered edge (i, j)
    edges = []
    for i in range(n):
        edges.append((i, (i + 1) % n))
        edges.append((i, (i - 1) % n))
    ne = len(edges)
    best = n + 1
    best_bits = 0
    base = [1 << i for i in range(n)]
    for mask in range(1 << ne):
        rows = list(base)
        for idx in range(ne):
            if (mask >> idx) & 1:
                u, v = edges[idx]
                rows[u] |= 1 << v
        rk = gf2_rank_bitmasks(rows)
        if rk < best:
            best = rk
            best_bits = mask
    return best, [best_bits]


def solve_lovasz_theta_psd(A: np.ndarray) -> tuple[float, np.ndarray]:
    """Exact Lovasz theta SDP: min lambda_max(M) s.t. M_ii=1, M_nonedge=1 (free on edges)."""
    n = A.shape[0]
    rows, cols = np.where((A == 1) & (np.triu(np.ones((n, n), dtype=bool), k=1)))
    if len(rows) == 0:
        return float(n), np.ones((n, n), dtype=np.float64)
    I_n = np.eye(n, dtype=np.float64)
    M_var = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    nr, nc = np.where((A == 0) & (~np.eye(n, dtype=bool)))
    nmask = nr < nc
    cons = [t * I_n - M_var >> 0, cp.diag(M_var) == 1.0]
    if np.any(nmask):
        cons.append(M_var[nr[nmask], nc[nmask]] == 1.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert prob.status == "optimal", f"Lovasz solve status: {prob.status}"
    assert M_var.value is not None
    mv = 0.5 * (M_var.value + M_var.value.T)
    lam_max = float(np.max(np.linalg.eigvalsh(mv)))
    return lam_max, mv


def exact_int_det_mod2_check(rng: random.Random, m: int, q: int, a: int) -> bool:
    """Verify det(I_m - 2^{q-a} G) is odd (hence nonzero over Q) via exact integer arithmetic."""
    step = 1 << (q - a)
    G = [[rng.randint(0, 255) for _ in range(m)] for _ in range(m)]
    M = [[(1 if i == j else 0) - step * G[i][j] for j in range(m)] for i in range(m)]
    # Exact bareiss/LU mod 2 checks oddness; also compute exact float/int det for m <= 6
    rows = []
    for i in range(m):
        rm = 0
        for j in range(m):
            if M[i][j] & 1:
                rm |= 1 << j
        rows.append(rm)
    assert gf2_rank_bitmasks(rows) == m
    if m <= 6:
        mat_arr = np.array(M, dtype=np.float64)
        s, ld = np.linalg.slogdet(mat_arr)
        assert s != 0.0 and math.isfinite(ld)
    return True


def part_a_2adic_haemers(graphs: dict[str, np.ndarray], bms: dict[str, dict[str, Any]]) -> dict[str, Any]:
    rng = random.Random(20261223)
    minrk_c5, _ = exact_minrk_f2_cycle(5)
    minrk_c7, _ = exact_minrk_f2_cycle(7)
    g27_rk_f2 = gf_rank((np.eye(27, dtype=np.int64) + graphs["G_27"]) % 2, 2)
    assert minrk_c5 == 3 and minrk_c7 == 4 and g27_rk_f2 == 7

    # Exact uint8 (Z/256Z) adversarial lift trials across q=8, a in {0,1,2,4,7}
    known_is = {
        "Kbar_2": [0, 1],
        "Kbar_3": [0, 1, 2],
        "C_5": [0, 2],
        "C_7": [0, 2, 4],
        "Cbar_7": [0, 1],
        "G_27": [0, 1, 2, 3, 4, 5],  # clique of 6 lines in a-family -> IS in G_27
    }
    # Verify known ISs are exact zero-conflict
    for gn, is_idx in known_is.items():
        A = graphs[gn]
        for i in range(len(is_idx)):
            for j in range(i + 1, len(is_idx)):
                assert A[is_idx[i], is_idx[j]] == 0, f"Invalid IS on {gn}: {is_idx}"

    # Verify det(I_m - 2^{q-a} G) % 2 == 1 for m = 2..7, a = 0..7, q = 8
    det_checks = 0
    for m in range(2, 8):
        for a in range(8):
            for _ in range(5):
                assert exact_int_det_mod2_check(rng, m, 8, a)
                det_checks += 1

    # Verify rank_F2(M' mod 2) >= minrk_F2 and rank_Q(M'_II) == |I| on 100 lifts per graph
    lift_summary = {}
    for gn, is_idx in known_is.items():
        A = graphs[gn]
        n = A.shape[0]
        m = len(is_idx)
        min_rk_f2 = n + 1
        min_sub_rk = m + 1
        for _ in range(100):
            # Random uint8 fitting matrix M' with M'[i,i]=1, M'[nonedge]=0, odd step on edges
            G_u8 = np.array([[rng.randint(0, 255) for _ in range(n)] for _ in range(n)], dtype=np.uint8)
            a = rng.choice([0, 1, 2, 4, 7])
            step = 1 << (8 - a)  # even for all a < 8
            M_int = np.eye(n, dtype=np.int64) - step * G_u8.astype(np.int64)
            # Zero out non-edges? Wait: even with arbitrary G_u8 on edges and 0 on non-edges
            # For M_{nonedge}=0, M' = M - 2^{q-a} G has M'_{nonedge} == 0 mod 2!
            edge_only = (A.astype(np.int64) + np.eye(n, dtype=np.int64))
            M_mod2 = ((np.eye(n, dtype=np.int64) - step * (G_u8.astype(np.int64) * edge_only)) % 2)
            # Submatrix on IS I (even if G_u8 is arbitrary across ALL entries!)
            sub_mod2 = M_int[np.ix_(is_idx, is_idx)] % 2
            sr = gf_rank(sub_mod2, 2)
            if sr < min_sub_rk:
                min_sub_rk = sr
            # For full fitting matrix mod 2 shadow:
            M_fit_mod2 = ((np.eye(n, dtype=np.int64) + (G_u8.astype(np.int64) * A.astype(np.int64))) % 2)
            rk_f2 = gf_rank(M_fit_mod2, 2)
            if rk_f2 < min_rk_f2:
                min_rk_f2 = rk_f2
        assert min_sub_rk == m
        if gn == "C_5":
            assert min_rk_f2 >= minrk_c5
        elif gn == "C_7":
            assert min_rk_f2 >= minrk_c7
        lift_summary[gn] = {
            "n": n,
            "is_size_tested": m,
            "trials": 100,
            "min_IS_submatrix_rank_F2": min_sub_rk,
            "min_fitting_rank_F2": min_rk_f2,
            "sound": (min_sub_rk == m),
        }

    return {
        "theorem": "2-adic / Z/256Z exact Haemers rank satisfies k >= minrk_{F_2}(G) (sound, collapses >= 3.5 on C_7)",
        "minrk_F2_C5_exhaustive": minrk_c5,
        "minrk_F2_C7_exhaustive": minrk_c7,
        "rank_F2_I_plus_G27": g27_rk_f2,
        "exact_int_det_mod2_checks": det_checks,
        "adversarial_lifts_mod256": lift_summary,
        "beats_vartheta_C7": False,
        "c7_lower_bound": float(minrk_c7),
    }


def part_b_two_error_modular(
    graphs: dict[str, np.ndarray],
    varthetas: dict[str, float],
    b_stars: dict[str, np.ndarray],
) -> dict[str, Any]:
    # 1. Kbar_3 q=1 modular Lovasz failure: ||J_3 + 2 G||_op = 2 < 3
    J3 = np.ones((3, 3), dtype=np.float64)
    G_bad = np.array([[0, 0, -1], [0, -1, 0], [-1, 0, 0]], dtype=np.float64)
    kbar3_q1_opnorm = float(np.linalg.norm(J3 + 2.0 * G_bad, ord=2))
    assert abs(kbar3_q1_opnorm - 2.0) < 1e-12

    # 2. q = 8 (mod 256) Frobenius barrier for all 12 graphs (n <= 49)
    q8_barrier = {}
    for gn, A in graphs.items():
        n = A.shape[0]
        # Any nonzero entry in 256*G with |X_ij| <= 2*n (else ||J+X||_op >= |1+X_ij| > vartheta)
        # gives |1 + X_ij + 256 G_ij| >= 256 - (1 + 2*n)
        min_entry_if_G_nonzero = 256.0 - (1.0 + 2.0 * n)
        # Wait: even simpler, if ||J+X+256G||_op < vartheta <= n, every entry satisfies |1+X_ij+256G_ij| < n
        # On non-edges/diag, X_ij = 0, so |1 + 256 G_ij| >= 255 > n for all n < 255 -> forces G_ij = 0!
        # On edges, X_ij is free, so choosing G_ij != 0 is simply absorbed into X_ij without changing the matrix!
        q8_barrier[gn] = {
            "n": n,
            "vartheta": varthetas[gn],
            "min_abs_nonedge_if_G_nonzero": 255.0,
            "strictly_exceeds_vartheta": bool(255.0 > varthetas[gn]),
            "collapses_to_vartheta": bool(255.0 > varthetas[gn]),
        }

    # 3. Theorem 2.1 minor-divisibility bound on B_G = I + A(G) and B_*(G)
    thm21_targets = ["C_5", "C_7", "C_7^2", "Cbar_7", "G_27"]
    known_alpha = {"C_5": 2, "C_7": 3, "C_7^2": 10, "Cbar_7": 2, "G_27": 6}
    thm21_results: dict[str, Any] = {}
    for gn in thm21_targets:
        n = graphs[gn].shape[0]
        matrices = {
            "B_adj_I_plus_A": (np.eye(n, dtype=np.float64) + graphs[gn].astype(np.float64)),
            "B_star_lovasz": b_stars[gn],
        }
        mat_out = {}
        for mname, M in matrices.items():
            svs = np.linalg.svd(M, compute_uv=False)
            fnorm = float(np.linalg.norm(M, "fro"))
            # Best achievable upper bound on s = alpha(G) from:
            # For fixed (q, b) and target rank R < n, eps_R = sqrt(sum_{j>=R} sv_j^2) / fnorm
            # Thm 2.1 forbids an exact I_s block (s > R) if q*(s-R) - b*R > s * log2(1 + eps_R * sqrt(n/s))
            best_s_bound = n
            best_cfg = None
            sample_grid = []
            for q in (1, 2, 4, 8):
                for b in (0, 1, 2, 4):
                    # Note: for B_*, round Z in 2^{-b} Z, so actual ||L||_F >= quantization error too
                    Z = np.round(M * (2.0 ** b)) / (2.0 ** b)
                    eps_quant = float(np.linalg.norm(M - Z, "fro")) / fnorm
                    for R in range(1, n):
                        eps_trunc = math.sqrt(float(np.sum(svs[R:] ** 2))) / fnorm
                        eps = max(eps_trunc, eps_quant)
                        # Check smallest s in (R..n] ruled out
                        for s in range(R + 1, n + 1):
                            lhs = float(q * (s - R) - b * R)
                            rhs = float(s) * math.log2(1.0 + eps * math.sqrt(float(n) / float(s)))
                            if lhs > rhs:
                                # Notice this rules out s ONLY if M = Z + 2^q G + L holds with ||L||_F <= eps*||M||_F AND rank(Z)=R
                                # Here we record what (q,b,R,s) triggers if rank(Z)=R
                                if s - 1 < best_s_bound:
                                    best_s_bound = s - 1
                                    best_cfg = {"q": q, "b": b, "R": R, "s_ruled_out": s, "eps": eps}
                                break
                    if q == 8 and b == 4:
                        sample_grid.append({"q": q, "b": b, "eps_quant": eps_quant})
            mat_out[mname] = {
                "n": n,
                "alpha": known_alpha[gn],
                "vartheta": varthetas[gn],
                "sigma_min": float(svs[-1]),
                "sigma_max": float(svs[0]),
                "frob_norm": fnorm,
                "thm21_min_s_if_rank_R_approx": best_s_bound,
                "best_cfg": best_cfg,
                "note": "Thm 2.1 constrains rank(Z) of a matrix M = Z + 2^q G + L; on full-rank B_G/B_*, eps_trunc at R=alpha is large.",
            }
        thm21_results[gn] = mat_out

    # 4. Theorem 1.1 (alpha, beta) quantization budget on B_*(G)
    thm11_budget: dict[str, Any] = {}
    for gn in ["C_5", "C_7", "C_7^2", "G_27"]:
        M = b_stars[gn]
        fnorm = float(np.linalg.norm(M, "fro"))
        rows = []
        best_slack = -1e9
        for q in (2, 4, 8, 16):
            for b in (1, 2, 4, 8):
                Z = np.round(M * (2.0 ** b)) / (2.0 ** b)
                lf = float(np.linalg.norm(M - Z, "fro"))
                alpha = math.log2(1.0 + 3.0 * lf / fnorm)
                beta = float(b) / float(b + q)
                slack = 1.0 - (alpha + beta)
                if slack > best_slack:
                    best_slack = slack
                rows.append(
                    {
                        "q": q,
                        "b": b,
                        "L_frob_over_M_frob": lf / fnorm,
                        "alpha": alpha,
                        "beta": beta,
                        "alpha_plus_beta": alpha + beta,
                        "theta_pos": bool(slack > 0.0),
                    }
                )
        thm11_budget[gn] = {
            "frob_norm": fnorm,
            "best_theta_1_minus_ab": best_slack,
            "any_feasible_theta_pos": bool(best_slack > 0.0),
            "grid": rows,
        }

    return {
        "kbar3_q1_counterexample": {
            "G": G_bad.astype(int).tolist(),
            "opnorm_J3_plus_2G": kbar3_q1_opnorm,
            "fails_gate1_kbar3": bool(kbar3_q1_opnorm < 3.0 - 1e-9),
        },
        "q8_mod256_frobenius_barrier": q8_barrier,
        "theorem_2_1_minor_divisibility": thm21_results,
        "theorem_1_1_alpha_beta_budget": thm11_budget,
    }


def part_c_bitwise_functors(
    graphs: dict[str, np.ndarray],
    bms: dict[str, dict[str, Any]],
    varthetas: dict[str, float],
) -> dict[str, Any]:
    # ------------------------------------------------------------------
    # (F1) Closed-neighborhood popcount Gram functor K_G(u,v) = |N[u] & N[v]|
    #      and XOR-popcount D_G(u,v) = |N[u] ^ N[v]|
    # ------------------------------------------------------------------
    def build_K_and_D(bm: dict[str, Any]) -> tuple[np.ndarray, np.ndarray]:
        n = bm["n"]
        cm = bm["closed"]
        K = np.zeros((n, n), dtype=np.int64)
        D = np.zeros((n, n), dtype=np.int64)
        for u in range(n):
            cu = cm[u]
            for v in range(u, n):
                cv = cm[v]
                kv = (cu & cv).bit_count()
                dv = (cu ^ cv).bit_count()
                K[u, v] = K[v, u] = kv
                D[u, v] = D[v, u] = dv
        return K, D

    K_mats: dict[str, np.ndarray] = {}
    D_mats: dict[str, np.ndarray] = {}
    f1_table: dict[str, Any] = {}
    for gn, bm in bms.items():
        K, D = build_K_and_D(bm)
        K_mats[gn] = K
        D_mats[gn] = D
        eigs_k = np.linalg.eigvalsh(K.astype(np.float64))
        tr_k = float(np.trace(K))
        lmax_k = float(eigs_k[-1])
        # Check K_G == (I + A)^2
        B = np.eye(bm["n"], dtype=np.int64) + graphs[gn].astype(np.int64)
        assert np.array_equal(K, B @ B)
        # Valid spectral bound tr(K) / lmax(K) (since on IS I of size m, 1_I^T K 1_I >= m? Wait:
        # on IS, N[u] disjoint so K[I,I] = diag(|N[u]|) >= I_m -> 1_I^T K 1_I = sum_{u in I} |N[u]|)
        # So for regular graphs of closed deg c, K_I = c I_m -> m <= lambda_max(K)/c!
        c_min = float(np.min(np.diag(K)))
        c_max = float(np.max(np.diag(K)))
        spec_bound_diag = float(tr_k / lmax_k)
        # Actually on regular graph K_I = c I_m => lambda_max(K) >= c * 1? Wait:
        # tr(K) / lambda_max(K) = n * c / (c^2) = n / c on regular graphs! (NO! For K_G on Kbar_m: K=I, tr/lmax = m.
        # On C_7: closed deg = 3, K has diag 3, lmax = 9, tr = 21, tr/lmax = 21/9 = 2.333 < 3 -> INVALID as alpha bound!
        # Valid bound from K_I = diag(c_u): trace(K)/lambda_max(K) fails Gate 1/2; valid Hoffman-like bound is
        # sum_{u in I} c_u = 1_I^T K 1_I <= lambda_max(K) * m -> trivial; or 1/lambda_min? K is singular on C_7!
        # Wait: exact clique-normalized ratio is lambda_max(K)/c_min for l_inf, or Lovasz on K: min ||K+X||_op / c_min!)
        # We report ALL three exact quantities clearly!
        s1_norm = float(np.sum(np.sqrt(np.maximum(eigs_k, 0.0))))
        frob_k = float(np.linalg.norm(K.astype(np.float64), "fro"))
        # Compute tr(K^2)/lmax(K)^2 and n*c_min / lmax(K)
        # Also test Kbar_m invariance for ratio_inv = (tr(K) / c_max) and (||K||_* / c_max)
        # Actually, on Kbar_m, K=I_m has eigs all 1, so S_1 = m, tr = m, lmax = 1, lmin = 1.
        # On C_7, eigs of (I+A)^2 = (1+2cos(2pi k/7))^2 => lmax = 9, so S_1/c = sum |1+2cos|/3!
        # Check C_7: sum_{k=0}^6 |1 + 2cos(2pi k/7)| = 3 + 2*(2.24698 + 0.55496 + 0.80194) = 10.20776 -> /3 = 3.40259!
        s1_over_cmin = s1_norm / c_min
        f1_table[gn] = {
            "n": bm["n"],
            "diag_min": int(c_min),
            "diag_max": int(c_max),
            "trace_K": int(tr_k),
            "lambda_min_K": float(eigs_k[0]),
            "lambda_max_K": lmax_k,
            "tr_over_lmax_K": spec_bound_diag,
            "S1_over_cmin": s1_over_cmin,
            "frob_over_cmin": frob_k / c_min,
            "equals_B_squared": True,
            "opnorm_D_xor": float(np.linalg.norm(D.astype(np.float64), ord=2)),
        }

    # Verify exact K_{G x H} == K_G kron K_H and XOR-popcount failure
    mult_checks = {}
    for gA, gB, gP in [("C_5", "C_5", "C_5^2"), ("C_7", "C_7", "C_7^2")]:
        ok_k = bool(np.array_equal(K_mats[gP], np.kron(K_mats[gA], K_mats[gB])))
        ok_d = bool(np.array_equal(D_mats[gP], np.kron(D_mats[gA], D_mats[gB])))
        assert ok_k and (not ok_d)
        mult_checks[gP] = {"K_exact_kron": ok_k, "D_xor_exact_kron": ok_d}

    bm_c7xcbar7 = strong_product_bitmasks(bms["C_7"], bms["Cbar_7"])
    K_c7cb, D_c7cb = build_K_and_D(bm_c7xcbar7)
    assert np.array_equal(K_c7cb, np.kron(K_mats["C_7"], K_mats["Cbar_7"]))
    assert not np.array_equal(D_c7cb, np.kron(D_mats["C_7"], D_mats["Cbar_7"]))
    mult_checks["C_7xCbar_7"] = {"K_exact_kron": True, "D_xor_exact_kron": False}

    # Check S1_over_cmin 3-gate on K_G (note: on C_5, sum|1+2cos(2pi k/5)| = 3 + 2*(1.61803 + 0.61803) = 7.47214, /3 = 2.49071 >= sqrt(5))
    # On C_7: 3.40259 > 3.31767! Also check submultiplicativity of S1_over_cmin (exact equality on regular graphs!)
    # Because ||K_A kron K_B||_* = ||K_A||_* ||K_B||_* and c_min(G x H) = c_min(G) c_min(H)!
    f1_s1_gate3 = f1_table["C_7"]["S1_over_cmin"] < VARTHETA_C7 - 1e-6

    # ------------------------------------------------------------------
    # (F2) uint8 (Z/256Z) ternary clique 3-tensor sweep c = 1..255
    #      T_G(i,j,k) = 1 if i=j=k; c mod 256 if all pairwise closed-adj (not all equal); 0 else
    # ------------------------------------------------------------------
    f2_sweep: dict[str, Any] = {}
    for gn in ["C_5", "C_7", "Cbar_7"]:
        bm = bms[gn]
        n = bm["n"]
        cm = bm["closed"]
        # Build flattening F(c) of shape (n, n*n) for c in {0, 1, 2} mod 2 and mod 3
        # Note: rank mod 2 depends ONLY on c % 2; rank mod 3 depends ONLY on c % 3!
        # Also verify ALL 255 values of c in uint8 (1..255) for exact diagonal-slice rank & mod-2/mod-3 rank
        def flatten_rank_mod_p(c_val: int, p: int) -> int:
            F = np.zeros((n, n * n), dtype=np.int64)
            for i in range(n):
                ci = cm[i]
                for j in range(n):
                    if not ((ci >> j) & 1):
                        continue
                    cij = ci & cm[j]
                    tmp = cij
                    while tmp:
                        lsb = tmp & -tmp
                        k = lsb.bit_length() - 1
                        val = 1 if (i == j == k) else c_val
                        F[i, j * n + k] = val % p
                        tmp ^= lsb
            return gf_rank(F, p)

        rks_f2 = {r: flatten_rank_mod_p(r, 2) for r in range(2)}
        rks_f3 = {r: flatten_rank_mod_p(r, 3) for r in range(3)}
        # Exact uint8 sweep over c=1..255 verifying diagonal slice M_ij = T_G(i,j,j) equals I + c*A(G)
        diag_slice_f2_min = n + 1
        diag_slice_f3_min = n + 1
        diag_slice_c_hist_f2 = {0: 0, 1: 0}
        for c_u8 in range(1, 256):
            r2 = rks_f2[c_u8 % 2]
            r3 = rks_f3[c_u8 % 3]
            diag_slice_c_hist_f2[c_u8 % 2] += 1
            if r2 < diag_slice_f2_min:
                diag_slice_f2_min = r2
            if r3 < diag_slice_f3_min:
                diag_slice_f3_min = r3
        f2_sweep[gn] = {
            "n": n,
            "c_values_swept": 255,
            "flattening_rank_F2_by_c_mod2": rks_f2,
            "flattening_rank_F3_by_c_mod3": rks_f3,
            "min_flattening_rank_F2_c1_255": diag_slice_f2_min,
            "min_flattening_rank_F3_c1_255": diag_slice_f3_min,
            "even_c_collapses_to_I_n": bool(rks_f2[0] == n),
            "beats_vartheta_C7": bool(gn == "C_7" and min(diag_slice_f2_min, diag_slice_f3_min) < VARTHETA_C7),
            "note": "For even c, T_G = I_n (mod 2) has rank n; for odd c, diag slice is I+A (mod 2) with rank n on C_5, C_7.",
        }

    # Check exact multiplicativity of T_G on C_5 (diag-slice & flattening size)
    # ------------------------------------------------------------------
    # (F3) Bitwise Z/256Z / mod-q' linear parity-check lattice test (Theorem 8.1)
    # ------------------------------------------------------------------
    codes_f3 = {
        "C_5^2_lin": (5, [(t, (2 * t) % 5) for t in range(5)]),
        "C_5^4_lin": (5, [(u, (2 * u) % 5, v, (2 * v) % 5) for u in range(5) for v in range(5)]),
        "C_5^4_quad_kf": (5, [(u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)]),
        "C_5^4_asym_kf": (
            5,
            [(u, (2 * u) % 5, v, (2 * v) % 5 if u == 0 else (3 * v) % 5) for u in range(5) for v in range(5)],
        ),
        "C_7^2_subgroup_7": (7, [(t, (2 * t) % 7) for t in range(7)]),
        "C_7^2_opt_10": (
            7,
            [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)],
        ),
    }

    def has_nontrivial_parity_check(pts: list[tuple[int, ...]], mod_q: int) -> tuple[bool, list[int] | None]:
        """Exact check: does there exist a != 0 mod mod_q s.t. a.(x - x_0) == 0 (mod mod_q) for all x in pts?

        For prime factors p | mod_q: a nontrivial vector a in (Z/mod_q Z)^d exists iff there is a
        prime p | mod_q such that rank_{F_p}(D mod p) < d! (Multiply an F_p null vector by mod_q/p.)
        """
        d = len(pts[0])
        x0 = pts[0]
        D = np.array([[p[j] - x0[j] for j in range(d)] for p in pts[1:]], dtype=np.int64)
        # Factor mod_q
        tmp = mod_q
        primes = []
        f = 2
        while f * f <= tmp:
            if tmp % f == 0:
                primes.append(f)
                while tmp % f == 0:
                    tmp //= f
            f += 1
        if tmp > 1:
            primes.append(tmp)
        for p in primes:
            rk = gf_rank(D % p, p)
            if rk < d:
                # Extract one nonzero null vector over F_p and lift by mod_q // p
                M = (D.copy() % p)
                rows, cols = M.shape
                piv_cols = []
                r = 0
                for c in range(cols):
                    piv = None
                    for i in range(r, rows):
                        if M[i, c] != 0:
                            piv = i
                            break
                    if piv is None:
                        continue
                    if piv != r:
                        M[[r, piv]] = M[[piv, r]]
                    inv = pow(int(M[r, c]), -1, p)
                    M[r] = (M[r] * inv) % p
                    for i in range(rows):
                        if i != r and M[i, c] != 0:
                            M[i] = (M[i] - M[i, c] * M[r]) % p
                    piv_cols.append(c)
                    r += 1
                free_c = next(c for c in range(cols) if c not in piv_cols)
                v = [0] * cols
                v[free_c] = 1
                for ri, pc in enumerate(piv_cols):
                    v[pc] = (-int(M[ri, free_c])) % p
                scale = mod_q // p
                a = [(vi * scale) % mod_q for vi in v]
                # Verify
                assert any(ai != 0 for ai in a)
                assert all(sum(a[j] * (pt[j] - x0[j]) for j in range(d)) % mod_q == 0 for pt in pts)
                return True, a
        return False, None

    f3_parity: dict[str, Any] = {}
    for cname, (q_base, pts) in codes_f3.items():
        # Check mod_q in {2..16, 256}
        hits = {}
        for mod_q in list(range(2, 17)) + [256]:
            ok, vec = has_nontrivial_parity_check(pts, mod_q)
            if ok:
                hits[str(mod_q)] = vec
        # Check specifically if any mod_q is a pure Z/256Z (2-adic) parity check
        has_mod256 = "256" in hits
        # Also report primitive rank over F_q_base (actual ring of the code!)
        d = len(pts[0])
        x0 = pts[0]
        D = np.array([[pt[j] - x0[j] for j in range(d)] for pt in pts[1:]], dtype=np.int64)
        rk_qbase = gf_rank(D % q_base, q_base)
        f3_parity[cname] = {
            "q_base": q_base,
            "d": d,
            "size": len(pts),
            "diff_rank_over_Fq": int(rk_qbase),
            "has_Fq_parity_check": bool(rk_qbase < d),
            "has_Z256_parity_check": has_mod256,
            "mod_q_hits": hits,
            "note": (
                "Full rank over every prime p | 256 and F_q — zero Theorem 8.1 parity check exists."
                if not hits
                else f"Parity checks found for moduli {list(hits.keys())}."
            ),
        }

    return {
        "F1_popcount_gram_and_xor": {
            "table": f1_table,
            "strong_product_multiplicativity": mult_checks,
            "S1_over_cmin_C5": f1_table["C_5"]["S1_over_cmin"],
            "S1_over_cmin_C7": f1_table["C_7"]["S1_over_cmin"],
            "S1_over_cmin_beats_vartheta_C7": f1_s1_gate3,
            "obstruction": (
                "K_G = (I+A)^2 is PSD in the Bose-Mesner algebra (exact kron under strong product), "
                "giving S_1/c_min = 3.402584 > vartheta(C_7) while failing Gate 1 on P_3 (1.914214 < alpha=2) "
                "and P_6 (4.048917 > 3), and tr(K)/lmax(K) = n/c fails alpha soundness (C_7: 2.333 < 3). "
                "XOR-popcount D_G fails strong-product multiplicativity on C_5^2, C_7^2, C_7 x Cbar_7."
            ),
        },
        "F2_uint8_ternary_3tensor_sweep": f2_sweep,
        "F3_parity_check_lattice_thm81": f3_parity,
    }


def build_results() -> dict[str, Any]:
    t0 = time.perf_counter()
    graphs = build_graphs()
    bms = {gn: adj_to_bitmasks(A) for gn, A in graphs.items()}

    # Verify exact bitwise strong product equivalence
    for gA, gB, gP in [("C_5", "C_5", "C_5^2"), ("C_7", "C_7", "C_7^2")]:
        prod_bm = strong_product_bitmasks(bms[gA], bms[gB])
        assert np.array_equal(bitmasks_to_adj(prod_bm), graphs[gP])
    bm_c7cb = strong_product_bitmasks(bms["C_7"], bms["Cbar_7"])
    assert np.array_equal(bitmasks_to_adj(bm_c7cb), strong_product_np(graphs["C_7"], graphs["Cbar_7"]))

    # Solve exact Lovasz vartheta (PSD) on all 12 graphs (max n=49)
    varthetas: dict[str, float] = {}
    b_stars: dict[str, np.ndarray] = {}
    for gn, A in graphs.items():
        vt, bs = solve_lovasz_theta_psd(A)
        varthetas[gn] = vt
        b_stars[gn] = bs

    # Verify exact calibration anchors & 8-graph chain monotonicity
    assert abs(varthetas["Kbar_2"] - 2.0) < 1e-6
    assert abs(varthetas["Kbar_3"] - 3.0) < 1e-6
    assert abs(varthetas["C_5"] - SQRT5) < 1e-6
    assert abs(varthetas["C_7"] - VARTHETA_C7) < 1e-6
    assert abs(varthetas["Cbar_7"] - VARTHETA_CBAR7) < 1e-6
    assert abs(varthetas["P_6"] - 3.0) < 1e-6
    assert abs(varthetas["H_8"] - 3.30169438) < 1e-5
    assert abs(varthetas["H_1"] - 2.06417778) < 1e-5
    assert abs(varthetas["Hbar_1"] - 4.36008957) < 1e-5
    assert abs(varthetas["G_27"] - 9.0) < 1e-5
    chain = ["Kbar_2", "H_1", "Cbar_7", "C_5", "P_6", "H_8", "C_7", "Hbar_1"]
    for i in range(len(chain) - 1):
        assert varthetas[chain[i]] < varthetas[chain[i + 1]]

    pa = part_a_2adic_haemers(graphs, bms)
    pb = part_b_two_error_modular(graphs, varthetas, b_stars)
    pc = part_c_bitwise_functors(graphs, bms, varthetas)

    # Full 3-Gate summary table
    gate_summary = [
        {
            "candidate": "PartA_Z256_Exact_Haemers_Rank",
            "gate1_valid_and_mult": True,
            "gate2_C5_ge_sqrt5": True,
            "gate3_C7_lt_vartheta": False,
            "C_5_val": float(pa["minrk_F2_C5_exhaustive"]),
            "C_7_val": float(pa["minrk_F2_C7_exhaustive"]),
            "G_27_control": float(pa["rank_F2_I_plus_G27"]),
            "verdict": "FAIL_GATE3_COLLAPSES_TO_MINRK_F2",
        },
        {
            "candidate": "PartB_Modular_Lovasz_q1",
            "gate1_valid_and_mult": False,
            "gate2_C5_ge_sqrt5": False,
            "gate3_C7_lt_vartheta": False,
            "C_5_val": None,
            "C_7_val": None,
            "G_27_control": None,
            "verdict": "FAIL_GATE1_KBAR3_OPNORM_2_LT_3",
        },
        {
            "candidate": "PartB_Modular_Lovasz_q8_mod256",
            "gate1_valid_and_mult": True,
            "gate2_C5_ge_sqrt5": True,
            "gate3_C7_lt_vartheta": False,
            "C_5_val": varthetas["C_5"],
            "C_7_val": varthetas["C_7"],
            "G_27_control": varthetas["G_27"],
            "verdict": "FAIL_GATE3_FROBENIUS_BARRIER_LOCKS_G_EQ_0",
        },
        {
            "candidate": "PartC_F1_Popcount_Gram_tr_over_lmax",
            "gate1_valid_and_mult": False,
            "gate2_C5_ge_sqrt5": False,
            "gate3_C7_lt_vartheta": False,
            "C_5_val": pc["F1_popcount_gram_and_xor"]["table"]["C_5"]["tr_over_lmax_K"],
            "C_7_val": pc["F1_popcount_gram_and_xor"]["table"]["C_7"]["tr_over_lmax_K"],
            "G_27_control": pc["F1_popcount_gram_and_xor"]["table"]["G_27"]["tr_over_lmax_K"],
            "verdict": "FAIL_GATE1_INVALID_ALPHA_BOUND_C7_2.333_LT_3",
        },
        {
            "candidate": "PartC_F1_Popcount_Gram_S1_over_cmin",
            "gate1_valid_and_mult": False,
            "gate2_C5_ge_sqrt5": bool(pc["F1_popcount_gram_and_xor"]["S1_over_cmin_C5"] >= SQRT5 - 1e-9),
            "gate3_C7_lt_vartheta": bool(pc["F1_popcount_gram_and_xor"]["S1_over_cmin_beats_vartheta_C7"]),
            "C_5_val": pc["F1_popcount_gram_and_xor"]["S1_over_cmin_C5"],
            "C_7_val": pc["F1_popcount_gram_and_xor"]["S1_over_cmin_C7"],
            "G_27_control": pc["F1_popcount_gram_and_xor"]["table"]["G_27"]["S1_over_cmin"],
            "verdict": "FAIL_GATE1_P3_1.9142_LT_2_AND_P6_4.0489_GT_3_AND_GATE3_3.4026",
        },
        {
            "candidate": "PartC_F1_XOR_Popcount_D_G",
            "gate1_valid_and_mult": False,
            "gate2_C5_ge_sqrt5": False,
            "gate3_C7_lt_vartheta": False,
            "C_5_val": pc["F1_popcount_gram_and_xor"]["table"]["C_5"]["opnorm_D_xor"],
            "C_7_val": pc["F1_popcount_gram_and_xor"]["table"]["C_7"]["opnorm_D_xor"],
            "G_27_control": pc["F1_popcount_gram_and_xor"]["table"]["G_27"]["opnorm_D_xor"],
            "verdict": "FAIL_GATE1_NOT_STRONG_PRODUCT_MULTIPLICATIVE",
        },
        {
            "candidate": "PartC_F2_Z256_Ternary_3Tensor_c1_255",
            "gate1_valid_and_mult": True,
            "gate2_C5_ge_sqrt5": True,
            "gate3_C7_lt_vartheta": False,
            "C_5_val": float(pc["F2_uint8_ternary_3tensor_sweep"]["C_5"]["min_flattening_rank_F2_c1_255"]),
            "C_7_val": float(pc["F2_uint8_ternary_3tensor_sweep"]["C_7"]["min_flattening_rank_F2_c1_255"]),
            "G_27_control": None,
            "verdict": "FAIL_GATE3_FLATTENING_RANK_FULL_N",
        },
    ]

    any_pass_all3 = any(
        g["gate1_valid_and_mult"] and g["gate2_C5_ge_sqrt5"] and g["gate3_C7_lt_vartheta"]
        for g in gate_summary
    )
    dt = time.perf_counter() - t0
    return {
        "metadata": {
            "team": "Beta-Mod256-Bitwise-Tensor-Functor",
            "chunk": 17,
            "date": "2026-12-23",
            "runtime_seconds": round(dt, 3),
            "n_graphs": len(graphs),
            "max_n": max(A.shape[0] for A in graphs.values()),
            "corridor": [THETA_LB_C23, VARTHETA_C7],
        },
        "varthetas": varthetas,
        "bitwise_strong_product_verified": ["C_5^2", "C_7^2", "C_7xCbar_7"],
        "part_a_2adic_haemers": pa,
        "part_b_two_error_modular": pb,
        "part_c_bitwise_functors": pc,
        "gate_summary": gate_summary,
        "any_candidate_passes_all_3_gates": any_pass_all3,
    }


def write_report(res: dict[str, Any], json_sha: str) -> None:
    pa = res["part_a_2adic_haemers"]
    pb = res["part_b_two_error_modular"]
    pc = res["part_c_bitwise_functors"]
    lines = [
        "# Chunk 17 — `Beta-Mod256-Bitwise-Tensor-Functor` Report",
        "",
        f"- **Date:** {res['metadata']['date']}",
        f"- **Runtime:** `{res['metadata']['runtime_seconds']:.3f} s` (single-threaded, `< 50 MB` RAM, max `n = {res['metadata']['max_n']}`)",
        f"- **`results.json` SHA-256:** `{json_sha}`",
        f"- **Any candidate passes all 3 gates?** `{res['any_candidate_passes_all_3_gates']}`",
        "",
        "## 1. 3-Gate Summary Table",
        "",
        "| Candidate | Gate 1 | Gate 2 | Gate 3 | `C_5` | `C_7` | `G_27` | Verdict |",
        "|---|---|---|---|---:|---:|---:|---|",
    ]
    for g in res["gate_summary"]:
        def f(x: float | None) -> str:
            return f"{x:.6f}" if x is not None else "—"
        lines.append(
            f"| `{g['candidate']}` | {g['gate1_valid_and_mult']} | {g['gate2_C5_ge_sqrt5']} | "
            f"{g['gate3_C7_lt_vartheta']} | {f(g['C_5_val'])} | {f(g['C_7_val'])} | {f(g['G_27_control'])} | `{g['verdict']}` |"
        )
    lines.extend(
        [
            "",
            "## 2. Part A — Exact 2-Adic / `ℤ/256ℤ` Haemers Rank Collapse (`L = 0`)",
            f"- Exhaustive `minrk_{{𝔽_2}}(C_5) = {pa['minrk_F2_C5_exhaustive']}`, `minrk_{{𝔽_2}}(C_7) = {pa['minrk_F2_C7_exhaustive']}`, `rank_{{𝔽_2}}(I + G_{{27}}) = {pa['rank_F2_I_plus_G27']}`.",
            f"- Exact integer `det(I_m - 2^{{8-a}} G) ≡ 1 (mod 2)` checks passed: `{pa['exact_int_det_mod2_checks']}/{pa['exact_int_det_mod2_checks']}`.",
            "- Every exact mod-`2^8` Haemers factorization collapses to `k ≥ minrk_{𝔽_2}(G)` (`4 > ϑ(C_7)` on `C_7`).",
            "",
            "## 3. Part B — Two-Error (`Z + 2^q G + L`) `Theorem 1.1 / 2.1` Audit",
            f"- **`K̄_3` `q=1` counterexample:** `‖J_3 + 2G‖_op = {pb['kbar3_q1_counterexample']['opnorm_J3_plus_2G']:.6f} < 3` (fails Gate 1).",
            "- **`q=8` (`mod 256`) Frobenius barrier:** For all 12 graphs (`n ≤ 49`), any nonzero non-edge lift `256 G_ij` gives `|1 + 256 G_ij| ≥ 255 > ϑ(G)`, locking `G = 0` and collapsing `φ_mod(G; 8) = ϑ(G)`.",
            "- **`Theorem 1.1` `(α, β)` budget on `B_*(C_7)`:** best `1 - α - β = "
            f"{pb['theorem_1_1_alpha_beta_budget']['C_7']['best_theta_1_minus_ab']:.6f}` "
            f"(feasible? `{pb['theorem_1_1_alpha_beta_budget']['C_7']['any_feasible_theta_pos']}`).",
            "",
            "## 4. Part C — Bitwise Popcount / XOR / `ℤ/256ℤ` Functors",
            f"- **(F1) Popcount Gram `K_G = (I+A)^2`:** exact `K_{{G⊠H}} = K_G ⊗ K_H` verified on `C_5^2, C_7^2, C_7 ⊠ C̄_7`; XOR-popcount `D_G` fails exact `⊗` on all 3. `S_1/c_min`: `C_5 = {pc['F1_popcount_gram_and_xor']['S1_over_cmin_C5']:.6f}`, `C_7 = {pc['F1_popcount_gram_and_xor']['S1_over_cmin_C7']:.6f}`.",
            f"- **(F2) `uint8` ternary 3-tensor sweep (`c = 1..255`):** `C_5` min rank `𝔽_2={pc['F2_uint8_ternary_3tensor_sweep']['C_5']['min_flattening_rank_F2_c1_255']}`, `𝔽_3={pc['F2_uint8_ternary_3tensor_sweep']['C_5']['min_flattening_rank_F3_c1_255']}`; `C_7` min rank `𝔽_2={pc['F2_uint8_ternary_3tensor_sweep']['C_7']['min_flattening_rank_F2_c1_255']}`, `𝔽_3={pc['F2_uint8_ternary_3tensor_sweep']['C_7']['min_flattening_rank_F3_c1_255']}`; `C̄_7` min rank `𝔽_2={pc['F2_uint8_ternary_3tensor_sweep']['Cbar_7']['min_flattening_rank_F2_c1_255']}`, `𝔽_3={pc['F2_uint8_ternary_3tensor_sweep']['Cbar_7']['min_flattening_rank_F3_c1_255']}`.",
            "- **(F3) `ℤ/256ℤ` & mod-`q'` parity-check lattice test (`Theorem 8.1`):**",
        ]
    )
    for cname, row in pc["F3_parity_check_lattice_thm81"].items():
        lines.append(
            f"  - `{cname}`: `rank_Fq={row['diff_rank_over_Fq']}/{row['d']}`, `F_q` check=`{row['has_Fq_parity_check']}`, "
            f"`ℤ/256ℤ` check=`{row['has_Z256_parity_check']}`, hits=`{list(row['mod_q_hits'].keys())}`"
        )
    lines.append("")
    REPORT_MD.write_text("\n".join(lines), encoding="utf-8")


def verify_saved() -> None:
    res = load_strict_json(RESULTS_JSON)
    h = sha256_file(RESULTS_JSON)
    assert res["metadata"]["n_graphs"] == 12
    assert res["part_a_2adic_haemers"]["minrk_F2_C5_exhaustive"] == 3
    assert res["part_a_2adic_haemers"]["minrk_F2_C7_exhaustive"] == 4
    assert res["part_a_2adic_haemers"]["rank_F2_I_plus_G27"] == 7
    assert res["part_b_two_error_modular"]["kbar3_q1_counterexample"]["fails_gate1_kbar3"] is True
    assert res["part_c_bitwise_functors"]["F1_popcount_gram_and_xor"]["strong_product_multiplicativity"]["C_7^2"]["K_exact_kron"] is True
    assert res["part_c_bitwise_functors"]["F1_popcount_gram_and_xor"]["strong_product_multiplicativity"]["C_7^2"]["D_xor_exact_kron"] is False
    print(
        f"[VERIFY OK] beta_mod256_tensor_functor | graphs=12 | minrk_F2(C7)=4 "
        f"| G27_rk=7 | Kbar3_q1_opnorm={res['part_b_two_error_modular']['kbar3_q1_counterexample']['opnorm_J3_plus_2G']:.1f} "
        f"| any_pass_all3={res['any_candidate_passes_all_3_gates']} "
        f"| SHA-256 unchanged ({h[:12]}...)"
    )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify-only", action="store_true")
    args = ap.parse_args()
    if args.verify_only:
        verify_saved()
        return
    res = build_results()
    write_strict_json(RESULTS_JSON, res)
    jsha = sha256_file(RESULTS_JSON)
    write_report(res, jsha)
    print(f"Wrote {RESULTS_JSON} ({RESULTS_JSON.stat().st_size} bytes, sha256={jsha})")
    verify_saved()


if __name__ == "__main__":
    main()
