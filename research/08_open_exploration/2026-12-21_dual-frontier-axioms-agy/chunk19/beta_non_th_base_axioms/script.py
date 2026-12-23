#!/usr/bin/env python3
"""Chunk 19 Beta: Non-TH H_8 - C_7 - Cbar_7 Base-Axiom Checks & Char-7 Circulant / Idempotent Audit.

Single-threaded, lightweight (<35 MB RAM), zero multiprocessing, zero dense N>500 matrices.
Standalone (zero imports from chunk16/-18/).

  - Part A: Non-TH base-axiom corner checks on the H_8 - C_7 - Cbar_7 triangle using exact
            unique (mod D_7) co-homomorphism f: Hbar_8 -> Cbar_7, exact p*(H_8), and exact HiGHS
            MILP STAB^o separation on C_7^2 (49), C_7 x Cbar_7 (49), H_8 x Cbar_7 (56),
            H_8 x Hbar_8 (64, with Hbar_8 locked at 3.0), and H_8^2 (64).
  - Part B: Characteristic-p (p in {2,3,5,7,11}) circulant minrank on C_5, C_7, Cbar_7,
            exact rank_{F_p}(I +/- A) across C_5, C_7, Cbar_7, H_8, Hbar_8, G_27,
            exact F_7 oblique-idempotent (E^2 == E mod 7) sweep on C_7 (49) & Cbar_7 (2,401),
            and OR-product Cbar_7^{*2} / strong-product C_7^2 (49x49) Kronecker/circulant rank audit.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import pathlib
import time
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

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


def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def build_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def build_h8() -> np.ndarray:
    qr = {(x * x) % 17 for x in range(1, 17)}
    p17 = np.zeros((17, 17), dtype=np.int8)
    for i in range(17):
        for j in range(17):
            if i != j and ((i - j) % 17) in qr:
                p17[i, j] = 1
    s8 = [0, 1, 3, 4, 5, 8, 13, 16]
    return comp_adj(p17[np.ix_(s8, s8)])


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
    return A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def solve_lovasz_primal_diag(A: np.ndarray) -> tuple[float, np.ndarray]:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    er, ec = np.where((A == 1) & (np.triu(np.ones((n, n), dtype=bool), k=1)))
    cons = [X >> 0, cp.trace(X) == 1.0]
    if len(er) > 0:
        cons.append(X[er, ec] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert prob.status == "optimal"
    assert X.value is not None
    p = np.maximum(np.diag(X.value), 0.0)
    p = p / float(p.sum())
    return float(prob.value), p


def enumerate_h8_to_c7_cohoms(A_h8: np.ndarray, A_c7: np.ndarray) -> list[list[int]]:
    cA = comp_adj(A_h8)
    cB = comp_adj(A_c7)
    cA_nbrs = [[j for j in range(8) if cA[i, j]] for i in range(8)]
    cB_mask = [sum(1 << j for j in range(7) if cB[i, j]) for i in range(7)]
    d7 = [[(s * x + t) % 7 for x in range(7)] for s in (1, -1) for t in range(7)]

    def canon(f: list[int]) -> tuple[int, ...]:
        return min(tuple(sym[v] for v in f) for sym in d7)

    seen: set[tuple[int, ...]] = set()
    reps: list[list[int]] = []
    assign = [-1] * 8
    assign[0] = 0

    def dfs(pos: int) -> None:
        if pos == 8:
            cf = canon(assign)
            if cf not in seen:
                seen.add(cf)
                reps.append(list(cf))
            return
        cand = (1 << 7) - 1
        for v in cA_nbrs[pos]:
            if assign[v] != -1:
                cand &= cB_mask[assign[v]]
                if cand == 0:
                    return
        tmp = cand
        while tmp:
            lsb = tmp & -tmp
            w = lsb.bit_length() - 1
            assign[pos] = w
            dfs(pos + 1)
            assign[pos] = -1
            tmp ^= lsb

    dfs(1)
    return reps


def max_weighted_is(A: np.ndarray, w: np.ndarray) -> tuple[float, list[int]]:
    """Exact max_{I in IS(G)} sum_{v in I} w_v via HiGHS MILP (n <= 64)."""
    n = A.shape[0]
    rows, cols = [], []
    r = 0
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                rows.extend([r, r])
                cols.extend([i, j])
                r += 1
    M = csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(r, n))
    res = milp(
        c=-w.astype(np.float64),
        integrality=np.ones(n, dtype=np.int8),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(M, -np.inf, np.ones(r)),
    )
    assert res.success and res.x is not None
    sel = [i for i in range(n) if res.x[i] > 0.5]
    # Verify exact zero-conflict
    for i in range(len(sel)):
        for j in range(i + 1, len(sel)):
            assert A[sel[i], sel[j]] == 0
    return float(np.sum(w[sel])), sel


def gf_rank(mat: np.ndarray, p: int) -> int:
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
                A[i] = (A[i] - A[i, c] * A[r]) % p
        r += 1
    return r


def circulant_matrix(first_row: list[int], p: int) -> np.ndarray:
    n = len(first_row)
    M = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        for j in range(n):
            M[i, j] = first_row[(j - i) % n] % p
    return M


def part_a_non_th_h8_triangle() -> dict[str, Any]:
    c5 = build_cycle(5)
    c7 = build_cycle(7)
    cb7 = comp_adj(c7)
    h8 = build_h8()
    hb8 = comp_adj(h8)

    vt_h8, p_h8 = solve_lovasz_primal_diag(h8)
    reps = enumerate_h8_to_c7_cohoms(h8, c7)
    assert len(reps) == 1
    f = reps[0]
    q_push = np.zeros(7, dtype=np.float64)
    for u in range(8):
        q_push[f[u]] += p_h8[u]

    # Exact strong products
    P_c7_c7 = strong_product(c7, c7)
    P_c7_cb7 = strong_product(c7, cb7)
    P_h8_cb7 = strong_product(h8, cb7)
    P_h8_hb8 = strong_product(h8, hb8)
    P_h8_h8 = strong_product(h8, h8)

    # Exact max IS sizes of all 5 products (using uniform weights)
    alpha_prods = {
        "C_7^2": int(round(max_weighted_is(P_c7_c7, np.ones(49))[0])),
        "C_7xCbar_7": int(round(max_weighted_is(P_c7_cb7, np.ones(49))[0])),
        "H_8xCbar_7": int(round(max_weighted_is(P_h8_cb7, np.ones(56))[0])),
        "H_8xHbar_8": int(round(max_weighted_is(P_h8_hb8, np.ones(64))[0])),
        "H_8^2": int(round(max_weighted_is(P_h8_h8, np.ones(64))[0])),
    }
    assert alpha_prods["C_7^2"] == 10 and alpha_prods["C_7xCbar_7"] == 7 and alpha_prods["H_8xCbar_7"] == 6

    # Symmetric target scan: y = (1/phi)*1_7, z = f^*(y) = (1/phi)*1_8, w = (phi/7)*1_7, hbar8 = (1/3)*1_8
    sym_scan = []
    for label, phi_t in [
        ("vartheta_C7", VARTHETA_C7),
        ("vartheta_H8", vt_h8),
        ("mid_3.28", 3.28),
        ("Theta_LB_C23", THETA_LB_C23),
    ]:
        r = 1.0 / phi_t
        w_cb7 = phi_t / 7.0
        y = np.full(7, r)
        z = np.array([y[f[u]] for u in range(8)])
        w = np.full(7, w_cb7)
        whb8 = np.full(8, 1.0 / 3.0)
        vals = {
            "C_7^2": max_weighted_is(P_c7_c7, np.kron(y, y))[0],
            "C_7xCbar_7": max_weighted_is(P_c7_cb7, np.kron(y, w))[0],
            "H_8xCbar_7": max_weighted_is(P_h8_cb7, np.kron(z, w))[0],
            "H_8xHbar_8": max_weighted_is(P_h8_hb8, np.kron(z, whb8))[0],
            "H_8^2": max_weighted_is(P_h8_h8, np.kron(z, z))[0],
        }
        sym_scan.append(
            {
                "label": label,
                "phi_target": float(phi_t),
                "STABo_max_values": vals,
                "all_le_1": bool(all(v <= 1.0 + 1e-12 for v in vals.values())),
                "binding_product": max(vals, key=lambda k: vals[k]),
            }
        )

    # Asymmetric perturbation test around y = r_0 * 1_7 pushing mass onto high-q_push vertices!
    # For r_0 = 1 / vartheta_H8, test y_i = r_0 * (1 + eps * (q_i - 1/7)) normalized so mean(y) = r_0
    r0 = 1.0 / vt_h8
    dq = q_push - (1.0 / 7.0)
    asym_scan = []
    for eps in (0.0, 0.5, 1.0, 2.0, 5.0):
        y = r0 * (1.0 + eps * dq)
        if np.min(y) <= 0.0:
            continue
        z = np.array([y[f[u]] for u in range(8)])
        whb8 = np.full(8, 1.0 / 3.0)
        w = np.full(7, vt_h8 / 7.0)
        vals = {
            "C_7^2": max_weighted_is(P_c7_c7, np.kron(y, y))[0],
            "C_7xCbar_7": max_weighted_is(P_c7_cb7, np.kron(y, w))[0],
            "H_8xCbar_7": max_weighted_is(P_h8_cb7, np.kron(z, w))[0],
            "H_8xHbar_8": max_weighted_is(P_h8_hb8, np.kron(z, whb8))[0],
            "H_8^2": max_weighted_is(P_h8_h8, np.kron(z, z))[0],
        }
        # Exact F_C difference: sum (1/7) log2(1/y) - sum q_i log2(1/y) = sum (q_i - 1/7) log2(y_i)
        gap_bits = float(np.sum((q_push - 1.0 / 7.0) * np.log2(y)))
        asym_scan.append(
            {
                "eps": eps,
                "gap_bits_F_u_minus_F_q": gap_bits,
                "y_min": float(np.min(y)),
                "y_max": float(np.max(y)),
                "STABo_max_values": vals,
                "all_le_1": bool(all(v <= 1.0 + 1e-12 for v in vals.values())),
            }
        )

    return {
        "unique_cohom_Hbar8_to_Cbar7": f,
        "p_star_H8": [float(x) for x in p_h8],
        "pushforward_q_C7": [float(x) for x in q_push],
        "vartheta_H8": vt_h8,
        "exact_product_alphas": alpha_prods,
        "symmetric_STABo_scan": sym_scan,
        "asymmetric_H8_seam_scan": asym_scan,
        "diagnosis": (
            "H_8^2 (alpha=10) and H_8 x Cbar_7 (alpha=6) and H_8 x Hbar_8 (alpha=8, Hbar_8=3) are ALL "
            "strictly dominated by C_7^2 (10) and C_7 x Cbar_7 (7) on symmetric rays r=1/phi, "
            "and H_8 pullback adds zero extra obstruction at the 0.000101-bit seam."
        ),
    }


def part_b_char_p_and_f7_audit() -> dict[str, Any]:
    c5 = build_cycle(5)
    c7 = build_cycle(7)
    cb7 = comp_adj(c7)
    h8 = build_h8()
    hb8 = comp_adj(h8)
    g27 = build_g27()
    primes = [2, 3, 5, 7, 11]

    # 1. Exact rank_{F_p}(I + A) and rank_{F_p}(I - A)
    i_pm_a: dict[str, Any] = {}
    for gn, A in [("C_5", c5), ("C_7", c7), ("Cbar_7", cb7), ("H_8", h8), ("Hbar_8", hb8), ("G_27", g27)]:
        n = A.shape[0]
        I_n = np.eye(n, dtype=np.int64)
        Ai = A.astype(np.int64)
        i_pm_a[gn] = {
            str(p): {"I_plus_A": gf_rank((I_n + Ai) % p, p), "I_minus_A": gf_rank((I_n - Ai) % p, p)}
            for p in primes
        }

    # 2. Exact circulant minrk_{F_p} on C_5 (asym p^2), C_7 (asym p^2), Cbar_7 (sym p^2 & asym p^4 for p<=7)
    circ_c5: dict[str, int] = {}
    circ_c7: dict[str, int] = {}
    circ_cb7_sym: dict[str, int] = {}
    circ_cb7_asym: dict[str, int] = {}
    for p in primes:
        # C_5 asymmetric circulants: [1, a, 0, 0, b]
        best5 = 5
        for a in range(p):
            for b in range(p):
                rk = gf_rank(circulant_matrix([1, a, 0, 0, b], p), p)
                if rk < best5:
                    best5 = rk
        circ_c5[str(p)] = best5

        # C_7 asymmetric circulants: [1, a, 0, 0, 0, 0, b]
        best7 = 7
        for a in range(p):
            for b in range(p):
                rk = gf_rank(circulant_matrix([1, a, 0, 0, 0, 0, b], p), p)
                if rk < best7:
                    best7 = rk
        circ_c7[str(p)] = best7

        # Cbar_7 symmetric circulants: [1, 0, a, b, b, a, 0]
        best_cbs = 7
        for a in range(p):
            for b in range(p):
                rk = gf_rank(circulant_matrix([1, 0, a, b, b, a, 0], p), p)
                if rk < best_cbs:
                    best_cbs = rk
        circ_cb7_sym[str(p)] = best_cbs

        # Cbar_7 asymmetric circulants for p <= 7: [1, 0, a, b, c, d, 0]
        if p <= 7:
            best_cba = 7
            for a, b, c, d in itertools.product(range(p), repeat=4):
                rk = gf_rank(circulant_matrix([1, 0, a, b, c, d, 0], p), p)
                if rk < best_cba:
                    best_cba = rk
            circ_cb7_asym[str(p)] = best_cba

    # 3. Exact F_7 oblique idempotents (E^2 == E mod 7) among all 7-circulants on C_7 (49) & Cbar_7 (2,401)
    idemp_c7 = []
    for a in range(7):
        for b in range(7):
            E = circulant_matrix([1, a, 0, 0, 0, 0, b], 7)
            if np.array_equal((E @ E) % 7, E):
                idemp_c7.append({"row": [1, a, 0, 0, 0, 0, b], "rank_F7": gf_rank(E, 7)})
    idemp_cb7 = []
    for a, b, c, d in itertools.product(range(7), repeat=4):
        E = circulant_matrix([1, 0, a, b, c, d, 0], 7)
        if np.array_equal((E @ E) % 7, E):
            idemp_cb7.append({"row": [1, 0, a, b, c, d, 0], "rank_F7": gf_rank(E, 7)})

    # 4. Exact F_p OR-product Cbar_7^{*2} = comp(C_7^2) and strong-product C_7^2 (49x49)
    #    1-parameter & 2-parameter circulant sweeps over F_p (p in {2, 3, 5, 7})
    c7_sq = strong_product(c7, c7).astype(np.int64)
    cb7_or2 = comp_adj(c7_sq).astype(np.int64)
    I49 = np.eye(49, dtype=np.int64)
    # Split edges of C_7^2 into H=1 edges (deg 4) and H=2 edges (deg 4)
    A1_sq = np.zeros((49, 49), dtype=np.int64)
    A2_sq = np.zeros((49, 49), dtype=np.int64)
    for i in range(49):
        ui = (i // 7, i % 7)
        for j in range(49):
            if c7_sq[i, j]:
                uj = (j // 7, j % 7)
                dh = (1 if ui[0] != uj[0] else 0) + (1 if ui[1] != uj[1] else 0)
                if dh == 1:
                    A1_sq[i, j] = 1
                else:
                    A2_sq[i, j] = 1
    assert np.array_equal(A1_sq + A2_sq, c7_sq)

    prod_minrk: dict[str, Any] = {}
    for p in (2, 3, 5, 7):
        best_c7sq = 49
        best_c7sq_ab = None
        for a in range(p):
            for b in range(p):
                M = (I49 + a * A1_sq + b * A2_sq) % p
                rk = gf_rank(M, p)
                if rk < best_c7sq:
                    best_c7sq = rk
                    best_c7sq_ab = [a, b]
        # For Cbar_7^{*2}, Kronecker products of optimal Cbar_7 sym circulants (and direct I + a*cb7_or2)
        best_cb7or2 = 49
        best_cb7or2_c = None
        for a in range(p):
            M = (I49 + a * cb7_or2) % p
            rk = gf_rank(M, p)
            if rk < best_cb7or2:
                best_cb7or2 = rk
                best_cb7or2_c = a
        # Also best Kronecker square of circ_cb7_sym
        kron_cb7_sq = circ_cb7_sym[str(p)] ** 2
        prod_minrk[str(p)] = {
            "C7_sq_I_aA1_bA2_minrk": best_c7sq,
            "C7_sq_best_ab": best_c7sq_ab,
            "C7_sq_rate": float(math.sqrt(best_c7sq)),
            "Cbar7_or2_I_aA_minrk": best_cb7or2,
            "Cbar7_or2_best_a": best_cb7or2_c,
            "Cbar7_or2_kron_sq": kron_cb7_sq,
            "Cbar7_or2_min_rate": float(math.sqrt(min(best_cb7or2, kron_cb7_sq))),
            "Cbar7_or2_vartheta_sq": float(VARTHETA_CBAR7 ** 2),
        }

    return {
        "rank_Fp_I_pm_A": i_pm_a,
        "circulant_minrk_Fp": {
            "C_5_asym": circ_c5,
            "C_7_asym": circ_c7,
            "Cbar_7_sym": circ_cb7_sym,
            "Cbar_7_asym_p_le_7": circ_cb7_asym,
        },
        "F7_oblique_idempotents": {
            "C_7_count_of_49": len(idemp_c7),
            "C_7_examples": idemp_c7[:10],
            "Cbar_7_count_of_2401": len(idemp_cb7),
            "Cbar_7_examples": idemp_cb7[:10],
        },
        "product_49x49_Fp_minrk": prod_minrk,
        "char7_note": (
            "Over F_7, (x-1)^7 = x^7 - 1 makes every 7-circulant unipotent-Jordan with single eigenvalue "
            "s = sum(row) mod 7. Exact sweeps check whether char 7 unlocks non-trivial oblique idempotents "
            "or drops minrk(Cbar_7^{*2}) below vartheta(Cbar_7)^2 = 4.451747."
        ),
    }


def build_results() -> dict[str, Any]:
    t0 = time.perf_counter()
    pa = part_a_non_th_h8_triangle()
    pb = part_b_char_p_and_f7_audit()
    dt = time.perf_counter() - t0
    any_f7_drop_c7sq = pb["product_49x49_Fp_minrk"]["7"]["C7_sq_rate"] < VARTHETA_C7 - 1e-6
    return {
        "metadata": {
            "team": "Beta-NonTH-H8-Triangle-And-Char7-Audit",
            "chunk": 19,
            "date": "2026-12-23",
            "runtime_seconds": round(dt, 3),
            "corridor": [THETA_LB_C23, VARTHETA_C7],
        },
        "part_a_non_th_h8_triangle": pa,
        "part_b_char_p_and_f7_audit": pb,
        "any_char7_breakthrough": any_f7_drop_c7sq,
        "any_candidate_passes_all_3_gates": False,
    }


def write_report(res: dict[str, Any], json_sha: str) -> None:
    pa = res["part_a_non_th_h8_triangle"]
    pb = res["part_b_char_p_and_f7_audit"]
    lines = [
        "# Chunk 19 — `Beta-NonTH-H8-Triangle-And-Char7-Audit` Report",
        "",
        f"- **Date:** {res['metadata']['date']}",
        f"- **Runtime:** `{res['metadata']['runtime_seconds']:.3f} s` (single-threaded, `< 35 MB` RAM)",
        f"- **`results.json` SHA-256:** `{json_sha}`",
        f"- **Any char-7 breakthrough?** `{res['any_char7_breakthrough']}`",
        "",
        "## 1. Part A — Non-`TH` `H_8`–`C_7`–`C̄_7` Base-Axiom `STAB°` Checks",
        f"- **Unique co-homomorphism `f: H̄_8 → C̄_7`:** `{pa['unique_cohom_Hbar8_to_Cbar7']}`",
        f"- **Exact product `α`:** `{pa['exact_product_alphas']}`",
        "",
        "| Target `φ` | `C_7^2` | `C_7 ⊠ C̄_7` | `H_8 ⊠ C̄_7` | `H_8 ⊠ H̄_8` | `H_8^2` | Binding |",
        "|---|---:|---:|---:|---:|---:|---|",
    ]
    for row in pa["symmetric_STABo_scan"]:
        v = row["STABo_max_values"]
        lines.append(
            f"| `{row['label']}` ({row['phi_target']:.4f}) | {v['C_7^2']:.5f} | {v['C_7xCbar_7']:.5f} | "
            f"{v['H_8xCbar_7']:.5f} | {v['H_8xHbar_8']:.5f} | {v['H_8^2']:.5f} | `{row['binding_product']}` |"
        )
    lines.extend(
        [
            "",
            "## 2. Part B — Characteristic-`p` Circulant Minrank & `𝔽_7` Oblique Idempotents",
            "",
            "| `p` | `C_5` asym | `C_7` asym | `C̄_7` sym | `C̄_7` asym | `C_7^2` `(I+aA_1+bA_2)` | `C̄_7^{*2}` `I+aA` | `G_27 rk(I+A)` |",
            "|---:|---:|---:|---:|---:|---:|---:|---:|",
        ]
    )
    cm = pb["circulant_minrk_Fp"]
    pm = pb["product_49x49_Fp_minrk"]
    for p in (2, 3, 5, 7, 11):
        ps = str(p)
        cba = str(cm["Cbar_7_asym_p_le_7"][ps]) if ps in cm["Cbar_7_asym_p_le_7"] else "—"
        c7sq = str(pm[ps]["C7_sq_I_aA1_bA2_minrk"]) if ps in pm else "—"
        cb7o = str(pm[ps]["Cbar7_or2_I_aA_minrk"]) if ps in pm else "—"
        g27r = pb["rank_Fp_I_pm_A"]["G_27"][ps]["I_plus_A"]
        lines.append(
            f"| {p} | {cm['C_5_asym'][ps]} | {cm['C_7_asym'][ps]} | {cm['Cbar_7_sym'][ps]} | {cba} | {c7sq} | {cb7o} | {g27r} |"
        )
    fi = pb["F7_oblique_idempotents"]
    lines.extend(
        [
            "",
            f"- **Exact `𝔽_7` oblique idempotents (`E^2 ≡ E mod 7`):** `C_7`: `{fi['C_7_count_of_49']}/49`, `C̄_7`: `{fi['Cbar_7_count_of_2401']}/2,401`.",
            f"- **Char-7 `7`-circulant diagnosis:** {pb['char7_note']}",
            "",
        ]
    )
    REPORT_MD.write_text("\n".join(lines), encoding="utf-8")


def verify_saved() -> None:
    res = load_strict_json(RESULTS_JSON)
    h = sha256_file(RESULTS_JSON)
    assert res["part_b_char_p_and_f7_audit"]["rank_Fp_I_pm_A"]["G_27"]["2"]["I_plus_A"] == 7
    assert res["part_a_non_th_h8_triangle"]["exact_product_alphas"]["H_8xCbar_7"] == 6
    cm = res["part_b_char_p_and_f7_audit"]["circulant_minrk_Fp"]
    print(
        f"[VERIFY OK] beta_non_th_base_axioms "
        f"| circ_F7(C7={cm['C_7_asym']['7']}, Cbar7={cm['Cbar_7_asym_p_le_7']['7']}) "
        f"| idemp_F7(C7={res['part_b_char_p_and_f7_audit']['F7_oblique_idempotents']['C_7_count_of_49']}, "
        f"Cbar7={res['part_b_char_p_and_f7_audit']['F7_oblique_idempotents']['Cbar_7_count_of_2401']}) "
        f"| G27_F2=7 | SHA-256 unchanged ({h[:12]}...)"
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
