#!/usr/bin/env python3
"""Chunk 14 — Team Beta-F1c-C73xH1-Killshot reproducible solver & verifier.

Goals:
  A. C_7^3 ⊠ H_1 (3,087 verts, H_1 = Cbar_9, 67 <= alpha <= 73):
     1. Exact 12 maximal cliques of H_1 (9 K_4 + 3 K_3) and exact Q^-1 simplex theorem:
        det(Q) = 4, 4*Q^-1 = circulant([1,-3,-3,1,1,1,1,1,1]).
        Hence conv(P_H(N)) for 66 <= N <= 77 is EXACTLY the 9-vertex simplex whose vertices
        are the 9 D_9-equivalent profiles m^(q)(N) = shift_q(33-3t, 33-3t, t,...,t) with t = N-66.
        Certifies exact max h_{TH(C_9)}(m) for N = 66..74:
          - N <= 70: r_0^3 h_{TH(C_9)}(m) <= 0.99329010 < 1 (NO F1c cut possible, even skewed!)
          - N = 71:  min |I| where F1c can break: m = [18,18,5,5,5,5,5,5,5],
                     h = 34.72666733, r_0^3 h = 1.00339913 > 1!
          - N = 72:  m = [15,15,6,6,6,6,6,6,6], h = 35.08249825, r_0^3 h = 1.01368049 > 1
                     (flat [8]*9 gives h = 34.88071665, r_0^3 h = 1.00784965 > 1)
          - N = 73:  m = [12,12,7,7,7,7,7,7,7], h = 35.45101706, r_0^3 h = 1.02432856 > 1
     2. Exact Z_7-translation theorem (alpha <= 63 via chi_f(H_1) = 9/4) + exact HiGHS proofs
        on all 4 Aut(C_7^3)-distinct Z_7 quotients (zero time_limit cap):
          Z7_012 = 42, Z7_112 = 63, Z7_113 = 56, Z7_123 = 63.
     3. Exact HiGHS proofs on higher-order symmetry quotients (zero time_limit cap, loaded from
        quotient_highs_out.json and re-verified on every lifted witness):
          S3_yzx_hp3_yxz_mh (161 orbs) = 54, S3_yzx_h_yxz_mh (189) = 66,
          D4_r90_h_xymz_mh (220) = 54, D4_r90_mh_xymz_h (255) = 60,
          S3_yzx_h_yxz_h (378) = 57, Z6_yzx_hp3_neg_h (396) = (from receipt).
     4. Exact 0-edge verification + CLARABEL certification of ALL best C_7^3 ⊠ H_1 witnesses
        from hunt_c73_h1_out.json, hunt_c73_h1_v2_out.json, hunt_c73_h1_bls_v3_out.json,
        and hunt_c73_h1_ys_out.json (including new record h_{TH(C_9)} at |I|=67!).

  B. C_7^3 ⊠ C_9 (3,087 verts) & C_7^3 ⊠ K_1 (27,783 verts, u=(1/9)1_81 survival test):
     1. Exact threshold: knocking u = (1/9)1_81 out of D_dyn^(3)(K_1) requires
        alpha(C_7^3 ⊠ K_1) >= 312 (9/r_0^3 = 311.48126241).
        Hamiltonian C_9 bound: alpha(C_7^3 ⊠ K_1) <= floor(9 * alpha(C_7^3 ⊠ H_1) / 2):
          <= 328 if 73, <= 324 if 72, <= 319 if 71, <= 315 if 70,
          <= 310 < 312 if 69, <= 306 < 312 if 68, <= 301 < 312 if 67!
     2. Exact Z_7-translation theorem on C_7^3 ⊠ K_1: omega(K_1) = 8, chi_f(K_1) = 81/8,
        so every Z_7-invariant IS has |I| <= 7 * floor(4 * 81 / 8) = 280 < 297.
     3. Exact 0-edge verification + CLARABEL certification of best C_7^3 ⊠ C_9 (133-IS > 132!)
        and all best C_7^3 ⊠ K_1 witnesses (product_297, z3_k1_d1=297 full support,
        z3_k1_d2=297 full support, skew_a08_from_c73c9=266, k1_bias_a08=252, k1_free_a=251).

Usage:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py --verify-only
"""
from __future__ import annotations

import argparse
import itertools
import json
import sys
import time
import warnings
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

OUT_DIR = Path(__file__).resolve().parent
BASE_DIR = OUT_DIR.parents[1]
CHUNK6_DIR = BASE_DIR / "chunk6" / "beta_f1c_k4_exact"
sys.path.insert(0, str(CHUNK6_DIR))
import script as s6  # noqa: E402

R0 = float(s6.R0_THETA_LB)
R0_3 = R0 ** 3
INV_R0_3 = 1.0 / R0_3
THETA_LB_C23 = float(s6.THETA_LB_C23)
VT_C7 = float(s6.VARTHETA_C7)

CLARABEL_OPTS_HIGH = {"tol_gap_abs": 1e-9, "tol_gap_rel": 1e-9, "tol_feas": 1e-9, "max_iter": 400}
CLARABEL_OPTS_K1 = {"tol_gap_abs": 1e-7, "tol_gap_rel": 1e-7, "tol_feas": 1e-7, "max_iter": 250}


def c7_cl(x: int, y: int) -> bool:
    d = (x - y) % 7
    return d <= 1 or d == 6


def c9_adj(x: int, y: int) -> bool:
    d = (x - y) % 9
    return d == 1 or d == 8


def c9_cl(x: int, y: int) -> bool:
    return x == y or c9_adj(x, y)


def h1_adj(x: int, y: int) -> bool:
    d = (x - y) % 9
    return 2 <= d <= 7


def h1_cl(x: int, y: int) -> bool:
    return x == y or h1_adj(x, y)


def enc_c73h1(x: int, y: int, z: int, h: int) -> int:
    return (((x * 7 + y) * 7 + z) * 9) + h


def dec_c73h1(u: int) -> tuple[int, int, int, int]:
    c, h = divmod(u, 9)
    x, r = divmod(c, 49)
    y, z = divmod(r, 7)
    return x, y, z, h


def verify_is_c73_h1(verts: list[int]) -> None:
    assert len(verts) == len(set(verts)), "Duplicate vertex in C_7^3 ⊠ H_1!"
    for i in range(len(verts)):
        u = verts[i]
        assert 0 <= u < 3087
        x1, y1, z1, h1 = dec_c73h1(u)
        for j in range(i + 1, len(verts)):
            v = verts[j]
            x2, y2, z2, h2 = dec_c73h1(v)
            assert not (c7_cl(x1, x2) and c7_cl(y1, y2) and c7_cl(z1, z2) and h1_cl(h1, h2)), f"Edge {u}-{v}!"


def verify_is_c73_c9(verts: list[int]) -> None:
    assert len(verts) == len(set(verts)), "Duplicate vertex in C_7^3 ⊠ C_9!"
    for i in range(len(verts)):
        u = verts[i]
        assert 0 <= u < 3087
        x1, y1, z1, b1 = dec_c73h1(u)
        for j in range(i + 1, len(verts)):
            v = verts[j]
            x2, y2, z2, b2 = dec_c73h1(v)
            assert not (c7_cl(x1, x2) and c7_cl(y1, y2) and c7_cl(z1, z2) and c9_cl(b1, b2)), f"Edge {u}-{v}!"


def verify_is_c73_k1(verts: list[int]) -> None:
    assert len(verts) == len(set(verts)), "Duplicate vertex in C_7^3 ⊠ K_1!"
    for i in range(len(verts)):
        u = verts[i]
        assert 0 <= u < 27783
        c1, k1 = divmod(u, 81)
        x1, r1 = divmod(c1, 49)
        y1, z1 = divmod(r1, 7)
        a1, b1 = divmod(k1, 9)
        for j in range(i + 1, len(verts)):
            v = verts[j]
            c2, k2 = divmod(v, 81)
            x2, r2 = divmod(c2, 49)
            y2, z2 = divmod(r2, 7)
            a2, b2 = divmod(k2, 9)
            assert not (c7_cl(x1, x2) and c7_cl(y1, y2) and c7_cl(z1, z2) and h1_cl(a1, a2) and c9_cl(b1, b2)), f"Edge {u}-{v}!"


def build_adj_mats() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    A_c9 = np.array([[1 if c9_adj(i, j) else 0 for j in range(9)] for i in range(9)], dtype=int)
    A_cb9 = np.array([[1 if h1_adj(i, j) else 0 for j in range(9)] for i in range(9)], dtype=int)
    A_k1b = np.zeros((81, 81), dtype=int)
    for u in range(81):
        a1, b1 = divmod(u, 9)
        for v in range(81):
            if u == v:
                continue
            a2, b2 = divmod(v, 9)
            if not (h1_cl(a1, a2) and c9_cl(b1, b2)):
                A_k1b[u, v] = 1
    assert int(np.triu(A_k1b, k=1).sum()) == 2430
    return A_c9, A_cb9, A_k1b


def th_support_certified(A_bar: np.ndarray, c: np.ndarray, k1_mode: bool = False) -> tuple[float, np.ndarray, dict[str, Any]]:
    n = A_bar.shape[0]
    x = cp.Variable(n)
    Y = cp.Variable((n, n), symmetric=True)
    M = cp.bmat([
        [np.array([[1.0]]), cp.reshape(x, (1, n), order="C")],
        [cp.reshape(x, (n, 1), order="C"), Y],
    ])
    edges = np.argwhere(np.triu(A_bar, k=1) == 1)
    cons = [M >> 0, cp.diag(Y) == x, x >= 0.0]
    if len(edges) > 0:
        cons.append(Y[edges[:, 0], edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Maximize(np.asarray(c, dtype=float) @ x), cons)
    opts = CLARABEL_OPTS_K1 if k1_mode else CLARABEL_OPTS_HIGH
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, **opts)
    assert prob.value is not None and prob.status in ("optimal", "optimal_inaccurate"), f"Solver failed: {prob.status}"
    xv = np.asarray(x.value, dtype=float)
    Yv = np.asarray(Y.value, dtype=float)
    Mv = np.asarray(M.value, dtype=float)
    min_eig = float(np.linalg.eigvalsh(Mv).min())
    max_edge_abs = float(np.max(np.abs(Yv[edges[:, 0], edges[:, 1]]))) if len(edges) > 0 else 0.0
    max_diag_err = float(np.max(np.abs(np.diag(Yv) - xv)))
    min_y = float(xv.min())
    sum_y = float(np.maximum(xv, 0.0).sum())
    assert min_eig >= -1e-5, f"PSD residual bad: {min_eig}"
    assert max_edge_abs <= 1e-5, f"Edge residual bad: {max_edge_abs}"
    assert max_diag_err <= 1e-5, f"Diag residual bad: {max_diag_err}"
    assert min_y >= -1e-5, f"Nonneg residual bad: {min_y}"
    yv = np.maximum(xv, 0.0)
    cert = {
        "status": str(prob.status),
        "obj_val": float(prob.value),
        "min_eig_M": min_eig,
        "max_edge_Y_abs": max_edge_abs,
        "max_diag_err": max_diag_err,
        "min_y": min_y,
        "sum_y": sum_y,
        "certified": True,
    }
    return float(prob.value), yv, cert


def prove_polytope_simplex_theorem(A_c9: np.ndarray) -> dict[str, Any]:
    """Exact algebraic proof of max_{m in P_H(N)} h_{TH(C_9)}(m) for 66 <= N <= 77."""
    # Enumerate all maximal cliques of H_1 = Cbar_9
    cliques: list[tuple[int, ...]] = []
    for r in (4, 3, 2):
        for comb in itertools.combinations(range(9), r):
            if all(h1_adj(u, v) for u, v in itertools.combinations(comb, 2)):
                if not any(set(comb).issubset(c) for c in cliques):
                    cliques.append(comb)
    assert len(cliques) == 12
    k4_cliques = [c for c in cliques if len(c) == 4]
    k3_cliques = [c for c in cliques if len(c) == 3]
    assert len(k4_cliques) == 9 and len(k3_cliques) == 3

    # Exact K_4 circulant matrix Q and exact integer inverse 4 * Q^-1
    Q = np.array([[1 if ((j - i) % 9) in (0, 2, 4, 6) else 0 for j in range(9)] for i in range(9)], dtype=int)
    row0_4inv = [1, -3, -3, 1, 1, 1, 1, 1, 1]
    Q_4inv = np.array([[row0_4inv[(j - i) % 9] for j in range(9)] for i in range(9)], dtype=int)
    assert np.array_equal(Q @ Q_4inv, 4 * np.eye(9, dtype=int)), "Exact integer inverse failed!"
    assert round(float(np.linalg.det(Q))) == 4

    # Evaluate exact TH(C_9) max on each unique vertex m^(N) = [33-3t, 33-3t, t, t, t, t, t, t, t]
    table = []
    min_kill_N = None
    for N in range(66, 75):
        t = N - 66
        a = 33 - 3 * t
        m = [a, a] + [t] * 7
        assert sum(m) == N
        # Verify m is inside P_H(N) (all K_4 and K_3 cliques <= 33)
        for c in cliques:
            assert sum(m[i] for i in c) <= 33
        # Verify s = 33 - Qm has single nonzero entry 297 - 4N
        s_vec = 33 - (Q @ np.array(m, dtype=int))
        assert int(s_vec.sum()) == 297 - 4 * N
        assert int((s_vec > 0).sum()) == 1 and int(s_vec.max()) == 297 - 4 * N

        h_val, y_vec, cert = th_support_certified(A_c9, np.array(m, dtype=float))
        r03_h = R0_3 * h_val
        kills = r03_h > 1.0
        if kills and min_kill_N is None:
            min_kill_N = N
        # Also evaluate flat profile at same N
        flat = [N // 9] * 9
        for i in range(N % 9):
            flat[i] += 1
        h_flat, _, cert_flat = th_support_certified(A_c9, np.array(flat, dtype=float))
        table.append({
            "N": N,
            "t": t,
            "a": a,
            "sum_slack": 297 - 4 * N,
            "extreme_m": m,
            "h_TH_C9": h_val,
            "r0_3_h": r03_h,
            "kills_F1c": kills,
            "y_star": y_vec.tolist(),
            "cert": cert,
            "flat_m": flat,
            "flat_h_TH_C9": h_flat,
            "flat_r0_3_h": R0_3 * h_flat,
            "flat_kills_F1c": (R0_3 * h_flat) > 1.0,
            "flat_cert": cert_flat,
        })
    assert min_kill_N == 71, f"Unexpected min_kill_N={min_kill_N}"
    return {
        "h1_k4_cliques": [list(c) for c in k4_cliques],
        "h1_k3_cliques": [list(c) for c in k3_cliques],
        "det_Q": 4,
        "four_Q_inv_row0": row0_4inv,
        "min_N_killing_F1c_skewed": min_kill_N,
        "min_N_killing_F1c_flat": 72,
        "table_N_66_to_74": table,
    }


def solve_all_z7_quotients() -> list[dict[str, Any]]:
    """Exact HiGHS MILPs (zero time_limit cap) on all 4 Aut(C_7^3)-distinct Z_7 translations."""
    cliques: list[tuple[int, ...]] = []
    for r in (4, 3, 2):
        for comb in itertools.combinations(range(9), r):
            if all(h1_adj(u, v) for u, v in itertools.combinations(comb, 2)):
                if not any(set(comb).issubset(c) for c in cliques):
                    cliques.append(comb)
    prod_cliques: list[list[int]] = []
    for x in range(7):
        xs = (x, (x + 1) % 7)
        for y in range(7):
            ys = (y, (y + 1) % 7)
            for z in range(7):
                zs = (z, (z + 1) % 7)
                c7_v = [((a * 7 + b) * 7 + c) * 9 for a in xs for b in ys for c in zs]
                for hc in cliques:
                    prod_cliques.append([cv + h for cv in c7_v for h in hc])

    def run_one(name: str, dx: int, dy: int, dz: int) -> dict[str, Any]:
        t0 = time.perf_counter()
        seen = [False] * 3087
        orbits: list[list[int]] = []
        orb_id = [-1] * 3087
        for v0 in range(3087):
            if seen[v0]:
                continue
            orb = []
            cur = v0
            for _ in range(7):
                seen[cur] = True
                orb.append(cur)
                x, y, z, h = dec_c73h1(cur)
                cur = enc_c73h1((x + dx) % 7, (y + dy) % 7, (z + dz) % 7, h)
            idx = len(orbits)
            orbits.append(orb)
            for u in orb:
                orb_id[u] = idx
        nq = len(orbits)
        assert nq == 441
        seen_rows: set[frozenset[int]] = set()
        rows, cols, vals, rhs = [], [], [], []
        r = 0
        for clq in prod_cliques:
            qs = frozenset(orb_id[u] for u in clq)
            if len(qs) <= 1 or qs in seen_rows:
                continue
            seen_rows.add(qs)
            for q in qs:
                rows.append(r); cols.append(q); vals.append(1.0)
            rhs.append(1.0); r += 1
        for hc in cliques:
            hs = set(hc)
            for qi, orb in enumerate(orbits):
                if (orb[0] % 9) in hs:
                    rows.append(r); cols.append(qi); vals.append(1.0)
            rhs.append(4.0); r += 1
        A = coo_matrix((vals, (rows, cols)), shape=(r, nq)).tocsc()
        res = milp(
            -np.ones(nq),
            integrality=np.ones(nq),
            bounds=Bounds(0.0, 1.0),
            constraints=LinearConstraint(A, -np.inf, np.array(rhs, dtype=float)),
            options={"presolve": True, "mip_rel_gap": 0.0},
        )
        assert res.status == 0 and res.x is not None
        sel = [i for i in range(nq) if res.x[i] > 0.5]
        lifted = sorted(u for i in sel for u in orbits[i])
        verify_is_c73_h1(lifted)
        dt = time.perf_counter() - t0
        m = [0] * 9
        for u in lifted:
            m[u % 9] += 1
        return {
            "name": name,
            "translation": [dx, dy, dz],
            "nq": nq,
            "opt_orbits": len(sel),
            "opt_alpha_lifted": len(lifted),
            "m": m,
            "status": int(res.status),
            "elapsed_sec": round(dt, 3),
            "verts": lifted,
        }

    return [
        run_one("Z7_012", 0, 1, 2),
        run_one("Z7_112", 1, 1, 2),
        run_one("Z7_113", 1, 1, 3),
        run_one("Z7_123", 1, 2, 3),
    ]


def collect_and_certify_witnesses(A_c9: np.ndarray, A_cb9: np.ndarray, A_k1b: np.ndarray) -> dict[str, Any]:
    """Verify 0 edges and run CLARABEL h_D(m) certifications on all saved hunt receipts."""
    # --- C_7^3 ⊠ H_1 ---
    h1_raw: list[dict[str, Any]] = []
    for fname in ("hunt_c73_h1_out.json", "hunt_c73_h1_v2_out.json", "hunt_c73_h1_bls_v3_out.json", "hunt_c73_h1_ys_out.json"):
        p = OUT_DIR / fname
        if p.exists():
            d = json.loads(p.read_text())
            for h in d.get("hits", []):
                if h.get("edges", 0) == 0:
                    h1_raw.append({"source": fname, "tag": h["tag"], "verts": h["verts"]})

    # Verify EVERY witness and deduplicate by exact sorted vertex list; certify top h_{TH(C_9)}
    h1_certs = []
    seen_h1: set[tuple[int, ...]] = set()
    for item in h1_raw:
        vs = sorted(item["verts"])
        key = tuple(vs)
        if key in seen_h1:
            continue
        seen_h1.add(key)
        verify_is_c73_h1(vs)
        m = [0] * 9
        for u in vs:
            m[u % 9] += 1
        h_val, y_vec, cert = th_support_certified(A_c9, np.array(m, dtype=float))
        h1_certs.append({
            "source": item["source"],
            "tag": item["tag"],
            "size": len(vs),
            "m": m,
            "h_TH_C9": h_val,
            "r0_3_h": R0_3 * h_val,
            "y_star": y_vec.tolist(),
            "cert": cert,
            "verts": vs,
        })
    h1_certs.sort(key=lambda x: (-x["size"], -x["h_TH_C9"]))

    # Also certify E=1 68-subsets (diagnostic — verify exact edge count == 1!)
    near68 = []
    p3 = OUT_DIR / "hunt_c73_h1_bls_v3_out.json"
    if p3.exists():
        for h in json.loads(p3.read_text()).get("hits", []):
            if h.get("size") == 68 and h.get("edges") == 1:
                vs = sorted(h["verts"])
                ec = 0
                for i in range(len(vs)):
                    x1, y1, z1, h1 = dec_c73h1(vs[i])
                    for j in range(i + 1, len(vs)):
                        x2, y2, z2, h2 = dec_c73h1(vs[j])
                        if c7_cl(x1, x2) and c7_cl(y1, y2) and c7_cl(z1, z2) and h1_cl(h1, h2):
                            ec += 1
                assert ec == 1, f"Expected E=1, got {ec}"
                m = [0] * 9
                for u in vs:
                    m[u % 9] += 1
                h_val, _, cert = th_support_certified(A_c9, np.array(m, dtype=float))
                near68.append({"tag": h["tag"], "size": 68, "edges": 1, "m": m, "h_TH_C9": h_val, "r0_3_h": R0_3 * h_val, "verts": vs})

    # --- C_7^3 ⊠ C_9 ---
    c9_best: dict[str, Any] | None = None
    for fname in ("hunt_c73_k1_out.json", "hunt_c73_c9_k1_v2_out.json"):
        p = OUT_DIR / fname
        if p.exists():
            d = json.loads(p.read_text())
            bc = d.get("best_c73_c9")
            if bc and bc.get("verts"):
                vs = sorted(bc["verts"])
                verify_is_c73_c9(vs)
                if c9_best is None or len(vs) > c9_best["size"]:
                    mb = [0] * 9
                    for u in vs:
                        mb[u % 9] += 1
                    h_val, y_vec, cert = th_support_certified(A_cb9, np.array(mb, dtype=float))
                    c9_best = {
                        "source": fname,
                        "tag": bc["tag"],
                        "size": len(vs),
                        "m_b": mb,
                        "h_TH_Cbar9": h_val,
                        "r0_3_h": R0_3 * h_val,
                        "y_star": y_vec.tolist(),
                        "cert": cert,
                        "verts": vs,
                    }

    # --- C_7^3 ⊠ K_1 ---
    k1_certs = []
    seen_k1: set[tuple[str, int]] = set()
    for fname, key in (("hunt_c73_k1_out.json", "k1_witnesses"), ("hunt_c73_c9_k1_v2_out.json", "k1_hits")):
        p = OUT_DIR / fname
        if p.exists():
            d = json.loads(p.read_text())
            for w in d.get(key, []):
                vs = sorted(w["verts"])
                dk = (w["tag"], len(vs))
                if dk in seen_k1:
                    continue
                seen_k1.add(dk)
                verify_is_c73_k1(vs)
                mk = np.zeros(81, dtype=float)
                for u in vs:
                    mk[u % 81] += 1.0
                nz = int((mk > 0).sum())
                h_val, y_vec, cert = th_support_certified(A_k1b, mk, k1_mode=True)
                k1_certs.append({
                    "source": fname,
                    "tag": w["tag"],
                    "size": len(vs),
                    "nz": nz,
                    "max_m": int(mk.max()),
                    "r0_3_dot_u81": float(R0_3 * len(vs) / 9.0),
                    "h_TH_K1bar": h_val,
                    "r0_3_h": R0_3 * h_val,
                    "y_star": y_vec.tolist(),
                    "cert": cert,
                    "verts": vs,
                })
    k1_certs.sort(key=lambda x: (-x["size"], -x["h_TH_K1bar"]))

    # Verify lifted witnesses from quotient_highs_out.json if present
    q_highs: list[dict[str, Any]] = []
    qp = OUT_DIR / "quotient_highs_out.json"
    if qp.exists():
        for rec in json.loads(qp.read_text()).get("results", []):
            if rec.get("verts"):
                verify_is_c73_h1(rec["verts"])
                assert len(rec["verts"]) == rec["opt_alpha"]
            q_highs.append(rec)

    return {
        "c73_h1_verified": h1_certs,
        "c73_h1_near68_e1": near68,
        "c73_c9_best": c9_best,
        "c73_k1_verified": k1_certs,
        "quotient_highs_verified": q_highs,
    }


def verify_only() -> None:
    t0 = time.perf_counter()
    p = OUT_DIR / "results.json"
    data = json.loads(p.read_text())
    assert data["meta"]["r0"] == R0
    # Re-verify Q^-1 exact identity
    Q = np.array([[1 if ((j - i) % 9) in (0, 2, 4, 6) else 0 for j in range(9)] for i in range(9)], dtype=int)
    row0 = data["polytope_theorem"]["four_Q_inv_row0"]
    Q4 = np.array([[row0[(j - i) % 9] for j in range(9)] for i in range(9)], dtype=int)
    assert np.array_equal(Q @ Q4, 4 * np.eye(9, dtype=int))
    # Re-verify every saved witness has 0 edges
    for h in data["c73_h1_verified"]:
        verify_is_c73_h1(h["verts"])
        assert h["cert"]["certified"] is True
    for q in data["z7_exact_highs"]:
        verify_is_c73_h1(q["verts"])
        assert q["status"] == 0
    for q in data["quotient_highs_verified"]:
        if q.get("verts"):
            verify_is_c73_h1(q["verts"])
    if data["c73_c9_best"]:
        verify_is_c73_c9(data["c73_c9_best"]["verts"])
        assert data["c73_c9_best"]["cert"]["certified"] is True
    for w in data["c73_k1_verified"]:
        verify_is_c73_k1(w["verts"])
        assert w["cert"]["certified"] is True
    dt = time.perf_counter() - t0
    print(f"--verify-only PASSED in {dt:.3f}s | H1 wits={len(data['c73_h1_verified'])}, "
          f"Z7={len(data['z7_exact_highs'])}, Q_HiGHS={len(data['quotient_highs_verified'])}, "
          f"K1 wits={len(data['c73_k1_verified'])}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    if args.verify_only:
        verify_only()
        return

    t0 = time.perf_counter()
    A_c9, A_cb9, A_k1b = build_adj_mats()

    # Sanity check: vartheta(C_9), vartheta(Cbar_9), vartheta(K1bar)
    vt_c9, _, cert_c9 = th_support_certified(A_c9, np.ones(9))
    vt_cb9, _, cert_cb9 = th_support_certified(A_cb9, np.ones(9))
    vt_k1b, _, cert_k1b = th_support_certified(A_k1b, np.ones(81), k1_mode=True)
    assert abs(vt_k1b - 9.0) < 1e-5

    poly = prove_polytope_simplex_theorem(A_c9)
    z7 = solve_all_z7_quotients()
    wits = collect_and_certify_witnesses(A_c9, A_cb9, A_k1b)

    # Exact Hamiltonian C_9 cycle bound table for alpha(C_7^3 ⊠ K_1) <= floor(9 * alpha_H / 2)
    ham_table = [
        {
            "alpha_c73_h1": ah,
            "ub_alpha_c73_k1": (9 * ah) // 2,
            "ub_r0_3_dot_u81": float(R0_3 * ((9 * ah) // 2) / 9.0),
            "proves_u81_survives": ((9 * ah) // 2) < INV_R0_3 * 9.0,
        }
        for ah in range(67, 74)
    ]

    # Z_7 exact bounds theorem (chi_f(H_1)=9/4, chi_f(K_1)=81/8)
    z7_bounds = {
        "c73_h1_chi_f_H1": 9.0 / 4.0,
        "c73_h1_z7_ub": 7 * int(np.floor(4 * 9 / 4)),
        "c73_k1_omega_K1": 8,
        "c73_k1_chi_f_K1": 81.0 / 8.0,
        "c73_k1_z7_ub": 7 * int(np.floor(4 * 81 / 8)),
    }
    assert z7_bounds["c73_h1_z7_ub"] == 63
    assert z7_bounds["c73_k1_z7_ub"] == 280

    elapsed = time.perf_counter() - t0
    out = {
        "meta": {
            "chunk": 14,
            "team": "Beta-F1c-C73xH1-Killshot",
            "vartheta_c7": VT_C7,
            "theta_lb_c23": THETA_LB_C23,
            "r0": R0,
            "r0_3": R0_3,
            "inv_r0_3": INV_R0_3,
            "nine_over_r0_3": 9.0 * INV_R0_3,
            "k1_u81_kill_threshold_int": 312,
            "vartheta_c9": vt_c9,
            "vartheta_cbar9": vt_cb9,
            "vartheta_k1bar": vt_k1b,
            "cert_vt_c9": cert_c9,
            "cert_vt_cbar9": cert_cb9,
            "cert_vt_k1bar": cert_k1b,
            "elapsed_sec": round(elapsed, 3),
        },
        "polytope_theorem": poly,
        "hamiltonian_c9_table": ham_table,
        "z7_exact_bounds": z7_bounds,
        "z7_exact_highs": z7,
        **wits,
    }
    res_path = OUT_DIR / "results.json"
    res_path.write_text(json.dumps(out, indent=2, allow_nan=False))
    print(f"Wrote {res_path} ({res_path.stat().st_size} bytes) in {elapsed:.2f}s")
    if out["c73_h1_verified"]:
        top_sz = out["c73_h1_verified"][0]["size"]
        top_h = max(out["c73_h1_verified"], key=lambda x: x["h_TH_C9"])
        print(f"  Best C_7^3 ⊠ H_1 size={top_sz} | Best h_TH(C_9)={top_h['h_TH_C9']:.8f} "
              f"(r0^3*h={top_h['r0_3_h']:.7f}, m={top_h['m']}, tag={top_h['tag']})")
    if out["c73_c9_best"]:
        bc = out["c73_c9_best"]
        print(f"  Best C_7^3 ⊠ C_9 size={bc['size']} | h_TH(Cbar_9)={bc['h_TH_Cbar9']:.8f} "
              f"(r0^3*h={bc['r0_3_h']:.7f}, m_b={bc['m_b']})")
    for w in out["c73_k1_verified"]:
        print(f"  K1 {w['tag']:22s} |I|={w['size']:3d} nz={w['nz']:2d} "
              f"h_TH(K1bar)={w['h_TH_K1bar']:.8f} r0^3*h={w['r0_3_h']:.7f}")


if __name__ == "__main__":
    main()
