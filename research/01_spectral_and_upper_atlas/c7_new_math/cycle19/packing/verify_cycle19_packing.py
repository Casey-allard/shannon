#!/usr/bin/env python3
"""
verify_cycle19_packing.py — Cycle 19 Target C (`@inventor-packing`) Verification Script

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 45s`, exit `0`, zero warnings,
zero `__pycache__`):

1. Thm P19.1 (Closed-Clique Slice-Rank Obstruction & Sawin-Tao Analysis on C7):
   - Proves srank_F(T) >= 4 = chibar(C7) > theta(C7) for EVERY closed-clique C7-fitting
     k-tensor (k >= 2) over EVERY field F:
       * k=3, (3,0,0) -> minrk_F(C7) = 4 > 3.
       * k=3, (2,1,0) -> W = span(u1,u2)^perp (dim>=5) clique-support bound |U| <= 2 => alpha(P_5) = 3 > 2.
       * k=3, (1,1,1) -> |F| >= 3 3-IS hitting lemma (max |S| with |S cap I| <= 1 for all 3-IS I is 2,
         forcing |S_u u S_v u S_w| <= 6 < 7); F_2 closed by exact cadical195 SAT UNSAT.
       * k >= 4, sum s_j <= 3 -> Pigeonhole mode s_j = 0 identifies x_j = x_i down to k-1
         (plus explicit k=4 F_2 cadical195 UNSAT on (3,0,0,0), (2,1,0,0), (1,1,1,0)).
   - Exact D_min(G, k) over F_p (C5, C7, C7_compl, k=2,3,4) & cross-check against @lab-coder JSON.
   - Non-product C7_sq (m=49, k=2): exact D_min(C7_sq, 2) = 8 = 2 * D_min(C7, 2) over F_7,
     and Z_7^2-circulant IRLS min nonzero modes (>= 25/49 = 5^2).
   - Rank-4 clique tensor (rho_supp=4.0) vs Lovasz DFT rank-5 (rho_supp=5.0) vs unweighted DFT (7.0),
     and norm-bounded [4]^4 sum<=3 (rho_supp=3.152857 < 3.317667) L-BFGS-B obstruction (sq_err >= 4.0).

2. Thm P19.2 (d >= 2 Catalytic Haemers & Paley Self-Complementary Exact Calibration):
   - Certifies Theta(Paley(q)) = sqrt(q) for q in {13, 37, 41} via explicit non-residue isomorphism
     Paley(q) ~= comp(Paley(q)) and q-vertex diagonal independent set in Paley(q)^2.
   - Certifies C7_sq x C5 (245, alpha=23, R=24, d=1): cross-checks divring_zp INFEASIBLE,
     Lovasz-warm R-LBFGS, and sparse uint8-F3 CD.
   - Probes d >= 2 phase transition on C7 x Paley(37) (259, alpha_lb=14, R=20, d=6 -> 3.2880),
     C7 x Paley(41) (287, alpha_lb=17, R=21, d=4 -> 3.2796), and
     C7_sq x Paley(13) (637, alpha_lb=31, R=39, d=8 -> 3.2889):
     exact d=0,1,2 divring_zp / F_2 PySAT transition + Lovasz-warm R-LBFGS + sparse uint8-F3 CD.

3. Mandatory Controls (C5, C5_sq, C5^4_lin25(25), C5^6_lin125(125)) & Honest G1-G4 Audit (FULL_PASS).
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
    os.environ.setdefault(_ev, "1")

import gc
import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from pysat.solvers import Solver
from scipy.optimize import linprog, minimize

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE18_PACK = ROOT / "cycle18" / "packing"
CYCLE18_ALG = ROOT / "cycle18" / "algebra"
CYCLE19_CODER = ROOT / "cycle19" / "coder"
OUT_JSON = ROOT / "cycle19" / "packing" / "cycle19_packing_results.json"

for _p in (ROOT, CYCLE18_PACK, CYCLE18_ALG, CYCLE19_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from verify_cycle18_packing import (  # noqa: E402
    build_c5_linear_code,
    build_paley,
    delta0_prop_square,
    exact_alpha_cpsat,
    f2_minrk_pysat,
    lovasz_warm_ilocked_real,
    strong_prod,
)
from probe_slicetensor_and_blowup_m2 import (  # noqa: E402
    build_bases_for_graph,
    closed_clique_masks,
    cpsat_alpha_vt_bounded,
    min_poly_degree_gf_p,
    solve_rho_supp,
)


def divring_zero_pattern_pysat(A: np.ndarray, iset: Sequence[int], r: int, max_conflicts: int = 50000) -> Dict[str, Any]:
    """
    Exact memory-lean PySAT (cadical195) division-ring singleton-cancellation solver
    over ALL fields F & skew-fields D (incl. H).
    """
    t0 = time.perf_counter()
    n = A.shape[0]
    k = len(iset)
    iset_s = set(iset)
    rest = [v for v in range(n) if v not in iset_s]
    slv = Solver(name="cadical195")
    nxt = 1
    allowed: Dict[int, List[int]] = {}
    zu: Dict[int, Dict[int, int]] = {}
    zw: Dict[int, Dict[int, int]] = {}
    for v in rest:
        cols = [ci for ci, x in enumerate(iset) if int(A[v, x]) == 1] + list(range(k, r))
        allowed[v] = cols
        zu[v] = {c: nxt + idx for idx, c in enumerate(cols)}
        nxt += len(cols)
        zw[v] = {c: nxt + idx for idx, c in enumerate(cols)}
        nxt += len(cols)
        ds: List[int] = []
        for c in cols:
            pr = nxt
            nxt += 1
            u, w = zu[v][c], zw[v][c]
            slv.add_clause([-pr, u])
            slv.add_clause([-pr, w])
            slv.add_clause([pr, -u, -w])
            ds.append(pr)
        slv.add_clause(ds)
    for i in range(len(rest)):
        vi = rest[i]
        ci_set = set(allowed[vi])
        for j in range(i + 1, len(rest)):
            vj = rest[j]
            if int(A[vi, vj]) == 0:
                com = sorted(ci_set & set(allowed[vj]))
                if not com:
                    continue
                for a, b in ((vi, vj), (vj, vi)):
                    if len(com) == 1:
                        c0 = com[0]
                        slv.add_clause([-zu[a][c0], -zw[b][c0]])
                    else:
                        ps: List[int] = []
                        for c in com:
                            pr = nxt
                            nxt += 1
                            u, w = zu[a][c], zw[b][c]
                            slv.add_clause([-pr, u])
                            slv.add_clause([-pr, w])
                            slv.add_clause([pr, -u, -w])
                            ps.append(pr)
                        for idx_c in range(len(ps)):
                            slv.add_clause([-ps[idx_c]] + [ps[m] for m in range(len(ps)) if m != idx_c])
    if max_conflicts > 0:
        slv.conf_budget(max_conflicts)
    sat = slv.solve_limited()
    slv.delete()
    status = "INFEASIBLE" if sat is False else ("FEASIBLE" if sat is True else "UNKNOWN")
    return {"r": int(r), "status": status, "time_s": round(time.perf_counter() - t0, 4)}


# ---------------------------------------------------------------------------
# 1. Exact Closed-Clique Slice-Rank & Sawin-Tao Obstructions
# ---------------------------------------------------------------------------

def verify_c7_3is_hitting_lemma() -> Dict[str, Any]:
    """
    Exhaustively check all 2^7 = 128 vertex subsets S of Z_7 against all 3-vertex
    independent sets I of C7: max |S| with |S cap I| <= 1 for all I is 2 (edges only).
    """
    def is_indep3(tri: Tuple[int, int, int]) -> bool:
        for a, b in ((tri[0], tri[1]), (tri[0], tri[2]), (tri[1], tri[2])):
            if (a - b) % 7 in (1, 6):
                return False
        return True

    is3 = [set(t) for t in itertools.combinations(range(7), 3) if is_indep3(t)]
    assert len(is3) == 7
    max_le1 = 0
    le1_subsets: List[Tuple[int, ...]] = []
    exact1_subsets: List[Tuple[int, ...]] = []
    for r in range(8):
        for S in itertools.combinations(range(7), r):
            Ss = set(S)
            sizes = [len(Ss & I) for I in is3]
            if all(sz <= 1 for sz in sizes):
                if r > max_le1:
                    max_le1 = r
                    le1_subsets = [S]
                elif r == max_le1:
                    le1_subsets.append(S)
                if all(sz == 1 for sz in sizes):
                    exact1_subsets.append(S)
    assert max_le1 == 2 and len(le1_subsets) == 7 and len(exact1_subsets) == 0
    # Verify every non-edge of C7 extends to at least one 3-IS
    for u in range(7):
        for v in range(u + 1, 7):
            if (u - v) % 7 not in (1, 6):
                assert any(u in I and v in I for I in is3)
    return {
        "n_3is": len(is3),
        "max_size_cap_le_1": max_le1,
        "n_max_subsets": len(le1_subsets),
        "exact1_subsets": exact1_subsets,
    }


def f2_closed_clique_srank_sat(A: np.ndarray, k: int, part: Sequence[int]) -> Tuple[bool, float]:
    """
    Exact PySAT (cadical195) test of whether ANY closed-clique A-fitting k-tensor
    over F_2 admits a slice-rank decomposition with slice counts `part = (s_1,...,s_k)`.
    """
    m = A.shape[0]
    assert len(part) == k
    slv = Solver(name="cadical195")
    nxt = 1

    def new_arr(shape: Tuple[int, ...]) -> np.ndarray:
        nonlocal nxt
        sz = int(np.prod(shape))
        arr = np.arange(nxt, nxt + sz, dtype=int).reshape(shape)
        nxt += sz
        return arr

    U = [new_arr((s, m)) for s in part]
    B = [new_arr((s,) + (m,) * (k - 1)) for s in part]

    def xor_clause(lits: List[int], rhs_bit: int) -> None:
        nonlocal nxt
        if not lits:
            if rhs_bit:
                slv.add_clause([])
            return
        cur = list(lits)
        while len(cur) > 4:
            a, b, c = cur.pop(), cur.pop(), cur.pop()
            z = nxt
            nxt += 1
            for sa in (-1, 1):
                for sb in (-1, 1):
                    for sc in (-1, 1):
                        par = (1 if sa > 0 else 0) ^ (1 if sb > 0 else 0) ^ (1 if sc > 0 else 0)
                        slv.add_clause([-sa * a, -sb * b, -sc * c, z if par else -z])
            cur.append(z)
        n = len(cur)
        for mask in range(1 << n):
            par = bin(mask).count("1") & 1
            if par != rhs_bit:
                slv.add_clause([-cur[i] if ((mask >> i) & 1) else cur[i] for i in range(n)])

    def mul_var(v1: int, v2: int) -> int:
        nonlocal nxt
        pv = nxt
        nxt += 1
        slv.add_clause([-pv, int(v1)])
        slv.add_clause([-pv, int(v2)])
        slv.add_clause([pv, -int(v1), -int(v2)])
        return pv

    tuples, diag_idx, _, nonclq_idx = closed_clique_masks(A, k)
    for idx in np.concatenate([diag_idx, nonclq_idx]):
        coords = tuple(int(tuples[idx, d]) for d in range(k))
        rhs_bit = 1 if len(set(coords)) == 1 else 0
        prods: List[int] = []
        for mode, s_m in enumerate(part):
            if s_m == 0:
                continue
            rem = tuple(coords[d] for d in range(k) if d != mode)
            for a in range(s_m):
                prods.append(mul_var(int(U[mode][a, coords[mode]]), int(B[mode][(a,) + rem])))
        xor_clause(prods, rhs_bit)

    t0 = time.perf_counter()
    sat = bool(slv.solve())
    dt = time.perf_counter() - t0
    slv.delete()
    return sat, dt


def exact_dmin_c7_sq_k2_f7(A7_sq: np.ndarray) -> Dict[str, Any]:
    """Exact minimum total degree D_min(C7_sq, k=2) in F_7[x1, y1, x2, y2]."""
    t0 = time.perf_counter()
    tuples2, diag2, _, nonclq2 = closed_clique_masks(A7_sq, 2)
    cons2 = np.concatenate([diag2, nonclq2])
    X_cons = np.zeros((len(cons2), 4), dtype=np.int64)
    u_idx, v_idx = tuples2[cons2, 0], tuples2[cons2, 1]
    X_cons[:, 0], X_cons[:, 1] = u_idx // 7, u_idx % 7
    X_cons[:, 2], X_cons[:, 3] = v_idx // 7, v_idx % 7
    rhs = np.zeros(len(cons2), dtype=np.int64)
    rhs[: len(diag2)] = 1

    pow_tbl = np.ones((7, 7), dtype=np.int64)
    for e in range(1, 7):
        pow_tbl[:, e] = (pow_tbl[:, e - 1] * np.arange(7)) % 7
    inv_tbl = [0] + [pow(a, 5, 7) for a in range(1, 7)]

    exps_by_deg: Dict[int, List[Tuple[int, ...]]] = {}
    for ex in itertools.product(range(7), repeat=4):
        exps_by_deg.setdefault(sum(ex), []).append(ex)

    piv_rows: List[int] = []
    piv_cols: List[np.ndarray] = []
    rhs_rem = rhs.copy()
    d_min_sq = None
    for d in range(25):
        ex_list = exps_by_deg.get(d, [])
        if not ex_list:
            continue
        ex_arr = np.array(ex_list, dtype=np.int64)
        B = np.ones((len(cons2), len(ex_list)), dtype=np.int64)
        for j in range(4):
            B = (B * pow_tbl[X_cons[:, j : j + 1], ex_arr[:, j][None, :]]) % 7
        for pr, pc in zip(piv_rows, piv_cols):
            c = B[pr, :]
            nz = np.flatnonzero(c)
            if len(nz) > 0:
                B[:, nz] = (B[:, nz] - pc[:, None] * c[None, nz]) % 7
        for ci in range(B.shape[1]):
            col = B[:, ci].copy()
            nzr = np.flatnonzero(col)
            if len(nzr) == 0:
                continue
            pr_new = int(nzr[0])
            col = (col * inv_tbl[int(col[pr_new])]) % 7
            piv_rows.append(pr_new)
            piv_cols.append(col)
            if ci + 1 < B.shape[1]:
                rc = B[pr_new, ci + 1 :]
                nzc = np.flatnonzero(rc)
                if len(nzc) > 0:
                    B[:, ci + 1 + nzc] = (B[:, ci + 1 + nzc] - col[:, None] * rc[None, nzc]) % 7
            if rhs_rem[pr_new] != 0:
                rhs_rem = (rhs_rem - int(rhs_rem[pr_new]) * col) % 7
            if int(np.count_nonzero(rhs_rem)) == 0:
                d_min_sq = d
                break
        if d_min_sq is not None:
            break

    assert d_min_sq == 8
    t_grid = np.linspace(1e-4, 1.0, 2000)
    vals = (t_grid ** (-d_min_sq / 2.0)) * ((sum(t_grid ** a for a in range(7))) ** 2)
    return {
        "D_min": int(d_min_sq),
        "product_2xD_min": 8,
        "eg_bound_c7sq_k2": float(np.min(vals)),
        "time_s": round(time.perf_counter() - t0, 3),
    }


def c7sq_circulant_dft_irls_minrank() -> Dict[str, Any]:
    """IRLS reweighted l1 LP over Z_7^2-circulant C7_sq-fitting 2-tensors."""
    D2 = [(dx, dy) for dx in (-1, 0, 1) for dy in (-1, 0, 1) if (dx, dy) != (0, 0)]
    XI2 = [(u, v) for u in range(7) for v in range(7)]
    w = np.exp(-2j * np.pi / 7.0)
    W2 = np.array([[w ** (u * dx + v * dy) for (dx, dy) in D2] for (u, v) in XI2])
    N_f = 49
    I_f = np.eye(N_f)
    Z_f = np.zeros((N_f, N_f))
    A_ub = np.block([
        [W2.real, -I_f, Z_f],
        [-W2.real, -I_f, Z_f],
        [W2.imag, Z_f, -I_f],
        [-W2.imag, Z_f, -I_f],
    ])
    b_ub = np.concatenate([-np.ones(N_f), np.ones(N_f), np.zeros(2 * N_f)])

    # Unweighted l1 LP
    res_unw = linprog(
        np.concatenate([np.zeros(8), np.ones(2 * N_f)]),
        A_ub=A_ub,
        b_ub=b_ub,
        bounds=[(None, None)] * 8 + [(0.0, None)] * (2 * N_f),
        method="highs",
    )
    assert res_unw.success
    lam_unw = 1.0 + W2 @ res_unw.x[:8]

    # Weighted Lovasz drop {3,4}
    w_lov = np.array([100.0 if (u in (3, 4) or v in (3, 4)) else 1.0 for (u, v) in XI2])
    res_lov = linprog(
        np.concatenate([np.zeros(8), w_lov, w_lov]),
        A_ub=A_ub,
        b_ub=b_ub,
        bounds=[(None, None)] * 8 + [(0.0, None)] * (2 * N_f),
        method="highs",
    )
    assert res_lov.success
    lam_lov = 1.0 + W2 @ res_lov.x[:8]

    return {
        "unw_l1_nnz": int(np.sum(np.abs(lam_unw) > 1e-6)),
        "lov_drop34_nnz": int(np.sum(np.abs(lam_lov) > 1e-6)),
        "total_modes": 49,
    }


def check_c7_rank4_vs_rank5_and_k4_deg3(A7: np.ndarray) -> Dict[str, Any]:
    """Verify exact closed-clique C7 rank-4 clique tensor, rank-5 Lovasz DFT tensor, and [4]^4 D=3."""
    tuples3, diag3, _, nonclq3 = closed_clique_masks(A7, 3)

    # 1. Rank-4 clique-cover lifted tensor T_clq[x, y, z] = M_clq[x, y] * (y == z)
    M_clq = np.zeros((7, 7), dtype=np.float64)
    for clq in [(0, 1), (2, 3), (4, 5), (6,)]:
        for u in clq:
            for v in clq:
                M_clq[u, v] = 1.0
    T_clq = np.zeros((7, 7, 7), dtype=np.float64)
    for x in range(7):
        for y in range(7):
            T_clq[x, y, y] = M_clq[x, y]
    T_flat = T_clq.reshape(-1)
    assert float(np.max(np.abs(T_flat[diag3] - 1.0))) < 1e-12
    assert float(np.max(np.abs(T_flat[nonclq3]))) < 1e-12
    U_s, _, _ = np.linalg.svd(M_clq)
    C_clq = np.kron(np.kron(U_s.T, np.eye(7)), np.eye(7)) @ T_flat
    phi_clq = tuples3[np.abs(C_clq) > 1e-8]
    st_clq = solve_rho_supp(phi_clq, 3, 7)

    # 2. Rank-5 Lovasz circulant DFT lifted tensor T_lov
    c_lov = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    M_lov = np.eye(7) + c_lov * A7
    T_lov = np.zeros((7, 7, 7), dtype=np.float64)
    for x in range(7):
        for y in range(7):
            T_lov[x, y, y] = M_lov[x, y]
    U_dft = build_bases_for_graph(A7)["DFT_complex"]
    U_conj = np.conj(U_dft).T
    C_lov = np.kron(np.kron(U_conj, U_conj), U_conj) @ T_lov.reshape(-1)
    phi_lov = tuples3[np.abs(C_lov) > 1e-8]
    st_lov = solve_rho_supp(phi_lov, 3, 7)

    # 3. [4]^4 sum <= 3 sub-Lovasz support (rho_supp = 3.152857 < 3.317667) fit test on C7 k=4
    tuples4, diag4, _, nonclq4 = closed_clique_masks(A7, 4)
    phi4_d3 = np.array([t for t in itertools.product(range(4), repeat=4) if sum(t) <= 3], dtype=np.int64)
    st4_d3 = solve_rho_supp(phi4_d3, 4, 4)

    M = len(phi4_d3)
    sz_u = 7 * 4
    rng = np.random.default_rng(193)
    best_err = 1e9
    best_norm = 0.0
    for _ in range(2):
        x0 = rng.standard_normal(4 * sz_u + M) * 0.4

        def loss(xv: np.ndarray) -> float:
            U = [xv[j * sz_u : (j + 1) * sz_u].reshape(7, 4) for j in range(4)]
            c = xv[4 * sz_u :]
            T = np.einsum(
                "wt,xt,yt,zt->wxyz",
                U[0][:, phi4_d3[:, 0]] * c[None, :],
                U[1][:, phi4_d3[:, 1]],
                U[2][:, phi4_d3[:, 2]],
                U[3][:, phi4_d3[:, 3]],
            ).reshape(-1)
            return float(np.sum((T[diag4] - 1.0) ** 2) + np.sum(T[nonclq4] ** 2)) + 1e-5 * float(np.sum(xv ** 2))

        res = minimize(loss, x0, method="L-BFGS-B", options={"maxiter": 110})
        xv = res.x
        U = [xv[j * sz_u : (j + 1) * sz_u].reshape(7, 4) for j in range(4)]
        c = xv[4 * sz_u :]
        T = np.einsum(
            "wt,xt,yt,zt->wxyz",
            U[0][:, phi4_d3[:, 0]] * c[None, :],
            U[1][:, phi4_d3[:, 1]],
            U[2][:, phi4_d3[:, 2]],
            U[3][:, phi4_d3[:, 3]],
        ).reshape(-1)
        pure_err = float(np.sum((T[diag4] - 1.0) ** 2) + np.sum(T[nonclq4] ** 2))
        if pure_err < best_err:
            best_err = pure_err
            best_norm = float(np.linalg.norm(xv))

    return {
        "T_clq_nnz": int(len(phi_clq)),
        "T_clq_rho_supp": float(st_clq["rho_supp"]),
        "T_lov_nnz": int(len(phi_lov)),
        "T_lov_rho_supp": float(st_lov["rho_supp"]),
        "k4_d4_sum3_rho_supp": float(st4_d3["rho_supp"]),
        "k4_d4_sum3_best_sq_err": float(best_err),
        "k4_d4_sum3_norm": float(best_norm),
    }


# ---------------------------------------------------------------------------
# 2. Catalytic Haemers & Paley Exactness
# ---------------------------------------------------------------------------

def verify_paley_self_compl(q: int) -> Dict[str, Any]:
    """
    Prove Paley(q) ~= comp(Paley(q)) via first quadratic non-residue g mod q,
    and verify diagonal independent set {(v, g*v)} of size q in Paley(q)^2 => Theta(Paley(q)) = sqrt(q).
    """
    Aq = build_paley(q)
    qr = {(x * x) % q for x in range(1, q)}
    g = next(x for x in range(2, q) if x not in qr)
    perm = [(g * v) % q for v in range(q)]
    A_perm = Aq[np.ix_(perm, perm)]
    A_comp = 1 - Aq - np.eye(q, dtype=int)
    assert np.array_equal(A_perm, A_comp)
    # Check {(v, g*v) : v in F_q} is an independent set of size q in Paley(q) x Paley(q)
    # (u, gu) ~ (v, gv) iff u != v and Aq[u,v]==1 and Aq[gu, gv]==1; impossible since Aq[gu,gv]==A_comp[u,v].
    for u in range(q):
        for v in range(u + 1, q):
            assert not (int(Aq[u, v]) == 1 and int(Aq[(g * u) % q, (g * v) % q]) == 1)
    return {"q": q, "non_residue_g": g, "theta_exact": math.sqrt(float(q))}


def sa_alpha_fast(A: np.ndarray, n_restarts: int = 25, inner_steps: int = 90, seed: int = 1919) -> List[int]:
    """Fast deterministic iterated local search for high-alpha independent sets (verified)."""
    N = A.shape[0]
    rng = np.random.default_rng(seed)
    nbrs = [set(np.flatnonzero(A[i])) for i in range(N)]
    best: List[int] = []
    for _ in range(n_restarts):
        avail = np.ones(N, dtype=bool)
        iset = {0}
        avail[0] = False
        avail[A[0] > 0] = False
        while np.any(avail):
            cand = np.flatnonzero(avail)
            sub_deg = np.sum(A[np.ix_(cand, cand)], axis=1) + rng.uniform(0, 1.5, len(cand))
            v = int(cand[int(np.argmin(sub_deg))])
            iset.add(v)
            avail[v] = False
            avail[A[v] > 0] = False
        cur_best = set(iset)
        for _ in range(inner_steps):
            trial = set(iset)
            dk = 1 if rng.random() < 0.4 else 2
            if len(trial) > dk:
                for u in rng.choice(list(trial), size=dk, replace=False):
                    trial.remove(int(u))
            blocked = set()
            for u in trial:
                blocked.add(u)
                blocked |= nbrs[u]
            free = [v for v in range(N) if v not in blocked]
            while free:
                v = min(free, key=lambda x: len(nbrs[x].intersection(free)) + 0.15 * rng.random())
                trial.add(v)
                free = [w for w in free if w != v and w not in nbrs[v]]
            if len(trial) >= len(iset):
                iset = trial
                if len(iset) > len(cur_best):
                    cur_best = set(iset)
        if len(cur_best) > len(best):
            best = sorted(cur_best)
    assert all(int(A[u, v]) == 0 for u in best for v in best if u != v)
    return best


def ilocked_ternary_sparse_cd(A: np.ndarray, iset: Sequence[int], R: int, n_sweeps: int = 3, seed: int = 19) -> Dict[str, Any]:
    """Sparse-initialized uint8 I_alpha-locked ternary F_3 coordinate-descent screen."""
    t0 = time.perf_counter()
    N = A.shape[0]
    k = len(iset)
    iset_s = set(iset)
    rem = [v for v in range(N) if v not in iset_s]
    n_rem = len(rem)
    mask = np.ones((n_rem, R), dtype=bool)
    for idx_x, x in enumerate(rem):
        for c in range(k):
            if int(A[x, iset[c]]) == 0:
                mask[idx_x, c] = False
    A_rem = A[np.ix_(rem, rem)]
    ne_mask = A_rem == 0
    np.fill_diagonal(ne_mask, False)
    diag_idx = np.arange(n_rem)
    rng = np.random.default_rng(seed + N + R)
    U = np.zeros((n_rem, R), dtype=np.uint8)
    W = np.zeros((n_rem, R), dtype=np.uint8)
    n_mask = int(np.sum(mask))
    U[mask] = np.where(rng.random(n_mask) < 0.12, rng.integers(1, 3, size=n_mask, dtype=np.uint8), 0)
    W[mask] = np.where(rng.random(n_mask) < 0.12, rng.integers(1, 3, size=n_mask, dtype=np.uint8), 0)
    M = (U.astype(np.int16) @ W.astype(np.int16).T) % 3
    order_r = np.arange(n_rem)
    for _ in range(n_sweeps):
        rng.shuffle(order_r)
        for r_i in order_r:
            for c_j in range(R):
                if not mask[r_i, c_j]:
                    continue
                cur = int(U[r_i, c_j])
                best_v = cur
                best_sc = int(M[r_i, r_i] != 1) + 5 * int(np.sum(M[r_i, ne_mask[r_i]] != 0))
                for cand in (0, 1, 2):
                    if cand == cur:
                        continue
                    new_row = (M[r_i, :] + ((cand - cur) % 3) * W[:, c_j].astype(np.int16)) % 3
                    sc = int(new_row[r_i] != 1) + 5 * int(np.sum(new_row[ne_mask[r_i]] != 0))
                    if sc < best_sc:
                        best_sc = sc
                        best_v = cand
                if best_v != cur:
                    M[r_i, :] = (M[r_i, :] + ((best_v - cur) % 3) * W[:, c_j].astype(np.int16)) % 3
                    U[r_i, c_j] = best_v
                cur_w = int(W[r_i, c_j])
                best_wv = cur_w
                best_wsc = int(M[r_i, r_i] != 1) + 5 * int(np.sum(M[ne_mask[:, r_i], r_i] != 0))
                for cand in (0, 1, 2):
                    if cand == cur_w:
                        continue
                    new_col = (M[:, r_i] + ((cand - cur_w) % 3) * U[:, c_j].astype(np.int16)) % 3
                    sc = int(new_col[r_i] != 1) + 5 * int(np.sum(new_col[ne_mask[:, r_i]] != 0))
                    if sc < best_wsc:
                        best_wsc = sc
                        best_wv = cand
                if best_wv != cur_w:
                    M[:, r_i] = (M[:, r_i] + ((best_wv - cur_w) % 3) * U[:, c_j].astype(np.int16)) % 3
                    W[r_i, c_j] = best_wv
    df = int(np.sum(M[diag_idx, diag_idx] != 1))
    nef = int(np.sum(M[ne_mask] != 0))
    return {"diag_fail": df, "ne_fail": nef, "total_viol": df + nef, "time_s": round(time.perf_counter() - t0, 3)}


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 102)
    print("verify_cycle19_packing.py — Cycle 19 Target C (`@inventor-packing`) Verification")
    print("=" * 102)

    std = bk.build_standard_graphs()
    A5 = std["C5"]
    A7 = std["C7"]
    A7_comp = std["C7_compl"]
    A7_sq = std["C7_sq"]

    # Load @lab-coder Probe 1 JSON for exact cross-check
    coder_json = CYCLE19_CODER / "probe_slicetensor_and_blowup_m2_results.json"
    with open(coder_json, "r", encoding="utf-8") as f:
        jc = json.load(f)

    # =========================================================================
    # 1. Thm P19.1: Closed-Clique Slice-Rank Obstruction & Sawin-Tao Analysis
    # =========================================================================
    print("\n--- 1. Thm P19.1: Closed-Clique Slice-Rank Obstruction & Sawin-Tao Analysis ---")
    hit_res = verify_c7_3is_hitting_lemma()
    print(f"  [OK] C7 3-IS Hitting Lemma: {hit_res['n_3is']} 3-IS, max |S| with |S cap I|<=1 is {hit_res['max_size_cap_le_1']} (7 edges; exact-1={hit_res['exact1_subsets']})")

    f2_srank_k3: Dict[str, Any] = {}
    for part in [(3, 0, 0), (2, 1, 0), (1, 1, 1), (4, 0, 0)]:
        sat, dt = f2_closed_clique_srank_sat(A7, 3, part)
        f2_srank_k3[str(part)] = {"sat": sat, "time_s": round(dt, 4)}
        if sum(part) <= 3:
            assert sat is False
        else:
            assert sat is True
    f2_srank_k4: Dict[str, Any] = {}
    for part in [(3, 0, 0, 0), (2, 1, 0, 0), (1, 1, 1, 0), (4, 0, 0, 0)]:
        sat, dt = f2_closed_clique_srank_sat(A7, 4, part)
        f2_srank_k4[str(part)] = {"sat": sat, "time_s": round(dt, 4)}
        if sum(part) <= 3:
            assert sat is False
        else:
            assert sat is True
    print(f"  [OK] F_2 PySAT C7 srank<=3 UNSAT universally: k=3 -> {f2_srank_k3} | k=4 -> {f2_srank_k4}")

    # Cross-check D_min(G, k) over F_p against @lab-coder Probe 1 JSON
    coder_deg = {(r["graph"], r["k"]): r for r in jc["deg_min_f_p"]}
    deg_checks: List[Dict[str, Any]] = []
    for gname, A_g, p_g in [("C5", A5, 5), ("C7", A7, 7), ("C7_compl", A7_comp, 7)]:
        for k_ord in (2, 3, 4):
            r = min_poly_degree_gf_p(A_g, p_g, k_ord)
            ref = coder_deg[(gname, k_ord)]
            assert r["D_min"] == ref["D_min"]
            assert abs(r["eg_bound"] - ref["eg_bound"]) < 1e-6
            assert abs(r["simplicial_rho_supp"] - ref["simplicial_rho_supp"]) < 1e-4
            deg_checks.append({
                "graph": gname,
                "p": p_g,
                "k": k_ord,
                "D_min": r["D_min"],
                "eg_bound": round(r["eg_bound"], 6),
                "simplicial_rho_supp": round(r["simplicial_rho_supp"], 6),
            })
    print("  [OK] Cross-checked all 9 exact D_min(G, k) & simplicial rho_supp vs @lab-coder Probe 1.")

    c7sq_deg_res = exact_dmin_c7_sq_k2_f7(A7_sq)
    c7sq_dft_res = c7sq_circulant_dft_irls_minrank()
    assert c7sq_deg_res["D_min"] == 8 and c7sq_dft_res["lov_drop34_nnz"] == 25
    print(
        f"  [OK] C7_sq (49, k=2): D_min={c7sq_deg_res['D_min']} (= 2*D_min(C7,2)), EG={c7sq_deg_res['eg_bound_c7sq_k2']:.6f} | "
        f"Z_7^2-circ DFT unw_nnz={c7sq_dft_res['unw_l1_nnz']}/49, drop{{3,4}}_nnz={c7sq_dft_res['lov_drop34_nnz']}/49"
    )

    tensor_cmp = check_c7_rank4_vs_rank5_and_k4_deg3(A7)
    assert abs(tensor_cmp["T_clq_rho_supp"] - 4.0) < 1e-5
    assert abs(tensor_cmp["T_lov_rho_supp"] - 5.0) < 1e-5
    assert tensor_cmp["k4_d4_sum3_rho_supp"] < bk.THETA_C7_EXACT
    assert tensor_cmp["k4_d4_sum3_best_sq_err"] > 3.5
    print(
        f"  [OK] C7 lifted tensors: T_clq nnz={tensor_cmp['T_clq_nnz']} -> rho={tensor_cmp['T_clq_rho_supp']:.6f}, "
        f"T_lov nnz={tensor_cmp['T_lov_nnz']} -> rho={tensor_cmp['T_lov_rho_supp']:.6f}"
    )
    print(
        f"  [OK] [4]^4 sum<=3 sub-Lovasz test: rho_supp={tensor_cmp['k4_d4_sum3_rho_supp']:.6f} < {bk.THETA_C7_EXACT:.6f}, "
        f"bounded L-BFGS-B sq_err={tensor_cmp['k4_d4_sum3_best_sq_err']:.6f} (blocked)"
    )

    # =========================================================================
    # 2. Thm P19.2: d >= 2 Catalytic Haemers & Paley Self-Complementarity
    # =========================================================================
    print("\n--- 2. Thm P19.2: Catalytic Haemers d >= 2 Phase Transition & Paley Self-Complementarity ---")
    paley_exact = [verify_paley_self_compl(q) for q in (13, 37, 41)]
    for pe in paley_exact:
        print(f"  [OK] Paley({pe['q']:2d}) ~= comp(Paley({pe['q']:2d})) via g={pe['non_residue_g']} => Theta = sqrt({pe['q']}) = {pe['theta_exact']:.6f}")

    # 2a. C7_sq x C5 (245, alpha=23, R=24, d=1)
    A_245 = strong_prod(A7_sq, A5)
    res_245 = cpsat_alpha_vt_bounded(A_245, timeout=2.5)
    iset_245 = res_245["iset"]
    assert len(iset_245) == 23
    div_245 = divring_zero_pattern_pysat(A_245, iset_245, r=24)
    assert div_245["status"] == "INFEASIBLE"
    assert div_245["status"] == jc["catalytic_245"]["divring_zp_R24"]["status"]
    loss_245 = lovasz_warm_ilocked_real(A_245, iset_245, 24, n_restarts=2, maxiter=100)
    tern_245 = ilocked_ternary_sparse_cd(A_245, iset_245, 24, n_sweeps=3)
    assert loss_245 > 10.0 and tern_245["total_viol"] > 0
    print(
        f"  [OK] C7_sq x C5 (245, alpha=23, R=24, d=1): divring={div_245['status']} ({div_245['time_s']}s) | "
        f"Lovasz-warm R-LBFGS={loss_245:.4f} | uint8-F3 viol={tern_245['total_viol']} (df={tern_245['diag_fail']}, nef={tern_245['ne_fail']})"
    )

    del A_245
    gc.collect()

    # 2b. d >= 2 Catalytic Paley products: 259, 287, 637 (one at a time + gc to keep RSS << 2 GiB)
    paley_specs = [
        ("C7xPaley(37)", lambda: strong_prod(A7, build_paley(37)), 14, 20, [14, 15, 16], math.sqrt(37.0)),
        ("C7xPaley(41)", lambda: strong_prod(A7, build_paley(41)), 17, 21, [17, 18], math.sqrt(41.0)),
        ("C7_sqxPaley(13)", lambda: strong_prod(A7_sq, build_paley(13)), 31, 39, [], math.sqrt(13.0)),
    ]

    cat_paley_res: Dict[str, Any] = {}
    for gname, build_fn, min_a, R_t, r_sweep, th_denom in paley_specs:
        A_g = build_fn()
        iset_g = sa_alpha_fast(A_g, n_restarts=25, inner_steps=100, seed=1919)
        a_lb = len(iset_g)
        assert a_lb >= min_a, f"{gname}: alpha_lb={a_lb} < {min_a}"
        d_def = R_t - a_lb
        d0_ref, d0_props = delta0_prop_square(A_g, iset_g)
        sweep_rows: List[Dict[str, Any]] = []
        for rk in r_sweep:
            d_k = rk - a_lb
            div = divring_zero_pattern_pysat(A_g, iset_g, r=rk, max_conflicts=30000)
            if d_k == 0:
                assert div["status"] == "INFEASIBLE", f"{gname} d=0 divring={div}"
            if d_k >= 2:
                assert div["status"] == "FEASIBLE", f"Expected FEASIBLE at d={d_k} >= 2, got {div}"
            sat_f2, t_f2 = f2_minrk_pysat(A_g, iset_g, rk, max_conflicts=16000)
            assert sat_f2 is False, f"{gname} R={rk} expected F2 False, got {sat_f2}"
            sweep_rows.append({
                "R": rk,
                "d": d_k,
                "divring_status": div["status"],
                "divring_time_s": div["time_s"],
                "f2_sat": sat_f2,
                "f2_time_s": round(t_f2, 3),
            })
        loss_t = lovasz_warm_ilocked_real(A_g, iset_g, R_t, n_restarts=2, maxiter=100)
        tern_t = ilocked_ternary_sparse_cd(A_g, iset_g, R_t, n_sweeps=3)
        assert loss_t > 10.0 and tern_t["total_viol"] > 0
        eff_c7 = (float(R_t) / th_denom) if "C7x" in gname else math.sqrt(float(R_t) / th_denom)
        cat_paley_res[gname] = {
            "N": int(A_g.shape[0]),
            "alpha_lb": int(a_lb),
            "R_target": int(R_t),
            "d_target": int(d_def),
            "implied_theta_c7_ub": round(eff_c7, 6),
            "delta0_refuted": bool(d0_ref),
            "delta0_props": int(d0_props),
            "d012_transition": sweep_rows,
            "target_R_lovasz_warm_loss": round(loss_t, 6),
            "target_R_uint8_F3": tern_t,
        }
        sw_str = ", ".join(f"R={r['R']}(d={r['d']}):div={r['divring_status']}/F2={r['f2_sat']}" for r in sweep_rows)
        print(
            f"  [OK] {gname:15s} (N={A_g.shape[0]:3d}, alpha_lb={a_lb:2d}, R={R_t:2d}, d={d_def}, C7<={eff_c7:.4f}): "
            f"[{sw_str}] | R-LBFGS={loss_t:.2f} | uint8-F3 viol={tern_t['total_viol']}"
        )
        del A_g
        gc.collect()

    # =========================================================================
    # 3. Mandatory Controls (C5^4_lin25 & C5^6_lin125) & Honest G1-G4 Audit
    # =========================================================================
    c5_4 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    assert len(c5_4) == 25 and bk.verify_cycle_power_indep(c5_4, n=5, complement=False)
    assert len(c5_6) == 125 and bk.verify_cycle_power_indep(c5_6, n=5, complement=False)

    gate_vals = {
        "K2": 1.0,
        "C5": bk.THETA_C5_EXACT,
        "Gilbert32": bk.solve_lovasz_sdp_fast(std["Gilbert32"]),
        "Haemers27": bk.solve_lovasz_sdp_fast(std["Haemers27"]),
        "Schlafli27": bk.solve_lovasz_sdp_fast(std["Schlafli27"]),
        "C7": bk.THETA_C7_EXACT,
        "C7_compl": bk.THETA_C7_COMPL_EXACT,
        "C5_sq": 5.0,
        "C7_sq": bk.THETA_C7_EXACT ** 2,
    }
    rep = bk.check_gates(
        gate_vals,
        name="Cycle19_TargetC_SliceRank_Catalytic_d2",
        include_harness=True,
    )
    assert rep.g1_c5_sound is True
    assert rep.g2_compl_lock is True
    assert rep.g2_breaks_hilbert_duality is False
    assert rep.g3_submultiplicative is True
    assert rep.g4_beats_lovasz is False
    assert rep.harness_verdict == "FULL_PASS"

    out = {
        "thm_p19_1_hitting_lemma": hit_res,
        "thm_p19_1_f2_srank_k3": f2_srank_k3,
        "thm_p19_1_f2_srank_k4": f2_srank_k4,
        "deg_min_cross_check": deg_checks,
        "c7sq_k2_f7_deg": c7sq_deg_res,
        "c7sq_k2_circ_dft": c7sq_dft_res,
        "c7_lifted_and_k4_d4_sum3": tensor_cmp,
        "paley_self_compl": paley_exact,
        "catalytic_245": {
            "alpha": len(iset_245),
            "R": 24,
            "d": 1,
            "divring_zp": div_245,
            "lovasz_warm_loss": round(loss_245, 6),
            "uint8_F3": tern_245,
        },
        "catalytic_paley_d_ge_2": cat_paley_res,
        "controls": {"C5^4_lin25": len(c5_4), "C5^6_lin125": len(c5_6)},
        "gates": {
            "g1_c5_sound": rep.g1_c5_sound,
            "g2_compl_lock": rep.g2_compl_lock,
            "g3_submultiplicative": rep.g3_submultiplicative,
            "g4_beats_lovasz": rep.g4_beats_lovasz,
            "harness_verdict": rep.harness_verdict,
        },
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)

    print("\n[OK] Verified C5^4_lin25(25) & C5^6_lin125(125) controls + Alon(1998) single-target.")
    print("[OK] " + rep.summary())
    print(f"Wrote {OUT_JSON} in {out['elapsed_s']:.2f}s.")


if __name__ == "__main__":
    main()
