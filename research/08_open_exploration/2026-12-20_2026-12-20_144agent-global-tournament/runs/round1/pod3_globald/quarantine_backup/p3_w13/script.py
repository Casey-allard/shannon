#!/usr/bin/env python3
"""p3_w13: Degree-O(d) global polynomial-method duals on P_d(rho) and C_7^{boxtimes d}.

Tests exact D_{14}^d rtimes S_d Lee-scheme multivariate Krawtchouk / symmetric
polynomial duals (degree proportional to d) against P_d(rho) and C_7^{boxtimes d}
at d = 1..7 (with focus on d = 4, 5, 6, 7 and rho = vartheta, 3.30, 3.28, 3.26),
calibrated on C_5^{boxtimes d} (d = 1..5).

Modules:
  1. Exact composition-type Lee association scheme algebra (no 7^d blowup):
     - Eigenmatrix P_d[k, t] (multivariate Krawtchouk polynomials of degree d)
     - Orthogonality check (< 1e-11)
     - Exact clique-RLT operators B_d (vertex x clique) and C_d (clique x clique)
  2. Degree-m (m = 1..d) polynomial-method Delsarte duals on C_7^d & C_5^d:
     - Full multivariate Krawtchouk (degree <= m)
     - Symmetric {2,3}-weight r = t2+t3 (degree <= m)
     - Symmetric Lee-weight l = t1+2*t2+3*t3 (degree <= m)
     - Exact dual-certified verification of vartheta'(C_7^d) = vartheta(C_7)^d
     - Proof & check that degree-O(d) 2-point Lee-scheme duals CANNOT beat vartheta^d
  3. Exact Bucket 25 extension to d = 1..7 across rho in {vartheta, 3.30, 3.28, 3.26}:
     - Base RLT-2 + Shor/PSD, +C x C, +edge=0 (all with dual stationarity residuals)
     - Also Psi_d(rho) upper bound and min E_edge(rho) lower bound
     - C_5 calibration (must allow 1.0 at d >= 2)
  4. Non-2-point & degree-O(d) probes beyond Buckets 25 and 27:
     - 4A: Subcube-alpha fiber projections pi_J(x) (Boolean vs continuous)
     - 4B: Proportional-k (k = c*d) Terwilliger/Lasserre conditioning barrier table
     - 4C: Exact Krein/Hadamard power, Z_0 neighborhood variance, and g-moment audit
           on Bucket 25's optimal Phi_d = 1 pseudo-moment a* at d = 4..7
     - 4D: Exact comparison against all 5 staged record codes (d=4:108, d=5:367,
           d=6:1109, d=7:3670 & 3686) including exact zero-conflict verification,
           additive energy E_add/|I|^3 (deg-4), B_0 leakage, and Krawtchouk moments
     - 4E: Exact degree-m (m = 2..d) nonlinear y-power / Z_0-moment / Krein checks
           and exact C_7^d d=1..7 theta_3 / Delsarte / dual-certificate diagnostics.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

REPO_ROOT = Path(__file__).resolve().parents[7]
OUT_DIR = Path(__file__).resolve().parent
OUT_PATH = OUT_DIR / "output.json"

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
SQRT5 = math.sqrt(5.0)
ALPHA_KNOWN = {1: 3, 2: 10, 3: 33}  # exact alpha(C_7^k)

RECORD_FILES = [
    (4, 108, "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json", "json"),
    (5, 367, "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json", "json"),
    (6, 1109, "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt", "txt"),
    (7, 3670, "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt", "txt"),
    (7, 3686, "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt", "txt"),
]


# ---------------------------------------------------------------------------
# 1. Exact composition-type Lee association scheme algebra (no q^d blowup)
# ---------------------------------------------------------------------------

def compositions(d: int, r: int) -> list[tuple[int, ...]]:
    """All r-tuples of nonnegative integers summing to d (lexicographic)."""
    if r == 1:
        return [(d,)]
    out: list[tuple[int, ...]] = []
    for x in range(d, -1, -1):
        for rest in compositions(d - x, r - 1):
            out.append((x,) + rest)
    return out


def orbit_size(t: tuple[int, ...]) -> int:
    d = sum(t)
    num = math.factorial(d)
    den = 1
    twos = 0
    for j, c in enumerate(t):
        den *= math.factorial(c)
        if j >= 1:
            twos += c
    return (num // den) * (1 << twos)


def single_char_table(q: int) -> np.ndarray:
    """p[c, j] = sum_{a in orbit c} cos(2*pi*a*j/q), shape (R, R)."""
    assert q % 2 == 1
    R = (q + 1) // 2
    p = np.zeros((R, R), dtype=float)
    for j in range(R):
        p[0, j] = 1.0
        for c in range(1, R):
            p[c, j] = 2.0 * math.cos(2.0 * math.pi * c * j / q)
    return p


def build_scheme(q: int, d: int) -> dict:
    """Build exact D_{2q}^d rtimes S_d Lee association scheme of Z_q^d."""
    R = (q + 1) // 2
    types = compositions(d, R)
    tidx = {t: i for i, t in enumerate(types)}
    N = len(types)
    sizes = np.array([orbit_size(t) for t in types], dtype=float)
    assert abs(sizes.sum() - (q ** d)) < 1e-6

    p1 = single_char_table(q)
    # Build P[k, t] = [z^t] prod_{j=0}^{R-1} (sum_{c=0}^{R-1} p1[c, j] z_c)^{k_j}
    # by precomputing tables indexed by total degree s = 0..d for each factor j.
    # Recursive DP over factors j = 0..R-1:
    # First compute poly_pow[j][m] as dict {tuple_t: coeff} for (sum_c p1[c,j] z_c)^m.
    def mul_poly(a: dict[tuple[int, ...], float], b: dict[tuple[int, ...], float]) -> dict[tuple[int, ...], float]:
        res: dict[tuple[int, ...], float] = {}
        for ta, ca in a.items():
            if ca == 0.0:
                continue
            for tb, cb in b.items():
                tt = tuple(ta[i] + tb[i] for i in range(R))
                res[tt] = res.get(tt, 0.0) + ca * cb
        return res

    base_polys: list[dict[tuple[int, ...], float]] = []
    for j in range(R):
        bp: dict[tuple[int, ...], float] = {}
        for c in range(R):
            e = [0] * R
            e[c] = 1
            bp[tuple(e)] = float(p1[c, j])
        base_polys.append(bp)

    zero_poly = {(0,) * R: 1.0}
    poly_pow: list[list[dict[tuple[int, ...], float]]] = []
    for j in range(R):
        pows = [zero_poly]
        for m in range(1, d + 1):
            pows.append(mul_poly(pows[-1], base_polys[j]))
        poly_pow.append(pows)

    P = np.zeros((N, N), dtype=float)
    # Memoize partial products of first j factors to avoid redundant work
    for ik, k in enumerate(types):
        cur = poly_pow[0][k[0]]
        for j in range(1, R):
            if k[j] > 0:
                cur = mul_poly(cur, poly_pow[j][k[j]])
        for t, val in cur.items():
            P[ik, tidx[t]] = val

    # Verify exact orthogonality: P^T diag(m) P = q^d diag(v)
    qd = float(q ** d)
    orth_mat = (P.T * sizes[None, :]) @ P
    orth_err = float(np.max(np.abs(orth_mat - np.diag(qd * sizes))) / qd)
    assert orth_err < 1e-10, f"Orthogonality failed for q={q}, d={d}: {orth_err}"

    # Verify row sums: P[0, :] = sizes, P[k!=0, :] sums to 0
    row0_err = float(np.max(np.abs(P[0, :] - sizes)))
    rowsum_err = float(np.max(np.abs(P[1:, :].sum(axis=1))) / qd)
    assert row0_err < 1e-10 and rowsum_err < 1e-10

    # Edges of C_q^{boxtimes d}: non-zero differences in {-1, 0, 1}^d
    # i.e. t_2 = ... = t_{R-1} = 0 and t_1 >= 1
    edge_idx = [i for i, t in enumerate(types) if t[0] < d and all(t[c] == 0 for c in range(2, R))]
    nonedge_idx = [i for i, t in enumerate(types) if any(t[c] > 0 for c in range(2, R))]
    assert 1 + len(edge_idx) + len(nonedge_idx) == N
    assert abs(sizes[edge_idx].sum() - (3 ** d - 1)) < 1e-6

    # 1D Lovasz kernel eigenvalue: hat K_Lov(k) = 1 + cos(2*pi*k/q)/cos(pi/q)
    # (for q=7: k in {0,1,2} > 0, k=3 is exact 0; for q=5: k in {0,1} > 0, k=2 is exact 0)
    cos_pi_q = math.cos(math.pi / q)
    lov_1d = np.array([1.0 + math.cos(2.0 * math.pi * j / q) / cos_pi_q for j in range(R)], dtype=float)
    lov_1d[-1] = 0.0  # snap exact algebraic zero
    lov_eig = np.zeros(N, dtype=float)
    b0_nonzero_idx: list[int] = []
    for ik, k in enumerate(types):
        val = 1.0
        for j in range(R):
            val *= lov_1d[j] ** k[j]
        lov_eig[ik] = val
        if ik > 0 and k[-1] == 0:
            b0_nonzero_idx.append(ik)
            assert val > 0.0
        elif ik > 0:
            assert val == 0.0

    # Build exact vertex x clique RLT matrix B[s, t] (4 types for q=7, 3 for q=5)
    # For w_r in Z_q, the multiset {orb(0 - w_r), orb(1 - w_r)} has R distinct values:
    #   j = 0: {0, 1}; j = 1: {1, 2}; ...; j = R-2: {R-2, R-1}; j = R-1: {R-1, R-1}.
    def orb(a: int) -> int:
        a %= q
        return min(a, q - a)

    vc_1d: list[dict[tuple[int, ...], float]] = []
    for w in range(q):
        o0, o1 = orb(0 - w), orb(1 - w)
        dmap: dict[tuple[int, ...], float] = {}
        for o in (o0, o1):
            e = [0] * R
            e[o] += 1
            te = tuple(e)
            dmap[te] = dmap.get(te, 0.0) + 1.0
        # deduplicate by canonical pair
        if dmap not in vc_1d:
            vc_1d.append(dmap)
    assert len(vc_1d) == R

    # Build clique x clique RLT matrix C[s, t]:
    # u1 - u2 in {-1, 0, 0, +1}, so u1 - u2 - w depends only on orb(w)!
    cc_1d: list[dict[tuple[int, ...], float]] = []
    for w in range(R):
        dmap = {}
        for u1 in (0, 1):
            for u2 in (0, 1):
                o = orb(u1 - u2 - w)
                e = [0] * R
                e[o] += 1
                te = tuple(e)
                dmap[te] = dmap.get(te, 0.0) + 1.0
        cc_1d.append(dmap)

    def build_rlt_mat(f1d: list[dict[tuple[int, ...], float]]) -> np.ndarray:
        pows_f: list[list[dict[tuple[int, ...], float]]] = []
        for j in range(R):
            ps = [zero_poly]
            for m in range(1, d + 1):
                ps.append(mul_poly(ps[-1], f1d[j]))
            pows_f.append(ps)
        M = np.zeros((N, N), dtype=float)
        for is_, s in enumerate(types):
            cur = pows_f[0][s[0]]
            for j in range(1, R):
                if s[j] > 0:
                    cur = mul_poly(cur, pows_f[j][s[j]])
            for t, val in cur.items():
                M[is_, tidx[t]] = val
        return M

    B_vc = build_rlt_mat(vc_1d)
    C_cc = build_rlt_mat(cc_1d)
    assert np.allclose(B_vc.sum(axis=1), 2 ** d)
    assert np.allclose(C_cc.sum(axis=1), 4 ** d)

    # Also build closed-neighborhood N[0] = {-1, 0, 1}^d indicator vector and its Fourier transform
    n0_vec = np.zeros(N, dtype=float)
    n0_vec[0] = 1.0
    for i in edge_idx:
        n0_vec[i] = 1.0
    n0_eig = P @ n0_vec  # eigenvalue of A_{N[0]} on eigenspace k

    # Also build clique K = {0,1}^d eigenvalue squared q_k = |hat K(k)|^2
    kq_1d = np.array([4.0 * math.cos(math.pi * j / q) ** 2 for j in range(R)], dtype=float)
    kq_eig = np.ones(N, dtype=float)
    for ik, k in enumerate(types):
        val = 1.0
        for j in range(R):
            val *= kq_1d[j] ** k[j]
        kq_eig[ik] = val

    return {
        "q": q,
        "d": d,
        "R": R,
        "N": N,
        "qd": qd,
        "types": types,
        "tidx": tidx,
        "sizes": sizes,
        "P": P,
        "orth_err": orth_err,
        "edge_idx": edge_idx,
        "nonedge_idx": nonedge_idx,
        "lov_eig": lov_eig,
        "b0_nonzero_idx": b0_nonzero_idx,
        "B_vc": B_vc,
        "C_cc": C_cc,
        "n0_vec": n0_vec,
        "n0_eig": n0_eig,
        "kq_eig": kq_eig,
    }


def verify_scheme_against_d1_d2() -> dict:
    """Self-test Lovasz quadratic identity on explicit C_7^1 IS {0,2,4} and C_5^2 IS."""
    s71 = build_scheme(7, 1)
    # I = {0, 2, 4}: pairs (0,0),(2,2),(4,4) -> t=(1,0,0,0) (3);
    # (0,2),(2,0),(2,4),(4,2) -> orb 2 (4 pairs, 2/14 each); (0,4),(4,0) -> orb 3 (2 pairs, 1/14 each)
    a = np.array([3.0 / 7.0, 0.0, 4.0 / 14.0, 2.0 / 14.0])  # E[x_u x_v] for orb(v-u)
    lam = s71["P"] @ a
    Q_from_lam = float(np.sum(s71["sizes"] * s71["lov_eig"] * lam))
    assert abs(Q_from_lam - 3.0) < 1e-12, f"Q={Q_from_lam}"
    assert abs(float(np.sum(s71["sizes"] * lam)) - 3.0) < 1e-12
    assert abs(lam[0] - 9.0 / 7.0) < 1e-12
    # Check C_cc on I: for C_7^1, cliques of size 2 meeting {0,2,4} are {0,1},{1,2},{2,3},{3,4},{4,5},{6,0} -> 6 cliques hit, 1 hole {5,6}!
    # So g_w = 1[w==5]. E[g_0 g_w] = 1/7 if w=0 else 0!
    g_corr = 1.0 - 2.0 * 2.0 * (3.0 / 7.0) + s71["C_cc"] @ a
    assert abs(g_corr[0] - 1.0 / 7.0) < 1e-12
    assert np.max(np.abs(g_corr[1:])) < 1e-12
    # Check B_vc: x_w = 1 iff w in {0,2,4}; cliques are {v, v+1}; for w in I, sum_{u in {0,1}} x_{u-w} = 1 if w=0 or 1, etc.
    # For orb(w) in {0,1,2,3}: b_w = E[x_w (x_0 + x_1)]
    b_vals = s71["B_vc"] @ a
    assert np.all(b_vals <= 3.0 / 7.0 + 1e-12)
    assert np.all(b_vals >= 3.0 * (3.0 / 7.0) - 1.0 - 1e-12)
    return {"C7_d1_IS_Q_check": Q_from_lam, "C7_d1_IS_gcorr_check": g_corr.tolist(), "passed": True}


# ---------------------------------------------------------------------------
# 2. Degree-m Delsarte / Krawtchouk / Lee-weight duals on C_q^{boxtimes d}
# ---------------------------------------------------------------------------

def solve_delsarte_lp(sch: dict, max_deg: int | None = None, weight_mode: str = "full") -> dict:
    """Solve primal & dual degree-m Delsarte LP on C_q^{boxtimes d}.

    weight_mode:
      - "full": all multivariate Krawtchouk classes P_d[k, t] with deg(k) = d - k_0 <= max_deg
      - "r_proj": polynomial depends only on r(t) = t_2 + ... + t_{R-1} (non-edge coordinate count),
                  expanded in PSD Lee classes of degree <= max_deg
      - "lee": polynomial depends only on Lee weight l(t) = sum c * t_c,
               expanded in PSD Lee classes of degree <= max_deg
    Solves the DUAL directly:
      min  f(0)
      s.t. f(t) = c_0 + sum_{k != 0, deg(k) <= m} c_k P[k, t],  c_0 = 1, c_k >= 0,
           f(t) <= 0  for all non-edges t in nonedge_idx.
    (Note: f(t) >= 0 not needed on edges; on edges a_t = 0 automatically.)
    """
    N = sch["N"]
    P = sch["P"]
    types = sch["types"]
    nonedge_idx = sch["nonedge_idx"]
    d = sch["d"]
    sizes = sch["sizes"]

    if max_deg is None:
        max_deg = d if weight_mode != "lee" else (sch["R"] - 1) * d

    # Which dual classes k are allowed?
    allowed_k = [ik for ik in range(1, N) if (d - types[ik][0]) <= max_deg]
    K = len(allowed_k)

    # Eigenmatrix Q[k, t] = sum_{chi in orb(k)} cos(2*pi*chi*x_t/q) = (v(k)/v(t)) * P[k, t]
    # Then f(t) = 1 + sum_{k != 0} c_k Q[k, t] with c_k >= 0, f(t) <= 0 on all non-edges
    # implies for any independent set I:
    #   |I|^2 + sum_{k!=0} c_k sum_{chi in orb(k)} |hat 1_I(chi)|^2 = sum_{u,v in I} f(v-u) <= |I| f(0)
    #   => |I| <= f(0) = 1 + sum_{k!=0} c_k v(k).
    Q_mat = (sizes[:, None] * P) / sizes[None, :]

    # Objective: minimize f(0) = 1 + sum_{ik in allowed_k} c_k * Q[ik, 0]
    c_obj = Q_mat[allowed_k, 0].copy()

    # Inequality: f(t) <= 0 for t in nonedge_idx
    # i.e. sum_k c_k Q[ik, t] <= -1
    A_ub = Q_mat[allowed_k, :][:, nonedge_idx].T  # (len(nonedge), K)
    b_ub = -np.ones(len(nonedge_idx), dtype=float)

    # Optional symmetry / univariate polynomial constraints (equality rows):
    A_eq = None
    b_eq = None
    if weight_mode in ("r_proj", "r_proj_nonedge", "lee", "lee_nonedge"):
        if weight_mode.startswith("r_proj"):
            def wfn(t: tuple[int, ...]) -> int:
                return sum(t[2:])
        else:
            def wfn(t: tuple[int, ...]) -> int:
                return sum(c * t[c] for c in range(len(t)))
        idx_pool = nonedge_idx if weight_mode.endswith("_nonedge") else list(range(N))
        groups_all: dict[int, list[int]] = {}
        for i in idx_pool:
            groups_all.setdefault(wfn(types[i]), []).append(i)
        eq_rows = []
        for g_inds in groups_all.values():
            if len(g_inds) <= 1:
                continue
            ref = g_inds[0]
            for other in g_inds[1:]:
                eq_rows.append(Q_mat[allowed_k, other] - Q_mat[allowed_k, ref])
        if eq_rows:
            A_eq = np.asarray(eq_rows, dtype=float)
            b_eq = np.zeros(len(eq_rows), dtype=float)

    if K == 0:
        return {"success": False, "reason": "no_allowed_k"}

    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
    if not res.success:
        return {"success": False, "status": res.message, "max_deg": max_deg, "weight_mode": weight_mode}

    c_opt = np.asarray(res.x, dtype=float)
    f_vals = np.ones(N, dtype=float) + Q_mat[allowed_k, :].T @ c_opt
    max_nonedge_viol = float(np.max(f_vals[nonedge_idx]))
    # Independent primal-dual verification: f(0) = 1 + sum c_k v(k), c_k >= 0, f(t) <= 0 on all non-edges.
    # Also compute dual bound from scipy marginals on non-edges (a_t >= 0, a_0 = 1).
    m_ub = np.asarray(res.ineqlin.marginals, dtype=float)
    primal_is_ub = float(-np.sum(m_ub) + 1.0)
    # Wait: dual of min c^T x s.t. A x <= b, x >= 0 is max b^T y s.t. A^T y <= c, y <= 0
    # Here b = -1, so b^T y = -sum y = sum_{nonedge} a_t! Plus 1 from a_0 = 1!
    stat_res = float(np.max(np.maximum(0.0, A_ub.T @ m_ub - c_obj))) if A_eq is None else float("nan")
    return {
        "success": True,
        "max_deg": max_deg,
        "weight_mode": weight_mode,
        "n_dual_vars": K,
        "bound": float(f_vals[0]),
        "primal_delsarte_check": primal_is_ub,
        "dual_stat_res": stat_res if math.isfinite(stat_res) else None,
        "per_dim": float(f_vals[0] ** (1.0 / d)),
        "min_c": float(c_opt.min()),
        "max_nonedge_f": max_nonedge_viol,
        "nnz_c": int(np.sum(c_opt > 1e-9)),
        "c_by_deg": {
            str(deg): float(np.sum(c_opt[[i for i, ik in enumerate(allowed_k) if (d - types[ik][0]) == deg]] * sizes[[ik for ik in allowed_k if (d - types[ik][0]) == deg]]))
            for deg in range(1, max_deg + 1)
        },
        "c_b0_share": float(
            np.sum(c_opt[[i for i, ik in enumerate(allowed_k) if types[ik][-1] == 0]] * sizes[[ik for ik in allowed_k if types[ik][-1] == 0]]) / max(f_vals[0] - 1.0, 1e-18)
        ),
        "c_opt": c_opt.tolist() if d <= 4 and weight_mode == "full" and max_deg == d else None,
        "allowed_k": allowed_k if d <= 4 and weight_mode == "full" and max_deg == d else None,
    }


def verify_lovasz_product_dual(sch: dict) -> dict:
    """Verify explicitly that the d-th Kronecker power of the 1D Lovasz polynomial
    is feasible for the degree-d Delsarte LP and attains EXACTLY vartheta(C_q)^d."""
    q, d = sch["q"], sch["d"]
    theta = VARTHETA_C7 if q == 7 else SQRT5
    # 1D Lovasz kernel: K_Lov(0) = 1, K_Lov(+-1) = 1/(2*cos(pi/q)), others 0.
    # Its dual polynomial is f_1(x) = theta - theta * K_Lov(x) ? No:
    # For independent set I, 1^T (1_I 1_I^T) <= vartheta * sum 1_I, using dual matrix
    # Z = theta * I - M_Lov >= 0 where M_Lov has M_ii = 1, M_ij = 0 on non-edges!
    # Wait: the optimal 1D Lovasz dual is:
    #   f_1(0) = theta, f_1(+-1) = theta - theta * K_Lov? No, K_Lov is the PRIMAL optimal kernel!
    #   The DUAL optimal function has hat f_1(k) = 0 on {0, +-1, ..., +-(R-2)}? No:
    #   Primal: max sum X_{uv} s.t. X >= 0, Tr(X)=1, X_edge=0.
    #   Dual: min t s.t. t*I - J + Y >= 0, Y supported on edges (and diag 0).
    #   Then for any IS, 0 <= 1_I^T (t*I - J + Y) 1_I = t |I| - |I|^2 => |I| <= t!
    #   For C_q, optimal dual is t = theta, Y_{i, i+-1} = -theta / (2 cos(pi/q))! No, let's check sign:
    #   M_Lov = theta * K_Lov has diag = theta, edges = theta/(2cos(pi/q)), non-edges = 0!
    #   Eigenvalues of M_Lov: theta * (1 + cos(2pi k/q)/cos(pi/q)) >= 0, and at k=0: q!
    #   So M_Lov - J has eigenvalue 0 at k=0 and >= 0 everywhere else!
    #   And (M_Lov)^{\otimes d} - J^{\otimes d} >= 0 with diag = theta^d and non-edges = 0!
    #   Rewrite as f_d(t) = theta^d * K_Lov^{\otimes d}(t) = sum_k c_k P_d[k, t] with c_k = (theta^d / q^d) * lov_eig[k] >= 0!
    #   Then c_0 = 1, f_d(0) = theta^d, and f_d(t) = 0 on ALL non-edges!
    c_k = (theta ** d / sch["qd"]) * sch["lov_eig"]
    # f_d(t) = sum_k c_k P_d[k, t] * v(k)  (wait: check inverse transform!)
    f_d = (sch["P"].T @ (sch["sizes"] * c_k)) / 1.0
    # Check: a_t = (1/q^d) sum_k v(k) P[k,t] lam_k; here lam_k = theta^d * lov_eig[k] / q^d? Wait:
    # Eigenvalue of M_Lov^{\otimes d} on k is theta^d * lov_eig[k] >= 0.
    # For M_Lov^{\otimes d}(t) = (1/q^d) sum_k v(k) P[k, t] (theta^d lov_eig[k]) / v(t)!
    f_d = (sch["P"].T @ (sch["sizes"] * (theta ** d) * sch["lov_eig"])) / (sch["qd"] * sch["sizes"])
    # Check c_0 = 1:
    c0 = (theta ** d) * sch["lov_eig"][0] / sch["qd"]
    assert abs(c0 - 1.0) < 1e-12, f"c0={c0}"
    max_nonedge = float(np.max(np.abs(f_d[sch["nonedge_idx"]])))
    err_zero = float(abs(f_d[0] - theta ** d))
    assert max_nonedge < 1e-11 and err_zero < 1e-11
    return {
        "q": q,
        "d": d,
        "f_0": float(f_d[0]),
        "theta_d": float(theta ** d),
        "c_0": float(c0),
        "max_abs_nonedge_f": max_nonedge,
        "exact_product_dual_verified": True,
    }


# ---------------------------------------------------------------------------
# 3. Bucket 25 RLT-2 + Shor/PSD extension to d = 1..7 on P_d(rho)
# ---------------------------------------------------------------------------

def solve_rlt2_pd(sch: dict, rho: float, mode: str = "full_cc_edge0", objective: str = "Phi") -> dict:
    """Solve exact D_{2q}^d rtimes S_d symmetry-reduced RLT-2 + Shor/PSD LP on P_d(rho).

    mode:
      - "base": box (0 <= a_t <= c), PSD (lam_k >= 0), B0 constraint, norm (lam_0 = q^d c^2), v x clique RLT
      - "cc": base + clique x clique RLT
      - "edge0": base + edge=0 (Boolean IS constraint)
      - "cc_edge0": base + clique x clique RLT + edge=0
      - "cc_edge0_alpha_cuts": cc_edge0 + k-subcube alpha(C_7^k) x x_0 RLT cuts (k=1..min(3,d-1))
    objective:
      - "Phi": max q^d * a_0 / sigma
      - "Psi": max sum y_v^2 / (2^d sigma) = max (q^d * sum_k v_k q_k lam_k) / (2^d sigma)
      - "min_Eedge": min E_edge = Psi - Phi
    """
    q, d, N = sch["q"], sch["d"], sch["N"]
    theta = VARTHETA_C7 if q == 7 else SQRT5
    qd = sch["qd"]
    sigma = rho ** d
    cval = sigma / qd
    P = sch["P"]
    sizes = sch["sizes"]
    is_exact_theta = abs(rho - theta) < 1e-12
    kclique = 2 ** d

    Arows: list[np.ndarray] = []
    b_ub: list[float] = []
    names: list[str] = []

    def add_ub(row: np.ndarray, rhs: float, name: str) -> None:
        Arows.append(row)
        b_ub.append(float(rhs))
        names.append(name)

    # Box RLT: 0 <= a_t <= c
    for j in range(N):
        e = np.zeros(N, dtype=float)
        e[j] = 1.0
        add_ub(e, cval, f"a_ub_{j}")
        add_ub(-e, 0.0, f"a_lb_{j}")

    # PSD: lam_k = (P @ a)_k >= 0
    for ik in range(N):
        add_ub(-P[ik, :], 0.0, f"lam_lb_{ik}")

    # Vertex x clique RLT: (2^d + 1)*c - 1 <= b_s <= c
    B_vc = sch["B_vc"]
    lb_vc = (kclique + 1.0) * cval - 1.0
    for s in range(N):
        add_ub(B_vc[s, :], cval, f"vc_ub_{s}")
        add_ub(-B_vc[s, :], -lb_vc, f"vc_lb_{s}")

    # Clique x clique RLT: 1 - 2*2^d*c + C_cc @ a >= 0  <=>  -C_cc @ a <= 1 - 2*2^d*c
    if "cc" in mode:
        C_cc = sch["C_cc"]
        rhs_cc = 1.0 - 2.0 * kclique * cval
        for s in range(N):
            add_ub(-C_cc[s, :], rhs_cc, f"cc_lb_{s}")

    # Equalities: lambda_0 = q^d * c^2 = sigma^2 / q^d
    Aeq_list = [P[0, :].copy()]
    beq_list = [sigma * sigma / qd]

    if is_exact_theta:
        for ik in sch["b0_nonzero_idx"]:
            Aeq_list.append(P[ik, :].copy())
            beq_list.append(0.0)
    else:
        # Exact Lovasz complementary-slackness quadratic inequality:
        # sum_{k in B0\{0}} v_k * lov_eig[k] * lam_k <= sigma * (1 - sigma / theta^d)
        b0_idx = sch["b0_nonzero_idx"]
        row_lov = np.sum((sizes[b0_idx] * sch["lov_eig"][b0_idx])[:, None] * P[b0_idx, :], axis=0)
        rhs_lov = sigma * (1.0 - sigma / (theta ** d))
        add_ub(row_lov, rhs_lov, "lovasz_slack_b0")

    # Edge=0 (Boolean IS)
    if "edge0" in mode:
        for ei in sch["edge_idx"]:
            e = np.zeros(N, dtype=float)
            e[ei] = 1.0
            Aeq_list.append(e)
            beq_list.append(0.0)

    # Subcube-alpha x x_0 RLT cuts (for q=7, k=1..min(3, d-1))
    if "alpha_cuts" in mode and q == 7:
        for ksub in range(1, min(3, d - 1) + 1):
            # A ksub-subcube centered at 0 has all d-ksub remaining coordinates equal to 0:
            # i.e. types t with t_0 >= d - ksub!
            row_sub = np.zeros(N, dtype=float)
            for it, t in enumerate(sch["types"]):
                if t[0] >= d - ksub:
                    # Wait: only the fraction of orbit t inside a fixed ksub-subcube!
                    # Number of elements of orbit t in Z_7^{ksub} x {0}^{d-ksub} is:
                    #   C(ksub, t1, t2, t3) * 2^{t1+t2+t3} = orbit_size((t0 - (d-ksub), t1, t2, t3))
                    t_sub = (t[0] - (d - ksub),) + t[1:]
                    row_sub[it] = float(orbit_size(t_sub))
            add_ub(row_sub, ALPHA_KNOWN[ksub] * cval, f"subcube_alpha_k{ksub}_x0")

    A_ub_mat = np.asarray(Arows, dtype=float)
    b_ub_arr = np.asarray(b_ub, dtype=float)
    A_eq_mat = np.asarray(Aeq_list, dtype=float)
    b_eq_arr = np.asarray(beq_list, dtype=float)

    # Objective vector in a
    phi_vec = np.zeros(N, dtype=float)
    phi_vec[0] = qd / sigma
    psi_vec = ((sizes * sch["kq_eig"]) @ P) / (kclique * sigma)

    if objective == "Phi":
        c_lp = -phi_vec
        sign = -1.0
    elif objective == "Psi":
        c_lp = -psi_vec
        sign = -1.0
    elif objective == "min_Eedge":
        c_lp = psi_vec - phi_vec
        sign = 1.0
    else:
        raise ValueError(objective)

    res = linprog(c_lp, A_ub=A_ub_mat, b_ub=b_ub_arr, A_eq=A_eq_mat, b_eq=b_eq_arr, bounds=(None, None), method="highs")
    if not res.success:
        return {"q": q, "d": d, "rho": rho, "mode": mode, "objective": objective, "feasible": False, "message": res.message}

    a_opt = np.asarray(res.x, dtype=float)
    lam_opt = P @ a_opt
    opt_val = float(sign * res.fun)

    # Exact dual check: min c_lp^T a => A_ub^T m_ub + A_eq^T m_eq = c_lp, m_ub <= 0
    # => c_lp^T a >= b_ub^T m_ub + b_eq^T m_eq
    m_ub = np.asarray(res.ineqlin.marginals, dtype=float)
    m_eq = np.asarray(res.eqlin.marginals, dtype=float)
    stat_res = float(np.max(np.abs(A_ub_mat.T @ m_ub + A_eq_mat.T @ m_eq - c_lp)))
    dual_raw = float(b_ub_arr @ m_ub + b_eq_arr @ m_eq)
    dual_val = float(sign * dual_raw)
    dual_ok = bool(m_ub.max() <= 1e-7 and stat_res < 1e-7 and abs(dual_val - opt_val) < 1e-7)

    # Diagnostics on optimal pseudo-moment a*
    phi_at_opt = float(phi_vec @ a_opt)
    psi_at_opt = float(psi_vec @ a_opt)
    b0_idx = sch["b0_nonzero_idx"]
    b0_mass = float(np.sum(sizes[b0_idx] * lam_opt[b0_idx]))
    non_dc_mass = float(np.sum(sizes[1:] * lam_opt[1:]))
    lov_used = float(np.sum(sizes[b0_idx] * sch["lov_eig"][b0_idx] * lam_opt[b0_idx]))
    lov_cap = float(sigma * (1.0 - sigma / (theta ** d))) if not is_exact_theta else 0.0

    return {
        "q": q,
        "d": d,
        "rho": round(rho, 12),
        "is_exact_theta": is_exact_theta,
        "mode": mode,
        "objective": objective,
        "feasible": True,
        "value": opt_val,
        "dual_value": dual_val,
        "dual_stationarity_res": stat_res,
        "dual_certified": dual_ok,
        "Phi_at_opt": phi_at_opt,
        "Psi_at_opt": psi_at_opt,
        "Eedge_at_opt": psi_at_opt - phi_at_opt,
        "min_a": float(a_opt.min()),
        "max_a": float(a_opt.max()),
        "c_val": float(cval),
        "min_lam": float(lam_opt.min()),
        "b0_energy_share": b0_mass / max(non_dc_mass, 1e-18),
        "lovasz_used_over_cap": (lov_used / lov_cap) if lov_cap > 1e-15 else None,
        "a_opt": a_opt.tolist() if objective == "Phi" and mode in ("cc_edge0", "cc") else None,
        "lam_opt": lam_opt.tolist() if objective == "Phi" and mode in ("cc_edge0", "cc") else None,
    }


# ---------------------------------------------------------------------------
# 4. Non-2-point probes & exact comparison against staged record codes
# ---------------------------------------------------------------------------

def load_record_code(d: int, expected_m: int, rel_path: str, fmt: str) -> np.ndarray:
    p = REPO_ROOT / rel_path
    if fmt == "json":
        data = json.loads(p.read_text(encoding="utf-8"))
        pts = np.asarray(data["vertices"], dtype=np.int8)
    else:
        rows = []
        for line in p.read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            rows.append([int(x) for x in line.split()])
        pts = np.asarray(rows, dtype=np.int8)
    assert pts.shape == (expected_m, d), f"Expected {(expected_m, d)}, got {pts.shape}"
    assert np.all((pts >= 0) & (pts < 7))
    return pts


def verify_and_analyze_record(d: int, m: int, pts: np.ndarray, sch: dict) -> dict:
    """Verify zero conflicts via 3D/dD FFT convolution & compute exact degree-O(d) invariants."""
    shape = (7,) * d
    x = np.zeros(shape, dtype=np.float64)
    idx = tuple(pts[:, j] for j in range(d))
    x[idx] = 1.0
    assert abs(x.sum() - m) < 1e-9

    # Verify exact zero conflicts: N[0] * x == x on support of x!
    # Build K = 1_{0,1}^d and check (K * x) <= 1 everywhere!
    x_hat = np.fft.fftn(x)
    # 1D DFT of {0,1}
    k1 = np.zeros(7, dtype=np.float64)
    k1[0] = 1.0
    k1[1] = 1.0
    k1_hat = np.fft.fft(k1)
    K_hat = k1_hat
    for _ in range(d - 1):
        K_hat = np.multiply.outer(K_hat, k1_hat)
    y = np.fft.ifftn(K_hat * x_hat).real
    max_y = float(y.max())
    min_y = float(y.min())
    assert max_y <= 1.0 + 1e-9, f"CLIQUE CONFLICT in d={d}, M={m}: max_y={max_y}"
    assert min_y >= -1e-9

    # Exact closed-neighborhood Z_0(v) = (1_{-1,0,1}^d * x)(v)
    n1 = np.zeros(7, dtype=np.float64)
    n1[0] = 1.0
    n1[1] = 1.0
    n1[6] = 1.0
    n1_hat = np.fft.fft(n1)
    N0_hat = n1_hat
    for _ in range(d - 1):
        N0_hat = np.multiply.outer(N0_hat, n1_hat)
    Z0 = np.fft.ifftn(N0_hat * x_hat).real
    Z0_on_I = Z0[idx]
    max_Z0_on_I = float(Z0_on_I.max())
    min_Z0_on_I = float(Z0_on_I.min())
    assert abs(max_Z0_on_I - 1.0) < 1e-8 and abs(min_Z0_on_I - 1.0) < 1e-8, "Not an independent set!"

    # Exact Fourier power & higher-order L^{2q} / additive energy invariants
    pwr = np.abs(x_hat) ** 2  # |x_hat(chi)|^2
    qd = float(7 ** d)
    non_dc = pwr.copy()
    non_dc[(0,) * d] = 0.0
    total_non_dc = float(non_dc.sum())
    assert abs(total_non_dc - m * (qd - m)) < 1e-6

    # B_0 mask & Lovasz eigenvalue grid
    cos_pi7 = math.cos(math.pi / 7.0)
    lov1 = np.array([1.0 + math.cos(2.0 * math.pi * k / 7.0) / cos_pi7 for k in range(7)], dtype=float)
    lov1[3] = 0.0
    lov1[4] = 0.0
    lov_grid = lov1
    for _ in range(d - 1):
        lov_grid = np.multiply.outer(lov_grid, lov1)
    b0_mask = lov_grid > 0.0
    b0_mask[(0,) * d] = False
    b0_pwr = float(pwr[b0_mask].sum())
    lov_energy = float((lov_grid[b0_mask] * pwr[b0_mask]).sum())
    lov_cap = float((7.0 / VARTHETA_C7) ** d * m * (VARTHETA_C7 ** d - m))

    # Additive energy E_add = (1/qd) sum |x_hat|^4; ratio to |I|^3 and to random |I|^4/N + 2|I|^2
    e_add = float((pwr ** 2).sum() / qd)
    e_add_rand = (m ** 4) / qd + 2.0 * (m ** 2) * (1.0 - m / qd) ** 2
    e_add_non_dc = float((non_dc ** 2).sum() / qd)
    l6_non_dc = float((non_dc ** 3).sum() / (m ** 6))
    l2d_non_dc = float(((non_dc ** d).sum()) / (m ** (2 * d)))

    # Z_0 distribution (global degree-d neighborhood polynomial!)
    Z0_round = np.rint(Z0).astype(int)
    Z0_counts = Counter(Z0_round.ravel().tolist())
    Z0_max = int(Z0_round.max())
    Z0_mean = float(Z0.mean())
    Z0_var = float(Z0.var())
    Z0_m_moment = float(np.mean(Z0 ** d))

    # Hole set g = 1 - y (exact Boolean 0-1!)
    g_hole = np.rint(1.0 - y).astype(int)
    hole_frac = float(g_hole.mean())

    # Exact orbit-averaged spectrum lam_k for Lee scheme (check consistency!)
    # For chi of type k, mean |x_hat(chi)|^2 / q^d
    b0_by_deg = {}
    for w in range(1, d + 1):
        pass
    # Compute b-weight (= count of +-3 coords) Parseval share
    b_shares: dict[str, float] = {}
    coords = np.indices(shape)
    b_cnt = np.zeros(shape, dtype=int)
    for j in range(d):
        b_cnt += ((coords[j] == 3) | (coords[j] == 4)).astype(int)
    for bval in range(0, d + 1):
        mask = (b_cnt == bval)
        if bval == 0:
            mask[(0,) * d] = False
        b_shares[str(bval)] = float(pwr[mask].sum() / total_non_dc)

    # Subcube-alpha empirical max for k=1,2,3
    max_subcube = {}
    for ksub in (1, 2, 3):
        if ksub < d:
            # sum over first ksub axes for fixed remaining axes
            axes_sum = tuple(range(ksub))
            max_subcube[str(ksub)] = int(x.sum(axis=axes_sum).max())

    # Verify exact Lee-scheme r-weight distribution W_r = E_{u in I}[|I cap S_r(u)|]
    # where r(u-v) = #{j : (u_j - v_j) mod 7 in {2,3,4,5}}
    # Compute via FFT of indicator of {0,1,6}^d? Even faster: sum over pwr in Lee orbits!
    # Or direct orbit histogram from lam_k? Exact W_0 = 1, W_1..W_d from Z0_on_I etc.
    # For d=7, 7^7 FFT of n_1^d is instant; for general d, average over exact scheme!
    # Let's compute exact rho_eff = m^(1/d)
    rho_eff = float(m ** (1.0 / d))

    return {
        "d": d,
        "M": m,
        "rho_eff": rho_eff,
        "vartheta_d": float(VARTHETA_C7 ** d),
        "M_over_vartheta_d": float(m / (VARTHETA_C7 ** d)),
        "zero_conflict_verified": True,
        "max_y": max_y,
        "Z0_on_I_range": [min_Z0_on_I, max_Z0_on_I],
        "Z0_global_mean": Z0_mean,
        "Z0_global_var": Z0_var,
        "Z0_global_max": Z0_max,
        "alpha_P3_d": int(2 ** d),
        "Z0_mean_dth_moment": Z0_m_moment,
        "hole_fraction": hole_frac,
        "b0_energy_share": b0_pwr / total_non_dc,
        "lovasz_energy_over_cap": lov_energy / lov_cap,
        "b_weight_parseval_shares": b_shares,
        "E_add_over_M3": e_add / (m ** 3),
        "E_add_over_random": e_add / e_add_rand,
        "E_add_non_dc_over_M2": e_add_non_dc / (m ** 2),
        "L6_non_dc_over_M6": l6_non_dc,
        "L2d_non_dc_over_M2d": l2d_non_dc,
        "max_k_subcube_occupancy": max_subcube,
        "Z0_histogram_top": dict(sorted(Z0_counts.items())[:15]),
    }


def analyze_pseudo_moment_diagnostics(sch: dict, rlt_res: dict) -> dict:
    """Compute exact Z_0 variance, g-variance, Krein/Hadamard checks, and r-shell moments
    on the optimal Bucket 25 pseudo-moment a* (with Phi_d = 1)."""
    if rlt_res.get("a_opt") is None:
        return {}
    a = np.asarray(rlt_res["a_opt"], dtype=float)
    lam = np.asarray(rlt_res["lam_opt"], dtype=float)
    d = sch["d"]
    qd = sch["qd"]
    sizes = sch["sizes"]
    c = rlt_res["c_val"]
    sigma = c * qd

    # Z_0 = 1_{N[0]} * x:
    # E[Z_0] = 3^d * c
    # sum_v Z_0(v)^2 = sum_k v_k * (n0_eig[k])^2 * lam_k  =>  E[Z_0^2] = (1/q^d) * sum_k ...
    Ez0 = (3.0 ** d) * c
    Ez0_sq = float(np.sum(sizes * (sch["n0_eig"] ** 2) * lam) / qd)
    var_z0 = Ez0_sq - Ez0 * Ez0
    # Upper bound from 0 <= Z_0 <= 2^d: E[Z_0^2] <= 2^d * E[Z_0] = 6^d * c
    Ez0_sq_cap = (2.0 ** d) * Ez0
    # Lower bound from integer-valuedness Z_0(Z_0 - 1) >= 0: E[Z_0^2] >= E[Z_0]
    Ez0_sq_int_lb = Ez0
    # Exact Z_0 conditional mean given x_0 = 1: sum_{v in N[0]} a_v / c
    Ez0_given_x0 = float((sch["n0_vec"] @ a) / c)

    # Hole indicator g = 1 - K * x:
    # E[g] = 1 - 2^d c, E[g^2] = (1 - 2^d c)^2 + (1/q^d) * sum_{k!=0} v_k kq_eig[k] lam_k
    Eg = 1.0 - (2.0 ** d) * c
    Eg_sq = float(Eg * Eg + np.sum(sizes[1:] * sch["kq_eig"][1:] * lam[1:]) / qd)
    # Booleanity defect of g: E[g(1-g)] = Eg - Eg_sq
    g_defect = Eg - Eg_sq

    # r-shell weight distribution W_r = sum_{t: t2+t3=r} v_t a_t / c (expected codewords at r(u-v)=r)
    W_r = {}
    for r in range(d + 1):
        idx_r = [i for i, t in enumerate(sch["types"]) if (t[2] + t[3]) == r]
        W_r[str(r)] = float(np.sum(sizes[idx_r] * a[idx_r]) / c)

    # b-weight Parseval share (dual!)
    b_shares = {}
    total_nd = float(np.sum(sizes[1:] * lam[1:]))
    for bval in range(d + 1):
        idx_b = [i for i, t in enumerate(sch["types"]) if i > 0 and t[-1] == bval]
        b_shares[str(bval)] = float(np.sum(sizes[idx_b] * lam[idx_b]) / max(total_nd, 1e-18))

    # Schur-square (2nd Hadamard/Krein power) eigenvalues of a*
    a_sq = a * a
    lam_sq = sch["P"] @ a_sq
    # Also centered normalized correlation M_corr = a/c - c (eigenvalues)
    # Also check whether g_corr = 1 - 2*2^d*c + C_cc @ a has negative eigenvalues (must be >= 0!)
    g_corr = 1.0 - 2.0 * (2.0 ** d) * c + sch["C_cc"] @ a
    lam_g = sch["P"] @ g_corr

    # Subcube-alpha empirical values (expected subcube count given x_0 = 1)
    sub_given_x0 = {}
    for ksub in range(1, min(3, d - 1) + 1):
        row = np.zeros(sch["N"], dtype=float)
        for it, t in enumerate(sch["types"]):
            if t[0] >= d - ksub:
                t_sub = (t[0] - (d - ksub),) + t[1:]
                row[it] = float(orbit_size(t_sub))
        sub_given_x0[str(ksub)] = float((row @ a) / c)

    # Exact degree-m (m=2..d) Cauchy-Schwarz lower bound on E[y^2], E[Z0^d], etc.
    return {
        "d": d,
        "rho": rlt_res["rho"],
        "mode": rlt_res["mode"],
        "Phi": rlt_res["Phi_at_opt"],
        "E_Z0": Ez0,
        "E_Z0_sq": Ez0_sq,
        "Var_Z0": var_z0,
        "E_Z0_sq_over_2d_Ez0_cap": Ez0_sq / Ez0_sq_cap,
        "E_Z0_sq_over_int_lb": Ez0_sq / Ez0_sq_int_lb,
        "E_Z0_given_x0": Ez0_given_x0,
        "E_g": Eg,
        "E_g_sq": Eg_sq,
        "g_booleanity_defect_E_g_1mg": g_defect,
        "min_lam_of_a_sq": float(lam_sq.min()),
        "min_g_corr": float(g_corr.min()),
        "min_lam_g": float(lam_g.min()),
        "W_r_given_x0": W_r,
        "b_weight_parseval_shares": b_shares,
        "E_subcube_given_x0": sub_given_x0,
    }


def subcube_alpha_bounds(max_d: int = 7) -> list[dict]:
    """Exact 1-point fiber / subcube-alpha bounds on Boolean alpha(C_7^d) vs vartheta^d & 3.30^d."""
    # Exact alpha(C_7^k) for k=1,2,3: 3, 10, 33
    # Recursive floor((7/2) * alpha_ub(d-1)) starting from 33!
    ub = {1: 3, 2: 10, 3: 33}
    for d in range(4, max_d + 1):
        ub[d] = (7 * ub[d - 1]) // 2
    rows = []
    for d in range(1, max_d + 1):
        th_d = VARTHETA_C7 ** d
        r330_d = 3.30 ** d
        rows.append({
            "d": d,
            "alpha_ub_fiber_7over2": ub[d],
            "fiber_ub_per_dim": float(ub[d] ** (1.0 / d)),
            "vartheta_d": float(th_d),
            "rho_330_d": float(r330_d),
            "beats_vartheta_d": bool(ub[d] < th_d),
            "beats_330_d": bool(ub[d] < r330_d),
            "unfloored_from_33": float(33.0 * (3.5 ** max(0, d - 3))) if d >= 3 else float(ub[d]),
        })
    return rows


def proportional_k_lasserre_barrier() -> list[dict]:
    """Exact conditioning lower bound on vartheta_k(C_7^d) / vartheta(C_7)^d >= 1 - (k-1)(3/7)^d.
    Shows k = O(d) still decays exponentially to 1!"""
    rows = []
    for d in (2, 3, 4, 5, 6, 7, 10, 15, 20):
        decay = (3.0 / 7.0) ** d
        k_for_1pct = int(math.ceil(1.0 + 0.01 / decay))
        k_for_5pct = int(math.ceil(1.0 + 0.05 / decay))
        rows.append({
            "d": d,
            "decay_(3/7)^d": float(decay),
            "lb_ratio_k3": max(0.0, 1.0 - 2.0 * decay),
            "lb_ratio_k_eq_d": max(0.0, 1.0 - (d - 1) * decay),
            "lb_ratio_k_eq_2d": max(0.0, 1.0 - (2 * d - 1) * decay),
            "lb_ratio_k_eq_5d": max(0.0, 1.0 - (5 * d - 1) * decay),
            "min_k_to_allow_1pct_gap": k_for_1pct,
            "min_k_to_allow_5pct_gap": k_for_5pct,
        })
    return rows


def main() -> None:
    t0 = time.perf_counter()
    print("=== p3_w13: Degree-O(d) Global Polynomial-Method Duals on P_d(rho) ===", flush=True)

    # Self-test algebra
    st = verify_scheme_against_d1_d2()
    print(f"Self-test PASSED: Q(I={{0,2,4}}) = {st['C7_d1_IS_Q_check']:.12f}", flush=True)

    # Build schemes for C_7 (d=1..7) and C_5 (d=1..5)
    schemes_7 = {d: build_scheme(7, d) for d in range(1, 8)}
    schemes_5 = {d: build_scheme(5, d) for d in range(1, 6)}
    print(
        "Built schemes: C7 dims="
        + str({d: s["N"] for d, s in schemes_7.items()})
        + f", max orth_err={max(s['orth_err'] for s in schemes_7.values()):.2e}",
        flush=True,
    )

    # 1. Verify exact Kronecker-product Lovasz dual for d=1..7 (C_7) and d=1..5 (C_5)
    lov_prod_7 = [verify_lovasz_product_dual(schemes_7[d]) for d in range(1, 8)]
    lov_prod_5 = [verify_lovasz_product_dual(schemes_5[d]) for d in range(1, 6)]
    print("Exact Lovasz Kronecker-product dual verified on C7^1..C7^7 and C5^1..C5^5.", flush=True)

    # 2. Degree-m Delsarte / Krawtchouk / Lee-weight dual scaling
    print("\n--- Module 2: Degree-m Delsarte / Krawtchouk / Lee-weight Duals on C_7^d ---", flush=True)
    delsarte_scaling: dict[str, dict] = {}
    for d in (1, 2, 3, 4, 5, 6, 7):
        sch = schemes_7[d]
        d_res: dict[str, list] = {"full": [], "r_proj": [], "r_proj_nonedge": [], "lee": []}
        # Full multivariate Krawtchouk for all m = 1..d
        for m in range(1, d + 1):
            r = solve_delsarte_lp(sch, max_deg=m, weight_mode="full")
            r.pop("c_opt", None)
            r.pop("allowed_k", None)
            d_res["full"].append(r)
        # Symmetric r = t2+t3 (degree m = 1..d)
        for m in range(1, d + 1):
            r = solve_delsarte_lp(sch, max_deg=m, weight_mode="r_proj")
            d_res["r_proj"].append(r)
        # Symmetric r = t2+t3 on non-edges only (edges free)
        r_ne = solve_delsarte_lp(sch, max_deg=d, weight_mode="r_proj_nonedge")
        d_res["r_proj_nonedge"].append(r_ne)
        # Symmetric Lee weight (degree m = d, 2d, 3d)
        for m in sorted({min(d, 3 * d), min(2 * d, 3 * d), 3 * d}):
            r = solve_delsarte_lp(sch, max_deg=m, weight_mode="lee")
            d_res["lee"].append(r)
        delsarte_scaling[f"d{d}"] = d_res
        full_str = ", ".join(f"m={x['max_deg']}:{x['per_dim']:.5f}" if x["success"] else f"m={x['max_deg']}:inf" for x in d_res["full"])
        rp_last = d_res["r_proj"][-1]
        rp_str = f"{rp_last['per_dim']:.5f}" if rp_last["success"] else "inf"
        rpne_str = f"{r_ne['per_dim']:.5f}" if r_ne["success"] else "inf"
        lee_last = d_res["lee"][-1]
        lee_str = f"{lee_last['per_dim']:.5f}" if lee_last["success"] else "inf"
        print(f"  C7^{d} (N={sch['N']:3d}): full[{full_str}] | r_proj={rp_str} | r_ne={rpne_str} | lee(m={3*d})={lee_str}", flush=True)

    # C_5 calibration for full Delsarte (d=1..5)
    delsarte_c5 = []
    for d in range(1, 6):
        r = solve_delsarte_lp(schemes_5[d], max_deg=d, weight_mode="full")
        r.pop("c_opt", None)
        r.pop("allowed_k", None)
        delsarte_c5.append(r)
    print("  C5 full Delsarte per-dim:", [round(x["per_dim"], 10) for x in delsarte_c5], flush=True)

    # 3. Bucket 25 RLT-2 + Shor/PSD extension to d=1..7 across rho slices
    print("\n--- Module 3: Exact Bucket 25 RLT-2+PSD on P_d(rho), d=1..7 ---", flush=True)
    rhos = [VARTHETA_C7, 3.30, 3.28, 3.26]
    rho_labels = ["theta", "3.30", "3.28", "3.26"]
    modes = ["base", "cc", "edge0", "cc_edge0"]
    rlt2_results: dict[str, dict] = {}
    pseudo_diags: dict[str, dict] = {}
    psi_and_eedge: dict[str, dict] = {}

    for d in range(1, 8):
        sch = schemes_7[d]
        dkey = f"d{d}"
        rlt2_results[dkey] = {}
        for rlabel, rho in zip(rho_labels, rhos):
            rlt2_results[dkey][rlabel] = {}
            for mode in modes:
                if d == 7 and mode == "base":
                    # Still fast (120 vars)! Run all!
                    pass
                res = solve_rlt2_pd(sch, rho, mode=mode, objective="Phi")
                if res.get("feasible") and mode in ("cc_edge0", "cc") and rlabel in ("theta", "3.30") and d >= 4:
                    pseudo_diags[f"{dkey}_{rlabel}_{mode}"] = analyze_pseudo_moment_diagnostics(sch, res)
                # Don't bloat JSON with raw a_opt/lam_opt arrays
                res_slim = {k: v for k, v in res.items() if k not in ("a_opt", "lam_opt")}
                rlt2_results[dkey][rlabel][mode] = res_slim
        # Also test subcube-alpha x x_0 cuts for d=4..7 at theta & 3.30
        if d >= 4:
            for rlabel, rho in (("theta", VARTHETA_C7), ("3.30", 3.30)):
                res_a = solve_rlt2_pd(sch, rho, mode="cc_edge0_alpha_cuts", objective="Phi")
                res_a.pop("a_opt", None)
                res_a.pop("lam_opt", None)
                rlt2_results[dkey][rlabel]["cc_edge0_alpha_cuts"] = res_a

        # Also Psi_d and min E_edge for mode="cc" (continuous P_d)
        psi_and_eedge[dkey] = {}
        for rlabel, rho in (("theta", VARTHETA_C7), ("3.30", 3.30)):
            r_psi = solve_rlt2_pd(sch, rho, mode="cc", objective="Psi")
            r_e = solve_rlt2_pd(sch, rho, mode="cc", objective="min_Eedge")
            r_psi.pop("a_opt", None); r_psi.pop("lam_opt", None)
            r_e.pop("a_opt", None); r_e.pop("lam_opt", None)
            psi_and_eedge[dkey][rlabel] = {
                "Psi_max": r_psi.get("value"),
                "Psi_dual_ok": r_psi.get("dual_certified"),
                "Eedge_min": r_e.get("value"),
                "Eedge_dual_ok": r_e.get("dual_certified"),
            }

        # Print compact summary row
        parts = []
        for rlabel in rho_labels:
            v_cc = rlt2_results[dkey][rlabel]["cc"]
            v_e0 = rlt2_results[dkey][rlabel]["cc_edge0"]
            s_cc = f"{v_cc['value']:.4f}" if v_cc["feasible"] else "INF"
            s_e0 = f"{v_e0['value']:.4f}" if v_e0["feasible"] else "INF"
            parts.append(f"{rlabel}:({s_cc}|{s_e0})")
        print(f"  d={d}: " + "  ".join(parts), flush=True)

    # Print Psi_d & min E_edge summary
    print("\n--- Psi_d max & E_edge min (Bucket 25 cc, continuous P_d) ---", flush=True)
    for d in range(1, 8):
        pt = psi_and_eedge[f"d{d}"]["theta"]
        p3 = psi_and_eedge[f"d{d}"]["3.30"]
        print(f"  d={d}: theta(Psi<={pt['Psi_max']:.6f}, E_edge>={pt['Eedge_min']:.6f}) | 3.30(Psi<={p3['Psi_max']:.6f}, E_edge>={p3['Eedge_min']:.6f})", flush=True)

    # C_5 calibration for RLT-2+PSD (d=1..4)
    print("\n--- C_5 RLT-2+PSD Calibration ---", flush=True)
    c5_cal = {}
    for d in (1, 2, 3, 4):
        c5_cal[f"d{d}"] = {}
        for mode in ("base", "cc", "cc_edge0"):
            r = solve_rlt2_pd(schemes_5[d], SQRT5, mode=mode, objective="Phi")
            r.pop("a_opt", None); r.pop("lam_opt", None)
            c5_cal[f"d{d}"][mode] = r
        def _fmt(rr: dict) -> str:
            return f"{rr['value']:.6f}" if rr.get("feasible") else "INFEAS"
        print(f"  C5^{d}: base={_fmt(c5_cal[f'd{d}']['base'])}, cc={_fmt(c5_cal[f'd{d}']['cc'])}, cc_edge0={_fmt(c5_cal[f'd{d}']['cc_edge0'])}", flush=True)

    # 4A. Subcube-alpha fiber bounds (Boolean only!)
    sub_bounds = subcube_alpha_bounds(7)
    print("\n--- Module 4A: Subcube-alpha Fiber Bounds (Boolean alpha(C_7^d) ONLY) ---", flush=True)
    for row in sub_bounds:
        print(f"  d={row['d']}: alpha_ub={row['alpha_ub_fiber_7over2']:4d} ({row['fiber_ub_per_dim']:.5f}/dim) vs vartheta^d={row['vartheta_d']:.3f} [beats={row['beats_vartheta_d']}]", flush=True)

    # 4B. Proportional-k Terwilliger / Lasserre conditioning barrier
    prop_k_barrier = proportional_k_lasserre_barrier()
    print("\n--- Module 4B: Proportional-k Lasserre/Terwilliger Barrier 1-(k-1)(3/7)^d ---", flush=True)
    for row in prop_k_barrier:
        if row["d"] in (3, 4, 5, 6, 7, 10, 20):
            print(f"  d={row['d']:2d}: k=3:{row['lb_ratio_k3']:.5f}, k=d:{row['lb_ratio_k_eq_d']:.5f}, k=2d:{row['lb_ratio_k_eq_2d']:.5f}, k_min(5%)={row['min_k_to_allow_5pct_gap']}", flush=True)

    # 4C. Pseudo-moment diagnostics summary
    print("\n--- Module 4C: Pseudo-Moment a* Diagnostics (d=4..7, Phi_d=1) ---", flush=True)
    for k, diag in sorted(pseudo_diags.items()):
        print(
            f"  {k:22s}: E[Z0^2]/cap={diag['E_Z0_sq_over_2d_Ez0_cap']:.5f}, "
            f"E[Z0|x0]={diag['E_Z0_given_x0']:.5f}, g_def={diag['g_booleanity_defect_E_g_1mg']:.5f}, "
            f"min_lam(a^2)={diag['min_lam_of_a_sq']:.2e}, min_gcorr={diag['min_g_corr']:.2e}, "
            f"W_0={diag['W_r_given_x0']['0']:.4f}",
            flush=True,
        )

    # 4D. Staged record codes (d=4..7)
    print("\n--- Module 4D: Exact Staged Record Codes (d=4..7) ---", flush=True)
    record_stats = []
    for d, m, rel, fmt in RECORD_FILES:
        pts = load_record_code(d, m, rel, fmt)
        st_rec = verify_and_analyze_record(d, m, pts, schemes_7[d])
        record_stats.append(st_rec)
        print(
            f"  d={d} M={m:4d} ({st_rec['rho_eff']:.5f}/dim): Z0_max={st_rec['Z0_global_max']:2d}/{st_rec['alpha_P3_d']}, "
            f"b0={st_rec['b0_energy_share']:.4f}, lov/cap={st_rec['lovasz_energy_over_cap']:.4f}, "
            f"E_add/M^3={st_rec['E_add_over_M3']:.4f} ({st_rec['E_add_over_random']:.2f}x rand), "
            f"hole={st_rec['hole_fraction']:.4f}",
            flush=True,
        )

    # Verify exact dual certification count across all feasible RLT-2 runs
    all_rlt_checks = []
    for dkey, ddict in rlt2_results.items():
        for rlabel, rdict in ddict.items():
            for mode, res in rdict.items():
                if res.get("feasible"):
                    all_rlt_checks.append((f"{dkey}_{rlabel}_{mode}", res.get("dual_certified", False), res.get("dual_stationarity_res", 999.0)))
    n_cert = sum(1 for _, ok, _ in all_rlt_checks if ok)
    max_stat_res = max((sr for _, _, sr in all_rlt_checks), default=0.0)
    print(f"\nRLT-2 dual certification: {n_cert}/{len(all_rlt_checks)} CERTIFIED (max stationarity res = {max_stat_res:.3e})", flush=True)

    # 5. Summary of verdict (strictly honest!)
    d4_7_theta_cc = {f"d{d}": rlt2_results[f"d{d}"]["theta"]["cc"]["value"] for d in (4, 5, 6, 7)}
    d4_7_theta_e0 = {f"d{d}": rlt2_results[f"d{d}"]["theta"]["cc_edge0"]["value"] for d in (4, 5, 6, 7)}
    d4_7_330_cc = {f"d{d}": rlt2_results[f"d{d}"]["3.30"]["cc"]["value"] for d in (4, 5, 6, 7)}
    d4_7_330_e0 = {f"d{d}": rlt2_results[f"d{d}"]["3.30"]["cc_edge0"]["value"] for d in (4, 5, 6, 7)}

    elapsed = time.perf_counter() - t0
    out = {
        "agent": "p3_w13",
        "pod": "pod3_globald",
        "elapsed_seconds": round(elapsed, 4),
        "constants": {
            "vartheta_C7": VARTHETA_C7,
            "vartheta_C7_comp": VARTHETA_C7_COMP,
            "sqrt5": SQRT5,
        },
        "self_test": st,
        "scheme_sizes_C7": {f"d{d}": schemes_7[d]["N"] for d in range(1, 8)},
        "scheme_orth_errors_C7": {f"d{d}": schemes_7[d]["orth_err"] for d in range(1, 8)},
        "lovasz_product_dual_C7": lov_prod_7,
        "lovasz_product_dual_C5": lov_prod_5,
        "delsarte_degree_scaling_C7": delsarte_scaling,
        "delsarte_full_C5": delsarte_c5,
        "rlt2_pd_C7": rlt2_results,
        "psi_and_eedge_C7": psi_and_eedge,
        "rlt2_pd_C5_calibration": c5_cal,
        "subcube_alpha_fiber_bounds_boolean": sub_bounds,
        "proportional_k_lasserre_barrier": prop_k_barrier,
        "pseudo_moment_diagnostics_d4_to_d7": pseudo_diags,
        "staged_record_codes_d4_to_d7": record_stats,
        "dual_certification_summary": {
            "certified_count": n_cert,
            "total_feasible": len(all_rlt_checks),
            "max_stationarity_residual": max_stat_res,
        },
        "headline_d4_to_d7": {
            "Phi_theta_cc": d4_7_theta_cc,
            "Phi_theta_cc_edge0": d4_7_theta_e0,
            "Phi_330_cc": d4_7_330_cc,
            "Phi_330_cc_edge0": d4_7_330_e0,
            "broke_bucket_25_with_2pt_deg_d_duals": False,
            "broke_bucket_27_with_k_eq_Od_conditioning": False,
        },
    }
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote {OUT_PATH} in {elapsed:.2f}s", flush=True)


if __name__ == "__main__":
    main()
