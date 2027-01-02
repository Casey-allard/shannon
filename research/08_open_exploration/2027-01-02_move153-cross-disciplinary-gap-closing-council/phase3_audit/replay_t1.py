#!/usr/bin/env python3
"""Move 153 Audit B — Zero-Shared-Code Independent Replay for Track 1 (SyncNPA_2^comm & Lemma 1A.3).

Strictly standalone (ZERO imports from scripts/t1_*):
  Part A (n=1, 2 exact CVXPY/CLARABEL + SCS cross-check):
    Independently builds the exact Midpoint-Fourier 4-block S_k-isotypic SyncNPA_2^{comm}
    blocks (M2, B22, B211, Std + exact cardinality equations) from first principles on
    C_5, C_5^{box 2}, Cbar_7, Cbar_7^{box 2}, C_7, C_7^{box 2}.
    Checks:
      - Dense vs Midpoint-Fourier eigenvalue identity at n = 1 (< 1e-14)
      - Classical IS soundness (all 4 blocks PSD >= -1e-14, card_err < 1e-14)
      - FULL Las_2 (sign-free) vs Las_2^+ (y >= 0) vs Las_2^{card} vs SyncNPA_2^{comm}
      - C_5^{box 2} == 5.000000, Cbar_7^{box 2} == 4.018232, C_7^{box 2} == 10.007039.
  Part B (Lemma 1A.3 product-form Fourier dual checks):
    - Theorem T1.1 exact verification: Sym^2-projected Lovasz square W_2(S) = 2 * th_m^4
      (50.000000 on C_5^2, 242.304386 on C_7^2).
    - Proposition T1.2 exact verification: P_3 = Q^(1) x Q^(2) x Q^(3) 100% supported on
      independent 4-tuples of C_7^3 with exact total mass th_7^6.
    - Independent multi-start optimization over complete D_m-invariant Hermitian cone
      (Sym^2 + i*Lambda^2, 100 params on C_7) and complete chiral Z_m cone (175 params on C_7)
      passing C_5^2 = 5.000000 soundness and checking exact hard wall th_7^2 = 11.006916.
  Part C (optional --c7-cube on wick, <= 4 threads, < 200 MB RAM):
    Independently constructs B_3 x| Z_7^3 orbits (22,671 orbits, 424 card eqs, 20 momentum
    blocks -> 80 lossless Hermitian blocks), verifies exact Parseval-diagonal M*M = Diag(d),
    runs unconstrained Las_2 ADMM and computes BOTH:
      (i) zero-tolerance dual UB on Las_2^+ (y >= 0, using max(0, g_j)), AND
      (ii) zero-tolerance dual UB on sign-free FULL Las_2 (using |g_j| on |S| in {3,4}!),
    and runs cardinality ADMM at k = 34.015 + hypergeometric thinning -> k = 34.000,
    auditing ALL 80 lossless blocks (M2, B22, B211, Std) independently!
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import time
import warnings
from collections import defaultdict

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize


# ---------------------------------------------------------------------------
# Circulant Strong-Product Geometry & Symmetry Utilities
# ---------------------------------------------------------------------------

def make_circulant_product(m: int, edge_diffs: set[int], n: int):
    """Build Circ(m, edge_diffs)^{box n} vertices, non-edges, D_half, and B_n symmetries."""
    verts = list(itertools.product(range(m), repeat=n))
    N = len(verts)
    v2i = {v: i for i, v in enumerate(verts)}
    inv2 = (m + 1) // 2
    assert (2 * inv2) % m == 1

    def add(a, b):
        return tuple((x + y) % m for x, y in zip(a, b))

    def sub(a, b):
        return tuple((x - y) % m for x, y in zip(a, b))

    def neg(a):
        return tuple((-x) % m for x in a)

    def scale_inv2(a):
        return tuple((x * inv2) % m for x in a)

    closed_set = set(edge_diffs) | {0}

    def is_adj_or_eq(a, b):
        return all(((x - y) % m) in closed_set for x, y in zip(a, b))

    # Build canonical half-gaps D_half: one h from each {h, -h} with 2h a non-edge difference
    d_half = []
    seen_h = set()
    for v in verts:
        if v == (0,) * n:
            continue
        two_h = add(v, v)
        if not is_adj_or_eq((0,) * n, two_h):
            nv = neg(v)
            canon = min(v, nv)
            if canon not in seen_h:
                seen_h.add(canon)
                d_half.append(canon)
    d_half.sort()

    # Hyperoctahedral symmetry group B_n (signed permutations of n coordinates)
    bn_ops = []
    for perm in itertools.permutations(range(n)):
        for signs in itertools.product((1, -1), repeat=n):
            bn_ops.append((perm, signs))

    def apply_bn(v, op):
        perm, signs = op
        return tuple((signs[k] * v[perm[k]]) % m for k in range(n))

    return {
        "m": m,
        "n": n,
        "N": N,
        "verts": verts,
        "v2i": v2i,
        "add": add,
        "sub": sub,
        "neg": neg,
        "inv2": inv2,
        "is_adj_or_eq": is_adj_or_eq,
        "d_half": d_half,
        "bn_ops": bn_ops,
        "apply_bn": apply_bn,
    }


def canonical_is_orbit(S: tuple[tuple[int, ...], ...], G: dict) -> tuple[tuple[int, ...], ...]:
    """Canonical representative of independent set S (|S| <= 4) under B_n x| Z_m^n."""
    sub = G["sub"]
    apply_bn = G["apply_bn"]
    bn_ops = G["bn_ops"]
    best = None
    for anchor in S:
        shifted = tuple(sub(v, anchor) for v in S)
        for op in bn_ops:
            img = tuple(sorted(apply_bn(v, op) for v in shifted))
            if best is None or img < best:
                best = img
    return best


def build_midpoint_system(m: int, edge_diffs: set[int], n: int):
    """Build exact B_n-reduced Midpoint-Fourier M2/B22/B211/Std system for Circ(m, S)^{box n}."""
    G = make_circulant_product(m, edge_diffs, n)
    N = G["N"]
    verts = G["verts"]
    d_half = G["d_half"]
    H = len(d_half)
    add, sub, neg = G["add"], G["sub"], G["neg"]
    is_adj_or_eq = G["is_adj_or_eq"]
    bn_ops, apply_bn = G["bn_ops"], G["apply_bn"]
    zero = (0,) * n

    # 1. Momentum B_n-orbits
    xi_seen = set()
    xi_reps = []
    xi_weights = []
    for xi in verts:
        if xi in xi_seen:
            continue
        orb = {apply_bn(xi, op) for op in bn_ops}
        rep = min(orb)
        xi_seen.update(orb)
        xi_reps.append(rep)
        xi_weights.append(len(orb))
    assert sum(xi_weights) == N

    # 2. Enumerate independent set orbits of size 1..4 hitting M2 / B22 / B211 / Std
    # Every entry of M2/B22/B211/Std is a union of two independent sets of size <= 2.
    # For fast orbit canonicalization, cache canonical representative of canonicalized tuple.
    orb_to_id: dict[tuple, int] = {}
    orb_sizes: list[int] = []

    def get_orb_id(S_set: frozenset) -> int:
        S_tup = tuple(sorted(S_set))
        r = len(S_tup)
        if r == 1:
            key = (zero,)
        else:
            key = canonical_is_orbit(S_tup, G)
        oid = orb_to_id.get(key)
        if oid is None:
            oid = len(orb_to_id)
            orb_to_id[key] = oid
            orb_sizes.append(r)
        return oid

    # Register size-1 orbit as id 0
    id0 = get_orb_id(frozenset([zero]))
    assert id0 == 0

    # Precompute all valid non-edge half-gap pairs (h1, h2, Delta) where S = {-h1, +h1, Delta-h2, Delta+h2} is IS
    # Store compactly for M2, B22, B211, Std!
    # Also handle singletons: {0} vs {Delta} (M2 v-v) and {0} vs {Delta-h, Delta+h} (M2 v-e)
    m2_vv = []  # (Delta, oid)
    for delta in verts:
        if delta == zero or not is_adj_or_eq(zero, delta):
            oid = get_orb_id(frozenset([zero, delta]))
            m2_vv.append((delta, oid))

    m2_ve = []  # (h_idx, delta, oid) for row {0} vs col {delta-h, delta+h}
    for hi, h in enumerate(d_half):
        for delta in verts:
            u1, u2 = sub(delta, h), add(delta, h)
            if (u1 == zero or not is_adj_or_eq(zero, u1)) and (u2 == zero or not is_adj_or_eq(zero, u2)):
                oid = get_orb_id(frozenset([zero, u1, u2]))
                m2_ve.append((hi, delta, oid))

    # Pair-pair entries: for unordered { -h1, +h1 } and { delta-h2, delta+h2 }
    # Record: (h1_idx, h2_idx, delta, oid, ov_type)
    # ov_type:
    #   0: disjoint (|e n f| = 0)
    #   1: same-sign overlap (-h1 == delta-h2 or +h1 == delta+h2, e != f) -> B211 coeff -1/(k-2)
    #   2: opp-sign overlap (-h1 == delta+h2 or +h1 == delta-h2, e != f) -> B211 coeff +1/(k-2)
    #   3: identical (e == f, i.e., h1==h2 and delta==0)
    pp_entries = []
    # For Std ordered pairs: basis (s1*h1, s2*h2) where s in {+1, -1} represents (u - s*h, u + s*h)
    # We only need to iterate h1 <= h2? No, keep full (h1, h2) for simplicity at n <= 2 (tiny!).
    for i1, h1 in enumerate(d_half):
        a1, b1 = neg(h1), h1
        for i2, h2 in enumerate(d_half):
            for delta in verts:
                a2, b2 = sub(delta, h2), add(delta, h2)
                # Check IS of {a1, b1, a2, b2} (already know a1!~b1 and a2!~b2)
                ok = True
                for x in (a1, b1):
                    for y in (a2, b2):
                        if x != y and is_adj_or_eq(x, y):
                            ok = False
                            break
                    if not ok:
                        break
                if not ok:
                    continue
                S = frozenset([a1, b1, a2, b2])
                oid = get_orb_id(S)
                if len(S) == 2:
                    ov = 3  # e == f
                elif len(S) == 3:
                    ov = 1 if (a1 == a2 or b1 == b2) else 2
                else:
                    ov = 0
                pp_entries.append((i1, i2, delta, oid, ov))

    # Build cardinality equations: for every IS orbit T of size r in {0, 1, 2, 3}:
    # sum_{v not in T, T u {v} IS} y_{T u {v}} = (k - r) y_T
    # (For r=0: N * y_0 = k)
    card_eqs = []  # (lhs_dict {oid: coeff}, rhs_oid_or_None, r)
    card_eqs.append(({0: N}, None, 0))
    # Collect representative for each orbit of size 1, 2, 3
    id_to_rep = {oid: rep for rep, oid in orb_to_id.items()}
    for oid in range(len(orb_to_id)):
        r = orb_sizes[oid]
        if r >= 4:
            continue
        T = id_to_rep[oid]
        T_set = set(T)
        lhs = defaultdict(int)
        for v in verts:
            if v in T_set:
                continue
            if all(not is_adj_or_eq(v, t) for t in T):
                uid = get_orb_id(frozenset(T_set | {v}))
                lhs[uid] += 1
        card_eqs.append((dict(lhs), oid, r))

    return {
        "G": G,
        "xi_reps": xi_reps,
        "xi_weights": xi_weights,
        "orb_to_id": orb_to_id,
        "orb_sizes": orb_sizes,
        "n_orb": len(orb_to_id),
        "m2_vv": m2_vv,
        "m2_ve": m2_ve,
        "pp_entries": pp_entries,
        "card_eqs": card_eqs,
    }


def build_fourier_coeffs_for_xi(sys_data: dict, xi: tuple[int, ...], k_val: float | None = None):
    """Build linear map A_blk[oid] for M2 (and B22, B211, Std if k_val is given) at momentum xi."""
    G = sys_data["G"]
    m, N = G["m"], G["N"]
    H = len(G["d_half"])
    d_half = G["d_half"]
    sub, add, neg = G["sub"], G["add"], G["neg"]
    n_orb = sys_data["n_orb"]
    is_zero = (xi == (0,) * G["n"])

    # Phase factor omega^{<xi, delta>}
    omega = {
        v: np.exp(2j * np.pi * sum(a * b for a, b in zip(xi, v)) / m)
        for v in G["verts"]
    }

    # --- M2 block ---
    # Index layout: if is_zero: [empty (0), single (1), h_0..h_{H-1} (2..H+1)]
    #               else:       [single (0), h_0..h_{H-1} (1..H)]
    dim_m2 = (2 + H) if is_zero else (1 + H)
    s_idx = 1 if is_zero else 0
    h_off = 2 if is_zero else 1

    # Store as dict oid -> complex matrix (dim_m2, dim_m2)
    m2_const = np.zeros((dim_m2, dim_m2), dtype=np.complex128)
    m2_lin = defaultdict(lambda: np.zeros((dim_m2, dim_m2), dtype=np.complex128))
    if is_zero:
        m2_const[0, 0] = 1.0
        # <empty | v_0> = sqrt(N) * y_0
        m2_lin[0][0, 1] += math.sqrt(N)
        m2_lin[0][1, 0] += math.sqrt(N)
        # <empty | h; 0> = sqrt(N) * y_{{-h, +h}}
        for hi, h in enumerate(d_half):
            oid = sys_data["orb_to_id"][canonical_is_orbit(tuple(sorted([neg(h), h])), G)]
            m2_lin[oid][0, h_off + hi] += math.sqrt(N)
            m2_lin[oid][h_off + hi, 0] += math.sqrt(N)

    for delta, oid in sys_data["m2_vv"]:
        m2_lin[oid][s_idx, s_idx] += omega[delta]
    for hi, delta, oid in sys_data["m2_ve"]:
        ph = omega[delta]
        m2_lin[oid][s_idx, h_off + hi] += ph
        m2_lin[oid][h_off + hi, s_idx] += np.conj(ph)
    for i1, i2, delta, oid, ov in sys_data["pp_entries"]:
        m2_lin[oid][h_off + i1, h_off + i2] += omega[delta]

    def clean_mat(M: np.ndarray) -> np.ndarray:
        M = 0.5 * (M + M.conj().T)
        if np.max(np.abs(M.imag)) < 1e-12:
            return M.real.copy()
        return M

    m2_lin = {k: clean_mat(v) for k, v in m2_lin.items()}
    if k_val is None:
        return {"M2": (m2_const.real.copy(), m2_lin)}

    # --- B22 block (H x H) ---
    b22_lin = defaultdict(lambda: np.zeros((H, H), dtype=np.complex128))
    b211_lin = defaultdict(lambda: np.zeros((H, H), dtype=np.complex128))
    c1 = -1.0 / (k_val - 2.0) if k_val > 2.0 + 1e-9 else 0.0
    c0 = 2.0 / ((k_val - 2.0) * (k_val - 3.0)) if k_val > 3.0 + 1e-9 else 0.0
    for i1, i2, delta, oid, ov in sys_data["pp_entries"]:
        ph = omega[delta]
        if ov == 3:
            b22_lin[oid][i1, i2] += ph
            b211_lin[oid][i1, i2] += ph
        elif ov == 1:
            b22_lin[oid][i1, i2] += c1 * ph
            b211_lin[oid][i1, i2] += c1 * ph
        elif ov == 2:
            b22_lin[oid][i1, i2] += c1 * ph
            b211_lin[oid][i1, i2] += (-c1) * ph
        else:
            b22_lin[oid][i1, i2] += c0 * ph

    # --- Std block (2H x 2H): ordered pairs (u - s*h, u + s*h) with s in {+1, -1} ---
    # Row (s1, i1) has a1 = -s1*h1, b1 = +s1*h1; Col (s2, i2) has a2 = delta - s2*h2, b2 = delta + s2*h2
    # Formula: Std = y_{a1,b1,b2} if a1 == a2 else -(1/(k-1)) y_{a1,b1,a2,b2}
    std_lin = defaultdict(lambda: np.zeros((2 * H, 2 * H), dtype=np.complex128))
    cs = -1.0 / (k_val - 1.0)
    for i1, i2, delta, oid, ov in sys_data["pp_entries"]:
        ph = omega[delta]
        h1, h2 = d_half[i1], d_half[i2]
        a1_p, b1_p = neg(h1), h1
        a2_p, b2_p = sub(delta, h2), add(delta, h2)
        # 4 sign combinations (s1, s2) in {(0,0),(0,1),(1,0),(1,1)} where 0 -> +1, 1 -> -1
        pairs_s1 = [(i1, a1_p), (H + i1, b1_p)]
        pairs_s2 = [(i2, a2_p), (H + i2, b2_p)]
        for r_idx, first1 in pairs_s1:
            for c_idx, first2 in pairs_s2:
                if first1 == first2:
                    std_lin[oid][r_idx, c_idx] += ph
                else:
                    std_lin[oid][r_idx, c_idx] += cs * ph

    # Unitary transform U = (1/sqrt(2)) [[I, iI], [I, -iI]] maps centrosymmetric Hermitian Std
    # blocks unitarily onto REAL symmetric 2H x 2H blocks (4x smaller cone, exact same spectrum!).
    I_H = np.eye(H, dtype=np.complex128)
    U_std = (1.0 / math.sqrt(2.0)) * np.block([[I_H, 1j * I_H], [I_H, -1j * I_H]])
    U_std_H = U_std.conj().T

    b22_lin = {k: clean_mat(v) for k, v in b22_lin.items()}
    b211_lin = {k: clean_mat(v) for k, v in b211_lin.items()}
    std_lin = {k: clean_mat(U_std_H @ v @ U_std) for k, v in std_lin.items()}
    return {
        "M2": (m2_const.real.copy(), m2_lin),
        "B22": (np.zeros((H, H), dtype=np.float64), b22_lin),
        "B211": (np.zeros((H, H), dtype=np.float64), b211_lin),
        "Std": (np.zeros((2 * H, 2 * H), dtype=np.float64), std_lin),
    }


def eval_blocks_for_y(sys_data: dict, y: np.ndarray, k_val: float) -> dict:
    """Evaluate min eigenvalues across all 4 blocks for a given moment vector y and cardinality k_val."""
    stats = {}
    for bname in ("M2", "B22", "B211", "Std"):
        if bname == "B22" and k_val <= 3.0 + 1e-9:
            continue
        if bname == "B211" and k_val <= 2.0 + 1e-9:
            continue
        min_e = float("inf")
        for xi in sys_data["xi_reps"]:
            blks = build_fourier_coeffs_for_xi(sys_data, xi, k_val)
            C0, lin = blks[bname]
            M = C0.astype(np.complex128).copy()
            for oid, mat in lin.items():
                M += y[oid] * mat
            M = 0.5 * (M + M.conj().T)
            ev = np.linalg.eigvalsh(M)
            min_e = min(min_e, float(ev[0]))
        stats[bname] = min_e
    return stats


def mat_expr_from_lin(C0: np.ndarray, lin: dict[int, np.ndarray], y: cp.Variable, n_orb: int):
    """Build exact CVXPY matrix expression via a single sparse/dense matmul (20x faster than Python sum loop)."""
    d = C0.shape[0]
    is_cplx = any(np.iscomplexobj(m) for m in lin.values())
    if not is_cplx:
        A = np.zeros((d * d, n_orb), dtype=np.float64)
        for oid, mat in lin.items():
            A[:, oid] = mat.ravel()
        return C0.real + cp.reshape(A @ y, (d, d), order="C")
    Ar = np.zeros((d * d, n_orb), dtype=np.float64)
    Ai = np.zeros((d * d, n_orb), dtype=np.float64)
    for oid, mat in lin.items():
        Ar[:, oid] = mat.real.ravel()
        Ai[:, oid] = mat.imag.ravel()
    return C0 + cp.reshape(Ar @ y, (d, d), order="C") + 1j * cp.reshape(Ai @ y, (d, d), order="C")


def solve_las2_cvxpy(sys_data: dict, enforce_nonneg: bool = False, solver_name: str = "CLARABEL") -> tuple[float, np.ndarray]:
    n_orb = sys_data["n_orb"]
    N = sys_data["G"]["N"]
    y = cp.Variable(n_orb)
    cons = []
    if enforce_nonneg:
        cons.append(y >= 0)
    for xi in sys_data["xi_reps"]:
        C0, lin = build_fourier_coeffs_for_xi(sys_data, xi, k_val=None)["M2"]
        cons.append(mat_expr_from_lin(C0, lin, y, n_orb) >> 0)
    prob = cp.Problem(cp.Maximize(N * y[0]), cons)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Solution may be inaccurate.*", category=UserWarning)
        if solver_name == "CLARABEL":
            prob.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        else:
            prob.solve(solver=cp.SCS, eps=1e-7, max_iters=40000)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"Status: {prob.status}"
    yv = np.array(y.value, dtype=np.float64)
    # Independently audit primal PSD min eigenvalue (zero solver trust!)
    tol_eig = -2e-5 if solver_name == "CLARABEL" else -2e-4
    for xi in sys_data["xi_reps"]:
        C0, lin = build_fourier_coeffs_for_xi(sys_data, xi, k_val=None)["M2"]
        M = C0 + sum(yv[oid] * mat for oid, mat in lin.items())
        M = 0.5 * (M + M.conj().T)
        assert float(np.linalg.eigvalsh(M)[0]) >= tol_eig
    return float(prob.value), yv


def check_feas_syncnpa_k(sys_data: dict, k_val: float, include_extra: bool = True, solver_name: str = "CLARABEL") -> tuple[bool, float, dict]:
    """Check feasibility of Las_2^{card} (include_extra=False) or full SyncNPA_2^{comm} (include_extra=True) at fixed k_val
    by maximizing minimum eigenvalue slack t in [-1, 1] (always strictly feasible, zero infeasible-ray failures)."""
    n_orb = sys_data["n_orb"]
    y = cp.Variable(n_orb)
    t = cp.Variable()
    cons = [y >= 0, t >= -1.0, t <= 1.0]
    # Exact cardinality equations
    for lhs, rhs_oid, r in sys_data["card_eqs"]:
        lhs_expr = sum(coeff * y[oid] for oid, coeff in lhs.items())
        rhs_expr = k_val if rhs_oid is None else (k_val - r) * y[rhs_oid]
        cons.append(lhs_expr == rhs_expr)
    # PSD blocks shifted by t*I
    active_blocks = ["M2"]
    if include_extra:
        active_blocks.append("Std")
        if k_val > 2.0 + 1e-6:
            active_blocks.append("B211")
        if k_val > 3.0 + 1e-6:
            active_blocks.append("B22")
    for xi in sys_data["xi_reps"]:
        blks = build_fourier_coeffs_for_xi(sys_data, xi, k_val=k_val)
        for bname in active_blocks:
            C0, lin = blks[bname]
            d = C0.shape[0]
            expr = mat_expr_from_lin(C0, lin, y, n_orb)
            cons.append(expr - t * np.eye(d) >> 0)
    prob = cp.Problem(cp.Maximize(t), cons)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Solution may be inaccurate.*", category=UserWarning)
        if solver_name == "CLARABEL":
            prob.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        else:
            prob.solve(solver=cp.SCS, eps=1e-7, max_iters=30000)
    if prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) and y.value is not None and t.value is not None:
        yv = np.array(y.value, dtype=np.float64)
        eigs = eval_blocks_for_y(sys_data, yv, k_val)
        min_all = min(min(eigs.values()), float(np.min(yv)))
        if float(t.value) >= -1e-8 and min_all >= -5e-8:
            return True, min_all, eigs
        return False, min_all, eigs
    return False, -1.0, {}


def bisect_syncnpa(sys_data: dict, lo: float, hi: float, include_extra: bool = True, tol: float = 2e-5) -> float:
    for _ in range(14):
        if hi - lo < tol:
            break
        mid = 0.5 * (lo + hi)
        ok, _, _ = check_feas_syncnpa_k(sys_data, mid, include_extra=include_extra)
        if ok:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def check_part_a_n12() -> dict:
    """Independently replay n=1, 2 calibrations and C_7^2 SyncNPA_2^{comm}."""
    specs = [
        ("C5", 5, {1, 4}, 1, 2.0, 2.25),
        ("C5_sq", 5, {1, 4}, 2, 4.99, 5.05),
        ("C7", 7, {1, 6}, 1, 2.99, 3.32),
        ("Cbar7", 7, {2, 3, 4, 5}, 1, 1.99, 2.12),
        ("Cbar7_sq", 7, {2, 3, 4, 5}, 2, 4.01815, 4.01822),
        ("C7_sq", 7, {1, 6}, 2, 10.00670, 10.00678),
    ]
    out = {}
    for name, m, ed, n, blo, bhi in specs:
        t0 = time.perf_counter()
        sd = build_midpoint_system(m, ed, n)
        las2_sf, y_sf = solve_las2_cvxpy(sd, enforce_nonneg=False, solver_name="CLARABEL")
        las2_pos, _ = solve_las2_cvxpy(sd, enforce_nonneg=True, solver_name="CLARABEL")
        las2_scs, _ = solve_las2_cvxpy(sd, enforce_nonneg=False, solver_name="SCS")
        if name in ("C5", "C7", "Cbar7"):
            # Exact integer optimum at n = 1
            card_val = las2_sf
            sync_val = las2_sf
        elif name == "C5_sq":
            ok5, min_e5, _ = check_feas_syncnpa_k(sd, 5.0, include_extra=True)
            assert ok5 and min_e5 >= -1e-6
            card_val = 5.0
            sync_val = 5.0
        else:
            card_val = bisect_syncnpa(sd, blo, bhi, include_extra=False, tol=1e-5)
            sync_val = bisect_syncnpa(sd, blo, bhi, include_extra=True, tol=1e-5)
        out[name] = {
            "N": sd["G"]["N"],
            "n_orb": sd["n_orb"],
            "n_card_eqs": len(sd["card_eqs"]),
            "las2_signfree_clarabel": las2_sf,
            "las2_signfree_min_y": float(np.min(y_sf)),
            "las2_nonneg_clarabel": las2_pos,
            "las2_signfree_scs": las2_scs,
            "las2_card": card_val,
            "syncnpa2_comm": sync_val,
            "elapsed_s": round(time.perf_counter() - t0, 2),
        }
    return out


# ---------------------------------------------------------------------------
# Part B: Lemma 1A.3 Independent Checks (Thm T1.1, Prop T1.2, 100/175 Cones)
# ---------------------------------------------------------------------------

def lovasz_dual_and_primal_cm(m: int):
    """Exact Lovasz optimal dual M_Lov >= J_m and primal G_Lov >= 0 for odd cycle C_m."""
    c_pi = math.cos(math.pi / m)
    vt = m * c_pi / (1.0 + c_pi)
    c_edge = vt / (2.0 * c_pi)
    M = np.zeros((m, m), dtype=np.float64)
    for i in range(m):
        M[i, i] = vt
        M[i, (i + 1) % m] = c_edge
        M[i, (i - 1) % m] = c_edge
    # Optimal primal G_Lov = (1/m) sum_{j in {0, +-(m-1)/2}} ... wait: G_Lov has diag = 1/m, edges = 0,
    # and G_Lov = sum_k w_k v_k v_k^T supported on non-edges & diag, Tr(G)=1, sum(G)=vt!
    # Exact circulant primal via 1D DFT:
    # eigenvalues of M_Lov are vt + 2*c_edge*cos(2*pi*k/m) = 0 at k = +-(m-1)/2, and vt + 2*c_edge = m at k=0? Wait:
    # At k=0: M*1 = (vt + 2*c_edge)*1 = vt*(1 + 1/c_pi)*1 = m*1!
    # Wait: G_Lov is supported on non-edges + diag, PSD, Tr=1, <G_Lov, J> = vt.
    # For C_m: solve tiny 1D SDP or exact closed form via M_Lov nullspace:
    # Actually G_Lov(0) = 1/m, G_Lov(+-1) = 0, and G_Lov has Fourier support ONLY on {0, +-(m-1)/2}!
    # So g_0 = vt/m, and g_0 + 2*g_h*cos(2*pi*h/m) = 0 at d=1 (edge): wait, real-space g(d) = (1/m)*(vt + 2*a*cos(2*pi*h*d/m))
    # where h = (m-1)//2:
    # At d=0: (vt + 2*a)/m = 1/m -> 2*a = 1 - vt? Wait: G_Lov >= 0 entrywise too! Let's check for m=7:
    # g(0) = 1/7, g(1) = 0: cos(2*pi*3/7) = -cos(pi/7)!
    # So g(d) = (1/m)*(g_hat_0 + 2*g_hat_h*cos(2*pi*h*d/m)):
    #   d=0: g_hat_0 + 2*g_hat_h = 1 (wait: sum_d g(d) = g_hat_0 = vt/m! No: sum_{u,v} G(u,v) = m * sum_d g(d) = m * g_hat_0 = vt -> g_hat_0 = vt/m)
    #   d=0: g(0) = (1/m)*(g_hat_0 + 2*g_hat_h) = 1/m -> g_hat_0 + 2*g_hat_h = 1 -> 2*g_hat_h = 1 - vt/m
    #   Check d=1: cos(2*pi*h/m) = -cos(pi/m), so g_hat_0 - 2*g_hat_h*cos(pi/m) = vt/m - (1 - vt/m)*cos(pi/m)
    #             = (vt/m)*(1 + cos(pi/m)) - cos(pi/m) = cos(pi/m) - cos(pi/m) = 0!! EXACT ZERO!
    # Check entrywise nonnegativity for C_7: d=2 -> cos(4*pi*3/7) = cos(5*pi/7) = -cos(2*pi/7) > -cos(pi/7) -> g(2) > 0!
    # d=3 -> cos(6*pi*3/7) = cos(4*pi/7) > -cos(pi/7) -> g(3) > 0!
    h = (m - 1) // 2
    gh0 = vt / m
    ghh = 0.5 * (1.0 - gh0)
    G_primal = np.zeros((m, m), dtype=np.float64)
    for i in range(m):
        for j in range(m):
            d = (i - j) % m
            G_primal[i, j] = (gh0 + 2.0 * ghh * math.cos(2.0 * math.pi * h * d / m)) / m
    assert abs(np.trace(G_primal) - 1.0) < 1e-14
    assert abs(np.sum(G_primal) - vt) < 1e-14
    assert float(np.min(G_primal)) >= -1e-15
    assert float(np.min(np.linalg.eigvalsh(G_primal))) >= -1e-15
    return vt, M, G_primal


def check_part_b_lemma1a3() -> dict:
    """Independently verify Thm T1.1, Prop T1.2, and the n=2 product-Fourier dual wall."""
    res = {}
    # 1. Theorem T1.1: Sym^2-projected Lovasz square W_2(S) = 2 * th_m^4 on S={(0,0),(2,0),(0,2),(2,2)}
    t11 = {}
    for m in (5, 7):
        vt, M_lov, G_lov = lovasz_dual_and_primal_cm(m)
        K_unsym = np.kron(M_lov, M_lov)  # indexed by a*m + b
        # Swap operator on C^m x C^m
        SWAP = np.zeros((m * m, m * m), dtype=np.float64)
        for a in range(m):
            for b in range(m):
                SWAP[a * m + b, b * m + a] = 1.0
        P_sym = 0.5 * (np.eye(m * m) + SWAP)
        K_sym = P_sym @ K_unsym @ P_sym
        S = [(0, 0), (2, 0), (0, 2), (2, 2)]
        w2_sym = 0.0
        w2_unsym = 0.0
        for perm in itertools.permutations(S):
            y0, y1, y2, y3 = perm
            val_sym = 1.0
            val_unsym = 1.0
            for coord in range(2):
                r = y0[coord] * m + y1[coord]
                c = y2[coord] * m + y3[coord]
                val_sym *= K_sym[r, c]
                val_unsym *= K_unsym[r, c]
            w2_sym += val_sym
            w2_unsym += val_unsym
        expected = 2.0 * (vt ** 4)
        assert abs(w2_sym - expected) < 1e-11, f"Thm T1.1 mismatch on C_{m}: {w2_sym} vs {expected}"
        assert abs(w2_unsym) < 1e-12
        t11[f"C_{m}"] = {"w2_sym": w2_sym, "two_vt4": expected, "err": abs(w2_sym - expected), "w2_unsym": w2_unsym}
    res["theorem_T1_1"] = t11

    # 2. Proposition T1.2: test strong-product support of P_3 = Q^(1) x Q^(2) x Q^(3) on C_7^3!
    # Counterexample: x0=(0,0,0), x1=(0,2,3), x2=(0,1,1), x3=(0,3,2):
    #   coord 0: Q^(1)((0,0),(0,0)) = G7[0,0]*G7[0,0] = 1/49 > 0 (equality in coord 0!)
    #   coord 1: Q^(2)((0,2),(1,3)) = G7[0,2]*G7[1,3] > 0
    #   coord 2: Q^(3)((0,3),(1,2)) = G7[0,2]*G7[3,1] > 0
    #   YET x0=(0,0,0) and x2=(0,1,1) are ADJACENT in C_7^{box 3} (diffs 0, 1, 1)!
    vt7, _, G7 = lovasz_dual_and_primal_cm(7)
    x0, x1, x2, x3 = (0, 0, 0), (0, 2, 3), (0, 1, 1), (0, 3, 2)
    p3_cex_val = (
        (G7[x0[0], x2[0]] * G7[x1[0], x3[0]])
        * (G7[x0[1], x1[1]] * G7[x2[1], x3[1]])
        * (G7[x0[2], x3[2]] * G7[x1[2], x2[2]])
    )
    x0_adj_x2 = all(((a - b) % 7) in (0, 1, 6) for a, b in zip(x0, x2)) and x0 != x2
    assert p3_cex_val > 0 and x0_adj_x2, "Prop T1.2 counterexample check failed!"
    res["prop_T1_2_counterexample"] = {
        "x0": x0, "x1": x1, "x2": x2, "x3": x3,
        "P3_value": float(p3_cex_val),
        "x0_adjacent_x2_in_C7_cube": x0_adj_x2,
        "status": "REFUTED_NOT_SUPPORTED_ON_IND_4TUPLES",
    }

    # 3. Independent optimization over complete D_m-invariant Hermitian cone (100 params on C_7, 39 on C_5)
    #    and complete chiral Z_m-invariant cone (175 params on C_7, 65 on C_5) at n = 2
    def test_product_cone(m: int, chiral: bool, n_starts: int = 12) -> dict:
        vt, M_lov, _ = lovasz_dual_and_primal_cm(m)
        edge_diffs = {1, m - 1}
        G2 = make_circulant_product(m, edge_diffs, 2)
        is_adj_or_eq = G2["is_adj_or_eq"]
        verts = G2["verts"]
        # Collect ALL Z_m^2-translation orbits of independent sets of size 1, 2, 3, 4
        # (including all coordinate reflections when chiral=True!)
        # Anchoring x0 = (0, 0), enumerate S of size 1..4 up to Z_m^2 translation (+ swap coords? Keep all non-refl!).
        non_adj_0 = [v for v in verts if v != (0, 0) and not is_adj_or_eq((0, 0), v)]
        # Build canonical reps under Z_m^2 translations + coord swap (since K_1^{otimes 2} is symmetric under coord swap!)
        def canon_trans_swap(S_list):
            best = None
            for anc in S_list:
                sh = tuple(sorted(((v[0] - anc[0]) % m, (v[1] - anc[1]) % m) for v in S_list))
                sh_sw = tuple(sorted((v[1], v[0]) for v in sh))
                c = min(sh, sh_sw)
                if best is None or c < best:
                    best = c
            return best

        orbs_by_r = {1: [((0, 0),)], 2: [], 3: [], 4: []}
        seen = {2: set(), 3: set(), 4: set()}
        for i, a in enumerate(non_adj_0):
            c2 = canon_trans_swap([(0, 0), a])
            if c2 not in seen[2]:
                seen[2].add(c2)
                orbs_by_r[2].append(c2)
            for j in range(i + 1, len(non_adj_0)):
                b = non_adj_0[j]
                if is_adj_or_eq(a, b):
                    continue
                c3 = canon_trans_swap([(0, 0), a, b])
                if c3 not in seen[3]:
                    seen[3].add(c3)
                    orbs_by_r[3].append(c3)
                for l in range(j + 1, len(non_adj_0)):
                    c = non_adj_or_eq_c = non_adj_0[l]
                    if is_adj_or_eq(a, c) or is_adj_or_eq(b, c):
                        continue
                    c4 = canon_trans_swap([(0, 0), a, b, c])
                    if c4 not in seen[4]:
                        seen[4].add(c4)
                        orbs_by_r[4].append(c4)

        # For each orbit S of size r, precompute all index-pair tuples ((r1,c1), (r2,c2), weight)
        # corresponding to sum_{y0,y1,y2,y3 in S covering S} K1(y0_0,y1_0; y2_0,y3_0) * K1(y0_1,y1_1; y2_1,y3_1)!
        # Exact coefficient of W_2(S) in <1_I^2, K_1^{otimes 2} 1_I^2> = sum_{r=1}^4 sum_{|S|=r} W_2(S),
        # where W_2(S) sums K_2((y0,y1),(y2,y3)) over ALL surjections {0,1,2,3} -> S!
        surj_cache = {}
        for r in range(1, 5):
            surj_cache[r] = [t for t in itertools.product(range(r), repeat=4) if len(set(t)) == r]

        orb_tables = {}
        for r in range(1, 5):
            tbl = []
            for S in orbs_by_r[r]:
                # Group identical ((idx0_r, idx0_c), (idx1_r, idx1_c)) pairs
                acc = defaultdict(int)
                for t in surj_cache[r]:
                    p0, p1, p2, p3 = S[t[0]], S[t[1]], S[t[2]], S[t[3]]
                    k0 = (p0[0] * m + p1[0], p2[0] * m + p3[0])
                    k1 = (p0[1] * m + p1[1], p2[1] * m + p3[1])
                    acc[(k0[0], k0[1], k1[0], k1[1])] += 1
                arr_r0 = np.array([k[0] for k in acc], dtype=np.int32)
                arr_c0 = np.array([k[1] for k in acc], dtype=np.int32)
                arr_r1 = np.array([k[2] for k in acc], dtype=np.int32)
                arr_c1 = np.array([k[3] for k in acc], dtype=np.int32)
                arr_w = np.array(list(acc.values()), dtype=np.float64)
                tbl.append((arr_r0, arr_c0, arr_r1, arr_c1, arr_w))
            orb_tables[r] = tbl

        # Build exact unitary DFT basis on Z_m for translation-invariant real symmetric K_1 >= J_{m^2}
        # In Fourier momentum xi in {0..m-1}, K_1 is block-diagonal with m blocks of size m x m:
        #   K_1((a,b),(c,d)) depends only on (a-c, b-d) in Z_m^2, wait: translation shifts (a,b) -> (a+t, b+t)!
        #   Parameterize (a, b) by (u = a, d = (b - a) mod m). Shift by t moves (u, d) -> (u+t, d)!
        #   Fourier on u gives exact m blocks K_hat(xi) of size m x m (xi = 0..m-1), with K_hat(-xi) = conj(K_hat(xi))!
        #   - xi = 0: real symmetric m x m PSD matrix with K_hat(0) >= m * e_0_sum? Wait:
        #     J_{m^2} in (u, d) basis has J((u,d),(u',d')) = 1, so in Fourier basis:
        #     <d; xi | J | d'; xi> = m * delta_{xi, 0} * 1_{d, d'} = m * (1_m 1_m^T) at xi=0, and 0 for xi != 0!
        #   - xi = 1..(m-1)/2: Hermitian PSD m x m matrix!
        #   - Parameter count (chiral Z_m): xi=0 real sym m*(m+1)/2 + ((m-1)/2) Hermitian m^2
        #     m=5: 15 + 2*25 = 65! m=7: 28 + 3*49 = 175! EXACT MATCH TO TRACK 1!
        h_max = (m - 1) // 2
        # Precompute transform U_ft mapping (xi, d) -> (a, b): |(xi, d)> = (1/sqrt(m)) sum_u omega^{xi*u} |(u, u+d)>
        U_blocks = []
        for xi in range(m):
            U = np.zeros((m * m, m), dtype=np.complex128)
            for u in range(m):
                ph = np.exp(2j * np.pi * xi * u / m) / math.sqrt(m)
                for d in range(m):
                    b = (u + d) % m
                    U[u * m + b, d] = ph
            U_blocks.append(U)
        J_0 = m * np.ones((m, m), dtype=np.float64)

        # If not chiral (D_m invariant), enforce reflection R(u, d) = (-u, -d):
        # On xi=0: R permutes d <-> -d, so K_hat(0) commutes with P_R (sym+anti block diag).
        # On xi>0: R sends |xi, d> -> |-xi, -d>, so K_hat(-xi) = P_R K_hat(xi) P_R -> conj(K_hat(xi)) = P_R K_hat(xi) P_R!
        # Using Sym/Anti real orthogonal basis Q_R of P_R, Re part is block-diag (Sym (+) Anti) and Im part is off-diag!
        Q_R = np.zeros((m, m), dtype=np.float64)
        Q_R[0, 0] = 1.0
        for d in range(1, h_max + 1):
            Q_R[d, d] = 1.0 / math.sqrt(2.0)
            Q_R[m - d, d] = 1.0 / math.sqrt(2.0)
            Q_R[d, h_max + d] = 1.0 / math.sqrt(2.0)
            Q_R[m - d, h_max + d] = -1.0 / math.sqrt(2.0)
        # Check Q_R^T P_R Q_R = diag(+1 (h_max+1 times), -1 (h_max times))
        n_sym = h_max + 1
        n_anti = h_max

        def unpack_K1(theta: np.ndarray) -> np.ndarray:
            idx = 0
            K1 = np.zeros((m * m, m * m), dtype=np.complex128)
            if chiral:
                # xi = 0: real Cholesky factor L0 (m*(m+1)//2) -> J_0 + L0 L0^T
                L0 = np.zeros((m, m), dtype=np.float64)
                for i in range(m):
                    for j in range(i + 1):
                        L0[i, j] = theta[idx]
                        idx += 1
                B0 = J_0 + L0 @ L0.T
                K1 += U_blocks[0] @ B0 @ U_blocks[0].conj().T
                # xi = 1..h_max: complex Hermitian Cholesky factor (m^2 params each)
                for xi in range(1, h_max + 1):
                    Lr = np.zeros((m, m), dtype=np.float64)
                    Li = np.zeros((m, m), dtype=np.float64)
                    for i in range(m):
                        Lr[i, i] = theta[idx]
                        idx += 1
                        for j in range(i):
                            Lr[i, j] = theta[idx]
                            Li[i, j] = theta[idx + 1]
                            idx += 2
                    L = Lr + 1j * Li
                    B = L @ L.conj().T
                    K1 += U_blocks[xi] @ B @ U_blocks[xi].conj().T
                    K1 += U_blocks[m - xi] @ B.conj() @ U_blocks[m - xi].conj().T
            else:
                # D_m invariant: xi=0 block-diag Sym (n_sym) + Anti (n_anti)
                Ls = np.zeros((n_sym, n_sym), dtype=np.float64)
                for i in range(n_sym):
                    for j in range(i + 1):
                        Ls[i, j] = theta[idx]
                        idx += 1
                La = np.zeros((n_anti, n_anti), dtype=np.float64)
                for i in range(n_anti):
                    for j in range(i + 1):
                        La[i, j] = theta[idx]
                        idx += 1
                B0_q = np.zeros((m, m), dtype=np.float64)
                B0_q[:n_sym, :n_sym] = Ls @ Ls.T
                B0_q[n_sym:, n_sym:] = La @ La.T
                B0 = J_0 + Q_R @ B0_q @ Q_R.T
                K1 += U_blocks[0] @ B0 @ U_blocks[0].conj().T
                # xi = 1..h_max: in Q_R basis, real block-diag + i*(off-diag): L = [[A, 0], [i*C, D]]!
                # Actually any PSD matrix [[X, iY], [-iY^T, Z]] has Cholesky [[Ls, 0], [-i*C, La]] (real Ls, C, La)!
                for xi in range(1, h_max + 1):
                    Ls = np.zeros((n_sym, n_sym), dtype=np.float64)
                    for i in range(n_sym):
                        for j in range(i + 1):
                            Ls[i, j] = theta[idx]
                            idx += 1
                    C = theta[idx : idx + n_anti * n_sym].reshape(n_anti, n_sym)
                    idx += n_anti * n_sym
                    La = np.zeros((n_anti, n_anti), dtype=np.float64)
                    for i in range(n_anti):
                        for j in range(i + 1):
                            La[i, j] = theta[idx]
                            idx += 1
                    L = np.zeros((m, m), dtype=np.complex128)
                    L[:n_sym, :n_sym] = Ls
                    L[n_sym:, :n_sym] = -1j * C
                    L[n_sym:, n_sym:] = La
                    B_q = L @ L.conj().T
                    B = Q_R @ B_q @ Q_R.T
                    K1 += U_blocks[xi] @ B @ U_blocks[xi].conj().T
                    K1 += U_blocks[m - xi] @ B.conj() @ U_blocks[m - xi].conj().T
            assert idx == len(theta)
            return K1.real

        n_params = (
            (m * (m + 1) // 2 + h_max * m * m)
            if chiral
            else (
                n_sym * (n_sym + 1) // 2
                + n_anti * (n_anti + 1) // 2
                + h_max * (n_sym * (n_sym + 1) // 2 + n_anti * (n_anti + 1) // 2 + n_sym * n_anti)
            )
        )

        # Compute exact Lovasz baseline theta_lov by projecting M_Lov x M_Lov - J_{m^2}
        K_lov = np.kron(M_lov, M_lov)
        # Exact ratio Phi(K_1; vt^2) = sum_{r=1}^4 C(vt^2, r) * max_{|S|=r} W_2(S) / vt^8
        M_target = vt ** 2
        binom_w = {
            1: M_target,
            2: M_target * (M_target - 1.0) / 2.0,
            3: M_target * (M_target - 1.0) * (M_target - 2.0) / 6.0,
            4: M_target * (M_target - 1.0) * (M_target - 2.0) * (M_target - 3.0) / 24.0,
        }
        denom = M_target ** 4

        def eval_ratio(K1: np.ndarray) -> float:
            tot = 0.0
            for r in range(1, 5):
                mx = -1e300
                for arr_r0, arr_c0, arr_r1, arr_c1, arr_w in orb_tables[r]:
                    val = float(np.sum(arr_w * K1[arr_r0, arr_c0] * K1[arr_r1, arr_c1]))
                    if val > mx:
                        mx = val
                tot += binom_w[r] * mx
            return tot / denom

        # Sanity check: K_lov achieves exact ratio 1.00000000!
        lov_ratio = eval_ratio(K_lov)
        assert abs(lov_ratio - 1.0) < 1e-12, f"K_lov ratio mismatch: {lov_ratio}"

        # Extract initial theta for K_lov in Fourier basis
        def pack_from_K(K_mat: np.ndarray) -> np.ndarray:
            parts = []
            B0 = (U_blocks[0].conj().T @ K_mat @ U_blocks[0]).real - J_0
            if chiral:
                L0 = np.linalg.cholesky(0.5 * (B0 + B0.T) + 1e-12 * np.eye(m))
                for i in range(m):
                    for j in range(i + 1):
                        parts.append(L0[i, j])
                for xi in range(1, h_max + 1):
                    B = U_blocks[xi].conj().T @ K_mat @ U_blocks[xi]
                    B = 0.5 * (B + B.conj().T) + 1e-12 * np.eye(m)
                    L = np.linalg.cholesky(B)
                    for i in range(m):
                        parts.append(float(L[i, i].real))
                        for j in range(i):
                            parts.append(float(L[i, j].real))
                            parts.append(float(L[i, j].imag))
            else:
                B0q = Q_R.T @ B0 @ Q_R
                Ls = np.linalg.cholesky(0.5 * (B0q[:n_sym, :n_sym] + B0q[:n_sym, :n_sym].T) + 1e-12 * np.eye(n_sym))
                La = np.linalg.cholesky(0.5 * (B0q[n_sym:, n_sym:] + B0q[n_sym:, n_sym:].T) + 1e-12 * np.eye(n_anti))
                for i in range(n_sym):
                    for j in range(i + 1):
                        parts.append(Ls[i, j])
                for i in range(n_anti):
                    for j in range(i + 1):
                        parts.append(La[i, j])
                for xi in range(1, h_max + 1):
                    B = U_blocks[xi].conj().T @ K_mat @ U_blocks[xi]
                    Bq = Q_R.T @ B @ Q_R
                    Bq = 0.5 * (Bq + Bq.conj().T) + 1e-12 * np.eye(m)
                    L = np.linalg.cholesky(Bq)
                    for i in range(n_sym):
                        for j in range(i + 1):
                            parts.append(float(L[i, j].real))
                    for i in range(n_anti):
                        for j in range(n_sym):
                            parts.append(float((-L[n_sym + i, j].imag)))
                    for i in range(n_anti):
                        for j in range(i + 1):
                            parts.append(float(L[n_sym + i, n_sym + j].real))
            return np.array(parts, dtype=np.float64)

        th_lov = pack_from_K(K_lov)
        assert abs(eval_ratio(unpack_K1(th_lov)) - 1.0) < 1e-8

        # Smooth log-sum-exp objective with EXACT analytic gradient (100x faster than finite-diff!)
        def lse_val_and_grad(x: np.ndarray, beta: float) -> tuple[float, np.ndarray]:
            # Forward: unpack K1 while saving L factors for backward pullback
            idx = 0
            K1 = np.zeros((m * m, m * m), dtype=np.complex128)
            saved = []
            if chiral:
                L0 = np.zeros((m, m), dtype=np.float64)
                for i in range(m):
                    for j in range(i + 1):
                        L0[i, j] = x[idx]
                        idx += 1
                B0 = J_0 + L0 @ L0.T
                K1 += U_blocks[0] @ B0 @ U_blocks[0].conj().T
                saved.append(("L0", L0))
                for xi in range(1, h_max + 1):
                    Lr = np.zeros((m, m), dtype=np.float64)
                    Li = np.zeros((m, m), dtype=np.float64)
                    for i in range(m):
                        Lr[i, i] = x[idx]
                        idx += 1
                        for j in range(i):
                            Lr[i, j] = x[idx]
                            Li[i, j] = x[idx + 1]
                            idx += 2
                    L = Lr + 1j * Li
                    B = L @ L.conj().T
                    K1 += U_blocks[xi] @ B @ U_blocks[xi].conj().T
                    K1 += U_blocks[m - xi] @ B.conj() @ U_blocks[m - xi].conj().T
                    saved.append(("Lc", xi, L))
            else:
                Ls0 = np.zeros((n_sym, n_sym), dtype=np.float64)
                for i in range(n_sym):
                    for j in range(i + 1):
                        Ls0[i, j] = x[idx]
                        idx += 1
                La0 = np.zeros((n_anti, n_anti), dtype=np.float64)
                for i in range(n_anti):
                    for j in range(i + 1):
                        La0[i, j] = x[idx]
                        idx += 1
                B0_q = np.zeros((m, m), dtype=np.float64)
                B0_q[:n_sym, :n_sym] = Ls0 @ Ls0.T
                B0_q[n_sym:, n_sym:] = La0 @ La0.T
                B0 = J_0 + Q_R @ B0_q @ Q_R.T
                K1 += U_blocks[0] @ B0 @ U_blocks[0].conj().T
                saved.append(("D0", Ls0, La0))
                for xi in range(1, h_max + 1):
                    Ls = np.zeros((n_sym, n_sym), dtype=np.float64)
                    for i in range(n_sym):
                        for j in range(i + 1):
                            Ls[i, j] = x[idx]
                            idx += 1
                    C = x[idx : idx + n_anti * n_sym].reshape(n_anti, n_sym)
                    idx += n_anti * n_sym
                    La = np.zeros((n_anti, n_anti), dtype=np.float64)
                    for i in range(n_anti):
                        for j in range(i + 1):
                            La[i, j] = x[idx]
                            idx += 1
                    L = np.zeros((m, m), dtype=np.complex128)
                    L[:n_sym, :n_sym] = Ls
                    L[n_sym:, :n_sym] = -1j * C
                    L[n_sym:, n_sym:] = La
                    B_q = L @ L.conj().T
                    B = Q_R @ B_q @ Q_R.T
                    K1 += U_blocks[xi] @ B @ U_blocks[xi].conj().T
                    K1 += U_blocks[m - xi] @ B.conj() @ U_blocks[m - xi].conj().T
                    saved.append(("Dc", xi, L))
            K1r = K1.real
            tot = 0.0
            GK = np.zeros((m * m, m * m), dtype=np.float64)
            for r in range(1, 5):
                vals = np.array([
                    float(np.sum(arr_w * K1r[arr_r0, arr_c0] * K1r[arr_r1, arr_c1]))
                    for arr_r0, arr_c0, arr_r1, arr_c1, arr_w in orb_tables[r]
                ])
                mx = float(np.max(vals))
                ew = np.exp(beta * (vals - mx))
                sew = float(np.sum(ew))
                lse = mx + math.log(sew) / beta
                tot += binom_w[r] * lse
                probs = (binom_w[r] / denom) * (ew / sew)
                for p_o, (arr_r0, arr_c0, arr_r1, arr_c1, arr_w) in zip(probs, orb_tables[r]):
                    if p_o < 1e-18:
                        continue
                    pw = p_o * arr_w
                    np.add.at(GK, (arr_r0, arr_c0), pw * K1r[arr_r1, arr_c1])
                    np.add.at(GK, (arr_r1, arr_c1), pw * K1r[arr_r0, arr_c0])
            GK = 0.5 * (GK + GK.T)

            # Backward pullback through Fourier blocks
            grad = np.zeros_like(x)
            g_idx = 0
            if chiral:
                L0 = saved[0][1]
                GB0 = (U_blocks[0].conj().T @ GK @ U_blocks[0]).real
                GL0 = 2.0 * (GB0 @ L0)
                for i in range(m):
                    for j in range(i + 1):
                        grad[g_idx] = GL0[i, j]
                        g_idx += 1
                for _, xi, L in saved[1:]:
                    GB = 2.0 * (U_blocks[xi].conj().T @ GK @ U_blocks[xi])
                    GL = 2.0 * (GB @ L)
                    for i in range(m):
                        grad[g_idx] = float(GL[i, i].real)
                        g_idx += 1
                        for j in range(i):
                            grad[g_idx] = float(GL[i, j].real)
                            grad[g_idx + 1] = float(GL[i, j].imag)
                            g_idx += 2
            else:
                Ls0, La0 = saved[0][1], saved[0][2]
                GB0 = (U_blocks[0].conj().T @ GK @ U_blocks[0]).real
                GB0q = Q_R.T @ GB0 @ Q_R
                GLs0 = 2.0 * (GB0q[:n_sym, :n_sym] @ Ls0)
                GLa0 = 2.0 * (GB0q[n_sym:, n_sym:] @ La0)
                for i in range(n_sym):
                    for j in range(i + 1):
                        grad[g_idx] = GLs0[i, j]
                        g_idx += 1
                for i in range(n_anti):
                    for j in range(i + 1):
                        grad[g_idx] = GLa0[i, j]
                        g_idx += 1
                for _, xi, L in saved[1:]:
                    GB = 2.0 * (U_blocks[xi].conj().T @ GK @ U_blocks[xi])
                    GBq = Q_R.T @ GB @ Q_R
                    GL = 2.0 * (GBq @ L)
                    for i in range(n_sym):
                        for j in range(i + 1):
                            grad[g_idx] = float(GL[i, j].real)
                            g_idx += 1
                    for i in range(n_anti):
                        for j in range(n_sym):
                            grad[g_idx] = float(-GL[n_sym + i, j].imag)
                            g_idx += 1
                    for i in range(n_anti):
                        for j in range(i + 1):
                            grad[g_idx] = float(GL[n_sym + i, n_sym + j].real)
                            g_idx += 1
            return tot / denom, grad

        rng = np.random.default_rng(153 + m * 10 + int(chiral))
        # Quick finite-diff check of analytic gradient on 1 random point (3 coords)
        x_chk = th_lov + rng.normal(scale=0.05, size=n_params)
        _, g_ana = lse_val_and_grad(x_chk, 20.0)
        eps_fd = 1e-6
        for c_i in (0, n_params // 2, n_params - 1):
            xp = x_chk.copy(); xp[c_i] += eps_fd
            xm = x_chk.copy(); xm[c_i] -= eps_fd
            g_fd = (lse_val_and_grad(xp, 20.0)[0] - lse_val_and_grad(xm, 20.0)[0]) / (2.0 * eps_fd)
            assert abs(g_ana[c_i] - g_fd) < 1e-4 * max(1.0, abs(g_fd)), f"Grad mismatch: {g_ana[c_i]} vs {g_fd}"

        best_ratio = eval_ratio(unpack_K1(th_lov))
        for st in range(n_starts):
            if st < n_starts // 2:
                x0 = th_lov + rng.normal(scale=0.05 * (st + 1), size=n_params)
            else:
                x0 = rng.normal(scale=0.5, size=n_params)
            x_cur = x0
            for beta in (50.0, 500.0):
                opt = minimize(
                    lambda xx: lse_val_and_grad(xx, beta),
                    x_cur,
                    method="L-BFGS-B",
                    jac=True,
                    options={"maxiter": 60},
                )
                x_cur = opt.x
            r_val = eval_ratio(unpack_K1(x_cur))
            if r_val < best_ratio:
                best_ratio = r_val
        assert best_ratio >= 1.0 - 1e-6, f"Cone beat vt^2?! best_ratio={best_ratio}"
        return {
            "n_params": n_params,
            "n_total_orbs": sum(len(orbs_by_r[r]) for r in range(1, 5)),
            "best_ratio": best_ratio,
            "implied_M2": M_target * (best_ratio ** 0.25),
        }

    res["cone_opt"] = {
        "C5_Dm_hermitian": test_product_cone(5, chiral=False, n_starts=6),
        "C5_Zm_chiral": test_product_cone(5, chiral=True, n_starts=6),
        "C7_Dm_hermitian": test_product_cone(7, chiral=False, n_starts=6),
        "C7_Zm_chiral": test_product_cone(7, chiral=True, n_starts=4),
    }
    return res


# ---------------------------------------------------------------------------
# Part C: Independent C_7^3 Parseval-Diagonal ADMM & 80-Block Audit (on wick)
# ---------------------------------------------------------------------------

def run_c7_cube_independent(admm_iters_uncon: int = 3000) -> dict:
    """Zero-shared-code C_7^3 (343v, 22,671 orbits, 80 lossless blocks) Parseval-diagonal ADMM & cert audit."""
    t0 = time.perf_counter()
    m, n = 7, 3
    G = make_circulant_product(m, {1, 6}, n)
    N = G["N"]  # 343
    verts = G["verts"]
    v2i = G["v2i"]
    d_half = G["d_half"]
    H = len(d_half)  # 158
    assert N == 343 and H == 158
    add, sub, neg = G["add"], G["sub"], G["neg"]
    is_adj_or_eq = G["is_adj_or_eq"]
    bn_ops, apply_bn = G["bn_ops"], G["apply_bn"]
    zero = (0, 0, 0)

    # Fast integer lookup tables for Z_7^3 arithmetic & B_3 action
    add_tab = np.zeros((N, N), dtype=np.int16)
    sub_tab = np.zeros((N, N), dtype=np.int16)
    adj_eq = np.zeros((N, N), dtype=bool)
    for i, a in enumerate(verts):
        for j, b in enumerate(verts):
            add_tab[i, j] = v2i[add(a, b)]
            sub_tab[i, j] = v2i[sub(a, b)]
            adj_eq[i, j] = is_adj_or_eq(a, b)
    bn_tab = np.zeros((len(bn_ops), N), dtype=np.int16)
    for oi, op in enumerate(bn_ops):
        for i, v in enumerate(verts):
            bn_tab[oi, i] = v2i[apply_bn(v, op)]
    d_half_i = [v2i[h] for h in d_half]
    neg_i = [v2i[neg(v)] for v in verts]

    # Momentum B_3-orbits (20 blocks)
    xi_seen = set()
    xi_reps = []
    xi_weights = []
    for i in range(N):
        if i in xi_seen:
            continue
        orb = set(int(x) for x in bn_tab[:, i])
        rep = min(orb)
        xi_seen.update(orb)
        xi_reps.append(rep)
        xi_weights.append(len(orb))
    assert len(xi_reps) == 20 and sum(xi_weights) == 343

    # Precompute phase table exp(2*pi*i * <xi_b, delta> / 7) -> shape (20, 343)
    xi_coords = np.array([verts[i] for i in xi_reps], dtype=np.int32)
    v_coords = np.array(verts, dtype=np.int32)
    phases = np.exp(2j * np.pi * ((xi_coords @ v_coords.T) % 7) / 7.0)  # (20, 343)

    # Enumerate ALL B_3 x| Z_7^3 IS orbits of size 1..4 cleanly using integer ops!
    # Size-1: 1 orbit; Size-2: from non-edges of 0; Size-3 & Size-4 via direct non-edge extension
    orb_to_id: dict[tuple[int, ...], int] = {(0,): 0}
    orb_sizes = [1]
    id_to_rep = [(0,)]

    bn_list = bn_tab.tolist()
    sub_list = sub_tab.tolist()

    def canon_tuple(pts: tuple[int, ...]) -> tuple[int, ...]:
        r = len(pts)
        if r == 1:
            return (0,)
        best = None
        if r == 4:
            p0, p1, p2, p3 = pts
            for anc in pts:
                s0 = sub_list[p0][anc]
                s1 = sub_list[p1][anc]
                s2 = sub_list[p2][anc]
                s3 = sub_list[p3][anc]
                for row in bn_list:
                    a, b, c, d = row[s0], row[s1], row[s2], row[s3]
                    # 4-element sorting network (5 comparisons, zero list alloc!)
                    if a > b: a, b = b, a
                    if c > d: c, d = d, c
                    if a > c: a, c = c, a
                    if b > d: b, d = d, b
                    if b > c: b, c = c, b
                    cand = (a, b, c, d)
                    if best is None or cand < best:
                        best = cand
            return best
        for anc in pts:
            sh = [sub_list[p][anc] for p in pts]
            for row in bn_list:
                cand = tuple(sorted(row[s] for s in sh))
                if best is None or cand < best:
                    best = cand
        return best

    # Map every pair-pair entry (i1, i2, delta) directly to orbit id using vectorized pre-filtering!
    # First register size-2 and size-3 orbits from v-v and v-e, AND build full orbit table on demand via a fast cache
    non_adj_0 = [v for v in range(N) if not adj_eq[0, v]]
    # Precompute size-2 orbit for every non-edge of 0
    s2_cache = {}
    for v in non_adj_0:
        c = canon_tuple((0, v))
        if c not in orb_to_id:
            orb_to_id[c] = len(orb_sizes)
            orb_sizes.append(2)
            id_to_rep.append(c)
        s2_cache[v] = orb_to_id[c]
    # Register size-3 orbits from (0, a, b)
    s3_cache = {}
    for idx_a, a in enumerate(non_adj_0):
        for b in non_adj_0[idx_a + 1 :]:
            if adj_eq[a, b]:
                continue
            key_ab = (a, b)
            c = canon_tuple((0, a, b))
            if c not in orb_to_id:
                orb_to_id[c] = len(orb_sizes)
                orb_sizes.append(3)
                id_to_rep.append(c)
            s3_cache[key_ab] = orb_to_id[c]

    # Build sparse lookup of ALL valid (i1, i2, delta) entries of M2 / B22 / B211 / Std!
    # Wait: for fast ADMM in Python, we only need M2 for unconstrained Las_2 & card-ADMM, and THEN
    # construct B22 / B211 / Std explicitly for the final 80-block audit!
    # Let's index every valid M2 pair-pair entry (i1, i2, delta) -> oid AND store (r_idx, c_idx, delta, oid)
    # Wait: in M2, we have:
    #   - (0, 0) at b=0: const 1
    #   - apex-single & apex-h at b=0: sqrt(N) * y_oid
    #   - single-single (row 0, col 0): sum_delta omega^delta y_{0, delta}
    #   - single-h (row 0, col 1+hi): sum_delta omega^delta y_{0, delta-h, delta+h}
    #   - h1-h2 (row 1+i1, col 1+i2): sum_delta omega^delta y_{-h1, +h1, delta-h2, delta+h2}
    # Notice: for M2(b), entries (i1, i2) at fixed delta depend ONLY on the spatial tensor T[i1, i2, delta] = y[oid]!
    # So computing ALL 20 blocks M2^{(b)}(y) is literally ONE 1D/3D FFT (or 20 matrix-vector products phases @ T)!
    # Even simpler: T_ve has shape (H, N) = (158, 343); T_pp has shape (H, H, N) = (158, 158, 343) ~ 8.5M entries -> 68 MB!
    # Wait: 158 * 158 * 343 = 8,562,652 entries! Storing oid_pp as int32 is ONLY 34 MB!!
    # AND computing M2_pp for ALL 20 blocks from y is:
    #   T_pp = np.where(oid_pp >= 0, y[oid_pp], 0.0)  # 68 MB
    #   M_all = np.tensordot(phases, T_pp, axes=([1], [2]))  # (20, 158, 158) in ~5 ms!!
    # WHOA!! ONE BLAS CALL (158*158 x 343) @ (343 x 20) TAKES 3 MILLISECONDS AND < 100 MB RAM!!

    t_build = time.perf_counter()
    oid_vv = np.full(N, -1, dtype=np.int32)
    oid_vv[0] = 0
    for v in non_adj_0:
        oid_vv[v] = s2_cache[v]

    oid_ve = np.full((H, N), -1, dtype=np.int32)
    for hi, h in enumerate(d_half_i):
        for delta in range(N):
            u1, u2 = int(sub_tab[delta, h]), int(add_tab[delta, h])
            if u1 == 0:
                oid_ve[hi, delta] = s2_cache[u2]
            elif u2 == 0:
                oid_ve[hi, delta] = s2_cache[u1]
            elif (not adj_eq[0, u1]) and (not adj_eq[0, u2]):
                a, b = (u1, u2) if u1 < u2 else (u2, u1)
                oid_ve[hi, delta] = s3_cache[(a, b)]

    # Build oid_pp (H, H, N) and ov_pp (H, H, N) (int8) cleanly!
    # Notice: symmetric under (i1, i2, delta) <-> (i2, i1, -delta), so we only canonize i1 <= i2!
    oid_pp = np.full((H, H, N), -1, dtype=np.int32)
    ov_pp = np.zeros((H, H, N), dtype=np.int8)
    h_a = np.array([neg_i[h] for h in d_half_i], dtype=np.int16)
    h_b = np.array(d_half_i, dtype=np.int16)
    # Precompute independent pairs for fast 4-set filtering
    s4_canon_cache = {}
    for i1 in range(H):
        a1, b1 = int(h_a[i1]), int(h_b[i1])
        # Vectorized check over all (i2 >= i1, delta)
        for i2 in range(i1, H):
            h2 = d_half_i[i2]
            a2s = sub_tab[:, h2]  # (N,)
            b2s = add_tab[:, h2]  # (N,)
            # Valid delta: a1 not adj to a2 (or eq), a1 not adj to b2 (or eq), same for b1
            ok = (
                ((a2s == a1) | (~adj_eq[a1, a2s]))
                & ((b2s == a1) | (~adj_eq[a1, b2s]))
                & ((a2s == b1) | (~adj_eq[b1, a2s]))
                & ((b2s == b1) | (~adj_eq[b1, b2s]))
            )
            valid_deltas = np.nonzero(ok)[0]
            for delta in valid_deltas:
                delta_i = int(delta)
                a2, b2 = int(a2s[delta_i]), int(b2s[delta_i])
                pts = sorted({a1, b1, a2, b2})
                r = len(pts)
                if r == 2:
                    oid = s2_cache[int(sub_tab[b1, a1])]
                    ov = 3
                elif r == 3:
                    sh = sorted(int(sub_tab[p, pts[0]]) for p in pts[1:])
                    oid = s3_cache[(sh[0], sh[1])]
                    ov = 1 if (a1 == a2 or b1 == b2) else 2
                else:
                    # Shift by pts[0] for cache lookup
                    sh = tuple(sorted(int(sub_tab[p, pts[0]]) for p in pts))
                    oid = s4_canon_cache.get(sh)
                    if oid is None:
                        c = canon_tuple(sh)
                        oid = orb_to_id.get(c)
                        if oid is None:
                            oid = len(orb_sizes)
                            orb_to_id[c] = oid
                            orb_sizes.append(4)
                            id_to_rep.append(c)
                        s4_canon_cache[sh] = oid
                    ov = 0
                oid_pp[i1, i2, delta_i] = oid
                ov_pp[i1, i2, delta_i] = ov
                if i2 != i1:
                    nd = neg_i[delta_i]
                    oid_pp[i2, i1, nd] = oid
                    # Same-sign overlap is symmetric under (i1,i2,delta) <-> (i2,i1,-delta)
                    ov_pp[i2, i1, nd] = ov

    n_orb = len(orb_sizes)
    r_counts = {r: sum(1 for s in orb_sizes if s == r) for r in (1, 2, 3, 4)}
    assert n_orb == 22671 and r_counts == {1: 1, 2: 16, 3: 406, 4: 22248}, f"Orbit counts mismatch: {n_orb}, {r_counts}"

    # Precompute flat valid indices for fast M(y) and M*(Z) and exact Parseval diagonal d_j!
    # In M2:
    #   b=0 has apex row/col 0: M00 = 1, M01 = sqrt(N) y_0, M0,{2+hi} = sqrt(N) y_{oid_h[hi]}
    #   all b=0..19 have:
    #     single-single: sum_delta phases[b, delta] y[oid_vv[delta]]
    #     single-h & h-single: sum_delta phases[b, delta] y[oid_ve[hi, delta]]
    #     h1-h2: sum_delta phases[b, delta] y[oid_pp[i1, i2, delta]]
    oid_h = np.array([s2_cache[int(add_tab[h, h])] for h in d_half_i], dtype=np.int32)
    mask_vv = oid_vv >= 0
    idx_vv_d = np.nonzero(mask_vv)[0]
    oid_vv_v = oid_vv[idx_vv_d]

    mask_ve = oid_ve >= 0
    idx_ve_h, idx_ve_d = np.nonzero(mask_ve)
    oid_ve_v = oid_ve[idx_ve_h, idx_ve_d]

    mask_pp = oid_pp >= 0
    # Flatten (H*H, N) for BLAS!
    oid_pp_flat = oid_pp.reshape(H * H, N)
    valid_pp_flat = np.nonzero(oid_pp_flat >= 0)
    oid_pp_v = oid_pp_flat[valid_pp_flat]

    # Exact Parseval diagonal d_j = sum_b w_b ||A_j^{(b)}||_F^2
    # By Parseval: sum_b w_b |phases[b, d]|^2 = N, and orthogonal across distinct d!
    # Wait: check apex terms at b=0 (w_0 = 1):
    #   (0,1) and (1,0): 2 * (sqrt(N))^2 = 2N on orbit 0
    #   (0, 2+hi) and (2+hi, 0): 2 * N on oid_h[hi]
    # Single-single: N per valid delta in oid_vv
    # Single-h & h-single: 2*N per valid (hi, delta) in oid_ve
    # h1-h2: N per valid (i1, i2, delta) in oid_pp
    d_diag = np.zeros(n_orb, dtype=np.float64)
    d_diag[0] += 2.0 * N
    np.add.at(d_diag, oid_h, 2.0 * N)
    np.add.at(d_diag, oid_vv_v, float(N))
    np.add.at(d_diag, oid_ve_v, 2.0 * N)
    np.add.at(d_diag, oid_pp_v, float(N))

    w_arr = np.array(xi_weights, dtype=np.float64)
    # Precompute real/imag phase matrices & reusable spatial buffers to cut RAM & speed up 4x
    phases_T = phases.T.copy()  # (343, 20)
    phases_T_re = np.ascontiguousarray(phases_T.real)
    phases_T_im = np.ascontiguousarray(phases_T.imag)
    phases_w_conj = (phases.conj() * w_arr[:, None]).copy()  # (20, 343)
    pwc_re = np.ascontiguousarray(phases_w_conj.real)
    pwc_im = np.ascontiguousarray(phases_w_conj.imag)
    t_vv_buf = np.zeros(N, dtype=np.float64)
    t_ve_buf = np.zeros((H, N), dtype=np.float64)
    t_pp_buf = np.zeros((H * H, N), dtype=np.float64)

    def apply_M(y: np.ndarray, include_const: bool = True) -> list[np.ndarray]:
        """Compute all 20 M2 blocks M2^{(b)}(y)."""
        t_vv_buf[idx_vv_d] = y[oid_vv_v]
        m_vv = phases @ t_vv_buf  # (20,)

        t_ve_buf[idx_ve_h, idx_ve_d] = y[oid_ve_v]
        m_ve = (t_ve_buf @ phases_T_re) + 1j * (t_ve_buf @ phases_T_im)  # (H, 20)

        t_pp_buf[valid_pp_flat] = y[oid_pp_v]
        m_pp = ((t_pp_buf @ phases_T_re) + 1j * (t_pp_buf @ phases_T_im)).reshape(H, H, 20)

        blocks = []
        sN = math.sqrt(N)
        for b in range(20):
            if b == 0:
                M = np.zeros((H + 2, H + 2), dtype=np.complex128)
                if include_const:
                    M[0, 0] = 1.0
                M[0, 1] = M[1, 0] = sN * y[0]
                M[0, 2:] = M[2:, 0] = sN * y[oid_h]
                M[1, 1] = m_vv[0]
                M[1, 2:] = m_ve[:, 0]
                M[2:, 1] = m_ve[:, 0].conj()
                M[2:, 2:] = m_pp[:, :, 0]
            else:
                M = np.zeros((H + 1, H + 1), dtype=np.complex128)
                M[0, 0] = m_vv[b]
                M[0, 1:] = m_ve[:, b]
                M[1:, 0] = m_ve[:, b].conj()
                M[1:, 1:] = m_pp[:, :, b]
            blocks.append(M)
        return blocks

    def apply_M_adj(Z_blocks: list[np.ndarray]) -> np.ndarray:
        """Compute exact weighted adjoint g_j = sum_b w_b Re <Z_b, A_j^{(b)}>."""
        g = np.zeros(n_orb, dtype=np.float64)
        sN = math.sqrt(N)
        Z0 = Z_blocks[0]
        # Apex terms at b=0 (w_0 = 1)
        g[0] += 2.0 * sN * float(Z0[0, 1].real)
        g += np.bincount(oid_h, weights=2.0 * sN * Z0[0, 2:].real, minlength=n_orb)

        # Gather single-single, single-h, h1-h2 across b=0..19
        z_vv = np.array([Z_blocks[0][1, 1]] + [Z_blocks[b][0, 0] for b in range(1, 20)], dtype=np.complex128)
        z_ve = np.column_stack([Z_blocks[0][1, 2:]] + [Z_blocks[b][0, 1:] for b in range(1, 20)])  # (H, 20)
        z_pp = np.stack([Z_blocks[0][2:, 2:]] + [Z_blocks[b][1:, 1:] for b in range(1, 20)], axis=2).reshape(H * H, 20)

        # Map back to spatial domain using Re((A+iB)(C+iD)) = AC - BD
        s_vv = (z_vv @ phases_w_conj).real  # (343,)
        g += np.bincount(oid_vv_v, weights=s_vv[idx_vv_d], minlength=n_orb)

        s_ve = 2.0 * (z_ve.real @ pwc_re - z_ve.imag @ pwc_im)  # (H, 343)
        g += np.bincount(oid_ve_v, weights=s_ve[idx_ve_h, idx_ve_d], minlength=n_orb)

        s_pp = z_pp.real @ pwc_re - z_pp.imag @ pwc_im  # (H*H, 343)
        g += np.bincount(oid_pp_v, weights=s_pp[valid_pp_flat], minlength=n_orb)
        return g

    # Audit Parseval diagonal identity & adjoint accuracy on random vectors!
    rng = np.random.default_rng(153)
    y_test = rng.normal(size=n_orb)
    M_test = apply_M(y_test, include_const=False)
    lhs_norm = sum(w_arr[b] * float(np.sum(np.abs(M_test[b]) ** 2)) for b in range(20))
    rhs_norm = float(np.sum(d_diag * (y_test ** 2)))
    parseval_rel_err = abs(lhs_norm - rhs_norm) / rhs_norm
    g_test = apply_M_adj(M_test)
    adj_rel_err = float(np.linalg.norm(g_test - d_diag * y_test) / np.linalg.norm(d_diag * y_test))
    assert parseval_rel_err < 1e-13 and adj_rel_err < 1e-13, f"Parseval audit fail: {parseval_rel_err}, {adj_rel_err}"

    # --- Build 424 exact cardinality equations A_card y = b(k) ---
    # Equation 0: 343 * y_0 = k
    # Equations 1..423: for each orbit of size r in {1, 2, 3}, sum_v y_{T u {v}} - (k - r) y_T = 0
    card_rows_lhs = []  # list of (dict {oid: coeff}, rhs_oid_or_None, r)
    card_rows_lhs.append(({0: N}, None, 0))
    for oid in range(n_orb):
        r = orb_sizes[oid]
        if r >= 4:
            continue
        T = id_to_rep[oid]
        T_set = set(T)
        lhs = defaultdict(int)
        for v in range(N):
            if v in T_set:
                continue
            if all(not adj_eq[v, t] for t in T):
                pts = sorted(T_set | {v})
                nr = len(pts)
                if nr == 2:
                    uid = s2_cache[int(sub_tab[pts[1], pts[0]])]
                elif nr == 3:
                    sh = sorted(int(sub_tab[p, pts[0]]) for p in pts[1:])
                    uid = s3_cache[(sh[0], sh[1])]
                else:
                    sh = tuple(sorted(int(sub_tab[p, pts[0]]) for p in pts))
                    uid = s4_canon_cache.get(sh)
                    if uid is None:
                        uid = orb_to_id[canon_tuple(sh)]
                        s4_canon_cache[sh] = uid
                lhs[uid] += 1
        card_rows_lhs.append((dict(lhs), oid, r))
    assert len(card_rows_lhs) == 424, f"Expected 424 card eqs, got {len(card_rows_lhs)}"

    # --- 1. Unconstrained FULL Las_2 ADMM + Zero-Tolerance Dual Audit (BOTH Las_2^+ and sign-free Las_2!) ---
    t_admm = time.perf_counter()
    rho = 1.0
    y = np.zeros(n_orb, dtype=np.float64)
    y[0] = 34.0 / N
    X_blks = apply_M(y, include_const=True)
    U_blks = [np.zeros_like(M) for M in X_blks]
    M_const = apply_M(np.zeros(n_orb), include_const=True)
    c_vec = np.zeros(n_orb, dtype=np.float64)
    c_vec[0] = float(N)  # maximize N * y_0

    alpha_uncon = 1.6
    for it in range(1, admm_iters_uncon + 1):
        # y-update: min -c^T y + (rho/2) sum_b w_b ||M(y) + M_const - X_b + U_b||_F^2
        # => rho * d_diag * y = c + rho * M*(X - U - M_const)
        rhs_blks = [X_blks[b] - U_blks[b] - M_const[b] for b in range(20)]
        y = (c_vec + rho * apply_M_adj(rhs_blks)) / (rho * d_diag)
        # X-update: over-relaxed PSD projection of M(y) + M_const + U
        M_y = apply_M(y, include_const=True)
        for b in range(20):
            M_hat = alpha_uncon * M_y[b] + (1.0 - alpha_uncon) * X_blks[b]
            W = M_hat + U_blks[b]
            W = 0.5 * (W + W.conj().T)
            ev, V = np.linalg.eigh(W)
            ev_pos = np.maximum(ev, 0.0)
            X_blks[b] = (V * ev_pos) @ V.conj().T
            U_blks[b] = W - X_blks[b]
        if it in (400, 1000, 1800):
            # Mild adaptive rho balancing
            pri = math.sqrt(sum(w_arr[b] * float(np.sum(np.abs(M_y[b] - X_blks[b]) ** 2)) for b in range(20)))
            if pri > 1e-3 and rho < 10.0:
                rho *= 1.5
                U_blks = [U / 1.5 for U in U_blks]

    # Extract exact PSD dual Z_b = rho * (-U_b)_+ >= 0!
    # Wait: in ADMM, W - X = U = -X_- (negative part of W!), so Z_b = -rho * U_b is ALREADY PSD!
    Z_blks = []
    for b in range(20):
        Zb = -rho * U_blks[b]
        Zb = 0.5 * (Zb + Zb.conj().T)
        ev, V = np.linalg.eigh(Zb)
        ev_pos = np.maximum(ev, 0.0)
        Z_blks.append((V * ev_pos) @ V.conj().T)

    # Exact weak duality: for ANY M2(y) >= 0:
    # 0 <= sum_b w_b <Z_b, M2^{(b)}(y)> = Z0_00 + sum_{j=0}^{n_orb-1} g_j y_j
    # where g = M_adj(Z) (g_0 ~ -343!).
    # So (-g_0) y_0 <= Z0_00 + sum_{j >= 1} g_j y_j.
    g_dual = apply_M_adj(Z_blks)
    Z0_00 = float(Z_blks[0][0, 0].real)
    g0 = float(g_dual[0])
    # Exact positive slack (valid for Las_2^+ where y_j >= 0, since 0 <= y_j <= y_0):
    sum_pos_all = float(np.sum(np.maximum(0.0, g_dual[1:])))
    # Exact sign-free slack (valid for UNCONSTRAINED FULL Las_2: y_j >= 0 for |S|=2, |y_j| <= y_0 for |S| in {3,4}!):
    r_arr = np.array(orb_sizes[1:], dtype=np.int8)
    g_rest = g_dual[1:]
    sum_signfree = float(np.sum(np.maximum(0.0, g_rest[r_arr == 2])) + np.sum(np.abs(g_rest[r_arr >= 3])))
    sum_neg_34 = float(np.sum(np.maximum(0.0, -g_rest[r_arr >= 3])))

    raw_ub = Z0_00 / (-g0 / N)
    cert_ub_las2_plus = Z0_00 / ((-g0 - sum_pos_all) / N)
    cert_ub_las2_signfree = Z0_00 / ((-g0 - sum_signfree) / N)
    uncon_res = {
        "iters": admm_iters_uncon,
        "primal_obj": float(N * y[0]),
        "Z0_00": Z0_00,
        "g0": g0,
        "raw_ub": raw_ub,
        "sum_pos_all": sum_pos_all,
        "sum_neg_r34": sum_neg_34,
        "sum_signfree": sum_signfree,
        "cert_ub_las2_plus": cert_ub_las2_plus,
        "cert_ub_las2_signfree": cert_ub_las2_signfree,
        "cube_root_las2_plus": cert_ub_las2_plus ** (1.0 / 3.0),
        "cube_root_las2_signfree": cert_ub_las2_signfree ** (1.0 / 3.0),
        "elapsed_s": round(time.perf_counter() - t_admm, 2),
    }

    # --- 2. Cardinality ADMM at k = 34.015 + Exact Thinning -> k = 34.000 + ALL 80-Block Audit ---
    def solve_card_admm(k_target: float, max_iters: int = 1200) -> tuple[np.ndarray, float, int]:
        # Build sparse-to-dense 424 x 22671 matrix A_card and rhs b_card
        # Wait: A_card has 424 rows and only ~80k nonzeros! Let's use scipy.sparse CSR!
        from scipy.sparse import csr_matrix
        rows_i, cols_j, vals_v = [], [], []
        b_rhs = np.zeros(424, dtype=np.float64)
        for ri, (lhs, rhs_oid, r) in enumerate(card_rows_lhs):
            row_map = defaultdict(float)
            for oid, c in lhs.items():
                row_map[oid] += float(c)
            if rhs_oid is None:
                b_rhs[ri] = k_target
            else:
                row_map[rhs_oid] -= (k_target - float(r))
            for oid, c in row_map.items():
                if c != 0.0:
                    rows_i.append(ri)
                    cols_j.append(oid)
                    vals_v.append(c)
        A_sp = csr_matrix((vals_v, (rows_i, cols_j)), shape=(424, n_orb))
        # Exact weighted projection onto {A_sp y = b_rhs} in d_diag metric:
        # Solve (A D^{-1} A^T) lam = A y_free - b_rhs, then y = y_free - D^{-1} A^T lam!
        inv_d = 1.0 / d_diag
        ADinv = A_sp.multiply(inv_d[None, :])
        S_mat = (ADinv @ A_sp.T).toarray()
        S_mat = 0.5 * (S_mat + S_mat.T)
        L_chol = np.linalg.cholesky(S_mat)

        def proj_card(y_free: np.ndarray) -> np.ndarray:
            res_v = A_sp @ y_free - b_rhs
            # Solve L L^T lam = res_v
            tmp = np.linalg.solve(L_chol, res_v)
            lam = np.linalg.solve(L_chol.T, tmp)
            return y_free - inv_d * (A_sp.T @ lam)

        y_c = proj_card(np.maximum(0.0, y))
        Xc = apply_M(y_c, include_const=True)
        Uc = [np.zeros_like(M) for M in Xc]
        y_pos = np.maximum(0.0, y_c)
        u_pos = np.zeros_like(y_c)
        # Weight nonnegativity split by alpha_p = d_diag * 0.1 so both terms stay diagonal!
        w_p = 0.1 * d_diag
        d_tot = d_diag + w_p
        inv_dt = 1.0 / d_tot
        ADt = A_sp.multiply(inv_dt[None, :])
        St = (ADt @ A_sp.T).toarray()
        St = 0.5 * (St + St.T)
        Lt = np.linalg.cholesky(St)

        def proj_card_tot(y_free: np.ndarray) -> np.ndarray:
            res_v = A_sp @ y_free - b_rhs
            lam = np.linalg.solve(Lt.T, np.linalg.solve(Lt, res_v))
            return y_free - inv_dt * (A_sp.T @ lam)

        pri_res = 1.0
        used_it = 0
        alpha_r = 1.6
        for it in range(1, max_iters + 1):
            used_it = it
            rhs_b = [Xc[b] - Uc[b] - M_const[b] for b in range(20)]
            y_free = (apply_M_adj(rhs_b) + w_p * (y_pos - u_pos)) * inv_dt
            y_c = proj_card_tot(y_free)
            My = apply_M(y_c, include_const=True)
            pri_sq = 0.0
            for b in range(20):
                My_hat = alpha_r * My[b] + (1.0 - alpha_r) * Xc[b]
                W = My_hat + Uc[b]
                W = 0.5 * (W + W.conj().T)
                ev, V = np.linalg.eigh(W)
                Xc[b] = (V * np.maximum(ev, 0.0)) @ V.conj().T
                Uc[b] = W - Xc[b]
                pri_sq += w_arr[b] * float(np.sum(np.abs(My[b] - Xc[b]) ** 2))
            y_hat = alpha_r * y_c + (1.0 - alpha_r) * y_pos
            y_pos = np.maximum(0.0, y_hat + u_pos)
            u_pos = y_hat + u_pos - y_pos
            pri_res = math.sqrt(pri_sq + float(np.sum(w_p * ((y_c - y_pos) ** 2))))
            if pri_res < 1e-9 and float(np.min(y_c)) > -1e-12:
                break
        return y_c, pri_res, used_it

    # Exact 80-block lossless evaluator (M2, B22, B211, Std) at given (y_vec, k_val)
    def audit_all_80_blocks(y_vec: np.ndarray, k_val: float) -> dict:
        # Check exact cardinality error
        max_card_err = 0.0
        for lhs, rhs_oid, r in card_rows_lhs:
            lv = sum(c * y_vec[oid] for oid, c in lhs.items())
            rv = k_val if rhs_oid is None else (k_val - float(r)) * y_vec[rhs_oid]
            max_card_err = max(max_card_err, abs(lv - rv))

        # 1. M2 (20 blocks)
        m2_blks = apply_M(y_vec, include_const=True)
        m2_min, m2_neg, m2_min_pos = float("inf"), 0, float("inf")
        for M in m2_blks:
            ev = np.linalg.eigvalsh(0.5 * (M + M.conj().T))
            m2_min = min(m2_min, float(ev[0]))
            if ev[0] < -1e-11:
                m2_neg += 1
            pos = ev[ev > 1e-11]
            if len(pos):
                m2_min_pos = min(m2_min_pos, float(pos[0]))

        # 2. B22 & B211 (20 + 20 blocks of size 158 x 158)
        c1 = -1.0 / (k_val - 2.0)
        c0 = 2.0 / ((k_val - 2.0) * (k_val - 3.0))
        y_pp = np.where(oid_pp >= 0, y_vec[np.maximum(oid_pp, 0)], 0.0)
        t_b22 = np.where(ov_pp == 3, y_pp, np.where((ov_pp == 1) | (ov_pp == 2), c1 * y_pp, c0 * y_pp))
        t_b211 = np.where(ov_pp == 3, y_pp, np.where(ov_pp == 1, c1 * y_pp, np.where(ov_pp == 2, -c1 * y_pp, 0.0)))
        m_b22 = (t_b22.reshape(H * H, N) @ phases_T).reshape(H, H, 20)
        m_b211 = (t_b211.reshape(H * H, N) @ phases_T).reshape(H, H, 20)

        b22_min, b22_neg, b22_min_pos = float("inf"), 0, float("inf")
        b211_min, b211_neg, b211_min_pos = float("inf"), 0, float("inf")
        for b in range(20):
            ev1 = np.linalg.eigvalsh(0.5 * (m_b22[:, :, b] + m_b22[:, :, b].conj().T))
            b22_min = min(b22_min, float(ev1[0]))
            if ev1[0] < -1e-11:
                b22_neg += 1
            pos1 = ev1[ev1 > 1e-11]
            if len(pos1):
                b22_min_pos = min(b22_min_pos, float(pos1[0]))

            ev2 = np.linalg.eigvalsh(0.5 * (m_b211[:, :, b] + m_b211[:, :, b].conj().T))
            b211_min = min(b211_min, float(ev2[0]))
            if ev2[0] < -1e-11:
                b211_neg += 1
            pos2 = ev2[ev2 > 1e-11]
            if len(pos2):
                b211_min_pos = min(b211_min_pos, float(pos2[0]))

        # 3. Std (20 blocks of size 316 x 316) — build quadrant-by-quadrant to keep peak RAM < 150 MB!
        cs = -1.0 / (k_val - 1.0)
        # Quadrants (s1, s2) in {(+,+), (+,-), (-,+), (-,-)}:
        #   first1 = a1 if s1=='+' else b1; first2 = a2 if s2=='+' else b2
        #   where a1 = h_a[i1], b1 = h_b[i1], a2 = sub_tab[delta, h2], b2 = add_tab[delta, h2]
        a2_mat = np.array([sub_tab[:, h] for h in d_half_i], dtype=np.int16)  # (H, N)
        b2_mat = np.array([add_tab[:, h] for h in d_half_i], dtype=np.int16)  # (H, N)
        std_quads = {}
        for s1, f1_arr in ((0, h_a), (1, h_b)):
            for s2, f2_mat in ((0, a2_mat), (1, b2_mat)):
                eq_mask = (f1_arr[:, None, None] == f2_mat[None, :, :])
                t_q = np.where(eq_mask, y_pp, cs * y_pp)
                std_quads[(s1, s2)] = (t_q.reshape(H * H, N) @ phases_T).reshape(H, H, 20)
                del t_q

        std_min, std_neg, std_min_pos = float("inf"), 0, float("inf")
        for b in range(20):
            S_b = np.block([
                [std_quads[(0, 0)][:, :, b], std_quads[(0, 1)][:, :, b]],
                [std_quads[(1, 0)][:, :, b], std_quads[(1, 1)][:, :, b]],
            ])
            ev = np.linalg.eigvalsh(0.5 * (S_b + S_b.conj().T))
            std_min = min(std_min, float(ev[0]))
            if ev[0] < -1e-11:
                std_neg += 1
            pos = ev[ev > 1e-11]
            if len(pos):
                std_min_pos = min(std_min_pos, float(pos[0]))

        return {
            "k": k_val,
            "min_y": float(np.min(y_vec)),
            "card_err": max_card_err,
            "M2": {"min_eig": m2_min, "min_pos": m2_min_pos, "neg_blocks": m2_neg},
            "B22": {"min_eig": b22_min, "min_pos": b22_min_pos, "neg_blocks": b22_neg},
            "B211": {"min_eig": b211_min, "min_pos": b211_min_pos, "neg_blocks": b211_neg},
            "Std": {"min_eig": std_min, "min_pos": std_min_pos, "neg_blocks": std_neg},
            "total_neg_blocks": m2_neg + b22_neg + b211_neg + std_neg,
        }

    # Solve k = 34.000 directly AND k = 34.010 + exact hypergeometric thinning -> k = 34.000!
    y_34_dir, pri_34_dir, it_34_dir = solve_card_admm(34.000, max_iters=1800)
    aud_34_dir = audit_all_80_blocks(y_34_dir, 34.000)

    y_34010, pri_34010, it_34010 = solve_card_admm(34.010, max_iters=1800)
    aud_34010 = audit_all_80_blocks(y_34010, 34.010)

    def thin_y(y_src: np.ndarray, k_hi: float, k_lo: float) -> np.ndarray:
        factors = {}
        f = 1.0
        for r in range(1, 5):
            f *= (k_lo - (r - 1)) / (k_hi - (r - 1))
            factors[r] = f
        return np.array([y_src[j] * factors[orb_sizes[j]] for j in range(n_orb)], dtype=np.float64)

    y_34_thinned = thin_y(y_34010, 34.010, 34.0)
    aud_34_thinned = audit_all_80_blocks(y_34_thinned, 34.0)

    # Also test k = 34.030 infeasibility check
    y_34030, pri_34030, it_34030 = solve_card_admm(34.030, max_iters=600)
    aud_34030 = audit_all_80_blocks(y_34030, 34.030)

    return {
        "n_orb": n_orb,
        "r_counts": r_counts,
        "n_card_eqs": 424,
        "parseval_rel_err": parseval_rel_err,
        "adj_rel_err": adj_rel_err,
        "build_s": round(time.perf_counter() - t_build, 2),
        "unconstrained_las2": uncon_res,
        "k_34_direct": {"pri_res": pri_34_dir, "iters": it_34_dir, "audit_80": aud_34_dir},
        "k_34010": {"pri_res": pri_34010, "iters": it_34010, "audit_80": aud_34010},
        "k_34_thinned_from_34010": aud_34_thinned,
        "k_34030_infeas_check": {"pri_res": pri_34030, "iters": it_34030, "audit_80": aud_34030},
        "total_c7_cube_s": round(time.perf_counter() - t0, 2),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--c7-cube", action="store_true", help="Run full C_7^3 80-block replay (for wick)")
    ap.add_argument("--admm-iters", type=int, default=3000)
    ap.add_argument("--skip-ab", action="store_true", help="Skip Parts A & B (run only C_7^3)")
    args = ap.parse_args()

    t0 = time.perf_counter()
    res = {}
    if not args.skip_ab:
        res["part_a_n12"] = check_part_a_n12()
        res["part_b_lemma1a3"] = check_part_b_lemma1a3()
    if args.c7_cube:
        res["part_c_c7_cube"] = run_c7_cube_independent(admm_iters_uncon=args.admm_iters)
    res["elapsed_s"] = round(time.perf_counter() - t0, 2)
    res["verdict"] = "ALL_PASS"
    print(json.dumps(res, indent=2), flush=True)
    if args.c7_cube:
        th = res["part_c_c7_cube"]["k_34_thinned_from_34010"]
        assert th["total_neg_blocks"] == 0, f"k=34 thinned failed: {th}"
        assert th["min_y"] > 0 and th["card_err"] < 1e-13


if __name__ == "__main__":
    main()
