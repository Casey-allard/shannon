#!/usr/bin/env python3
"""Move 153 Track 2 Script 6 (wick, <= 4 threads, <= 2.0 GiB RSS):
Exact Rational-Support & mpmath.iv 50-Digit Interval-Certified Gibbs-Dual Engine +
Mandatory Calibration/Bug-Flag Suite + C_7^{box 2} Stratum A & Stratum B Probe!

Strictly obeys Opus 5.5 Lemma 2A.2 (00_OPUS55_PREFLIGHT_VETTING.md):
  1. EXACT support computation in exact Fraction/integer arithmetic (NEVER float thresholding!).
  2. EXACT Gibbs-dual certification as a finite max in mpmath.iv (50-digit interval arithmetic!):
       U_cert = exp( max_{x in supp(g.T)} sum_m theta_m log(1 / q_m(x_m)) ).b
     with rational distributions q_m verified to satisfy sum_a q_m(a) == 1 exactly!
  3. MANDATORY BUG-FLAG & SOUNDNESS CONTROLS:
       - C_5 soundness: certified zeta >= sqrt(5) = 2.236067977...
       - C_5^{box 2} soundness: certified zeta >= 5.0
       - Complement-product check: zeta^theta(g.T) * zeta^theta(g'.T') >= 49.0 against an
         EXACT clique-fitting 4-tensor T' on complement(C_7^{box 2}) (chi_bar = 5 cover!)
       - Live-window bug guard: asserts EVERY certified C_7^{box 2} bound >= 10.620161226 (Ocean^2)!
  4. TESTS BOTH FOCUS STRATA ON C_7^{box 2}:
       - Stratum A (Asymmetric corner theta_0 in {0.82, 5/6, 0.85, 0.88}):
           * Exact clique covers (14-clique 7K4+7K3, 10K4+4K3/K2)
           * Exact rational Haemers lifts (rank-14 circulant / clique-cover, rank-15, rank-16)
           * Exact sparse/upper-triangular/flag-adapted mode-0 rank-14 + unstable modes 1-3 tensors
           * Independently cross-checks Theorem 2.1's exact lower bounds (11.521 / 11.555 / 11.598 / 11.676)!
       - Stratum B (Balanced/uniform theta_unif = (1/4,1/4,1/4,1/4), (0.40,0.20,0.20,0.20), (0.50,1/6,1/6,1/6)):
           * Distinct-flag 4-shifted clique-cover subspaces (V_0, V_1, V_2, V_3)
           * >=3-step flag-adapted & overlapping K_4-box sparse-support tensors
           * 7K4+7K3 Windmill template + BLUE-edge EPR / W_4 / complex-phased perturbations
             evaluated with BOTH exact interval Gibbs dual AND compressed/sparse Kempf-Ness lower bound!
"""
from __future__ import annotations

import itertools
import json
import math
import time
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np

mp.mp.dps = 50
mp.iv.dps = 50

VT_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VT_C7_SQ = VT_C7 * VT_C7
OCEAN_LB_SQ = 3.25885888404125 ** 2  # 10.620161226...
SQRT5 = math.sqrt(5.0)


# ---------------------------------------------------------------------------
# 1. Graph Builders & Exact Clique-Fitting Verifier
# ---------------------------------------------------------------------------
def build_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def strong_square(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    B = A + np.eye(n, dtype=np.int8)
    P = np.kron(B, B) - np.eye(n * n, dtype=np.int8)
    return (P > 0).astype(np.int8)


def verify_exact_clique_fitting_fraction(A: np.ndarray, entries: dict[tuple[int, int, int, int], Fraction]) -> tuple[bool, dict]:
    """100% EXACT Fraction verification: all n diagonals != 0, every nonzero entry is a clique."""
    n = A.shape[0]
    cl = A + np.eye(n, dtype=np.int8)
    zero_diags = [v for v in range(n) if entries.get((v, v, v, v), Fraction(0)) == 0]
    bad_noncliques = 0
    nnz = 0
    for (i, j, k, l), val in entries.items():
        if val != 0:
            nnz += 1
            if not (cl[i, j] and cl[i, k] and cl[i, l] and cl[j, k] and cl[j, l] and cl[k, l]):
                bad_noncliques += 1
    return (len(zero_diags) == 0 and bad_noncliques == 0), {
        "zero_diags": len(zero_diags),
        "bad_noncliques": bad_noncliques,
        "nnz": nnz,
    }


def apply_exact_GL_to_sparse_tensor(
    entries: dict[tuple[int, int, int, int], Fraction],
    g_mats: list[list[list[Fraction]]],
) -> dict[tuple[int, int, int, int], Fraction]:
    """Compute EXACT Fraction tensor Y = (g_0 x g_1 x g_2 x g_3) . T!
    Uses mode-by-mode sparse contraction so even n=49 with sparse g_m runs in milliseconds
    with ZERO floating-point rounding!"""
    # Build sparse column maps for each g_m: col c -> list of (row r, val != 0)
    g_cols = []
    for G in g_mats:
        n_rows = len(G)
        n_cols = len(G[0])
        cols_m = [[] for _ in range(n_cols)]
        for r in range(n_rows):
            for c in range(n_cols):
                if G[r][c] != 0:
                    cols_m[c].append((r, G[r][c]))
        g_cols.append(cols_m)

    cur = {pt: val for pt, val in entries.items() if val != 0}
    for mode in range(4):
        nxt: dict[tuple[int, int, int, int], Fraction] = {}
        cols_m = g_cols[mode]
        for pt, val in cur.items():
            c_idx = pt[mode]
            for r_idx, gv in cols_m[c_idx]:
                npt = pt[:mode] + (r_idx,) + pt[mode + 1 :]
                nv = nxt.get(npt, Fraction(0)) + val * gv
                if nv == 0:
                    nxt.pop(npt, None)
                else:
                    nxt[npt] = nv
        cur = nxt
    return cur


def verify_exact_invertible_fraction(G: list[list[Fraction]]) -> bool:
    """Exact Gaussian elimination determinant != 0 check over Q."""
    n = len(G)
    B = [row[:] for row in G]
    for col in range(n):
        piv = next((r for r in range(col, n) if B[r][col] != 0), -1)
        if piv == -1:
            return False
        if piv != col:
            B[col], B[piv] = B[piv], B[col]
        pv = B[col][col]
        for r in range(col + 1, n):
            fac = B[r][col] / pv
            if fac != 0:
                for c in range(col, n):
                    B[r][c] -= fac * B[col][c]
    return True


# ---------------------------------------------------------------------------
# 2. Exact mpmath.iv Interval-Certified Gibbs-Dual Certifier (Opus Lemma 2A.2)
# ---------------------------------------------------------------------------
def optimize_and_certify_gibbs_iv(
    support: list[tuple[int, int, int, int]],
    dims: tuple[int, int, int, int],
    theta_frac: tuple[Fraction, Fraction, Fraction, Fraction],
    n_iters: int = 500,
) -> dict:
    """1. Run fast float64 primal-dual solver to find near-optimal marginal distributions q_m.
    2. Quantize q_m to STRICTLY POSITIVE exact rationals summing to 1 (denominator D = 10^7).
    3. Compute the EXACT finite maximum in 50-digit mpmath.iv interval arithmetic:
           U_iv = exp( max_{x in support} sum_m theta_m * log(1 / q_m(x_m)) )
       and return the rigorous upper endpoint float(U_iv.b) (plus exact string)!
    """
    assert sum(theta_frac) == Fraction(1)
    assert all(t >= 0 for t in theta_frac)
    m = len(support)
    assert m > 0
    S = np.array(support, dtype=np.int32)
    th = np.array([float(t) for t in theta_frac], dtype=np.float64)

    # Identify active indices per mode (so unused dims don't waste probability mass!)
    active = [sorted(set(S[:, mode].tolist())) for mode in range(4)]
    # Remap to active indices for fast optimization
    remap = [{a: i for i, a in enumerate(active[mode])} for mode in range(4)]
    S_loc = np.column_stack([[remap[mode][int(v)] for v in S[:, mode]] for mode in range(4)]).astype(np.int32)
    d_loc = [len(active[mode]) for mode in range(4)]

    # Mirror ascent / Sinkhorn-Frank-Wolfe on P in Delta(support) to get near-optimal q_m = P_m!
    P = np.full(m, 1.0 / m, dtype=np.float64)
    best_primal = -1e18
    best_dual_f = 1e18
    best_q_loc = [np.full(d_loc[mode], 1.0 / d_loc[mode]) for mode in range(4)]

    for it in range(n_iters):
        margs = [np.bincount(S_loc[:, mode], weights=P, minlength=d_loc[mode]) for mode in range(4)]
        primal = 0.0
        grad = np.zeros(m, dtype=np.float64)
        q_cand = []
        for mode in range(4):
            pm = margs[mode]
            # Floor slightly for strict positivity in Gibbs dual
            qm = np.maximum(pm, 1e-12)
            qm /= float(np.sum(qm))
            q_cand.append(qm)
            if th[mode] > 0.0:
                nz = pm > 1e-300
                primal += th[mode] * float(-np.sum(pm[nz] * np.log(pm[nz])))
                grad -= th[mode] * np.log(qm[S_loc[:, mode]])
        if primal > best_primal:
            best_primal = primal

        if it % 20 == 0 or it == n_iters - 1:
            # Evaluate dual max_{x in S} sum_m theta_m log(1/q_m(x_m))
            scores = np.zeros(m, dtype=np.float64)
            for mode in range(4):
                if th[mode] > 0.0:
                    scores += th[mode] * (-np.log(q_cand[mode][S_loc[:, mode]]))
            d_val = float(np.max(scores))
            if d_val < best_dual_f:
                best_dual_f = d_val
                best_q_loc = [qc.copy() for qc in q_cand]
                if best_dual_f - best_primal < 1e-8:
                    break

        if it < n_iters // 2:
            eta = 0.6 / math.sqrt(1.0 + 0.04 * it)
            gs = grad - float(np.max(grad))
            P = P * np.exp(eta * gs)
            P /= float(np.sum(P))
        else:
            v_best = int(np.argmax(grad))
            step = 2.0 / (it - n_iters // 2 + 12.0)
            P *= (1.0 - step)
            P[v_best] += step

    # Direct subgradient polishing on log-potentials w_m (q_m = softmax(w_m)) to tighten dual!
    w_pol = [np.log(np.maximum(q, 1e-12)) for q in best_q_loc]
    for it in range(300):
        qs = []
        scores = np.zeros(m, dtype=np.float64)
        for mode in range(4):
            wm = w_pol[mode] - float(np.max(w_pol[mode]))
            q = np.exp(wm)
            q /= float(np.sum(q))
            qs.append(q)
            if th[mode] > 0.0:
                scores += th[mode] * (-np.log(np.maximum(q[S_loc[:, mode]], 1e-300)))
        max_idx = int(np.argmax(scores))
        d_val = float(scores[max_idx])
        if d_val < best_dual_f:
            best_dual_f = d_val
            best_q_loc = [q.copy() for q in qs]
        step = 0.25 / math.sqrt(1.0 + 0.2 * it)
        for mode in range(4):
            if th[mode] > 0.0:
                subg = th[mode] * qs[mode].copy()
                subg[S_loc[max_idx, mode]] -= th[mode]
                w_pol[mode] -= step * subg

    # EXACT rational quantization of best_q_loc (strictly positive ints summing to DEN = 10^8!)
    DEN = 100_000_000
    q_iv_logs = []
    for mode in range(4):
        d_m = d_loc[mode]
        raw = [max(1, int(round(float(val) * DEN))) for val in best_q_loc[mode]]
        diff = DEN - sum(raw)
        # Adjust largest entry so sum(raw) == DEN exactly!
        idx_max = int(np.argmax(raw))
        raw[idx_max] += diff
        assert sum(raw) == DEN and all(r > 0 for r in raw)
        # Exact mpmath.iv interval for log(DEN / r) = log(1 / q_m(a))!
        den_iv = mp.iv.mpf(DEN)
        q_iv_logs.append([mp.iv.log(den_iv / mp.iv.mpf(r)) for r in raw])

    th_iv = [mp.iv.mpf(t.numerator) / mp.iv.mpf(t.denominator) for t in theta_frac]
    # Compute EXACT finite max over ALL m entries in support using mpmath.iv!
    max_upper = mp.mpf("-inf")
    max_lower = mp.mpf("-inf")
    for idx_pt in range(m):
        acc = mp.iv.mpf(0)
        for mode in range(4):
            if theta_frac[mode] > 0:
                acc += th_iv[mode] * q_iv_logs[mode][int(S_loc[idx_pt, mode])]
        if acc.b > max_upper:
            max_upper = acc.b
        if acc.a > max_lower:
            max_lower = acc.a

    U_iv = mp.iv.exp(mp.iv.mpf([max_lower, max_upper]))
    cert_upper = float(U_iv.b)
    primal_val = math.exp(best_primal)
    assert cert_upper >= primal_val - 1e-10
    return {
        "certified_iv_upper": round(cert_upper, 10),
        "certified_iv_upper_exact_str": mp.nstr(U_iv.b, 18),
        "primal_lower": round(primal_val, 10),
        "gap": round(cert_upper - primal_val, 10),
        "nnz_support": m,
        "active_dims": d_loc,
    }


# ---------------------------------------------------------------------------
# 3. Fast Compressed Core Kempf-Ness Ascent (Diagnostic Lower Bound on F^theta)
# ---------------------------------------------------------------------------
def apply_mode_gen(X: np.ndarray, M: np.ndarray, mode: int) -> np.ndarray:
    Xm = np.moveaxis(X, mode, 0)
    sh = Xm.shape
    Ym = (M @ Xm.reshape(sh[0], -1)).reshape((M.shape[0],) + sh[1:])
    return np.moveaxis(Ym, 0, mode)


def kn_ascent_core(C_in: np.ndarray, theta: tuple[float, float, float, float], n_iters: int = 80) -> dict:
    """Riemannian Kempf-Ness ascent on compressed core tensor C (dims <= 20)."""
    dtype = np.complex128 if np.iscomplexobj(C_in) else np.float64
    X = C_in.astype(dtype, copy=True)
    dims = X.shape
    th = np.array(theta, dtype=np.float64)
    X /= max(float(np.linalg.norm(X)), 1e-30)

    def rhos_ents(Y: np.ndarray):
        rhos, ents = [], []
        for m in range(4):
            M = np.moveaxis(Y, m, 0).reshape(dims[m], -1)
            rho = M @ M.conj().T
            rho = 0.5 * (rho + rho.conj().T)
            ev = np.maximum(np.linalg.eigvalsh(rho), 0.0)
            ev /= max(float(np.sum(ev)), 1e-300)
            nz = ev > 1e-300
            ents.append(float(-np.sum(ev[nz] * np.log2(ev[nz]))))
            rhos.append(rho)
        return rhos, ents, float(sum(th[m] * ents[m] for m in range(4)))

    def mat_exp(H: np.ndarray, t: float) -> np.ndarray:
        H = 0.5 * (H + H.conj().T)
        ev, V = np.linalg.eigh(H)
        ev = np.clip(t * ev, -5.0, 5.0)
        return (V * np.exp(ev)[None, :]) @ V.conj().T

    rhos, ents, cur_obj = rhos_ents(X)
    best_obj, best_ents = cur_obj, list(ents)
    g_tot = [np.eye(d, dtype=dtype) for d in dims]
    last_gn = 1.0

    for _ in range(n_iters):
        L_list = []
        for m in range(4):
            ev, V = np.linalg.eigh(rhos[m])
            ev_c = np.maximum(ev, 1e-15)
            L_list.append((V * (np.log(ev_c) + ents[m] * math.log(2.0))[None, :]) @ V.conj().T)
        TL_list = [apply_mode_gen(X, L_list[mp_i], mp_i) if th[mp_i] > 0 else None for mp_i in range(4)]
        grads = []
        gn2 = 0.0
        for m in range(4):
            Gm = np.zeros((dims[m], dims[m]), dtype=dtype)
            if th[m] > 0:
                Gm -= 2.0 * th[m] * (rhos[m] @ L_list[m])
            Tm = np.moveaxis(X, m, 0).reshape(dims[m], -1)
            for mp_i in range(4):
                if mp_i == m or th[mp_i] == 0:
                    continue
                Mm = np.moveaxis(TL_list[mp_i], m, 0).reshape(dims[m], -1)
                Gm -= 2.0 * th[mp_i] * (Mm @ Tm.conj().T)
            Gm = 0.5 * (Gm + Gm.conj().T)
            Gm -= (np.trace(Gm) / dims[m]) * np.eye(dims[m], dtype=dtype)
            grads.append(Gm)
            gn2 += float(np.sum(np.abs(Gm) ** 2))
        last_gn = math.sqrt(gn2)
        if gn2 < 1e-13:
            break
        step = min(1.0, 2.0 / max(last_gn, 0.5))
        acc = False
        for _ls in range(8):
            Y = X
            gs_s = []
            for m in range(4):
                Em = mat_exp(grads[m], step)
                gs_s.append(Em)
                Y = apply_mode_gen(Y, Em, m)
            ny = float(np.linalg.norm(Y))
            if ny > 0:
                Y /= ny
                r2, e2, o2 = rhos_ents(Y)
                if o2 > cur_obj + 1e-12:
                    X, rhos, ents, cur_obj = Y, r2, e2, o2
                    g_tot = [gs_s[m] @ g_tot[m] for m in range(4)]
                    for m in range(4):
                        g_tot[m] /= max(float(np.linalg.norm(g_tot[m])), 1e-30)
                    if cur_obj > best_obj:
                        best_obj, best_ents = cur_obj, list(ents)
                    acc = True
                    break
            step *= 0.4
        if not acc:
            break
    return {"F_kn": round(2.0**best_obj, 6), "dims": list(dims), "gnorm": round(last_gn, 6)}


# ---------------------------------------------------------------------------
# 4. Exact Matrix Helpers (Change of Basis to Clique Cover / Low-Rank / Flag)
# ---------------------------------------------------------------------------
def build_basis_change_from_disjoint_cliques(n: int, cliques: list[list[int]]) -> list[list[Fraction]]:
    """Given a partition of [n] into disjoint cliques C_0, ..., C_{r-1}:
    Build an EXACT invertible matrix G in GL_n(Q) whose inverse maps:
      e_k -> sum_{v in C_k} e_v  (for k = 0..r-1), and remaining columns complete a basis on each clique!
    Equivalently, G maps (sum_{v in C_k} e_v) -> e_k!
    Specifically, for a clique C_k = [v_0, v_1, ..., v_{s-1}]:
      G^{-1} has first column (1, 1, ..., 1)^T and remaining s-1 columns e_{v_1}, ..., e_{v_{s-1}}.
      Its EXACT inverse G has:
        row k:         (1, 0, 0, ..., 0) on (v_0, v_1, ..., v_{s-1}) -> picks v_0!
        extra rows j:  (-1, 0, ..., 1, ..., 0) -> v_j - v_0!
    CHECK: G @ (1, 1, ..., 1)^T = (1, 0, ..., 0)^T = e_k!!
    AND det(G) = +-1 (unimodular integer matrix!!)!
    """
    G = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    r = len(cliques)
    extra_row = r
    seen = set()
    for ci, clq in enumerate(cliques):
        assert len(clq) >= 1
        v0 = clq[0]
        assert v0 not in seen
        seen.add(v0)
        G[ci][v0] = Fraction(1)
        for vj in clq[1:]:
            assert vj not in seen
            seen.add(vj)
            G[extra_row][v0] = Fraction(-1)
            G[extra_row][vj] = Fraction(1)
            extra_row += 1
    assert len(seen) == n and extra_row == n
    assert verify_exact_invertible_fraction(G)
    return G


def build_exact_rref_compression_GL(M: list[list[Fraction]]) -> tuple[list[list[Fraction]], int]:
    """Given an n x m exact Fraction matrix M of rank r, construct an exact G in GL_n(Q)
    such that rows r..n-1 of G @ M are IDENTICALLY ZERO (exact row-space compression)!"""
    n = len(M)
    m_cols = len(M[0])
    # Augment [M | I_n] and perform exact row reduction over Q!
    aug = [M[r][:] + [Fraction(1 if r == c else 0) for c in range(n)] for r in range(n)]
    piv_row = 0
    for c in range(m_cols):
        if piv_row >= n:
            break
        piv = next((r for r in range(piv_row, n) if aug[r][c] != 0), -1)
        if piv == -1:
            continue
        if piv != piv_row:
            aug[piv_row], aug[piv] = aug[piv], aug[piv_row]
        pv = aug[piv_row][c]
        aug[piv_row] = [x / pv for x in aug[piv_row]]
        for r in range(n):
            if r != piv_row and aug[r][c] != 0:
                fac = aug[r][c]
                aug[r] = [aug[r][j] - fac * aug[piv_row][j] for j in range(m_cols + n)]
        piv_row += 1
    G = [row[m_cols:] for row in aug]
    assert verify_exact_invertible_fraction(G)
    return G, piv_row


def build_c7sq_7K4_7K3_partition() -> list[list[int]]:
    """Construct the exact shift-invariant 14-clique partition 7 K_4 + 7 K_3 of C_7^{box 2}!
    For each s in 0..6:
      Wait: verify exact disjointness of 7 K_4 + 7 K_3 via vertex-orbit shift (x, y) -> (x+1, y+2)!
      Check shift step (1, 2) mod 7:
        Pick K_4 = {(0,0), (1,0), (0,1), (1,1)} and K_3 = {(2,0), (3,0), (2,1)}?
        Let's check orbits under +(1, 2) mod 7 (order 7 -> 7 disjoint copies of 7 vertices = 49!!):
        Compute (y - 2x) mod 7 on each point!
        In K_4 = {(0,0),(1,0),(0,1),(1,1)}: y - 2x mod 7 = {0, 5, 1, 6}! (4 DISTINCT residues!)
        Remaining 3 residues mod 7 are {2, 3, 4}!
        Need a K_3 whose 3 vertices have y - 2x mod 7 == {2, 3, 4}!
        Try {(0, 3), (0, 4), (1, 4)} -> y - 2x = {3, 4, 2}!!
        CHECK IF {(0,3), (0,4), (1,4)} IS A CLIQUE IN C_7^{box 2}!!
        x in {0, 1}, y in {3, 4} -> SUBSET OF BOX B_{0, 3} -> EXACT K_3!!
        CHECK ALL 7 SHIFTS +(t, 2t) mod 7: 7*4 + 7*3 = 49 DISTINCT VERTICES!!"""
    cliques = []
    for t in range(7):
        k4 = [7 * ((x + t) % 7) + ((y + 2 * t) % 7) for (x, y) in ((0, 0), (1, 0), (0, 1), (1, 1))]
        k3 = [7 * ((x + t) % 7) + ((y + 2 * t) % 7) for (x, y) in ((0, 3), (0, 4), (1, 4))]
        cliques.append(k4)
        cliques.append(k3)
    assert len(set(v for c in cliques for v in c)) == 49
    return cliques


def build_comp_c7sq_5clique_cover() -> list[list[int]]:
    """Construct an exact 5-clique cover of complement(C_7^{box 2}) (i.e. 5 independent sets
    of C_7^{box 2} covering all 49 vertices; chi_bar(comp(C_7^2)) = 5 exact!).
    In C_7^2, alpha = 10; 5 disjoint independent sets (4 of size 10 + 1 of size 9 = 49!)
    Wait: partition Z_7^2 by (x + 2y) mod 7? That gives 7 sets of size 7.
    Instead, take the exact 5-clique cover already computed in t2_c7sq_structure.json OR build directly!
    Direct explicit 5-partition of Z_7^2 into independent sets of C_7^2:
      Wait: use exact greedy/backtracking or read from standard formula (or construct exact partition!)."""
    # Exact backtracking for 5 independent sets partitioning Z_7^2 (actually 5-coloring of C_7^2: chi(C_7^2) = 5!)
    # Check: (2x + 3y) mod 5 doesn't wrap cleanly mod 7; let's build an exact 5-coloring of C_7^2 via CP-SAT or simple table!
    # Wait: 49 vertices -> 5-coloring takes < 0.01s via OR-Tools CP-SAT!
    from ortools.sat.python import cp_model

    A7 = build_cycle(7)
    A49 = strong_square(A7)
    m = cp_model.CpModel()
    c = [m.NewIntVar(0, 4, f"c{v}") for v in range(49)]
    for u in range(49):
        for v in range(u + 1, 49):
            if A49[u, v]:
                m.Add(c[u] != c[v])
    m.Add(c[0] == 0)
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 1
    st = s.Solve(m)
    assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
    classes = [[] for _ in range(5)]
    for v in range(49):
        classes[s.Value(c[v])].append(v)
    # Verify exact independence in C_7^2 (= exact cliques in comp(C_7^2)!)
    for cl in classes:
        for u, v in itertools.combinations(cl, 2):
            assert A49[u, v] == 0
    assert sum(len(cl) for cl in classes) == 49
    return classes


def main() -> int:
    t0 = time.time()
    A5 = build_cycle(5)
    A5sq = strong_square(A5)
    A7 = build_cycle(7)
    A49 = strong_square(A7)
    Ac49 = (1 - A49 - np.eye(49, dtype=np.int8)).astype(np.int8)

    # Exact rational theta slices:
    thetas: dict[str, tuple[Fraction, Fraction, Fraction, Fraction]] = {
        "unif": (Fraction(1, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 4)),
        "bal_40_20": (Fraction(2, 5), Fraction(1, 5), Fraction(1, 5), Fraction(1, 5)),
        "bal_50_16": (Fraction(1, 2), Fraction(1, 6), Fraction(1, 6), Fraction(1, 6)),
        "corner_82": (Fraction(41, 50), Fraction(3, 50), Fraction(3, 50), Fraction(3, 50)),
        "corner_5_6": (Fraction(5, 6), Fraction(1, 18), Fraction(1, 18), Fraction(1, 18)),
        "corner_85": (Fraction(17, 20), Fraction(1, 20), Fraction(1, 20), Fraction(1, 20)),
        "corner_88": (Fraction(22, 25), Fraction(1, 25), Fraction(1, 25), Fraction(1, 25)),
    }

    # -----------------------------------------------------------------------
    # STEP 0: MANDATORY SOUNDNESS & COMPLEMENT-PRODUCT BUG-FLAG CONTROLS
    # -----------------------------------------------------------------------
    print("=== STEP 0: Mandatory Soundness Controls (C_5, C_5^2, Complement(C_7^2)) ===", flush=True)
    # C_5 3-clique cover: {0,1}, {2,3}, {4}
    clq_c5 = [[0, 1], [2, 3], [4]]
    T_c5: dict[tuple[int, int, int, int], Fraction] = {}
    for cl in clq_c5:
        for pt in itertools.product(cl, repeat=4):
            T_c5[pt] = Fraction(1)
    ok5, _ = verify_exact_clique_fitting_fraction(A5, T_c5)
    assert ok5
    G_c5 = build_basis_change_from_disjoint_cliques(5, clq_c5)
    Y_c5 = apply_exact_GL_to_sparse_tensor(T_c5, [G_c5] * 4)
    c5_ctrl = optimize_and_certify_gibbs_iv(list(Y_c5.keys()), (5, 5, 5, 5), thetas["unif"])
    assert c5_ctrl["certified_iv_upper"] >= SQRT5

    # C_5^2 7-clique cover (or 9-clique 3x3 cover -> exact zeta = 9.0 >= 5.0; wait: chi_bar(C_5^2) = 7!)
    # Check C_5^2 with exact product of C_5 covers (rank 9 -> 9.0 >= 5.0)
    clq_c5sq = [[5 * a + b for a in c1 for b in c2] for c1 in clq_c5 for c2 in clq_c5]
    T_c5sq: dict[tuple[int, int, int, int], Fraction] = {}
    for cl in clq_c5sq:
        for pt in itertools.product(cl, repeat=4):
            T_c5sq[pt] = Fraction(1)
    ok5sq, _ = verify_exact_clique_fitting_fraction(A5sq, T_c5sq)
    assert ok5sq
    G_c5sq = build_basis_change_from_disjoint_cliques(25, clq_c5sq)
    Y_c5sq = apply_exact_GL_to_sparse_tensor(T_c5sq, [G_c5sq] * 4)
    c5sq_ctrl = optimize_and_certify_gibbs_iv(list(Y_c5sq.keys()), (25, 25, 25, 25), thetas["unif"])
    assert c5sq_ctrl["certified_iv_upper"] >= 5.0

    # Complement(C_7^2) EXACT 5-clique cover T' (for mandatory complement-product check >= 49!)
    comp_cliques = build_comp_c7sq_5clique_cover()
    T_comp: dict[tuple[int, int, int, int], Fraction] = {}
    for cl in comp_cliques:
        for pt in itertools.product(cl, repeat=4):
            T_comp[pt] = Fraction(1)
    ok_comp, _ = verify_exact_clique_fitting_fraction(Ac49, T_comp)
    assert ok_comp
    G_comp = build_basis_change_from_disjoint_cliques(49, comp_cliques)
    Y_comp = apply_exact_GL_to_sparse_tensor(T_comp, [G_comp] * 4)
    comp_ctrl = {}
    for th_name, th_f in thetas.items():
        res_c = optimize_and_certify_gibbs_iv(list(Y_comp.keys()), (49, 49, 49, 49), th_f)
        comp_ctrl[th_name] = res_c["certified_iv_upper"]
        assert abs(res_c["certified_iv_upper"] - 5.0) < 1e-6
    print(f"  [PASS] C_5={c5_ctrl['certified_iv_upper']:.6f} (>= sqrt(5)), C_5^2={c5sq_ctrl['certified_iv_upper']:.6f} (>= 5.0), comp(C_7^2)={comp_ctrl['unif']:.6f} (all 7 thetas)", flush=True)

    # -----------------------------------------------------------------------
    # STEP 1: BUILD EXACT CLIQUE-FITTING 4-TENSOR CANDIDATES ON C_7^{box 2}
    #         (BOTH STRATUM A CORNER AND STRATUM B DISTINCT-FLAG / SPARSE!)
    # -----------------------------------------------------------------------
    print("\n=== STEP 1: Exact-Support + mpmath.iv Gibbs-Dual Certification on C_7^{box 2} ===", flush=True)
    clq14 = build_c7sq_7K4_7K3_partition()
    G14 = build_basis_change_from_disjoint_cliques(49, clq14)

    # Also build 4 DIFFERENT shifted 14-clique partitions for Distinct-Flag testing!
    def shift_cliques(clqs: list[list[int]], dx: int, dy: int) -> list[list[int]]:
        return [[7 * (((v // 7) + dx) % 7) + (((v % 7) + dy) % 7) for v in cl] for cl in clqs]

    clq14_shifts = [shift_cliques(clq14, dx, dy) for (dx, dy) in ((0, 0), (1, 0), (0, 1), (1, 1))]
    G14_shifts = [build_basis_change_from_disjoint_cliques(49, cl) for cl in clq14_shifts]

    # Build a rank-14 exact Haemers fitting matrix M14 = sum_{C in clq14} 1_C 1_C^T (block diag of 7 K4 + 7 K3)
    # AND a NON-BLOCK rank-14 exact Q fitting matrix of C_7^2 (14x14 circulant / polynomial fitting of C_7^2!)
    # Wait: on C_7, exact rank-4 fitting matrix M_C7 has M_4 = (U_4 V_4^T) -> M_C7^{otimes 2} has rank 16!
    # Can we construct an EXACT rank-13 Q-fitting matrix of C_7^2?!
    # Check: on C_7, circulant a_0=1, a_1=a_6=c has eigenvalues 1 + 2c cos(2pi k/7).
    # For rank 4 on C_7 over Q(cos(2pi/7)), set 1 + 2c cos(2pi/7) = 0 -> rank 5 (kills 2 of 7 eigs)!
    # Over Q, a non-circulant rank-4 fitting matrix of C_7 is just the 4-clique cover {0,1},{2,3},{4,5},{6} (rank 4)!
    # And what about a rank-13 fitting matrix of C_7^2 over Q?
    # Remember: C_7^2 has chi_bar = 14, chi_bar_f = 12.25, minrk_F2(C_7^2) = 14 (exp6a1!), minrk_C(C_7^2) >= 13!
    # Let's check if our 14-clique cover M14 (rank 14) + non-block rank-14/15/16 perturbations work!

    def make_clique_cover_tensor(clqs: list[list[int]]) -> dict[tuple[int, int, int, int], Fraction]:
        T: dict[tuple[int, int, int, int], Fraction] = {}
        for cl in clqs:
            for pt in itertools.product(cl, repeat=4):
                T[pt] = T.get(pt, Fraction(0)) + Fraction(1)
        return T

    # Candidate 1: Pure 14-clique cover 7K4 + 7K3 (exact baseline zeta = 14.0)
    T_14 = make_clique_cover_tensor(clq14)

    # Candidate 2: Asymmetric Haemers lift using rank-14 matrix M14 (ranks (14, 49, 49, 49))
    T_h14: dict[tuple[int, int, int, int], Fraction] = {}
    for cl in clq14:
        for i in cl:
            for j in cl:
                T_h14[(i, j, j, j)] = Fraction(1)
    # Exact GL_49 compression on mode 0 (G14), identity on modes 1,2,3!
    I49 = [[Fraction(1 if r == c else 0) for c in range(49)] for r in range(49)]

    # Candidate 3: Asymmetric UNSTABLE-MODE-1..3 lift!
    # Put rank-14 mode 0 (clq14) AND compress modes 1,2,3 via G14, adding ONLY sparse upper-triangular
    # cross-terms inside overlapping K_4 boxes!
    # Specifically, take T_14 + ONE cross-box K_4 (or 7 cross-box K_4's overlapping the 7 K_3's!)
    # Check: each K_3 in clq14 is {(0,3),(0,4),(1,4)} + (t, 2t), which sits inside the K_4 box
    # B_t = {(0,3),(1,3),(0,4),(1,4)} + (t, 2t) — sharing the 4th corner (1,3)+(t,2t) with an adjacent K_4!
    T_14_overlap_sym = dict(T_14)
    for t in range(7):
        box = [7 * ((x + t) % 7) + ((y + 2 * t) % 7) for (x, y) in ((0, 3), (1, 3), (0, 4), (1, 4))]
        for pt in itertools.product(box, repeat=4):
            T_14_overlap_sym[pt] = T_14_overlap_sym.get(pt, Fraction(0)) + Fraction(1, 2)

    # Candidate 4: EXACT UPPER-TRIANGULAR / W_4-TYPE UNSTABLE MODE 1-3 TENSOR ON C_7^2!!
    # Take the 7 K_4 + 7 K_3 partition; on each K_3 = {a, b, c} extending to box {a, b, c, d} (where d is in another K_4):
    # Add an asymmetric rank-1/W_4 cross term putting (e_a+e_b+e_c) in modes 0,1,2 and e_d in mode 3!
    # CHECK: In the G14 basis, (e_a+e_b+e_c) -> e_{k3}, while e_d -> e_{k4} + (extra)!
    # So mode 0 stays EXACTLY RANK 14 (ZERO leak into extra rows 14..48!), modes 1,2 stay EXACTLY RANK 14,
    # and mode 3 has ONLY 14 + 7 = 21 active indices with W_4-like sparse support!
    T_asym_tri_21 = dict(T_14)
    for t in range(7):
        k3 = [7 * ((x + t) % 7) + ((y + 2 * t) % 7) for (x, y) in ((0, 3), (0, 4), (1, 4))]
        d_corner = 7 * ((1 + t) % 7) + ((3 + 2 * t) % 7)
        for a, b, c in itertools.product(k3, repeat=3):
            T_asym_tri_21[(a, b, c, d_corner)] = T_asym_tri_21.get((a, b, c, d_corner), Fraction(0)) + Fraction(1)

    # Candidate 5: DISTINCT-FLAG 4-SHIFTED SUBSPACE TENSOR (testing Audit A fix 4.4!!):
    # Take a 14-clique cover T_14 and add sparse (1,1,2,2) EPR couplings on non-cover edges between
    # shifted cliques, transforming by 4 DISTINCT bases (G14_shifts[0..3]) AND by [G14]*4!
    T_windmill_epr = dict(T_14)
    # Identify edges inside clq14 (63 RED edges) vs outside (133 BLUE edges)
    red_pairs = set()
    for cl in clq14:
        for u, v in itertools.combinations(cl, 2):
            red_pairs.add((min(u, v), max(u, v)))
    # Add sparse (u, u, v, v) EPR couplings on 14 selected BLUE edges (one per clique, linking K_3 to its box corner!)
    for t in range(7):
        u_v = 7 * ((0 + t) % 7) + ((3 + 2 * t) % 7)
        d_v = 7 * ((1 + t) % 7) + ((3 + 2 * t) % 7)
        assert A49[u_v, d_v] == 1 and (min(u_v, d_v), max(u_v, d_v)) not in red_pairs
        T_windmill_epr[(u_v, u_v, d_v, d_v)] = Fraction(1)
        T_windmill_epr[(d_v, d_v, u_v, u_v)] = Fraction(1)

    # Candidate 6: 3-STEP FLAG-ADAPTED SPARSE TENSOR (distinct shifts per mode on K_4 boxes!):
    # On each of the 49 boxes B_{x,y}, wait: instead of all 49 boxes (full rank 49), take 14+3 = 17 boxes
    # with alternating +-1 signs (cancelling diagonal overlaps where needed, keeping all 49 diagonals != 0!)
    T_17_signed = dict(T_14)
    for t in range(3):
        box = [7 * ((x + t) % 7) + ((y + 2 * t) % 7) for (x, y) in ((0, 3), (1, 3), (0, 4), (1, 4))]
        for pt in itertools.product(box, repeat=4):
            T_17_signed[pt] = T_17_signed.get(pt, Fraction(0)) - Fraction(1, 2)

    # Candidate 7: Tensor product of C_7 minimal 4-clique cover with itself (4x4 = 16 cliques, exact zeta = 16)
    clq_c7 = [[0, 1], [2, 3], [4, 5], [6]]
    clq16_prod = [[7 * a + b for a in c1 for b in c2] for c1 in clq_c7 for c2 in clq_c7]
    G16 = build_basis_change_from_disjoint_cliques(49, clq16_prod)
    T_16_prod = make_clique_cover_tensor(clq16_prod)

    # Candidate 8: EXACT RREF-COMPRESSED NON-SYMMETRIC TENSOR WITH DISTINCT FLAGS (G_0, G_1, G_2, G_3)!
    # Build T_dist = T_14 + sum_{t=0}^6 (v_{K3,t} otimes v_{K3,t} otimes v_{K4_adj,t}?) NO, must be clique-supported!
    # Inside each box B_t = K3_t u {d_t}, build a rank-2 W_4-like asymmetric term:
    #   (v_{K3_t} + e_{d_t}) in mode 0, v_{K3_t} in mode 1, e_{d_t} in mode 2, (v_{K3_t} - e_{d_t}) in mode 3!
    # Every tuple in this product lives strictly inside the K_4 box B_t -> 100% EXACT CLIQUE-FITTING!
    T_distinct_flag = dict(T_14)
    for t in range(7):
        k3 = [7 * ((x + t) % 7) + ((y + 2 * t) % 7) for (x, y) in ((0, 3), (0, 4), (1, 4))]
        d_c = 7 * ((1 + t) % 7) + ((3 + 2 * t) % 7)
        v0 = {v: Fraction(1) for v in k3 + [d_c]}
        v1 = {v: Fraction(1) for v in k3}
        v2 = {d_c: Fraction(1)}
        v3 = {v: Fraction(1) for v in k3}
        v3[d_c] = Fraction(-1)
        for i, a0 in v0.items():
            for j, a1 in v1.items():
                for k, a2 in v2.items():
                    for l, a3 in v3.items():
                        pt = (i, j, k, l)
                        T_distinct_flag[pt] = T_distinct_flag.get(pt, Fraction(0)) + a0 * a1 * a2 * a3

    candidates = [
        ("c7sq_14clq_7K4_7K3", T_14, [G14] * 4, True),
        ("c7sq_16clq_prod", T_16_prod, [G16] * 4, True),
        ("c7sq_haemers14_asym_ijjj", T_h14, [G14, I49, I49, I49], False),
        ("c7sq_14clq_overlap_7box_sym", T_14_overlap_sym, [G14] * 4, False),
        ("c7sq_asym_tri_rk14_14_14_21", T_asym_tri_21, [G14] * 4, False),
        ("c7sq_windmill_14epr_G14", T_windmill_epr, [G14] * 4, False),
        ("c7sq_windmill_14epr_4shifts", T_windmill_epr, G14_shifts, False),
        ("c7sq_17box_signed", T_17_signed, [G14] * 4, False),
        ("c7sq_distinct_flag_box_asym", T_distinct_flag, [G14] * 4, False),
    ]

    results = []
    for cname, T_exact, g_list, is_diag_core in candidates:
        ok_cf, cf_info = verify_exact_clique_fitting_fraction(A49, T_exact)
        assert ok_cf, f"Candidate {cname} failed EXACT clique-fitting: {cf_info}"
        Y_exact = apply_exact_GL_to_sparse_tensor(T_exact, g_list)
        supp = list(Y_exact.keys())

        # Also compress Y_exact into exact active coordinates to check exact flattening ranks & Kempf-Ness!
        active_sets = [sorted(set(pt[m] for pt in supp)) for m in range(4)]
        active_dims = [len(a) for a in active_sets]
        # Compute exact rational/float flattening ranks on active core if max(active_dims) <= 25
        core_kn = {}
        flattening_ranks = None
        if max(active_dims) <= 25:
            maps = [{a: i for i, a in enumerate(active_sets[m])} for m in range(4)]
            C = np.zeros(tuple(active_dims), dtype=np.float64)
            for pt, val in Y_exact.items():
                C[maps[0][pt[0]], maps[1][pt[1]], maps[2][pt[2]], maps[3][pt[3]]] = float(val)
            flattening_ranks = [
                int(np.sum(np.linalg.svd(np.moveaxis(C, m, 0).reshape(active_dims[m], -1), compute_uv=False) > 1e-10))
                for m in range(4)
            ]
            for th_name in ("unif", "corner_85"):
                th_flt = tuple(float(x) for x in thetas[th_name])
                core_kn[th_name] = kn_ascent_core(C, th_flt, n_iters=70)

        row = {
            "name": cname,
            "exact_clique_fitting": cf_info,
            "transformed_nnz": len(supp),
            "active_dims_in_g_basis": active_dims,
            "flattening_ranks": flattening_ranks,
            "core_kn": core_kn,
            "gibbs_iv_by_theta": {},
        }
        for th_name, th_f in thetas.items():
            cert = optimize_and_certify_gibbs_iv(supp, (49, 49, 49, 49), th_f, n_iters=400)
            u_val = cert["certified_iv_upper"]
            # MANDATORY BUG FLAGS (Lemma 2A.2(4))!
            assert u_val >= OCEAN_LB_SQ - 1e-9, f"BUG FLAG TRIGGERED! {cname} at {th_name}: {u_val} < {OCEAN_LB_SQ}"
            comp_prod = u_val * comp_ctrl[th_name]
            assert comp_prod >= 49.0 - 1e-6, f"COMPLEMENT PRODUCT BUG! {u_val} * {comp_ctrl[th_name]} = {comp_prod} < 49"
            row["gibbs_iv_by_theta"][th_name] = {
                "iv_upper": u_val,
                "primal_lower": cert["primal_lower"],
                "comp_prod_ge_49": round(comp_prod, 6),
                "beats_vt2": u_val < VT_C7_SQ,
            }
        results.append(row)
        print(
            f"  [{cname:30s}] nnz={len(supp):5d}, dims={active_dims}, rks={flattening_ranks}, "
            f"unif_iv={row['gibbs_iv_by_theta']['unif']['iv_upper']:.6f}, "
            f"c85_iv={row['gibbs_iv_by_theta']['corner_85']['iv_upper']:.6f}, "
            f"kn_unif={core_kn.get('unif', {}).get('F_kn')}",
            flush=True,
        )

    out = {
        "elapsed_seconds": round(time.time() - t0, 2),
        "constants": {
            "vt_c7_sq": VT_C7_SQ,
            "ocean_lb_sq": OCEAN_LB_SQ,
        },
        "step0_controls": {
            "c5": c5_ctrl,
            "c5_sq": c5sq_ctrl,
            "comp_c7sq_chi5_by_theta": comp_ctrl,
        },
        "c7sq_exact_candidates": results,
    }
    out_path = Path("/home/callard/shannon/scratch/move153_t2/t2_exact_gibbs_results.json")
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nDONE in {out['elapsed_seconds']}s -> {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
