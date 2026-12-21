#!/usr/bin/env python3
"""Global Bethe, Chertkov-Chernyak loop series, Kikuchi, TRW, Minc-Bregman,
and Shearer/Galvin-Tetali-Zhao upper-bound audit on C_5, C_7, Cbar_7,
C_5^2, C_7^2, C_7 x Cbar_7, and scaling across C_7^{boxplus d} (d=1..7).

Runs strictly with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path
import sys
import time

import numpy as np
from scipy.optimize import brentq, minimize_scalar

REPO_ROOT = Path(__file__).resolve().parents[9]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

VARTHETA_C7 = cs.VARTHETA_C7
VARTHETA_C7_COMP = cs.VARTHETA_C7_COMP
SQRT5 = cs.THETA_C5


# ---------------------------------------------------------------------------
# Exact Independence Polynomials Z_G(lambda)
# ---------------------------------------------------------------------------
def poly_add(a: list[int], b: list[int]) -> list[int]:
    n = max(len(a), len(b))
    out = [0] * n
    for i, x in enumerate(a):
        out[i] += x
    for i, x in enumerate(b):
        out[i] += x
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def poly_eval(coeffs: list[int], lam: float) -> float:
    acc = 0.0
    for c in reversed(coeffs):
        acc = acc * lam + float(c)
    return acc


def poly_log_eval(coeffs: list[int], lam: float) -> float:
    """Stable log(sum_k coeffs[k] * lam^k) for large lam."""
    log_lam = math.log(lam)
    terms = []
    for k, c in enumerate(coeffs):
        if c > 0:
            terms.append(math.log(float(c)) + k * log_lam)
    m = max(terms)
    return m + math.log(sum(math.exp(t - m) for t in terms))


def exact_indep_sets_bitmask(A: np.ndarray) -> tuple[list[int], list[int]]:
    """Return (masks, sizes) of all independent sets of graph with adjacency A."""
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if A[i, j]:
                m |= 1 << j
        nbr[i] = m
    masks: list[int] = []
    sizes: list[int] = []

    def dfs(idx: int, mask: int, blocked: int, sz: int) -> None:
        if idx == n:
            masks.append(mask)
            sizes.append(sz)
            return
        dfs(idx + 1, mask, blocked, sz)
        if not (blocked & (1 << idx)):
            dfs(idx + 1, mask | (1 << idx), blocked | nbr[idx], sz + 1)

    dfs(0, 0, 0, 0)
    return masks, sizes


def exact_Z_cycle_strong_product(m_cycle: int, A_H: np.ndarray) -> list[int]:
    """Exact independence polynomial Z_{C_m boxplus H}(lambda) via transfer matrix.

    States are independent sets S of H. Transition S -> T is valid iff
    S intersects neither T nor N_H(T), equivalently S & closed_nbr(T) == 0.
    Uses exact Python int polynomials for zero rounding error.
    """
    n = A_H.shape[0]
    cnbr = [1 << i for i in range(n)]
    for i in range(n):
        for j in range(n):
            if A_H[i, j]:
                cnbr[i] |= 1 << j
    masks, sizes = exact_indep_sets_bitmask(A_H)
    s = len(masks)
    closed_of_state = [0] * s
    for idx, mask in enumerate(masks):
        c = 0
        mm = mask
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            c |= cnbr[v]
            mm ^= lsb
        closed_of_state[idx] = c
    compat: list[list[int]] = [[] for _ in range(s)]
    for i in range(s):
        mi = masks[i]
        for j in range(s):
            if (mi & closed_of_state[j]) == 0:
                compat[j].append(i)

    # Compute Tr(M(lam)^m) where M[i, j] = lam^{|S_i|} * [i compat j]
    # by evolving from each starting state s0.
    total: dict[int, int] = {}
    for s0 in range(s):
        # dp[state][deg] = count
        dp: list[dict[int, int]] = [{} for _ in range(s)]
        dp[s0][0] = 1
        for _step in range(m_cycle):
            nxt: list[dict[int, int]] = [{} for _ in range(s)]
            for u in range(s):
                du = dp[u]
                if not du:
                    continue
                for v in compat[u]:
                    dv = sizes[v]
                    nv = nxt[v]
                    for k, cnt in du.items():
                        nk = k + dv
                        nv[nk] = nv.get(nk, 0) + cnt
            dp = nxt
        for k, cnt in dp[s0].items():
            total[k] = total.get(k, 0) + cnt
    max_deg = max(total)
    return [total.get(k, 0) for k in range(max_deg + 1)]


def exact_Z_from_indep_sets(A: np.ndarray) -> list[int]:
    _, sizes = exact_indep_sets_bitmask(A)
    max_deg = max(sizes)
    coeffs = [0] * (max_deg + 1)
    for sz in sizes:
        coeffs[sz] += 1
    return coeffs


# ---------------------------------------------------------------------------
# Bethe Free Energy, Cavity BP Fixed Point, Bethe-Hessian & TRW
# ---------------------------------------------------------------------------
def solve_cavity_q(D: int, lam: float) -> float:
    """Solve exact uniform hard-core BP cavity equation q = lam * (1 - q)^D."""
    if D == 0:
        return lam / (1.0 + lam)
    if lam == 0.0:
        return 0.0

    def f(q: float) -> float:
        return q - lam * ((1.0 - q) ** D)

    return float(brentq(f, 0.0, 1.0, xtol=1e-15, rtol=1e-15))


def log_Z_bethe_regular(n: int, D: int, lam: float) -> tuple[float, float, float]:
    """Exact uniform hard-core Bethe log-partition function on D-regular n-vertex graph.

    Closed form: ln Z_Bethe = n * (ln(1+q) - (D/2) * ln(1-q^2)), where q = lam*(1-q)^D.
    Returns (ln_Z_bethe, q, b).
    """
    if D == 0:
        b = lam / (1.0 + lam)
        return n * math.log1p(lam), b, b
    # For very large lam, solve in log(1-q) to avoid underflow
    if lam > 1e12:
        # Let u = 1 - q, then (1 - u) = lam * u^D => ln(1-u) - D*ln(u) = ln(lam)
        log_lam = math.log(lam)

        def g(log_u: float) -> float:
            u = math.exp(log_u)
            return math.log1p(-u) - D * log_u - log_lam

        lo = -(log_lam + 2.0) / D
        hi = -log_lam / D + 1e-12
        log_u = float(brentq(g, lo, min(hi, -1e-15), xtol=1e-15, rtol=1e-15))
        u = math.exp(log_u)
        q = 1.0 - u
        b = q / (1.0 + q)
        # ln(1+q) - (D/2)*(ln(1-q) + ln(1+q)) = (1 - D/2)*ln(1+q) - (D/2)*ln(u)
        ln_z = n * ((1.0 - 0.5 * D) * math.log1p(q) - 0.5 * D * log_u)
        return ln_z, q, b

    q = solve_cavity_q(D, lam)
    b = q / (1.0 + q)
    ln_z = n * (math.log1p(q) - 0.5 * D * math.log1p(-q * q))
    return ln_z, q, b


def trw_log_Z_uniform_rho(n: int, D: int, lam: float, rho: float) -> tuple[float, float]:
    """Uniform-rho Wainwright-Jaakkola-Willsky TRW upper bound on ln Z_G(lam).

    Valid for any rho in the spanning-tree polytope (for edge-transitive graphs
    or by Nash-Williams on vertex-transitive D-regular graphs, rho = 2*(n-1)/(n*D)).
    Returns (ln_Z_trw, b_opt).
    """
    log_lam = math.log(lam)

    def neg_obj(b: float) -> float:
        if b <= 0.0 or b >= 0.5:
            return 1e300
        # H(b) - (rho * D / 2) * I_b(Xu; Xv)
        # I_b = (1-2b) ln(1-2b) - 2(1-b) ln(1-b)
        hb = -b * math.log(b) - (1.0 - b) * math.log1p(-b)
        ib = (1.0 - 2.0 * b) * math.log1p(-2.0 * b) - 2.0 * (1.0 - b) * math.log1p(-b)
        return -(b * log_lam + hb - 0.5 * rho * D * ib)

    res = minimize_scalar(neg_obj, bounds=(1e-15, 0.5 - 1e-15), method="bounded", options={"xatol": 1e-13})
    # Also check exact boundary b = 0.5 (I_{0.5} = 2*ln(2) - 2*0.5*ln(2) = ln(2))
    # wait: (1-2b)ln(1-2b) -> 0, -2(0.5)ln(0.5) = ln(2). H(0.5) = ln(2).
    b_opt = float(res.x)
    val = -float(res.fun)
    val_half = 0.5 * log_lam + math.log(2.0) * (1.0 - 0.5 * rho * D)
    if val_half > val:
        return n * val_half, 0.5
    return n * val, b_opt


# ---------------------------------------------------------------------------
# Exact Chertkov-Chernyak Loop Series on Small Graphs
# ---------------------------------------------------------------------------
def bernoulli_std_moment(k: int, b: float) -> float:
    """E[((X - b)/sqrt(b(1-b)))^k] for X ~ Bernoulli(b)."""
    if k == 0:
        return 1.0
    if k == 1:
        return 0.0
    if k == 2:
        return 1.0
    # exact formula: ((1-b)^(k-1) + (-1)^k * b^(k-1)) / (b*(1-b))^(k/2 - 1)
    num = ((1.0 - b) ** (k - 1)) + ((-1.0) ** k) * (b ** (k - 1))
    den = (b * (1.0 - b)) ** (0.5 * k - 1.0)
    return num / den


def exact_loop_series(A: np.ndarray, lam: float) -> dict:
    """Exact Chertkov-Chernyak generalized-loop expansion for uniform hard-core BP.

    For small graphs (|E| <= 16), enumerates every edge subset C != empty with
    minimum active vertex degree >= 2 and computes r(C) = (-q)^|C| * prod_v mu_{deg_C(v)}(b).
    Verifies Z_exact == Z_Bethe * (1 + sum_C r(C)).
    """
    n = A.shape[0]
    degs = A.sum(axis=1)
    assert np.all(degs == degs[0]), "requires regular graph"
    D = int(degs[0])
    edges = [(int(i), int(j)) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    m = len(edges)
    assert m <= 16, f"too many edges: {m}"

    ln_zb, q, b = log_Z_bethe_regular(n, D, lam)
    zb = math.exp(ln_zb)
    mu = [bernoulli_std_moment(k, b) for k in range(D + 1)]
    neg_q_pow = [(-q) ** k for k in range(m + 1)]

    s_signed = 0.0
    s_abs = 0.0
    s_even_edges = 0.0
    s_odd_edges = 0.0
    n_loops = 0
    by_size: dict[int, float] = {}

    for mask in range(1, 1 << m):
        dv = [0] * n
        cnt = 0
        mm = mask
        while mm:
            lsb = mm & -mm
            eidx = lsb.bit_length() - 1
            u, v = edges[eidx]
            dv[u] += 1
            dv[v] += 1
            cnt += 1
            mm ^= lsb
        ok = True
        prod_mu = 1.0
        for d_i in dv:
            if d_i == 1:
                ok = False
                break
            if d_i >= 2:
                prod_mu *= mu[d_i]
        if not ok:
            continue
        r = neg_q_pow[cnt] * prod_mu
        n_loops += 1
        s_signed += r
        s_abs += abs(r)
        if cnt % 2 == 0:
            s_even_edges += r
        else:
            s_odd_edges += r
        by_size[cnt] = by_size.get(cnt, 0.0) + r

    z_loop = zb * (1.0 + s_signed)
    coeffs = exact_Z_from_indep_sets(A)
    z_exact = poly_eval(coeffs, lam)
    return {
        "n_edges": m,
        "n_gen_loops": n_loops,
        "q": q,
        "b": b,
        "Z_exact": z_exact,
        "Z_bethe": zb,
        "Z_loop_reconstructed": z_loop,
        "rel_err": abs(z_loop - z_exact) / z_exact,
        "S_signed": 1.0 + s_signed,
        "S_abs": 1.0 + s_abs,
        "S_even_edges": s_even_edges,
        "S_odd_edges": s_odd_edges,
        "Z_abs_loop_ub": zb * (1.0 + s_abs),
        "by_edge_count": {str(k): v for k, v in sorted(by_size.items())},
    }


# ---------------------------------------------------------------------------
# Ihara-Bass / 1-Loop Non-Backtracking Determinant & Bethe-Hessian
# ---------------------------------------------------------------------------
def c7_power_eigenvalues(d: int) -> np.ndarray:
    """Exact eigenvalues of A_{C_7^{boxplus d}} with multiplicities (length 7^d)."""
    base = np.array([1.0 + 2.0 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
    vals = base
    for _ in range(d - 1):
        vals = np.kron(vals, base)
    return vals - 1.0


def ihara_bass_diagnostics(eigs: np.ndarray, D: int, lam: float) -> dict:
    """Exact Ihara-Bass determinant ln det(I - z B_G) at z = -q and Bethe-Hessian.

    For a D-regular n-vertex graph (m = nD/2):
      det(I - z B) = (1 - z^2)^{m-n} * prod_i (1 + (D-1)z^2 - z * lam_i).
    At z = -q: 1 + (D-1)q^2 + q * lam_i is the Bethe-Hessian eigenvalue.
    """
    n = len(eigs)
    m = n * D // 2
    ln_zb, q, b = log_Z_bethe_regular(n, D, lam)
    bh_eigs = 1.0 + (D - 1) * q * q + q * eigs
    bh_min = float(np.min(bh_eigs))
    q_c_tree = 1.0 / (D - 1) if D > 1 else 1.0
    lam_c_tree = ((D - 1) ** (D - 1)) / ((D - 2) ** D) if D > 2 else float("inf")
    # 1-loop Gaussian correction using only positive BH eigenvalues if PSD
    if bh_min > 0.0:
        ln_det_ihara = (m - n) * math.log1p(-q * q) + float(np.sum(np.log(bh_eigs)))
        ln_z_1loop_neg = ln_zb - 0.5 * ln_det_ihara
        ln_z_1loop_pos = ln_zb + 0.5 * ln_det_ihara
    else:
        ln_det_ihara = None
        ln_z_1loop_neg = None
        ln_z_1loop_pos = None
    lam_min = float(np.min(eigs))
    hoffman = -n * lam_min / (D - lam_min) if D > lam_min else float("nan")
    return {
        "n": n,
        "D": D,
        "q": q,
        "b": b,
        "q_c_tree_uniqueness": q_c_tree,
        "lam_c_tree_uniqueness": lam_c_tree if math.isfinite(lam_c_tree) else None,
        "bh_min_eig": bh_min,
        "bh_psd": bh_min > 0.0,
        "ln_Z_bethe": ln_zb,
        "ln_det_ihara_at_neg_q": ln_det_ihara,
        "ln_Z_1loop_det_minus_half": ln_z_1loop_neg,
        "ln_Z_1loop_det_plus_half": ln_z_1loop_pos,
        "hoffman_ratio_bound": hoffman,
    }


def bethe_hessian_instability_q(lam_min: float, D: int) -> float | None:
    """Smallest positive root q in (0, 1) of 1 + (D-1)q^2 + q*lam_min = 0."""
    disc = lam_min * lam_min - 4.0 * (D - 1)
    if disc < 0.0:
        return None
    r = (-lam_min - math.sqrt(disc)) / (2.0 * (D - 1))
    if 0.0 < r < 1.0:
        return r
    return None


# ---------------------------------------------------------------------------
# Exact Kikuchi Free Energy on Maximal-Clique Poset
# ---------------------------------------------------------------------------
def kikuchi_d_torus_log_Z(d: int, lam: float) -> tuple[float, float]:
    """Exact Mobius-inverted Kikuchi free energy on the maximal-2^d-clique torus of C_7^{boxplus d}.

    For uniform b in [0, 2^{-d}]:
      F(b; lam)/7^d = b*ln(lam) - b*ln(b) - sum_{k=0}^d (-1)^k C(d,k) (1 - 2^{d-k} b) ln(1 - 2^{d-k} b).
    Maximizes F(b; lam) over b in (0, 2^{-d}).
    Returns (ln_Z_kikuchi, b_opt).
    """
    n = 7 ** d
    log_lam = math.log(lam)
    b_max = 1.0 / (2 ** d)
    combs = [((-1) ** k) * math.comb(d, k) for k in range(d + 1)]
    sizes = [2 ** (d - k) for k in range(d + 1)]

    def neg_density(b: float) -> float:
        if b <= 0.0 or b >= b_max:
            return 1e300
        val = b * log_lam - b * math.log(b)
        for ck, sk in zip(combs, sizes):
            rem = 1.0 - sk * b
            if rem > 0.0:
                val -= ck * rem * math.log(rem)
        return -val

    res = minimize_scalar(neg_density, bounds=(1e-15, b_max * (1.0 - 1e-14)), method="bounded", options={"xatol": 1e-14})
    b_opt = float(res.x)
    val = -float(res.fun)
    # Check boundary b = b_max
    val_max = b_max * log_lam - b_max * math.log(b_max)
    for ck, sk in zip(combs, sizes):
        rem = 1.0 - sk * b_max
        if rem > 0.0:
            val_max -= ck * rem * math.log(rem)
    if val_max > val:
        return n * val_max, b_max
    return n * val, b_opt


def kikuchi_d_torus_at_b(d: int, b: float) -> float:
    """Entropy density H_Kikuchi(b)/7^d on C_7^{boxplus d} at uniform marginal b in [0, 2^{-d}]."""
    combs = [((-1) ** k) * math.comb(d, k) for k in range(d + 1)]
    sizes = [2 ** (d - k) for k in range(d + 1)]
    val = -b * math.log(b) if b > 0.0 else 0.0
    for ck, sk in zip(combs, sizes):
        rem = 1.0 - sk * b
        if rem > 0.0:
            val -= ck * rem * math.log(rem)
    return val


def kikuchi_cbar7_log_Z(lam: float) -> tuple[float, float]:
    """Exact Mobius-inverted Kikuchi free energy on the 7 maximal triangles of Cbar_7.

    7 triangles (c=+1), 7 diff-2 edges (c=-1), 7 diff-3 edges (c=0), 7 vertices (c=0).
    Uniform marginal b in [0, 1/3]:
      F(b; lam)/7 = b*ln(lam) - b*ln(b) - (1-3b)*ln(1-3b) + (1-2b)*ln(1-2b).
    """
    log_lam = math.log(lam)
    b_max = 1.0 / 3.0

    def neg_density(b: float) -> float:
        if b <= 0.0 or b >= b_max:
            return 1e300
        val = b * log_lam - b * math.log(b) - (1.0 - 3.0 * b) * math.log1p(-3.0 * b) + (1.0 - 2.0 * b) * math.log1p(-2.0 * b)
        return -val

    res = minimize_scalar(neg_density, bounds=(1e-15, b_max - 1e-14), method="bounded", options={"xatol": 1e-14})
    b_opt = float(res.x)
    val = -float(res.fun)
    val_max = b_max * log_lam - b_max * math.log(b_max) + (1.0 - 2.0 * b_max) * math.log(1.0 - 2.0 * b_max)
    if val_max > val:
        return 7.0 * val_max, b_max
    return 7.0 * val, b_opt


def kikuchi_c5_c7_cycle_log_Z(m: int, lam: float) -> tuple[float, float]:
    """For cycles C_m, maximal-clique Kikuchi equals exact pairwise Bethe."""
    ln_z, _q, b = log_Z_bethe_regular(m, 2, lam)
    return ln_z, b


def kikuchi_c7_x_cbar7_log_Z(lam: float) -> tuple[float, float]:
    """Mobius-inverted maximal-K_6 Kikuchi on C_7 x Cbar_7 (n=49).

    Maximal cliques are E(C_7) x T(Cbar_7) = 7 * 7 = 49 copies of K_6.
    Face intersections between cliques have sizes:
      - K_6 (49, c=+1)
      - K_4 = e x e_2 (49, c=-1)
      - K_3 = v x T (49, c=-1)
      - K_2 = v x e_2 (49, c=+1)
    Check per vertex: 6(+1) + 4(-1) + 3(-1) + 2(+1) = 6 - 4 - 3 + 2 = 1!
    Check per e x e_2 (K_4): 2(+1) + 1(-1) = 1!
    Check per v x T (K_3): 2(+1) + 1(-1) = 1!
    Check per v x e_2 (K_2): 4(+1) + 2(-1) + 2(-1) + 1(+1) = 1!
    Check linear b coeff: (+6 - 4 - 3 + 2) = 1!
    """
    log_lam = math.log(lam)
    b_max = 1.0 / 6.0
    terms = [(1, 6), (-1, 4), (-1, 3), (1, 2)]

    def neg_density(b: float) -> float:
        if b <= 0.0 or b >= b_max:
            return 1e300
        val = b * log_lam - b * math.log(b)
        for ck, sk in terms:
            rem = 1.0 - sk * b
            if rem > 0.0:
                val -= ck * rem * math.log(rem)
        return -val

    res = minimize_scalar(neg_density, bounds=(1e-15, b_max - 1e-14), method="bounded", options={"xatol": 1e-14})
    b_opt = float(res.x)
    val = -float(res.fun)
    val_max = b_max * log_lam - b_max * math.log(b_max)
    for ck, sk in terms:
        rem = 1.0 - sk * b_max
        if rem > 0.0:
            val_max -= ck * rem * math.log(rem)
    if val_max > val:
        return 49.0 * val_max, b_max
    return 49.0 * val, b_opt


# ---------------------------------------------------------------------------
# Galvin-Tetali-Zhao, Shearer Clique, Minc-Bregman & Cluster Expansion
# ---------------------------------------------------------------------------
def log_Z_gtz(n: int, D: int, lam: float) -> float:
    """Galvin-Tetali (2004) / Zhao (2010) exact upper bound for D-regular n-vertex graphs:
      Z_G(lam) <= (2*(1+lam)^D - 1)^{n / (2*D)}.
    """
    if D == 0:
        return n * math.log1p(lam)
    # log(2*(1+lam)^D - 1) = log(2) + D*log(1+lam) + log(1 - 0.5*(1+lam)^(-D))
    lp = math.log1p(lam)
    t = math.log(2.0) + D * lp
    if t < 50.0:
        inner = math.log(2.0 * math.exp(D * lp) - 1.0)
    else:
        inner = t
    return (n / (2.0 * D)) * inner


def log_Z_shearer_clique(n: int, omega: int, lam: float) -> float:
    """Shearer fractional clique-cover upper bound: Z_G(lam) <= (1 + omega*lam)^{n / omega}."""
    return (n / float(omega)) * math.log1p(omega * lam)


def log_bregman_minc_non_edge_perm(n: int, D: int) -> float:
    """log of Bregman-Minc upper bound on perm(I + A_bar) for D-regular graph.

    Each row of I + A_bar has r = n - D ones. Bregman-Minc: perm <= (r!)^{n/r}.
    """
    r = n - D
    return (n / float(r)) * math.lgamma(r + 1.0)


def exact_permanent_small(M: np.ndarray) -> int:
    """Ryser's exact permanent formula for small integer matrices (n <= 16)."""
    n = M.shape[0]
    assert n <= 16
    total = 0
    for mask in range(1, 1 << n):
        row_sum = [0] * n
        pop = 0
        mm = mask
        while mm:
            lsb = mm & -mm
            j = lsb.bit_length() - 1
            pop += 1
            for i in range(n):
                row_sum[i] += int(M[i, j])
            mm ^= lsb
        prod = 1
        for x in row_sum:
            prod *= x
        if (n - pop) % 2 == 1:
            total -= prod
        else:
            total += prod
    return total


def cluster_expansion_radii(D: int) -> dict:
    """Exact convergence thresholds for the hard-core cluster expansion around lam=0."""
    # Kotecky-Preiss (with a(v)=a): lam * e^a <= a / D => max at a=1: lam_KP = 1/(e*D)
    kp = 1.0 / (math.e * D) if D > 0 else float("inf")
    # Dobrushin: lam <= 1/(e*(D+1)) (improved by Shearer/Fernandez-Procacci)
    # Fernandez-Procacci for K_2-free / general D-regular (worst-case tree T_D):
    #   lam_FP = (D-1)^{D-1} / D^D  (strictly larger than 1/(e*D), converges to 1/(e*D)!)
    fp_tree = ((D - 1) ** (D - 1)) / (D ** D) if D >= 2 else (0.5 if D == 1 else float("inf"))
    # Shearer exact disk / tree uniqueness threshold:
    lam_c_tree = ((D - 1) ** (D - 1)) / ((D - 2) ** D) if D >= 3 else float("inf")
    # Barvinok / Patel-Regts zero-free radius = Shearer's threshold (for general max degree D)
    shearer_disk = ((D - 1) ** (D - 1)) / (D ** D) if D >= 2 else float("inf")
    return {
        "kotecky_preiss_lam": kp if math.isfinite(kp) else None,
        "fernandez_procacci_lam": fp_tree if math.isfinite(fp_tree) else None,
        "shearer_disk_lam": shearer_disk if math.isfinite(shearer_disk) else None,
        "tree_uniqueness_lam_c": lam_c_tree if math.isfinite(lam_c_tree) else None,
    }


def log_Z_to_alpha_bound(ln_z: float, lam: float) -> float:
    return ln_z / math.log(lam)


def scan_best_lambda_alpha(fn_ln_z, lambdas: list[float]) -> tuple[float, float]:
    best_a = float("inf")
    best_lam = lambdas[0]
    for lam in lambdas:
        val = log_Z_to_alpha_bound(fn_ln_z(lam), lam)
        if val < best_a:
            best_a = val
            best_lam = lam
    return best_a, best_lam


def main() -> int:
    t0 = time.monotonic()

    A5 = cs.build_cycle(5)
    A7 = cs.build_cycle(7)
    A7c = cs.build_complement(A7)
    A5_sq = cs.strong_power(A5, 2)
    A7_sq = cs.strong_power(A7, 2)
    A7_x_A7c = cs.strong_product(A7, A7c)

    # 1. Exact independence polynomials (cross-check Bucket 28 for C7^2)
    polys = {
        "Kbar_2": [1, 2, 1],
        "Kbar_3": [1, 3, 3, 1],
        "Kbar_4": [1, 4, 6, 4, 1],
        "C5": exact_Z_from_indep_sets(A5),
        "C7": exact_Z_from_indep_sets(A7),
        "Cbar7": exact_Z_from_indep_sets(A7c),
        "C5_sq": exact_Z_cycle_strong_product(5, A5),
        "C7_sq": exact_Z_cycle_strong_product(7, A7),
        "C7_x_Cbar7": exact_Z_cycle_strong_product(7, A7c),
    }

    # Verify C7^2 independence polynomial against Bucket 28 (deg=10, i_10=980, 10 real roots, min|r|=0.07315)
    c7sq_roots = np.roots(list(reversed(polys["C7_sq"])))
    c7sq_real_roots = int(np.sum(np.abs(c7sq_roots.imag) < 1e-8))
    c7sq_min_abs_root = float(np.min(np.abs(c7sq_roots)))
    assert len(polys["C7_sq"]) - 1 == 10, f"Expected deg 10, got {len(polys['C7_sq']) - 1}"
    assert polys["C7_sq"][10] == 980, f"Expected i_10=980, got {polys['C7_sq'][10]}"

    # Graph metadata computed directly from adjacency matrices: (n, D, omega, alpha)
    adj_map = {
        "Kbar_2": np.zeros((2, 2), dtype=np.int8),
        "Kbar_3": np.zeros((3, 3), dtype=np.int8),
        "Kbar_4": np.zeros((4, 4), dtype=np.int8),
        "C5": A5,
        "C7": A7,
        "Cbar7": A7c,
        "C5_sq": A5_sq,
        "C7_sq": A7_sq,
        "C7_x_Cbar7": A7_x_A7c,
    }
    omegas = {
        "Kbar_2": 1,
        "Kbar_3": 1,
        "Kbar_4": 1,
        "C5": 2,
        "C7": 2,
        "Cbar7": 3,
        "C5_sq": 4,
        "C7_sq": 4,
        "C7_x_Cbar7": 6,
    }
    graphs = {}
    for name, A_g in adj_map.items():
        degs = A_g.sum(axis=1)
        assert np.all(degs == degs[0]), f"{name} is not regular"
        assert np.array_equal(A_g, A_g.T), f"{name} is not symmetric"
        assert np.all(np.diag(A_g) == 0), f"{name} has self-loops"
        n_g = int(A_g.shape[0])
        D_g = int(degs[0])
        alpha_g = len(polys[name]) - 1
        graphs[name] = (n_g, D_g, omegas[name], alpha_g)
    assert graphs["C7_x_Cbar7"] == (49, 14, 6, 7), f"Unexpected C7xCbar7: {graphs['C7_x_Cbar7']}"
    assert graphs["C7_sq"] == (49, 8, 4, 10), f"Unexpected C7_sq: {graphs['C7_sq']}"
    assert graphs["C5_sq"] == (25, 8, 4, 5), f"Unexpected C5_sq: {graphs['C5_sq']}"

    # Verify uniform rho_trw = 2*(n-1)/(n*D) lies in spanning-tree polytope for C5, C7, Cbar7
    trw_polytope_check = {}
    for name in ("C5", "C7", "Cbar7"):
        A_g = adj_map[name]
        n_g = A_g.shape[0]
        D_g = int(A_g.sum(axis=1)[0])
        rho = 2.0 * (n_g - 1) / (n_g * D_g)
        max_ratio = 0.0
        for mask in range(1, 1 << n_g):
            verts = [i for i in range(n_g) if (mask >> i) & 1]
            s = len(verts)
            if s < 2:
                continue
            es = 0
            for a_i in range(s):
                for b_i in range(a_i + 1, s):
                    es += int(A_g[verts[a_i], verts[b_i]])
            ratio = es / (s - 1)
            if ratio > max_ratio:
                max_ratio = ratio
        trw_polytope_check[name] = {
            "rho": rho,
            "max_E_over_S_minus_1": max_ratio,
            "valid_in_spanning_tree_polytope": rho * max_ratio <= 1.0 + 1e-12,
        }
        assert trw_polytope_check[name]["valid_in_spanning_tree_polytope"], f"TRW invalid on {name}"

    # 2. Exact Chertkov-Chernyak loop series verification on C5, C7, Cbar7
    loop_audit = {}
    for name, A in (("C5", A5), ("C7", A7), ("Cbar7", A7c)):
        loop_audit[name] = {}
        for lam in (0.1, 0.5, 1.0, 2.0, 5.0, 20.0):
            res = exact_loop_series(A, lam)
            assert res["rel_err"] < 1e-12, f"Loop series mismatch on {name} lam={lam}: {res['rel_err']}"
            loop_audit[name][str(lam)] = res

    # 3. Exact comparison across lambda for all 9 Species-2 graphs
    lambdas_detail = [0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 100.0, 1e4]
    lambdas_scan = [1.05, 1.2, 1.5, 2.0, 3.0, 5.0, 10.0, 30.0, 100.0, 1e3, 1e4, 1e6, 1e9, 1e12]

    kikuchi_fn = {
        "Kbar_2": lambda lam: 2.0 * math.log1p(lam),
        "Kbar_3": lambda lam: 3.0 * math.log1p(lam),
        "Kbar_4": lambda lam: 4.0 * math.log1p(lam),
        "C5": lambda lam: kikuchi_c5_c7_cycle_log_Z(5, lam)[0],
        "C7": lambda lam: kikuchi_c5_c7_cycle_log_Z(7, lam)[0],
        "Cbar7": lambda lam: kikuchi_cbar7_log_Z(lam)[0],
        "C5_sq": lambda lam: (lambda ln_z: ln_z)(
            25.0 * (
                (lambda b: b * math.log(lam) - b * math.log(b)
                 - (1.0 - 4.0 * b) * math.log1p(-4.0 * b)
                 + 2.0 * (1.0 - 2.0 * b) * math.log1p(-2.0 * b)
                 - (1.0 - b) * math.log1p(-b))(
                    float(minimize_scalar(
                        lambda b: -(b * math.log(lam) - b * math.log(b)
                                    - (1.0 - 4.0 * b) * math.log1p(-4.0 * b)
                                    + 2.0 * (1.0 - 2.0 * b) * math.log1p(-2.0 * b)
                                    - (1.0 - b) * math.log1p(-b)),
                        bounds=(1e-15, 0.25 - 1e-14),
                        method="bounded",
                        options={"xatol": 1e-14},
                    ).x)
                )
            )
        ),
        "C7_sq": lambda lam: kikuchi_d_torus_log_Z(2, lam)[0],
        "C7_x_Cbar7": lambda lam: kikuchi_c7_x_cbar7_log_Z(lam)[0],
    }

    graph_comparison = {}
    for name, (n, D, omega, alpha) in graphs.items():
        coeffs = polys[name]
        rho_trw = (2.0 * (n - 1) / (n * D)) if D > 0 else 0.0
        rows = {}
        for lam in lambdas_detail:
            ln_ex = poly_log_eval(coeffs, lam)
            ln_be, q, b = log_Z_bethe_regular(n, D, lam)
            ln_ki = kikuchi_fn[name](lam)
            ln_trw, b_trw = trw_log_Z_uniform_rho(n, D, lam, rho_trw) if D > 0 else (ln_ex, lam / (1.0 + lam))
            ln_gtz = log_Z_gtz(n, D, lam)
            ln_sh = log_Z_shearer_clique(n, omega, lam)
            rows[str(lam)] = {
                "ln_Z_exact": ln_ex,
                "ln_Z_bethe": ln_be,
                "bethe_minus_exact": ln_be - ln_ex,
                "bethe_is_ub": ln_be >= ln_ex - 1e-12,
                "ln_Z_kikuchi": ln_ki,
                "kikuchi_minus_exact": ln_ki - ln_ex,
                "kikuchi_is_ub": ln_ki >= ln_ex - 1e-12,
                "ln_Z_trw": ln_trw,
                "trw_minus_exact": ln_trw - ln_ex,
                "trw_is_ub": ln_trw >= ln_ex - 1e-12,
                "ln_Z_gtz": ln_gtz,
                "gtz_minus_exact": ln_gtz - ln_ex,
                "gtz_is_ub": ln_gtz >= ln_ex - 1e-12,
                "ln_Z_shearer_clique": ln_sh,
                "shearer_minus_exact": ln_sh - ln_ex,
                "shearer_is_ub": ln_sh >= ln_ex - 1e-12,
                "q_bp": q,
                "b_bp": b,
            }
        # Asymptotic lambda -> infinity exponents ln Z / ln lam
        asym = {
            "exact_alpha": float(alpha),
            "bethe_frac_edge_packing": float(n) if D == 0 else float(n) / 2.0,
            "kikuchi_frac_clique_cover": float(n) / float(omega),
            "trw_frac_edge_packing": float(n) if D == 0 else float(n) / 2.0,
            "gtz_limit": float(n) if D == 0 else float(n) / 2.0,
            "shearer_clique_limit": float(n) / float(omega),
        }
        # Also finite-lambda inf_{lam > 1} (ln Z / ln lam) across scan grid
        best_bethe, lam_be = scan_best_lambda_alpha(lambda l: log_Z_bethe_regular(n, D, l)[0], lambdas_scan)
        best_kik, lam_ki = scan_best_lambda_alpha(kikuchi_fn[name], lambdas_scan)
        best_trw, lam_trw = scan_best_lambda_alpha(
            lambda l: trw_log_Z_uniform_rho(n, D, l, rho_trw)[0] if D > 0 else n * math.log1p(l),
            lambdas_scan,
        )
        best_gtz, lam_gtz = scan_best_lambda_alpha(lambda l: log_Z_gtz(n, D, l), lambdas_scan)
        best_sh, lam_sh = scan_best_lambda_alpha(lambda l: log_Z_shearer_clique(n, omega, l), lambdas_scan)
        graph_comparison[name] = {
            "n": n,
            "D": D,
            "omega": omega,
            "alpha": alpha,
            "rho_trw": rho_trw,
            "asymptotic_lam_inf": asym,
            "best_finite_lam_ratio": {
                "bethe": {"value": best_bethe, "at_lam": lam_be},
                "kikuchi": {"value": best_kik, "at_lam": lam_ki},
                "trw": {"value": best_trw, "at_lam": lam_trw},
                "gtz": {"value": best_gtz, "at_lam": lam_gtz},
                "shearer_clique": {"value": best_sh, "at_lam": lam_sh},
            },
            "by_lambda": rows,
        }

    # 4. Exact permanent & Bregman-Minc audit on C5, C7, Cbar7 (and matching perm on C5, C7)
    perm_audit = {}
    for name, A in (("C5", A5), ("C7", A7), ("Cbar7", A7c)):
        n = A.shape[0]
        D = int(A.sum(axis=1)[0])
        M_non = (1 - A).astype(int)  # I + A_bar
        p_exact = exact_permanent_small(M_non)
        ln_breg = log_bregman_minc_non_edge_perm(n, D)
        p_breg = math.exp(ln_breg)
        # Note alpha! <= perm(I + A_bar)
        alpha_exact = graphs[name][3]
        # Inverse gamma upper bound on alpha from Bregman-Minc
        alpha_bm = 1.0
        while math.lgamma(alpha_bm + 1.0) <= ln_breg:
            alpha_bm += 0.01
        perm_audit[name] = {
            "n": n,
            "D": D,
            "row_sum_I_plus_Abar": n - D,
            "exact_perm_I_plus_Abar": p_exact,
            "ln_exact_perm": math.log(p_exact),
            "ln_bregman_minc_ub": ln_breg,
            "bregman_minc_ub": p_breg,
            "bregman_is_ub": p_breg >= p_exact - 1e-6,
            "alpha_factorial": math.factorial(alpha_exact),
            "gamma_inv_bregman_alpha_ub": round(alpha_bm, 2),
        }

    # 5. Species-2 Gate Matrix for each functional (lam -> infinity AND finite lam=10, 100)
    def eval_species2_gate(vals: dict[str, float]) -> dict:
        g1_k = all(vals[f"Kbar_{m}"] >= m - 1e-12 for m in (2, 3, 4))
        g1_sub = (
            vals["C5_sq"] <= vals["C5"] * vals["C5"] + 1e-12
            and vals["C7_sq"] <= vals["C7"] * vals["C7"] + 1e-12
            and vals["C7_x_Cbar7"] <= vals["C7"] * vals["Cbar7"] + 1e-12
        )
        g2_c5 = vals["C5"] >= SQRT5 - 1e-12
        g3_c7 = vals["C7"] < VARTHETA_C7
        g3_c7c = vals["Cbar7"] > VARTHETA_C7_COMP
        comp_dual = vals["C7"] * vals["Cbar7"] >= 7.0 - 1e-9
        return {
            "values": vals,
            "gate1_validity": g1_k,
            "gate1_submultiplicative": g1_sub,
            "gate2_C5": g2_c5,
            "gate3_C7_below_vartheta": g3_c7,
            "gate3_Cbar7_above_vartheta": g3_c7c,
            "complement_duality": comp_dual,
            "C7_x_Cbar7_product": vals["C7"] * vals["Cbar7"],
            "all_pass": all((g1_k, g1_sub, g2_c5, g3_c7, g3_c7c, comp_dual)),
        }

    s2_keys = ("Kbar_2", "Kbar_3", "Kbar_4", "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7")
    species2_summary = {
        "bethe_lam_inf": eval_species2_gate({k: graph_comparison[k]["asymptotic_lam_inf"]["bethe_frac_edge_packing"] for k in s2_keys}),
        "kikuchi_clique_lam_inf": eval_species2_gate({k: graph_comparison[k]["asymptotic_lam_inf"]["kikuchi_frac_clique_cover"] for k in s2_keys}),
        "trw_lam_inf": eval_species2_gate({k: graph_comparison[k]["asymptotic_lam_inf"]["trw_frac_edge_packing"] for k in s2_keys}),
        "gtz_lam_inf": eval_species2_gate({k: graph_comparison[k]["asymptotic_lam_inf"]["gtz_limit"] for k in s2_keys}),
        "shearer_clique_lam_inf": eval_species2_gate({k: graph_comparison[k]["asymptotic_lam_inf"]["shearer_clique_limit"] for k in s2_keys}),
        "bethe_lam_10": eval_species2_gate({k: graph_comparison[k]["by_lambda"]["10.0"]["ln_Z_bethe"] / math.log(10.0) for k in s2_keys}),
        "kikuchi_clique_lam_10": eval_species2_gate({k: graph_comparison[k]["by_lambda"]["10.0"]["ln_Z_kikuchi"] / math.log(10.0) for k in s2_keys}),
        "trw_lam_10": eval_species2_gate({k: graph_comparison[k]["by_lambda"]["10.0"]["ln_Z_trw"] / math.log(10.0) for k in s2_keys}),
        "gtz_lam_10": eval_species2_gate({k: graph_comparison[k]["by_lambda"]["10.0"]["ln_Z_gtz"] / math.log(10.0) for k in s2_keys}),
        "shearer_clique_lam_10": eval_species2_gate({k: graph_comparison[k]["by_lambda"]["10.0"]["ln_Z_shearer_clique"] / math.log(10.0) for k in s2_keys}),
        "bethe_lam_100": eval_species2_gate({k: graph_comparison[k]["by_lambda"]["100.0"]["ln_Z_bethe"] / math.log(100.0) for k in s2_keys}),
        "kikuchi_clique_lam_100": eval_species2_gate({k: graph_comparison[k]["by_lambda"]["100.0"]["ln_Z_kikuchi"] / math.log(100.0) for k in s2_keys}),
    }

    # Also test normalized ratio Z_bound(lam)^{1/log(lam)} / Z_Kbar1(lam)^{...} — specifically check C7 Bethe/Kikuchi
    # free energy per vertex at fixed lambda = 1, 2, 10 compared to exact:
    # Note: for d=1..7 scaling on C_7^{boxplus d}, compute exact spectra, Bethe, Kikuchi-d-torus,
    # TRW, GTZ, Shearer-clique, cluster-expansion radii, and Ihara-Bass / Bethe-Hessian!

    # 6. Scaling to C_7^{boxplus d} for d = 1..7
    scaling_c7d = {}
    record_alpha_lb = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367, 6: 1109, 7: 3686}
    for d in range(1, 8):
        n = 7 ** d
        D = 3 ** d - 1
        omega = 2 ** d
        rho_trw = 2.0 * (n - 1) / (n * D)
        eigs = c7_power_eigenvalues(d)
        lam_min = float(np.min(eigs))
        q_inst = bethe_hessian_instability_q(lam_min, D)
        lam_inst = (q_inst / ((1.0 - q_inst) ** D)) if q_inst is not None else None
        ce = cluster_expansion_radii(D)

        # Evaluate at lam = 1.0, 10.0, 100.0 and lam -> inf
        eval_lams = {}
        for lam in (0.01, 0.1, 1.0, 10.0, 100.0):
            ln_be, q, b = log_Z_bethe_regular(n, D, lam)
            ln_ki, b_ki = kikuchi_d_torus_log_Z(d, lam)
            ln_trw, b_trw = trw_log_Z_uniform_rho(n, D, lam, rho_trw)
            ln_gtz = log_Z_gtz(n, D, lam)
            ln_sh = log_Z_shearer_clique(n, omega, lam)
            entry = {
                "ln_Z_bethe": ln_be,
                "ln_Z_bethe_per_vertex": ln_be / n,
                "q_bp": q,
                "b_bp": b,
                "ln_Z_kikuchi_torus": ln_ki,
                "ln_Z_kikuchi_per_vertex": ln_ki / n,
                "b_kikuchi": b_ki,
                "ln_Z_trw": ln_trw,
                "ln_Z_trw_per_vertex": ln_trw / n,
                "ln_Z_gtz": ln_gtz,
                "ln_Z_gtz_per_vertex": ln_gtz / n,
                "ln_Z_shearer_clique": ln_sh,
                "ln_Z_shearer_per_vertex": ln_sh / n,
                "lb_alpha_log_lam": record_alpha_lb[d] * math.log(lam),
                "bethe_below_record_lb": ln_be < record_alpha_lb[d] * math.log(lam),
            }
            if d in (1, 2):
                key = "C7" if d == 1 else "C7_sq"
                ln_ex = poly_log_eval(polys[key], lam)
                entry["ln_Z_exact"] = ln_ex
                entry["ln_Z_exact_per_vertex"] = ln_ex / n
                entry["bethe_minus_exact"] = ln_be - ln_ex
                entry["kikuchi_minus_exact"] = ln_ki - ln_ex
                entry["trw_minus_exact"] = ln_trw - ln_ex
            eval_lams[str(lam)] = entry

        # Exact Ihara-Bass / Bethe-Hessian at lam = 1.0 and lam = 10.0 and lam = lam_c_tree/2
        ib_at_1 = ihara_bass_diagnostics(eigs, D, 1.0)
        ib_at_fp = ihara_bass_diagnostics(eigs, D, ce["fernandez_procacci_lam"])
        # Exact entropy density of Kikuchi d-torus at b = 2^{-d} vs b = (vartheta/7)^d vs b = (3/7)^d
        h_kik_at_half = kikuchi_d_torus_at_b(d, 2.0 ** (-d))
        h_kik_at_theta = kikuchi_d_torus_at_b(d, (VARTHETA_C7 / 7.0) ** d)
        h_kik_at_record = kikuchi_d_torus_at_b(d, record_alpha_lb[d] / n)

        # Count geodesic wrapping 7-cycles (each 1D fiber direction has 7^{d-1}, plus all (a_1..a_d) != 0
        # with max|a_i| = 1 in {-1,0,1}^d \ {0}: 3^d - 1 directions, divided by 2 for orientation = D/2)
        n_wrapping_7cycles = (D // 2) * (7 ** (d - 1))
        # Exact asymptotic Chertkov-Chernyak weight of a single 7-cycle at BP fixed point q
        q_at_1 = solve_cavity_q(D, 1.0)
        single_7cycle_r_at_1 = -(q_at_1 ** 7)
        # Check exact number of 3-cycles via Tr(A^3)/6
        n_triangles = round(float(np.sum(eigs ** 3)) / 6.0)
        n_4cycles_simple_plus_deg = float(np.sum(eigs ** 4))

        # Exact lam -> inf coefficient of Bethe: 2^{n*(1 - D/2)} * lam^{n/2}
        bethe_prefactor_log2 = n * (1.0 - 0.5 * D)
        # Exact lam -> inf coefficient of Kikuchi d-torus: exp(n * h_kik_at_half) * lam^{n / 2^d}
        # Note: b_max = 2^{-d}, so alpha limit = 7^d / 2^d = 3.5^d
        scaling_c7d[f"d{d}"] = {
            "d": d,
            "n": n,
            "D": D,
            "omega": omega,
            "record_alpha_lb": record_alpha_lb[d],
            "vartheta_pow_d": VARTHETA_C7 ** d,
            "half_n_limit": 0.5 * n,
            "frac_clique_cover_limit": (3.5 ** d),
            "per_dim_rate_bethe_trw_gtz_kikuchi": 3.5,
            "per_dim_rate_vartheta": VARTHETA_C7,
            "lambda_min_A": lam_min,
            "hoffman_unweighted_A": ib_at_1["hoffman_ratio_bound"],
            "bethe_hessian_instability_q": q_inst,
            "bethe_hessian_instability_lam": lam_inst,
            "cluster_expansion_radii": ce,
            "bethe_lam_inf_log2_prefactor": bethe_prefactor_log2,
            "kikuchi_entropy_at_b_half_d": h_kik_at_half,
            "kikuchi_entropy_at_b_theta_d": h_kik_at_theta,
            "kikuchi_entropy_at_b_record": h_kik_at_record,
            "n_triangles": n_triangles,
            "n_geodesic_wrapping_7cycles": n_wrapping_7cycles,
            "single_wrapping_7cycle_r_at_lam1": single_7cycle_r_at_1,
            "wrapping_7cycle_total_r_at_lam1": n_wrapping_7cycles * single_7cycle_r_at_1,
            "ihara_bass_at_fp_radius": ib_at_fp,
            "ihara_bass_at_lam1": ib_at_1,
            "by_lambda": eval_lams,
        }

    # 7. Exact C7^d d=1,2 1-loop (Ihara-Bass) vs exact Z/Z_bethe check at small lam
    # Plus exact simple triangle contribution r(C3) = -q^3 for C7^2
    ihara_vs_exact_c7 = {}
    for d, key in ((1, "C7"), (2, "C7_sq")):
        n = 7 ** d
        D = 3 ** d - 1
        eigs = c7_power_eigenvalues(d)
        n_tri = round(float(np.sum(eigs ** 3)) / 6.0)
        ihara_vs_exact_c7[key] = {}
        for lam in (0.001, 0.01, 0.05, 0.1, 0.5, 1.0):
            ib = ihara_bass_diagnostics(eigs, D, lam)
            ln_ex = poly_log_eval(polys[key], lam)
            ln_be = ib["ln_Z_bethe"]
            q = ib["q"]
            row = {
                "ln_Z_exact": ln_ex,
                "ln_Z_bethe": ln_be,
                "ln_ratio_exact_over_bethe": ln_ex - ln_be,
                "triangle_1loop_approx": n_tri * (-(q ** 3)),
                "bh_psd": ib["bh_psd"],
                "bh_min_eig": ib["bh_min_eig"],
            }
            if ib["ln_Z_1loop_det_minus_half"] is not None:
                row["ln_1loop_minus_half"] = ib["ln_Z_1loop_det_minus_half"] - ln_be
                row["ln_1loop_plus_half"] = ib["ln_Z_1loop_det_plus_half"] - ln_be
                row["err_bethe"] = abs(ln_ex - ln_be)
                row["err_1loop_minus_half"] = abs(ln_ex - ib["ln_Z_1loop_det_minus_half"])
                row["err_1loop_plus_half"] = abs(ln_ex - ib["ln_Z_1loop_det_plus_half"])
            ihara_vs_exact_c7[key][str(lam)] = row

    # 8. Exact universal-cover obstruction summary
    # On Z^d_boxplus (universal cover of C_7^{boxplus d}), (2Z)^d is an exact max-density
    # independent set of density 2^{-d} with ZERO local violations at any radius r <= 3
    # (every wrapping odd cycle of C_7^{boxplus d} has length >= 7).
    universal_cover_check = {
        "local_isomorphism_radius": 3,
        "min_wrapping_odd_cycle_len": 7,
        "universal_cover_indep_density": "2^{-d}",
        "projected_alpha_on_C7d": "3.5^d",
        "defect_per_dim_vs_vartheta": 3.5 - VARTHETA_C7,
        "ratio_3p5_over_vartheta": 3.5 / VARTHETA_C7,
        "note": (
            "Any local variational free energy (Bethe, finite-radius Kikuchi, TRW, "
            "Galvin-Tetali-Zhao, Shearer clique cover, finite-radius cluster expansion) "
            "is locally consistent with the periodic (2Z)^d independent set on the "
            "universal cover Z^d_boxplus, locking lim_{lam->inf} ln(Z)/ln(lam) >= 3.5^d."
        ),
    }

    # Check exact C7 x Cbar7 alpha and Bethe/Kikuchi
    # Check C7^2 Kikuchi upper bound vs exact!
    c7sq_kik_is_ub = {lam: graph_comparison["C7_sq"]["by_lambda"][lam]["kikuchi_is_ub"] for lam in graph_comparison["C7_sq"]["by_lambda"]}
    c7sq_be_is_ub = {lam: graph_comparison["C7_sq"]["by_lambda"][lam]["bethe_is_ub"] for lam in graph_comparison["C7_sq"]["by_lambda"]}
    c7sq_trw_is_ub = {lam: graph_comparison["C7_sq"]["by_lambda"][lam]["trw_is_ub"] for lam in graph_comparison["C7_sq"]["by_lambda"]}

    # Check Bethe-Kikuchi exact sign on Cbar7, C5, C7, C5^2, C7^2, C7xCbar7
    ub_validity_matrix = {}
    for name in ("C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7"):
        bl = graph_comparison[name]["by_lambda"]
        ub_validity_matrix[name] = {
            "bethe_ub_all_lam": all(v["bethe_is_ub"] for v in bl.values()),
            "kikuchi_ub_all_lam": all(v["kikuchi_is_ub"] for v in bl.values()),
            "trw_ub_all_lam": all(v["trw_is_ub"] for v in bl.values()),
            "gtz_ub_all_lam": all(v["gtz_is_ub"] for v in bl.values()),
            "shearer_ub_all_lam": all(v["shearer_is_ub"] for v in bl.values()),
        }

    # Check Species 2 exact kill summary:
    # Note: Bethe/Kikuchi at finite lam=10, 100 FAIL Gate 1 (validity Kbar_m >= m? Wait:
    # (1+lam)^m has ln(Z)/ln(lam) = m*ln(1+lam)/ln(lam) > m, so Kbar_m passes,
    # check C7, Cbar7, C5, submultiplicativity!)
    # 4b. Bregman-Minc asymptotic scaling on C_7^{boxplus d} (d=1..7)
    bregman_scaling_c7d = {}
    for d in range(1, 8):
        n_d = 7 ** d
        D_d = 3 ** d - 1
        r_d = n_d - D_d
        ln_bm = log_bregman_minc_non_edge_perm(n_d, D_d)
        # Stirling upper bound comparison: Gamma^{-1}(exp(ln_bm)) ~ ln_bm / ln(ln_bm)
        # Solve x*ln(x) - x + 0.5*ln(2*pi*x) = ln_bm via brentq
        alpha_bm_est = float(brentq(lambda x: math.lgamma(x + 1.0) - ln_bm, 1.0, float(n_d) * 2.0))
        bregman_scaling_c7d[f"d{d}"] = {
            "n": n_d,
            "r_non_edge_deg": r_d,
            "ln_bregman_minc_perm_ub": ln_bm,
            "gamma_inv_alpha_ub": alpha_bm_est,
            "per_dim_alpha_ub": alpha_bm_est ** (1.0 / d),
        }

    out = {
        "agent": "p1_sm_w3",
        "runtime_seconds": round(time.monotonic() - t0, 4),
        "exact_independence_polynomials": polys,
        "c7_sq_bucket28_crosscheck": {
            "degree": len(polys["C7_sq"]) - 1,
            "i_10": polys["C7_sq"][10],
            "num_real_roots": c7sq_real_roots,
            "min_abs_root": round(c7sq_min_abs_root, 8),
        },
        "trw_spanning_tree_polytope_check": trw_polytope_check,
        "exact_loop_series_verification": {
            name: {
                lam: {
                    "n_gen_loops": d["n_gen_loops"],
                    "rel_err": d["rel_err"],
                    "S_signed": d["S_signed"],
                    "S_abs": d["S_abs"],
                    "S_even_edges": d["S_even_edges"],
                    "S_odd_edges": d["S_odd_edges"],
                }
                for lam, d in lam_dict.items()
            }
            for name, lam_dict in loop_audit.items()
        },
        "upper_bound_validity_matrix": ub_validity_matrix,
        "species2_gate_matrix": species2_summary,
        "bregman_minc_permanent_audit": perm_audit,
        "bregman_minc_scaling_c7d": bregman_scaling_c7d,
        "graph_comparison": graph_comparison,
        "ihara_bass_vs_exact_c7": ihara_vs_exact_c7,
        "scaling_c7d_d1_to_d7": scaling_c7d,
        "universal_cover_obstruction": universal_cover_check,
    }

    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    # Print concise summary to stdout
    print(f"Wrote {out_path} in {out['runtime_seconds']}s")
    print("C7^2 Bucket 28 cross-check:", out["c7_sq_bucket28_crosscheck"])
    print("\nLoop series exactness max rel_err:")
    for name, lam_dict in out["exact_loop_series_verification"].items():
        merr = max(v["rel_err"] for v in lam_dict.values())
        s1 = lam_dict["1.0"]
        print(f"  {name:6s}: n_loops={s1['n_gen_loops']:4d}, max_rel_err={merr:.2e}, "
              f"lam=1: S_signed={s1['S_signed']:.6f}, S_abs={s1['S_abs']:.6f}, "
              f"S_even={s1['S_even_edges']:.6f}, S_odd={s1['S_odd_edges']:.6f}")
    print("\nUB validity across all tested lambdas (0.1..1e4):")
    for name, row in ub_validity_matrix.items():
        print(f"  {name:11s}: bethe={row['bethe_ub_all_lam']}, kikuchi={row['kikuchi_ub_all_lam']}, "
              f"trw={row['trw_ub_all_lam']}, gtz={row['gtz_ub_all_lam']}, shearer={row['shearer_ub_all_lam']}")
    print("\nSpecies-2 Gate Matrix (all_pass):")
    for k, v in species2_summary.items():
        vals = v["values"]
        print(f"  {k:24s}: C5={vals['C5']:.4f}, C7={vals['C7']:.4f}, Cbar7={vals['Cbar7']:.4f}, "
              f"C7*Cbar7={v['C7_x_Cbar7_product']:.4f}, G1v={v['gate1_validity']}, "
              f"G1s={v['gate1_submultiplicative']}, G2={v['gate2_C5']}, "
              f"G3={v['gate3_C7_below_vartheta'] and v['gate3_Cbar7_above_vartheta']}, "
              f"PASS={v['all_pass']}")
    print("\nBregman-Minc permanent audit on I + A_bar:")
    for name, row in perm_audit.items():
        print(f"  {name:6s}: exact={row['exact_perm_I_plus_Abar']}, bregman_ub={row['bregman_minc_ub']:.2f}, "
              f"alpha!={row['alpha_factorial']}, gamma^-1(BM)={row['gamma_inv_bregman_alpha_ub']}")
    print("\nBregman-Minc scaling on C_7^{boxplus d} (d=1..7):")
    for d in range(1, 8):
        b = bregman_scaling_c7d[f"d{d}"]
        print(f"  d={d}: n={b['n']:6d}, r={b['r_non_edge_deg']:6d}, gamma^-1(BM)={b['gamma_inv_alpha_ub']:.2f}, "
              f"per_dim={b['per_dim_alpha_ub']:.4f}")
    print("\nBethe/Kikuchi signed error vs exact (min, max of X - exact across lam=0.1..1e4):")
    for name in ("C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7"):
        bl = graph_comparison[name]["by_lambda"]
        be_vals = [v["bethe_minus_exact"] for v in bl.values()]
        ki_vals = [v["kikuchi_minus_exact"] for v in bl.values()]
        print(f"  {name:11s}: Be=[{min(be_vals):+.4f}, {max(be_vals):+.4f}] | "
              f"Ki=[{min(ki_vals):+.4f}, {max(ki_vals):+.4f}]")
    print("\nC_7^{boxplus d} scaling (d=1..7, lam=1.0 and lam=10.0):")
    for d in range(1, 8):
        s = scaling_c7d[f"d{d}"]
        l1 = s["by_lambda"]["1.0"]
        l10 = s["by_lambda"]["10.0"]
        print(f"  d={d} (n={s['n']:6d}, D={s['D']:4d}): "
              f"lam=1 lnZ/n [Be={l1['ln_Z_bethe_per_vertex']:.4f}, Ki={l1['ln_Z_kikuchi_per_vertex']:.4f}, "
              f"TRW={l1['ln_Z_trw_per_vertex']:.4f}, GTZ={l1['ln_Z_gtz_per_vertex']:.4f}, "
              f"Sh={l1['ln_Z_shearer_per_vertex']:.4f}] | "
              f"Be<rec*ln(10)={l10['bethe_below_record_lb']} | "
              f"lam_c_tree={s['cluster_expansion_radii']['tree_uniqueness_lam_c']} | "
              f"q_BH={s['bethe_hessian_instability_q']} | "
              f"7-cyc_r(1)={s['single_wrapping_7cycle_r_at_lam1']:.2e}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
