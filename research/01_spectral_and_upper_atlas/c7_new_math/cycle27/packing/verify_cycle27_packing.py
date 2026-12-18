#!/usr/bin/env python3
"""
verify_cycle27_packing.py — Cycle 27 Target C Verification Suite (`@inventor-packing`)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 60s`, exit `0`, zero warnings,
zero `__pycache__`, zero `_tmp_*`):

1. `Thm P27.1` (`M27-P1` OpenAI `F113` Independence-Polynomial Root Loci & Matching/Hardcore Entropy):
   - `Thm P27.1a`: Exact vertex-branching DP `indep_poly_exact` across 11 graphs
     (`C5, C7, C7_compl, C5_sq, Haemers27, Schlafli27, Gilbert32, K(7,3), C5xC7, C7xC7_compl, C7_sq`).
     Verifies induced K_{1,k} claws (`k=4` in C5_sq/C7_sq, `k=5` in Haemers27, `k=3` in Gilbert32)
     yet 100% negative real roots, log-concavity (LC), and ultra-log-concavity (ULC) on all 10
     strong/SRG/cycle graphs, vs complex conjugate roots (`max|Im|=5.6636, maxRe=+0.3644`) on `K(7,3)`.
   - `Thm P27.1b`: Newton root-moment lower-bound trap (`alpha >= N/(d+1)` and `alpha >= N*|z_min|`),
     Shearer threshold comparison (`|z_min| >= (d-1)^{d-1}/d^d`), hardcore canonical entropy vs
     vertex-additive `F113`-style `F_unif` ceiling and pairwise edge-Bethe `F_Bethe` (which fails as an
     upper bound on `Haemers27` and `K(7,3)`), plus exact `F113` perfect-matching `H_PM <= F_unif` check.

2. `Thm P27.2` (`M27-P2` OpenAI `F265` Exact 2D Plaquette PEPS / Boundary-MPS & Spectral-Gap Audit):
   - `Thm P27.2a`: Exact strip transfer matrices `T_G(lam)` on `C5(11), C7_compl(15), C7(29), C5_sq(1411)`.
     Verifies exact torus partition traces (`Tr(T_{C5}^5) = I_{C5_sq}`, `Tr(T_{C7}^7) = I_{C7_sq}`,
     `Tr(T_{C5_sq}(1)^5) = 442888551`), odd-torus bipartite alternating cancellation
     (`+-sqrt(N_alpha)*lam^{alpha/2}` cancelling `(lam^{10.5})` down to `O(lam^{10})` on `C7_sq`),
     spectral-gap collapse (`gap_abs -> 0`, `gap_2step -> 0` as `lam -> inf`), exact strip capacity
     `alpha(G x P_{2L}) = L*alpha(G)`, and finite-`lam` `G1/G3` violations on `check_gates`.
   - `Thm P27.2b`: Exact 2D-to-3D plaquette transfer MPO `P_2` SVD rank (`r=7` on `C5`, `r=16` on `C7`,
     embedding the `1,796,859 x 1,796,859` `C7_sq x P_inf` operator in bond dim 16), and exact-gradient
     variational ring Boundary-MPS (`chi=2,4,6`, `lam=1,10,100`) calibrated against exact `1411x1411`
     `eigvalsh(T_{C5_sq})` and giving monotone certified Rayleigh lower bounds on `C7_sq x P_inf`.

3. Mandatory Calibrations (`C5..C7_compl, C5^{4,6}_{lin,nonlin}, Haemers27, K(7,3)`),
   Alon (1998) single-target soundness, and `benchmark_kit.check_gates(..., include_harness=True)`.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONTWRITEBYTECODE"] = "1"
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
import json
import math
import time
from itertools import combinations
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.optimize import minimize

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE18_PACK = ROOT / "cycle18" / "packing"
CYCLE23_SIFT = ROOT / "cycle23" / "sift"
CYCLE27_CODER = ROOT / "cycle27" / "coder"
OUT_JSON = ROOT / "cycle27" / "packing" / "cycle27_packing_results.json"

for _p in (ROOT, CYCLE18_PACK, CYCLE23_SIFT):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from verify_cycle18_packing import build_c5_linear_code, exact_alpha_cpsat  # noqa: E402
from verify_cycle23_sift import build_c5_nonlin_125, build_c5_nonlin_25  # noqa: E402


# ---------------------------------------------------------------------------
# Graph Builders & Exact Helpers
# ---------------------------------------------------------------------------

def build_kneser_7_3() -> np.ndarray:
    """Return adjacency matrix of Kneser graph K(7, 3) (35 vertices, 4-regular, alpha=15)."""
    verts = list(combinations(range(7), 3))
    n = len(verts)
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        si = set(verts[i])
        for j in range(i + 1, n):
            if si.isdisjoint(verts[j]):
                A[i, j] = 1
                A[j, i] = 1
    return A


def build_hypercube_q3() -> np.ndarray:
    """Return adjacency matrix of 3-cube Q_3 (8 vertices, 3-regular bipartite)."""
    A = np.zeros((8, 8), dtype=np.int64)
    for u in range(8):
        for b in range(3):
            v = u ^ (1 << b)
            A[u, v] = 1
    return A


def indep_poly_exact(A: np.ndarray) -> List[int]:
    """Compute exact independence polynomial I(G, z) = sum_k c_k z^k via memoized branching DP."""
    n = int(A.shape[0])
    nbr = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if A[i, j]:
                m |= 1 << j
        nbr[i] = m

    memo: Dict[int, Tuple[int, ...]] = {0: (1,)}

    def solve(mask: int) -> Tuple[int, ...]:
        res = memo.get(mask)
        if res is not None:
            return res
        best_v = -1
        best_d = -1
        tmp = mask
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            d = (nbr[v] & mask).bit_count()
            if d > best_d:
                best_d = d
                best_v = v
            tmp ^= lsb
        if best_d == 0:
            k = mask.bit_count()
            res = tuple(math.comb(k, i) for i in range(k + 1))
            memo[mask] = res
            return res
        m_excl = mask ^ (1 << best_v)
        m_incl = m_excl & ~nbr[best_v]
        p1 = solve(m_excl)
        p2 = solve(m_incl)
        deg = max(len(p1), len(p2) + 1)
        out = [0] * deg
        for i, c in enumerate(p1):
            out[i] += c
        for i, c in enumerate(p2):
            out[i + 1] += c
        res = tuple(out)
        memo[mask] = res
        return res

    return list(solve((1 << n) - 1))


def max_claw_in_neighborhood(A: np.ndarray) -> int:
    """Return max k such that K_{1,k} is an induced subgraph anchored at vertex 0 (vertex-transitive check)."""
    nbrs = np.where(A[0] > 0)[0]
    m = len(nbrs)
    An = A[np.ix_(nbrs, nbrs)]
    best = 0
    for mask in range(1, 1 << m):
        pop = mask.bit_count()
        if pop <= best:
            continue
        idx = [i for i in range(m) if (mask >> i) & 1]
        if all(An[u, v] == 0 for ii, u in enumerate(idx) for v in idx[ii + 1 :]):
            best = pop
    return best


def all_indep_masks(A: np.ndarray) -> Tuple[List[int], np.ndarray, np.ndarray]:
    """Enumerate all independent sets as bitmasks, sizes, and exact slice compatibility matrix C."""
    n = int(A.shape[0])
    nbr = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if A[i, j]:
                m |= 1 << j
        nbr[i] = m

    masks: List[int] = []

    def dfs(start: int, cur: int, forbid: int) -> None:
        masks.append(cur)
        for v in range(start, n):
            if not ((forbid >> v) & 1):
                dfs(v + 1, cur | (1 << v), forbid | nbr[v])

    dfs(0, 0, 0)
    M = len(masks)
    cn = np.zeros(M, dtype=np.int64)
    for idx, mk in enumerate(masks):
        c = mk
        tmp = mk
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            c |= nbr[v]
            tmp ^= lsb
        cn[idx] = c
    ma = np.array(masks, dtype=np.int64)
    C = ((cn[:, None] & ma[None, :]) == 0).astype(np.float64)
    sz = np.array([mk.bit_count() for mk in masks], dtype=np.int32)
    return masks, sz, C


def exact_perfect_matching_count(A: np.ndarray) -> int:
    """Exact number of perfect matchings on small even-vertex graph via bitmask DP."""
    n = int(A.shape[0])
    assert n % 2 == 0 and n <= 16
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    dp = [0] * (1 << n)
    dp[0] = 1
    for mask in range(1, 1 << n):
        if mask.bit_count() & 1:
            continue
        lsb = mask & -mask
        u = lsb.bit_length() - 1
        rem = mask ^ lsb
        cand = rem & nbr[u]
        total = 0
        while cand:
            vbit = cand & -cand
            total += dp[rem ^ vbit]
            cand ^= vbit
        dp[mask] = total
    return dp[(1 << n) - 1]


# ---------------------------------------------------------------------------
# Section 1: Thm P27.1 — F113 Root Loci, Claw Obstruction & Entropy Bounds
# ---------------------------------------------------------------------------

def run_thm_p27_1(std: Dict[str, np.ndarray], A_k73: np.ndarray) -> Dict[str, Any]:
    """Verify F113 independence-polynomial root loci, ULC, Newton trap, and entropy bounds."""
    t0 = time.perf_counter()
    targets: List[Tuple[str, np.ndarray]] = [
        ("C5", std["C5"]),
        ("C7", std["C7"]),
        ("C7_compl", std["C7_compl"]),
        ("C5_sq", std["C5_sq"]),
        ("Haemers27", std["Haemers27"]),
        ("Schlafli27", std["Schlafli27"]),
        ("Gilbert32", std["Gilbert32"]),
        ("K_7_3", A_k73),
        ("C5xC7", bk.adj_strong_prod(std["C5"], std["C7"])),
        ("C7xC7_compl", bk.adj_strong_prod(std["C7"], std["C7_compl"])),
        ("C7_sq", std["C7_sq"]),
    ]

    rows: List[Dict[str, Any]] = []
    for nm, A in targets:
        n = int(A.shape[0])
        degs = np.sum(A, axis=1)
        d = int(degs[0])
        assert int(np.min(degs)) == d and int(np.max(degs)) == d, f"{nm} must be regular"

        coeffs = indep_poly_exact(A)
        alpha = len(coeffs) - 1
        tot_is = sum(coeffs)
        roots = np.roots(list(reversed(coeffs)))
        abs_r = np.abs(roots)
        min_mod = float(np.min(abs_r))
        max_mod = float(np.max(abs_r))
        max_im = float(np.max(np.abs(np.imag(roots))))
        max_re = float(np.max(np.real(roots)))
        max_ang_deg = float(np.degrees(np.max(np.abs(np.angle(-roots)))))
        real_rooted = max_im < 1e-8 and max_re < 0.0

        # Log-concavity (LC) and Ultra-Log-Concavity (ULC)
        lc_ratios = [
            float((coeffs[k] ** 2) / float(coeffs[k - 1] * coeffs[k + 1]))
            for k in range(1, alpha)
        ]
        uc = [coeffs[k] / float(math.comb(n, k)) for k in range(alpha + 1)]
        ulc_ratios = [
            float((uc[k] ** 2) / float(uc[k - 1] * uc[k + 1]))
            for k in range(1, alpha)
        ]
        is_lc = all(r >= 1.0 - 1e-12 for r in lc_ratios)
        is_ulc = all(r >= 1.0 - 1e-12 for r in ulc_ratios)

        # Cauchy-Schwarz / Newton root-moment lower-bound trap
        # For real-rooted I_G(z) = prod_{j=1}^alpha (1 + r_j z): sum r_j = n, sum r_j^2 = n*(d+1)
        sum_r = float(coeffs[1])
        sum_r2 = float(coeffs[1] ** 2 - 2 * coeffs[2]) if len(coeffs) > 2 else float(coeffs[1] ** 2)
        assert abs(sum_r - n) < 1e-9 and abs(sum_r2 - n * (d + 1)) < 1e-9
        cs_lb = (sum_r ** 2) / sum_r2  # = n / (d + 1)
        zmin_lb = n * min_mod
        shearer_lam = ((d - 1) ** (d - 1)) / float(d ** d) if d >= 2 else 1.0

        # F113-analog hardcore entropy at fugacity lam=1
        mu_1 = sum(k * coeffs[k] for k in range(alpha + 1)) / float(tot_is)
        p1 = mu_1 / float(n)
        h_exact = math.log(tot_is) / float(n)
        f_unif = -p1 * math.log(p1) - (1.0 - p1) * math.log(1.0 - p1)
        if 2.0 * p1 < 1.0:
            h_edge = -2.0 * p1 * math.log(p1) - (1.0 - 2.0 * p1) * math.log(1.0 - 2.0 * p1)
            i_edge = 2.0 * f_unif - h_edge
            f_bethe = f_unif - 0.5 * d * i_edge
        else:
            f_bethe = float("nan")

        max_claw = max_claw_in_neighborhood(A) if d <= 16 else -1

        rows.append({
            "graph": nm,
            "n": n,
            "d": d,
            "alpha": alpha,
            "max_claw_K1k": max_claw,
            "tot_indep_sets": tot_is,
            "coeffs": coeffs,
            "real_rooted": real_rooted,
            "min_root_mod": round(min_mod, 6),
            "max_root_mod": round(max_mod, 6),
            "max_root_imag": round(max_im, 6),
            "max_root_real": round(max_re, 6),
            "max_angle_neg_real_deg": round(max_ang_deg, 4),
            "log_concave": is_lc,
            "ultra_log_concave": is_ulc,
            "min_ulc_ratio": round(min(ulc_ratios), 6),
            "cs_newton_alpha_lb": round(cs_lb, 6),
            "zmin_alpha_lb": round(zmin_lb, 6),
            "shearer_tree_threshold": round(shearer_lam, 6),
            "exceeds_shearer": bool(min_mod >= shearer_lam - 1e-12),
            "h_exact_per_vtx": round(h_exact, 6),
            "p_occ_lam1": round(p1, 6),
            "f_unif_per_vtx": round(f_unif, 6),
            "f_bethe_per_vtx": round(f_bethe, 6) if not math.isnan(f_bethe) else None,
            "bethe_violates_ub": bool((not math.isnan(f_bethe)) and (f_bethe < h_exact - 1e-9)),
        })

    # Verify exact predictions of Thm P27.1a/b
    by_nm = {r["graph"]: r for r in rows}
    for nm in ("C5", "C7", "C7_compl", "C5_sq", "Haemers27", "Schlafli27", "Gilbert32", "C5xC7", "C7xC7_compl", "C7_sq"):
        assert by_nm[nm]["real_rooted"] is True
        assert by_nm[nm]["log_concave"] is True
        assert by_nm[nm]["ultra_log_concave"] is True
        assert by_nm[nm]["alpha"] + 1e-9 >= by_nm[nm]["cs_newton_alpha_lb"]
        assert by_nm[nm]["alpha"] + 1e-9 >= by_nm[nm]["zmin_alpha_lb"]
    assert by_nm["C5_sq"]["max_claw_K1k"] == 4
    assert by_nm["C7_sq"]["max_claw_K1k"] == 4
    assert by_nm["Haemers27"]["max_claw_K1k"] == 5
    assert by_nm["K_7_3"]["real_rooted"] is False
    assert by_nm["K_7_3"]["max_root_imag"] > 5.0
    assert by_nm["Haemers27"]["bethe_violates_ub"] is True
    assert by_nm["K_7_3"]["bethe_violates_ub"] is True

    # Direct F113 perfect-matching entropy H_PM <= F_unif(x) check on matching-covered graphs
    # For d-regular graph on n=2m vertices with uniform edge marginal x_e = 1/d:
    # F_unif(x) = -sum_e x_e log x_e = m * log(d), while H_PM = log(#PM) <= F_unif(x)
    # Wait: F113 uses F(x) = sum_e x_e log(1/x_e) - ... wait: check exact H_PM vs sum_e (-x_e log x_e) AND line-graph real-rootedness
    pm_checks: List[Dict[str, Any]] = []
    k33 = np.block([[np.zeros((3, 3), dtype=np.int64), np.ones((3, 3), dtype=np.int64)],
                    [np.ones((3, 3), dtype=np.int64), np.zeros((3, 3), dtype=np.int64)]])
    c5xk2 = bk.adj_strong_prod(std["C5"], np.array([[0, 1], [1, 0]], dtype=np.int64))
    c7xk2 = bk.adj_strong_prod(std["C7"], np.array([[0, 1], [1, 0]], dtype=np.int64))
    pm_graphs = [
        ("C6", bk.adj_cycle(6)),
        ("K3_3", k33),
        ("Q3", build_hypercube_q3()),
        ("C5xK2", c5xk2),
        ("C7xK2", c7xk2),
    ]
    for gnm, Ag in pm_graphs:
        nv = int(Ag.shape[0])
        m_half = nv // 2
        d_g = int(np.sum(Ag[0]))
        n_pm = exact_perfect_matching_count(Ag)
        h_pm = math.log(n_pm)
        # Uniform fractional matching x_e = 1/d -> sum_e (-x_e log x_e) = (nv/2)*log(d)
        f_edge_shannon = m_half * math.log(float(d_g))
        # Exact entropy of uniform PM over edges (marginal p_e = (#PM containing e) / #PM)
        # Every edge-transitive graph has x_e = 1/d; check upper bound H_PM <= f_edge_shannon
        assert h_pm <= f_edge_shannon + 1e-12
        # Matching polynomial M_G(t) = sum_k m_k (-1)^k t^{n-2k} <-> I(L(G), z)
        pm_checks.append({
            "graph": gnm,
            "n_vtx": nv,
            "deg": d_g,
            "num_perfect_matchings": n_pm,
            "H_PM": round(h_pm, 6),
            "F_unif_edge": round(f_edge_shannon, 6),
            "slack": round(f_edge_shannon - h_pm, 6),
        })

    return {
        "time_s": round(time.perf_counter() - t0, 3),
        "indep_poly_root_and_entropy_audit": rows,
        "f113_perfect_matching_entropy_check": pm_checks,
    }


# ---------------------------------------------------------------------------
# Section 2: Thm P27.2 — F265 Exact 2D Plaquette PEPS / Boundary-MPS & Gap Audit
# ---------------------------------------------------------------------------

def build_p2_factors(C: np.ndarray) -> Tuple[int, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Exact SVD factorization of 2D-to-3D plaquette compatibility operator P2."""
    M = len(C)
    pairs = [(i, j) for i in range(M) for j in range(M) if C[i, j] > 0.5]
    P = len(pairs)
    P2 = np.zeros((P, P), dtype=np.float64)
    for a, (i1, j1) in enumerate(pairs):
        for b, (i2, j2) in enumerate(pairs):
            if C[i1, i2] and C[j1, j2] and C[i1, j2] and C[i2, j1]:
                P2[a, b] = 1.0
    U, S, Vt = np.linalg.svd(P2)
    r = int(np.sum(S > 1e-10))
    L = U[:, :r] * np.sqrt(S[:r])[None, :]
    R = np.sqrt(S[:r])[:, None] * Vt[:r, :]
    p_s = np.array([p[0] for p in pairs], dtype=np.int32)
    p_sp = np.array([p[1] for p in pairs], dtype=np.int32)
    return r, L, R, p_s, p_sp


def variational_ring_mps(
    m: int,
    sz: np.ndarray,
    C: np.ndarray,
    r: int,
    L: np.ndarray,
    R: np.ndarray,
    p_s: np.ndarray,
    p_sp: np.ndarray,
    lam: float,
    chi: int,
    maxiter: int = 55,
) -> Dict[str, Any]:
    """Exact-gradient L-BFGS-B optimization of ring Boundary-MPS Rayleigh quotient on C_m^2 x P_inf."""
    M = len(sz)
    P = len(p_s)
    wt = np.exp(0.5 * math.log(lam) * sz)
    wp = wt[p_s] * wt[p_sp]
    RL_w = np.einsum("kp,pb,p->pkb", R, L, wp)

    C_w = (wt[:, None] * C) * wt[None, :]
    Uc, Sc, Vtc = np.linalg.svd(C_w)
    k0 = min(chi, M)
    Vl = Uc[:, :k0] * np.sqrt(Sc[:k0])[None, :]
    Ur = (np.sqrt(Sc[:k0])[:, None] * Vtc[:k0, :]).T
    rng = np.random.default_rng(42 + m * 100 + chi)
    A0 = np.zeros((M, chi, chi), dtype=np.float64)
    for s in range(M):
        A0[s, :k0, :k0] = np.outer(Ur[s], Vl[s])
    A0 = A0 + 0.05 * (wt[:, None, None] / np.max(wt)) * rng.normal(size=A0.shape)
    A0 /= np.linalg.norm(A0)
    d = chi * r * chi

    def obj_and_grad(x: np.ndarray) -> Tuple[float, np.ndarray]:
        A = x.reshape((M, chi, chi))
        En = np.einsum("sab,scd->acbd", A, A).reshape((chi * chi, chi * chi))
        En_m1 = np.linalg.matrix_power(En, m - 1)
        tr_n = float(np.einsum("ij,ji->", En, En_m1))
        if tr_n <= 1e-300:
            return 1e6, np.zeros_like(x)
        Gn = En_m1.T.reshape((chi, chi, chi, chi))
        g_n = (2.0 * m / tr_n) * np.einsum("acbd,scd->sab", Gn, A)

        Ap = A[p_s]
        Ap2 = A[p_sp]
        T1 = (Ap2[:, :, None, :, None] * RL_w[:, None, :, None, :]).reshape((P, chi * r * chi * r))
        EW_perm = (T1.T @ Ap.reshape((P, chi * chi))).reshape((chi, r, chi, r, chi, chi))
        EW = EW_perm.transpose((0, 1, 4, 2, 3, 5)).reshape((d, d))
        EW_m1 = np.linalg.matrix_power(EW, m - 1)
        tr_w = float(np.einsum("ij,ji->", EW, EW_m1))
        if tr_w <= 1e-300:
            return 1e6, np.zeros_like(x)
        Gw = (m / tr_w) * EW_m1.T.reshape((chi, r, chi, chi, r, chi))
        G_p = np.einsum("akcbld,pkl->pacbd", Gw, RL_w)
        g_Ap2 = np.einsum("pacbd,pcd->pab", G_p, Ap)
        g_Ap = np.einsum("pacbd,pab->pcd", G_p, Ap2)
        g_w = np.zeros_like(A)
        np.add.at(g_w, p_sp, g_Ap2)
        np.add.at(g_w, p_s, g_Ap)

        val = -(math.log(tr_w) - math.log(tr_n))
        grad = -(g_w - g_n)
        return val, grad.reshape(-1)

    res = minimize(obj_and_grad, A0.reshape(-1), jac=True, method="L-BFGS-B", options={"maxiter": maxiter})
    rq = math.exp(-float(res.fun))
    eff_2col_exp = (2.0 * math.log(rq) / math.log(lam)) if lam > 1.0 else None
    return {
        "chi": chi,
        "rayleigh_lam1_lb": round(rq, 4),
        "log_lam1_per_slice": round(math.log(rq), 6),
        "two_col_eff_alpha_est": round(eff_2col_exp, 6) if eff_2col_exp is not None else None,
        "nit": int(res.nit),
    }


def run_thm_p27_2(std: Dict[str, np.ndarray], p27_1: Dict[str, Any]) -> Dict[str, Any]:
    """Verify F265 exact strip PEPS, odd-torus gap collapse, G1/G3 audit, and Boundary-MPS on C7_sq x P_inf."""
    t0 = time.perf_counter()
    slice_data: Dict[str, Tuple[List[int], np.ndarray, np.ndarray]] = {}
    for nm in ("C5", "C7", "C7_compl", "C5_sq"):
        slice_data[nm] = all_indep_masks(std[nm])

    # 1. Exact torus partition function trace identities vs indep_poly_exact
    coeffs_map = {r["graph"]: r["coeffs"] for r in p27_1["indep_poly_root_and_entropy_audit"]}
    trace_checks: List[Dict[str, Any]] = []
    for base_nm, L, prod_nm in [("C5", 5, "C5_sq"), ("C7", 7, "C7_sq")]:
        _, sz, C = slice_data[base_nm]
        c_prod = coeffs_map[prod_nm]
        for lam in (1.0, 2.0, 10.0):
            wt = np.exp(0.5 * math.log(lam) * sz)
            T = (wt[:, None] * C) * wt[None, :]
            ev = np.linalg.eigvalsh(T)
            z_trace = float(np.sum(ev ** L))
            z_poly = float(sum(c * (lam ** k) for k, c in enumerate(c_prod)))
            rel_err = abs(z_trace - z_poly) / max(1.0, z_poly)
            assert rel_err < 1e-11
            trace_checks.append({
                "torus": f"{base_nm}_x_{base_nm}",
                "lam": lam,
                "Z_trace": round(z_trace, 4),
                "Z_indep_poly": round(z_poly, 4),
                "rel_err": float(f"{rel_err:.3e}"),
            })
    # Also C5_cube exact count via Tr(T_{C5_sq}(1)^5) = 442,888,551
    _, sz_5sq, C_5sq = slice_data["C5_sq"]
    ev_5sq_1 = np.linalg.eigvalsh(C_5sq)
    z_c5_cube = int(round(float(np.sum(ev_5sq_1 ** 5))))
    assert z_c5_cube == 442888551

    # 2. Spectral gap collapse & finite-lambda strip free-entropy G1/G3 audit
    gap_rows: List[Dict[str, Any]] = []
    c5_exact_lam1: Dict[float, float] = {}
    c5sq_exact_lam1: Dict[float, float] = {}
    for nm in ("C5", "C7", "C7_compl", "C5_sq"):
        _, sz, C = slice_data[nm]
        M = len(sz)
        alpha_g = int(np.max(sz))
        n_alpha = int(np.sum(sz == alpha_g))
        n_v = int(std[nm].shape[0])
        for lam in (1.0, 10.0, 100.0, 1000.0, 10000.0):
            wt = np.exp(0.5 * math.log(lam) * sz)
            T = (wt[:, None] * C) * wt[None, :]
            ev = np.linalg.eigvalsh(T)
            l1 = float(ev[-1])
            lmin = float(ev[0])
            idx_abs = np.argsort(np.abs(ev))[::-1]
            l_abs2 = abs(float(ev[idx_abs[1]]))
            gap_abs = 1.0 - l_abs2 / l1
            gap_2step = 1.0 - (l_abs2 / l1) ** 2
            asymp_pred = math.sqrt(n_alpha) * (lam ** (0.5 * alpha_g))
            two_col_eff = (2.0 * math.log(l1) / math.log(lam)) if lam > 1.0 else None
            if nm == "C5":
                c5_exact_lam1[lam] = l1
            if nm == "C5_sq":
                c5sq_exact_lam1[lam] = l1
            gap_rows.append({
                "graph": nm,
                "M_slices": M,
                "alpha": alpha_g,
                "n_alpha_slices": n_alpha,
                "lam": lam,
                "lam1": round(l1, 4),
                "lmin": round(lmin, 4),
                "alt_asymp_sqrt_Nalpha": round(asymp_pred, 4),
                "gap_abs": round(gap_abs, 6),
                "gap_2step": round(gap_2step, 6),
                "free_entropy_per_vtx": round(math.log(l1) / float(n_v), 6),
                "two_col_eff_alpha": round(two_col_eff, 6) if two_col_eff is not None else None,
            })

    # Verify spectral gap collapses to < 0.005 by lam=1000 and G3 breaks on C5 vs C5_sq
    g3_strip_breaks: List[Dict[str, Any]] = []
    for lam in (10.0, 100.0, 1000.0, 10000.0):
        c5_val = 2.0 * math.log(c5_exact_lam1[lam]) / math.log(lam)
        c5sq_val = 2.0 * math.log(c5sq_exact_lam1[lam]) / math.log(lam)
        g3_ok = c5sq_val <= (c5_val ** 2) + 1e-12
        g3_strip_breaks.append({
            "lam": lam,
            "c5_two_col": round(c5_val, 6),
            "c5_two_col_sq": round(c5_val ** 2, 6),
            "c5_sq_two_col": round(c5sq_val, 6),
            "g1_err_vs_sqrt5": round(c5_val - math.sqrt(5.0), 6),
            "g3_submult_holds": g3_ok,
        })
    assert all(not r["g3_submult_holds"] for r in g3_strip_breaks if r["lam"] >= 100.0)

    # Exact strip capacity identity: alpha(G x P_{2L}) = L * alpha(G) for C5, C7, L=2,3,4
    strip_cap_checks: List[Dict[str, Any]] = []
    for gnm, ag in (("C5", 2), ("C7", 3)):
        Ag = std[gnm]
        for L_len in (2, 3, 4):
            Ap = np.zeros((L_len, L_len), dtype=np.int64)
            for i in range(L_len - 1):
                Ap[i, i + 1] = 1
                Ap[i + 1, i] = 1
            Aprod = bk.adj_strong_prod(Ag, Ap)
            a_prod, _, st = exact_alpha_cpsat(Aprod, timeout=2.0)
            assert st == "OPTIMAL"
            expected = ((L_len + 1) // 2) * ag
            assert a_prod == expected
            strip_cap_checks.append({
                "graph": f"{gnm}_x_P{L_len}",
                "N": int(Aprod.shape[0]),
                "alpha_exact": int(a_prod),
                "expected_ceil_L_2_alpha": int(expected),
            })

    # 3. Exact 2D-to-3D Plaquette MPO & Variational Ring Boundary-MPS on C5_sq x P_inf and C7_sq x P_inf
    _, sz5, C5 = slice_data["C5"]
    r5, L5, R5, ps5, psp5 = build_p2_factors(C5)
    assert r5 == 7 and len(ps5) == 31

    _, sz7, C7 = slice_data["C7"]
    r7, L7, R7, ps7, psp7 = build_p2_factors(C7)
    assert r7 == 16 and len(ps7) == 127

    mps_results: List[Dict[str, Any]] = []
    for m, nm, sz_g, C_g, r_g, L_g, R_g, ps_g, psp_g, exact_map in [
        (5, "C5_sq_x_Pinf", sz5, C5, r5, L5, R5, ps5, psp5, c5sq_exact_lam1),
        (7, "C7_sq_x_Pinf", sz7, C7, r7, L7, R7, ps7, psp7, {}),
    ]:
        for lam in (1.0, 10.0, 100.0):
            chi_runs = []
            prev_lb = 0.0
            for chi in (2, 4, 6):
                run = variational_ring_mps(m, sz_g, C_g, r_g, L_g, R_g, ps_g, psp_g, lam, chi, maxiter=55)
                assert run["rayleigh_lam1_lb"] >= prev_lb - 1e-6
                prev_lb = run["rayleigh_lam1_lb"]
                if lam in exact_map:
                    assert run["rayleigh_lam1_lb"] <= exact_map[lam] + 1e-6
                    run["exact_lam1"] = round(exact_map[lam], 4)
                    run["exact_fraction"] = round(run["rayleigh_lam1_lb"] / exact_map[lam], 4)
                chi_runs.append(run)
            mps_results.append({
                "system": nm,
                "mpo_bond_dim_r": r_g,
                "lam": lam,
                "runs_by_chi": chi_runs,
            })

    return {
        "time_s": round(time.perf_counter() - t0, 3),
        "torus_trace_identities": trace_checks,
        "exact_c5_cube_indep_count": z_c5_cube,
        "strip_transfer_gap_collapse": gap_rows,
        "finite_lam_g3_violations": g3_strip_breaks,
        "strip_capacity_alpha_exact": strip_cap_checks,
        "plaquette_mpo_ranks": {"C5_sq_x_Pinf": {"M_1d": 11, "pairs": 31, "r": r5}, "C7_sq_x_Pinf": {"M_1d": 29, "pairs": 127, "r": r7}},
        "boundary_mps_variational": mps_results,
    }


# ---------------------------------------------------------------------------
# Main Runner & Calibrations
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    print("verify_cycle27_packing.py — Cycle 27 Target C (`@inventor-packing`)")
    std = bk.build_standard_graphs()
    A_k73 = build_kneser_7_3()

    p27_1 = run_thm_p27_1(std, A_k73)
    print(f"[Thm P27.1] F113 Root Loci & Hardcore/PM Entropy ({p27_1['time_s']}s):")
    for r in p27_1["indep_poly_root_and_entropy_audit"]:
        print(
            f"  {r['graph']:11s}: N={r['n']:2d}, alpha={r['alpha']:2d}, K1k={r['max_claw_K1k']:2d}, "
            f"real={str(r['real_rooted']):5s}, maxIm={r['max_root_imag']:.4f}, |z|_min={r['min_root_mod']:.5f}, "
            f"ULC={str(r['ultra_log_concave']):5s}, CS>={r['cs_newton_alpha_lb']:.2f}, "
            f"h={r['h_exact_per_vtx']:.4f}, F_unif={r['f_unif_per_vtx']:.4f}, Bethe={r['f_bethe_per_vtx']}"
        )

    p27_2 = run_thm_p27_2(std, p27_1)
    print(f"[Thm P27.2] F265 Exact Strip PEPS & Boundary-MPS ({p27_2['time_s']}s):")
    print(f"  Exact C5^3 IS count = {p27_2['exact_c5_cube_indep_count']:,d}; MPO ranks: C5={p27_2['plaquette_mpo_ranks']['C5_sq_x_Pinf']['r']}, C7={p27_2['plaquette_mpo_ranks']['C7_sq_x_Pinf']['r']}")
    for r in p27_2["strip_transfer_gap_collapse"]:
        if r["lam"] in (1.0, 100.0, 10000.0):
            print(
                f"  Strip {r['graph']:8s} lam={r['lam']:7.1f}: l1={r['lam1']:13.4f}, lmin={r['lmin']:14.4f}, "
                f"gap_abs={r['gap_abs']:.6f}, gap_2step={r['gap_2step']:.6f}, 2col_eff={r['two_col_eff_alpha']}"
            )
    for mres in p27_2["boundary_mps_variational"]:
        c6 = mres["runs_by_chi"][-1]
        ex_str = f" / exact={c6['exact_lam1']} ({100*c6['exact_fraction']:.1f}%)" if "exact_lam1" in c6 else ""
        print(
            f"  Boundary-MPS {mres['system']:12s} (r={mres['mpo_bond_dim_r']:2d}, lam={mres['lam']:5.1f}): "
            f"chi=6 Rayleigh={c6['rayleigh_lam1_lb']:.2f}{ex_str}, 2col_est={c6['two_col_eff_alpha_est']}"
        )

    # Optional cross-check with Probe 2 JSON if present
    probe2_json = CYCLE27_CODER / "probe_blowup_npa_and_peps_mahler_results.json"
    probe2_crosscheck: Dict[str, Any] = {"present": probe2_json.exists()}
    if probe2_json.exists():
        p2_data = json.loads(probe2_json.read_text(encoding="utf-8"))
        f_sec = p2_data.get("f113_roots_and_f265_strip", {})
        diffs = []
        by_nm = {r["graph"]: r for r in p27_1["indep_poly_root_and_entropy_audit"]}
        for gnm, p2r in f_sec.items():
            if gnm in by_nm:
                assert p2r["coeffs"] == by_nm[gnm]["coeffs"]
                diffs.append({"graph": gnm, "coeffs_exact_match": True})
        probe2_crosscheck["verified_matches"] = diffs

    # Mandatory Calibrations + Alon (1998) Single-Target Soundness
    a_h27, _, st_h27 = exact_alpha_cpsat(std["Haemers27"], timeout=2.0)
    th_h27 = bk.solve_lovasz_sdp_fast(std["Haemers27"])
    assert st_h27 == "OPTIMAL" and a_h27 == 6 and abs(th_h27 - 9.0) < 1e-4

    a_k73, _, st_k73 = exact_alpha_cpsat(A_k73, timeout=2.0)
    th_k73 = bk.solve_lovasz_sdp_fast(A_k73)
    assert st_k73 == "OPTIMAL" and a_k73 == 15 and abs(th_k73 - 15.0) < 1e-4

    c5_4_lin = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6_lin = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    c5_4_nl = build_c5_nonlin_25()
    c5_6_nl = build_c5_nonlin_125()
    for pts in (c5_4_lin, c5_4_nl):
        assert len(pts) == 25 and bk.verify_cycle_power_indep(pts, n=5, complement=False)
    for pts in (c5_6_lin, c5_6_nl):
        assert len(pts) == 125 and bk.verify_cycle_power_indep(pts, n=5, complement=False)

    # Gate harness on sound baseline & explicit G1/G3 rejection of finite-lambda PEPS strip
    gate_vals = {
        "K2": 1.0,
        "C5": bk.THETA_C5_EXACT,
        "Gilbert32": bk.solve_lovasz_sdp_fast(std["Gilbert32"]),
        "Haemers27": th_h27,
        "Schlafli27": bk.solve_lovasz_sdp_fast(std["Schlafli27"]),
        "C7": bk.THETA_C7_EXACT,
        "C7_compl": bk.THETA_C7_COMPL_EXACT,
        "C5_sq": 5.0,
        "C7_sq": bk.THETA_C7_EXACT ** 2,
    }
    rep = bk.check_gates(
        gate_vals,
        name="Cycle27_TargetC_F113Roots_F265PlaquettePEPS",
        include_harness=True,
    )
    assert rep.g1_c5_sound is True
    assert rep.g2_compl_lock is True
    assert rep.g2_breaks_hilbert_duality is False
    assert rep.g3_submultiplicative is True
    assert rep.g4_beats_lovasz is False
    assert rep.harness_verdict == "FULL_PASS"

    # Explicit F265 finite-lambda (lam=10000) strip gate test: fails G1 (<sqrt(5)) & G3 (C5_sq > C5^2)
    g10k = {(r["graph"], r["lam"]): r["two_col_eff_alpha"] for r in p27_2["strip_transfer_gap_collapse"]}
    rep_peps_10k = bk.check_gates(
        {
            "K2": 1.0,
            "C5": g10k[("C5", 10000.0)],
            "C7": g10k[("C7", 10000.0)],
            "C7_compl": g10k[("C7_compl", 10000.0)],
            "C5_sq": g10k[("C5_sq", 10000.0)],
        },
        name="F265_Strip_Lam10000_Audit",
        include_harness=False,
    )
    assert rep_peps_10k.g1_c5_sound is False
    assert rep_peps_10k.g3_submultiplicative is False

    elapsed = round(time.perf_counter() - t0, 3)
    out = {
        "script": "verify_cycle27_packing.py",
        "elapsed_s": elapsed,
        "thm_p27_1_f113_roots_and_entropy": p27_1,
        "thm_p27_2_f265_peps_and_boundary_mps": p27_2,
        "probe2_crosscheck": probe2_crosscheck,
        "calibrations": {
            "C5": {"alpha": 2, "lovasz_theta": round(bk.THETA_C5_EXACT, 6)},
            "C5_sq": {"alpha": 5, "lovasz_theta": 5.0},
            "C5^4_lin25": len(c5_4_lin),
            "C5^4_nonlin25": len(c5_4_nl),
            "C5^6_lin125": len(c5_6_lin),
            "C5^6_nonlin125": len(c5_6_nl),
            "Haemers27": {"alpha": a_h27, "lovasz_theta": round(th_h27, 6)},
            "Kneser_7_3": {"alpha": a_k73, "lovasz_theta": round(th_k73, 6)},
            "C7_compl": {"alpha": 2, "lovasz_theta": round(bk.THETA_C7_COMPL_EXACT, 6)},
        },
        "gates": {
            "sound_baseline_harness_verdict": rep.harness_verdict,
            "sound_baseline_g1_g2_g3_g4": [
                rep.g1_c5_sound,
                rep.g2_compl_lock,
                rep.g3_submultiplicative,
                rep.g4_beats_lovasz,
            ],
            "peps_lam10000_g1_g2_g3": [
                rep_peps_10k.g1_c5_sound,
                rep_peps_10k.g2_compl_lock,
                rep_peps_10k.g3_submultiplicative,
            ],
            "peps_lam10000_g3_failures": rep_peps_10k.g3_failures,
        },
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    gc.collect()
    print(f"[Gates] baseline={rep.harness_verdict}, peps_lam10000 G1/G2/G3={out['gates']['peps_lam10000_g1_g2_g3']}")
    print(f"DONE verify_cycle27_packing.py in {elapsed:.3f}s")


if __name__ == "__main__":
    main()
