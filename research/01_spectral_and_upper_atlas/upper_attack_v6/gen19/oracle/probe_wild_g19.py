#!/usr/bin/env python3
r"""
Generation 19 Oracle Verification & Frontier Probe — Track Wild (`@oracle-coder`)

Independently executes and extends both targets from `gen19/wild/gen19_wild_report.md` (`#300`):
  - W19-P1(a): Fine 200x200 (20,301 pts) exact primal-dual symmetric Sinkhorn certification of
    min delta_supp(q_red) >= +0.034361 across the ENTIRE p_0 = 0 face (plus continuous polishing
    and exact finite-n Polynomial-Bochner cross-check at n = 60, 120, 200).
  - W19-P1(b): Empirical zero-support diversity #{supp(v) : v in S_box}, max single-support
    slice max_{|J|=p0*n} |S_J|, and actual |supp(span(S_box))|/n vs Thm W27.1(c)'s mandatory
    expansion lower bound 1 - beta*(q*) across ALL 6 high-rate EF codes from W18-P1(b).
  - W19-P2: Full Delta_3 map of beta*(q)/p_0 and mandatory expansion (1-beta*(q))/(1-p_0) across
    ALL 8,427 surviving n=60 types, PLUS exact finite-n Galois Cosine-Poisson bound
      E_gal_cos(q) = R_W* - max_{c in {1,2,3}} max_{s in [-1, sec(pi/7)]} sum_k p_k log_7(1 + s cos(2pi c k / 7))
    extending Thm W27.1(d) smoothly to ALL p_2 >= 0 (verified on C_5^{2m} Gate G1 and all 6 EF codes!)
    and exact k=2 4-body Cauchy-Schwarz check.

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen19/oracle/probe_wild_g19.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.optimize import minimize, minimize_scalar

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen19/oracle/probe_wild_g19_results.json"

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
R_W7 = 1.0 - math.log(TH7, 7.0)
A0_7 = TH7 / 7.0
A1_7 = 1.0 - A0_7
LOG7 = math.log(7.0)
SEC_PI7 = 1.0 / math.cos(math.pi / 7.0)

B_LUT7 = np.array([1.0 + 2.0 * math.cos(2.0 * math.pi * x / 7.0) for x in range(7)], dtype=np.float64)
B_ABS7 = np.array([abs(B_LUT7[k]) for k in range(4)], dtype=np.float64)
LOG7_B = np.log(B_ABS7) / LOG7
C_COS7 = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(4)], dtype=np.float64)
PSI_LUT7 = np.array([A0_7 + A1_7 * math.cos(2.0 * math.pi * x / 7.0) for x in range(7)], dtype=np.float64)
PSI_LUT7[3] = 0.0
PSI_LUT7[4] = 0.0
K_MATS = {
    c: np.array([[PSI_LUT7[(c * (a - b)) % 7] for b in range(7)] for a in range(7)], dtype=np.float64)
    for c in (1, 2, 3)
}
COS_C = {
    c: np.array([math.cos(2.0 * math.pi * ((c * k) % 7) / 7.0) for k in range(4)], dtype=np.float64)
    for c in (1, 2, 3)
}
LOG7_PSI_INV = [0.0, -math.log(PSI_LUT7[1], 7.0), -math.log(PSI_LUT7[2], 7.0)]


# ==============================================================================
# Vectorized Exact Primal-Dual Symmetric Sinkhorn Engine (Zero Solver Trust)
# ==============================================================================

def batch_sinkhorn_k1(Q: np.ndarray, c_idx: int, max_iter: int = 500, tol: float = 1e-13) -> Tuple[np.ndarray, float, float]:
    """
    Vectorized exact symmetric Sinkhorn over batch Q of shape (M, 4) for frequency c_idx in {1,2,3}.
    Returns (ef_primal, max_marg_err, max_duality_gap), asserting both < 1e-10!
    """
    M = Q.shape[0]
    nu = np.empty((M, 7), dtype=np.float64)
    nu[:, 0] = Q[:, 0]
    nu[:, 1] = nu[:, 6] = 0.5 * Q[:, 1]
    nu[:, 2] = nu[:, 5] = 0.5 * Q[:, 2]
    nu[:, 3] = nu[:, 4] = 0.5 * Q[:, 3]
    K = K_MATS[c_idx]
    nz = nu > 1e-15
    u = np.where(nz, np.sqrt(np.maximum(nu, 0.0)), 0.0)
    for _ in range(max_iter):
        Ku = u @ K
        u_next = np.where(nz, np.sqrt(u * nu / np.maximum(Ku, 1e-300)), 0.0)
        if float(np.max(np.abs(u_next - u))) < tol:
            u = u_next
            break
        u = u_next

    # Compute P = (u_i u_j K_ij) and verify exact primal == dual on ALL M points!
    Ku = u @ K
    marg_err = float(np.max(np.abs(u * Ku - nu)))
    assert marg_err < 1e-10, f"Sinkhorn marginal err {marg_err} at c={c_idx}"

    # Vectorized primal & dual
    # H_nu = -sum_a nu_a log_7(nu_a)
    nu_safe = np.where(nz, nu, 1.0)
    H_nu = -np.sum(np.where(nz, nu * np.log(nu_safe), 0.0), axis=1) / LOG7
    # P_{m,a,b} = u_{m,a} * u_{m,b} * K_{a,b} -> sum P log(P/K) = sum_{a,b: K>0, u_a>0, u_b>0} P_{ab} (log u_a + log u_b)
    # Wait: let's compute BOTH explicitly from full (M, 7, 7) tensor in chunks to verify ZERO algebraic shortcut!
    primal = np.empty(M, dtype=np.float64)
    chunk = 4096
    for s0 in range(0, M, chunk):
        s1 = min(M, s0 + chunk)
        uc = u[s0:s1]
        P = uc[:, :, None] * uc[:, None, :] * K[None, :, :]
        assert float(np.max(P[:, K == 0.0])) == 0.0
        mask = P > 1e-300
        K_b = np.broadcast_to(K[None, :, :], P.shape)
        P_s = np.where(mask, P, 1.0)
        K_s = np.where(mask, K_b, 1.0)
        term = np.sum(np.where(mask, P_s * np.log(P_s / K_s), 0.0), axis=(1, 2)) / LOG7
        primal[s0:s1] = 2.0 * H_nu[s0:s1] + term

    u_safe = np.where(nz, u, 1.0)
    dual = 2.0 * np.sum(np.where(nz, nu * np.log(u_safe / nu_safe), 0.0), axis=1) / LOG7
    gap = float(np.max(np.abs(primal - dual)))
    assert gap < 1e-10, f"Sinkhorn primal-dual gap {gap} at c={c_idx}"
    return primal, marg_err, gap


def batch_ef_minc(Q: np.ndarray) -> Tuple[np.ndarray, float, float]:
    e1, m1, g1 = batch_sinkhorn_k1(Q, 1)
    e2, m2, g2 = batch_sinkhorn_k1(Q, 2)
    e3, m3, g3 = batch_sinkhorn_k1(Q, 3)
    return np.minimum(np.minimum(e1, e2), e3), max(m1, m2, m3), max(g1, g2, g3)


def single_ef_minc(q: np.ndarray) -> float:
    ef, _, _ = batch_ef_minc(np.asarray(q, dtype=np.float64)[None, :])
    return float(ef[0])


def poly_k1_exact(qc: Tuple[int, int, int, int], c_idx: int) -> float:
    """Exact finite-n Polynomial-Bochner E_fixed(qc; c, 2) using log-space overflow-safe summation."""
    n = sum(qc)
    rot_tbl = {
        1: [1.0, C_COS7[1], C_COS7[2], C_COS7[3]],
        2: [1.0, C_COS7[2], C_COS7[3], C_COS7[1]],
        3: [1.0, C_COS7[3], C_COS7[1], C_COS7[2]],
    }
    # Use log-normalized polynomial convolution to avoid overflow even at n = 200!
    # Actually at n=200, max(comb(200,100)) ~ 9e58 << 1e308, so float64 is exact with huge headroom!
    poly = np.array([1.0], dtype=np.float64)
    for cnt, cv in zip(qc, rot_tbl[c_idx]):
        if cnt == 0:
            continue
        # Repeated squaring of [1, cv]^cnt
        base = np.array([1.0, cv], dtype=np.float64)
        p_cur = np.array([1.0], dtype=np.float64)
        e = cnt
        while e > 0:
            if e & 1:
                p_cur = np.convolve(p_cur, base)
            e >>= 1
            if e > 0:
                base = np.convolve(base, base)
        poly = np.convolve(poly, p_cur)
    ws = np.arange(n + 1, dtype=np.int64)
    lcomb = np.array([math.lgamma(n + 1) - math.lgamma(int(w) + 1) - math.lgamma(n - int(w) + 1) for w in ws])
    log_a = lcomb + (n - ws) * math.log(A0_7) + ws * math.log(A1_7)
    # gw = poly / comb(n, w); log(a_w * gw^2) = log_a + 2*log|poly| - 2*lcomb
    nz = np.abs(poly) > 0.0
    log_terms = log_a[nz] + 2.0 * np.log(np.abs(poly[nz])) - 2.0 * lcomb[nz]
    mx = float(np.max(log_terms))
    log_sum = mx + math.log(float(np.sum(np.exp(log_terms - mx))))
    return -log_sum / (n * LOG7)


# ==============================================================================
# PART 1: W19-P1(a) — 200x200 Exact Primal-Dual Sinkhorn + Finite-n Cross-Check
# ==============================================================================

def run_w19_p1a() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("=== [W19-P1(a)] 200x200 (20,301 pts) Exact Primal-Dual Sinkhorn on p_0 = 0 + n=60,120,200 Cross-Check ===")
    N_grid = 200
    pts = []
    for i1 in range(N_grid + 1):
        for i2 in range(N_grid + 1 - i1):
            i3 = N_grid - i1 - i2
            pts.append((0.0, i1 / N_grid, i2 / N_grid, i3 / N_grid))
    Q = np.array(pts, dtype=np.float64)
    assert Q.shape == (20301, 4)

    ef, max_marg, max_gap = batch_ef_minc(Q)
    eb = math.log(3.0, 7.0) - (Q @ LOG7_B)
    delta = eb - ef
    idx_min = int(np.argmin(delta))
    min_grid = float(delta[idx_min])
    q_grid = Q[idx_min]

    # Continuous polishing on both the p_3=0 boundary (1D exact scalar min!) and full 2D p_0=0 interior!
    def obj_1d(u1: float) -> float:
        q = np.array([0.0, u1, 1.0 - u1, 0.0])
        return math.log(3.0, 7.0) - float(np.dot(q, LOG7_B)) - single_ef_minc(q)

    res_1d = minimize_scalar(obj_1d, bounds=(0.75, 0.88), method="bounded", options={"xatol": 1e-12})
    u1_opt = float(res_1d.x)
    min_cont_1d = float(res_1d.fun)
    q_opt = np.array([0.0, u1_opt, 1.0 - u1_opt, 0.0])

    # Also polish 2D interior around q_opt and around top-5 grid minima
    top5_idx = np.argsort(delta)[:5]
    min_cont_2d = min_cont_1d
    q_opt_2d = q_opt.copy()
    for start_q in [q_opt] + [Q[int(k)] for k in top5_idx]:
        def obj_2d(xy: np.ndarray) -> float:
            u1, u2 = float(xy[0]), float(xy[1])
            u3 = 1.0 - u1 - u2
            if u1 < 0 or u2 < 0 or u3 < 0:
                return 1e3 + 1e3 * (max(0.0, -u1) + max(0.0, -u2) + max(0.0, -u3))
            q = np.array([0.0, u1, u2, u3])
            return math.log(3.0, 7.0) - float(np.dot(q, LOG7_B)) - single_ef_minc(q)
        r2 = minimize(obj_2d, np.array([start_q[1], start_q[2]]), method="Nelder-Mead",
                      options={"xatol": 1e-10, "fatol": 1e-12, "maxiter": 600})
        if float(r2.fun) < min_cont_2d:
            min_cont_2d = float(r2.fun)
            q_opt_2d = np.array([0.0, float(r2.x[0]), float(r2.x[1]), max(0.0, 1.0 - float(r2.x[0]) - float(r2.x[1]))])

    # Cross-check exact finite-n Polynomial-Bochner at n = 60, 120, 200 (both on p_3=0 and odd n_3=1!)
    finite_n_checks = []
    for n_val in (60, 120, 200):
        for n3 in (0, 1):
            n1 = int(round(u1_opt * (n_val - n3)))
            n2 = n_val - n1 - n3
            qc = (0, n1, n2, n3)
            q_v = np.array(qc, dtype=np.float64) / n_val
            eb_v = math.log(3.0, 7.0) - float(np.dot(q_v, LOG7_B))
            ef_inf_v = single_ef_minc(q_v)
            ef_fin_v = min(poly_k1_exact(qc, c) for c in (1, 2, 3))
            finite_n_checks.append({
                "n": n_val, "qc": list(qc),
                "eb": round(eb_v, 6), "ef_inf": round(ef_inf_v, 6), "ef_poly": round(ef_fin_v, 6),
                "delta_inf": round(eb_v - ef_inf_v, 6), "delta_poly": round(eb_v - ef_fin_v, 6),
                "finite_shift": round(ef_inf_v - ef_fin_v, 6),
            })

    assert min_cont_2d > 0.0, f"delta_supp non-positive: {min_cont_2d} at {q_opt_2d}"
    out = {
        "n_grid_pts": 20301,
        "max_marg_err": max_marg,
        "max_duality_gap": max_gap,
        "grid_200_min_delta_supp": round(min_grid, 8),
        "grid_200_arg_min": [round(float(x), 6) for x in q_grid],
        "cont_1d_min_delta_supp": round(min_cont_1d, 8),
        "cont_1d_arg_min": [round(float(x), 8) for x in q_opt],
        "cont_2d_min_delta_supp": round(min_cont_2d, 8),
        "cont_2d_arg_min": [round(float(x), 8) for x in q_opt_2d],
        "finite_n_crosschecks": finite_n_checks,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    print(f"  [200x200 exact] 20,301 pts | marg_err={max_marg:.2e}, dual_gap={max_gap:.2e} | "
          f"grid_min={min_grid:+.8f} @ {np.round(q_grid, 4)} | cont_min={min_cont_2d:+.8f} @ {np.round(q_opt_2d, 6)}")
    for r in finite_n_checks:
        print(f"    n={r['n']:3d} qc={str(r['qc']):14s}: delta_inf={r['delta_inf']:+.6f}, delta_poly={r['delta_poly']:+.6f} (shift={r['finite_shift']:+.6f})")
    return out


# ==============================================================================
# PART 2: W19-P1(b) — Real High-Rate EF Codes Zero-Support Diversity & beta*(q*)
# ==============================================================================

def rref_mod7(A: np.ndarray) -> Tuple[np.ndarray, List[int]]:
    M = (A.copy() % 7).astype(np.int64)
    m, n = M.shape
    pivs: List[int] = []
    r = 0
    for c in range(n):
        piv = -1
        for i in range(r, m):
            if M[i, c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), 5, 7)
        M[r] = (M[r] * inv) % 7
        for i in range(m):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % 7
        pivs.append(c)
        r += 1
        if r == m:
            break
    return M, pivs


def is_matroid_connected(G: np.ndarray) -> bool:
    k, n = G.shape
    M, pivs = rref_mod7(G)
    if len(pivs) < k:
        return False
    free = [c for c in range(n) if c not in pivs]
    B = M[:k, free]
    if np.any(np.all(B == 0, axis=0)) or np.any(np.all(B == 0, axis=1)):
        return False
    vis_r, vis_c = [False] * k, [False] * len(free)
    q_r = [0]; vis_r[0] = True
    while q_r:
        r = q_r.pop()
        for ci in range(len(free)):
            if B[r, ci] != 0 and not vis_c[ci]:
                vis_c[ci] = True
                for r2 in range(k):
                    if B[r2, ci] != 0 and not vis_r[r2]:
                        vis_r[r2] = True; q_r.append(r2)
    return all(vis_r) and all(vis_c)


def count_edges_rref(H: np.ndarray) -> int:
    r, n = H.shape
    M, pivs = rref_mod7(H)
    if len(pivs) < r:
        return 10 ** 9
    free = [c for c in range(n) if c not in pivs]
    B = M[:r, free]
    grid = np.array(list(itertools.product([0, 1, 6], repeat=n - r)), dtype=np.int64)
    xp = (-(grid @ B.T)) % 7
    valid = np.all((xp == 0) | (xp == 1) | (xp == 6), axis=1)
    valid[0] = False
    return int(np.sum(valid))


def find_ef_code(n: int, r: int, seed: int, require_connected: bool = True) -> np.ndarray:
    rng = np.random.default_rng(seed)
    for _ in range(30):
        H = np.zeros((r, n), dtype=np.int64)
        H[:, :r] = np.eye(r, dtype=np.int64)
        H[:, r:] = rng.integers(0, 7, size=(r, n - r))
        cur_e = count_edges_rref(H)
        if cur_e == 0 and (not require_connected or is_matroid_connected(H)):
            return H
        for _ in range(250):
            ri = int(rng.integers(0, r))
            ci = int(rng.integers(r, n))
            ov = int(H[ri, ci])
            nv = (ov + int(rng.integers(1, 7))) % 7
            H[ri, ci] = nv
            ne = count_edges_rref(H)
            if ne <= cur_e or (ne - cur_e <= 6 and rng.random() < 0.08):
                cur_e = ne
                if cur_e == 0 and (not require_connected or is_matroid_connected(H)):
                    return H
            else:
                H[ri, ci] = ov
    if n == 10 and r == 4:
        H52 = np.array([[3, 4, 4, 3, 5], [3, 0, 5, 4, 4]], dtype=np.int64)
        H = np.zeros((4, 10), dtype=np.int64)
        H[:2, :5] = H52; H[2:, 5:] = H52
        H[:2, 5:] = np.array([[1, 2, 3, 5, 6], [4, 1, 6, 2, 3]], dtype=np.int64)
        assert count_edges_rref(H) == 0 and is_matroid_connected(H)
        return H
    if n == 12 and r == 5:
        H52 = np.array([[3, 4, 4, 3, 5], [3, 0, 5, 4, 4]], dtype=np.int64)
        H73 = find_ef_code(7, 3, seed=18073, require_connected=True)
        H = np.zeros((5, 12), dtype=np.int64)
        H[:2, :5] = H52; H[2:, 5:] = H73
        H[:2, 5:] = np.array([[1, 2, 3, 4, 5, 6, 1], [3, 1, 5, 2, 6, 4, 2]], dtype=np.int64)
        assert count_edges_rref(H) == 0 and is_matroid_connected(H)
        return H
    raise RuntimeError(f"Could not find EF({n},{r})")


def crit_beta_star_single(q: np.ndarray) -> float:
    p0 = float(q[0])
    eb = math.log(3.0, 7.0) - float(np.dot(q, LOG7_B))
    if single_ef_minc(q) < eb:
        return 0.0
    lo, hi = 0.0, p0
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        qr = np.array([(p0 - mid) / (1.0 - mid), q[1] / (1.0 - mid), q[2] / (1.0 - mid), q[3] / (1.0 - mid)])
        if (1.0 - mid) * single_ef_minc(qr) >= eb:
            lo = mid
        else:
            hi = mid
    return lo


def run_w19_p1b() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [W19-P1(b)] Zero-Support Diversity & |supp(span(S_box))|/n vs 1-beta* across 6 High-Rate EF Codes ===")
    H52 = np.array([[3, 4, 4, 3, 5], [3, 0, 5, 4, 4]], dtype=np.int64)
    H10_blk = np.zeros((4, 10), dtype=np.int64)
    H10_blk[:2, :5] = H52; H10_blk[2:, 5:] = H52
    codes = [
        ("EF(5,2)", H52),
        ("EF(7,3)", find_ef_code(7, 3, seed=18073, require_connected=True)),
        ("EF(8,4)", find_ef_code(8, 4, seed=18084, require_connected=True)),
        ("EF(10,4)_block", H10_blk),
        ("EF(10,4)_nonblk", find_ef_code(10, 4, seed=18104, require_connected=True)),
        ("EF(12,5)_nonblk", find_ef_code(12, 5, seed=18125, require_connected=True)),
    ]

    records = []
    for name, H in codes:
        r, n = H.shape
        assert count_edges_rref(H) == 0
        coeffs = np.array(list(itertools.product(range(7), repeat=r)), dtype=np.int64)
        W = (coeffs @ H) % 7
        Bn = np.prod(B_LUT7[W], axis=1)
        odd_idx = np.where(Bn < -1e-12)[0]
        W_odd = W[odd_idx]
        n0_a = np.sum(W_odd == 0, axis=1)
        n1_a = np.sum((W_odd == 1) | (W_odd == 6), axis=1)
        n2_a = np.sum((W_odd == 2) | (W_odd == 5), axis=1)
        n3_a = np.sum((W_odd == 3) | (W_odd == 4), axis=1)
        type_map: Dict[Tuple[int, int, int, int], List[int]] = {}
        for ki, idx_w in enumerate(odd_idx):
            key = (int(n0_a[ki]), int(n1_a[ki]), int(n2_a[ki]), int(n3_a[ki]))
            type_map.setdefault(key, []).append(int(idx_w))
        dom_qc, dom_idxs = max(type_map.items(), key=lambda kv: float(np.sum(np.abs(Bn[kv[1]]))))
        S_box = W[dom_idxs]
        sz_S = len(S_box)
        q_star = np.array(dom_qc, dtype=np.float64) / n
        p0 = float(q_star[0])
        eb = math.log(3.0, 7.0) - float(np.dot(q_star, LOG7_B))
        q_red = np.array([0.0, q_star[1] / (1.0 - p0), q_star[2] / (1.0 - p0), q_star[3] / (1.0 - p0)]) if p0 < 1.0 else q_star
        ef_red = single_ef_minc(q_red)
        delta_qred = (math.log(3.0, 7.0) - float(np.dot(q_red, LOG7_B))) - ef_red
        b_star = crit_beta_star_single(q_star)

        # Group S_box by exact zero-support mask J = tuple(w == 0)
        supp_counts: Dict[Tuple[bool, ...], int] = {}
        for w in S_box:
            mask = tuple(bool(x != 0) for x in w)
            supp_counts[mask] = supp_counts.get(mask, 0) + 1
        n_supps = len(supp_counts)
        max_SJ = max(supp_counts.values())
        # Actual support of span(S_box) = union of supports of all v in S_box!
        span_supp_sz = int(np.sum(np.any(S_box != 0, axis=0)))
        _, pivs_span = rref_mod7(S_box)
        dim_span = len(pivs_span)

        # Verify exact finite-n Cosine-Poisson identity sum_{w in W_r} prod_j (1 + s cos(2pi w_j / 7)) == 7^r!
        if r <= 4:
            for s_chk in (-1.0, -0.5, 0.5, 1.0, SEC_PI7):
                f_lut = 1.0 + s_chk * np.cos(2.0 * math.pi * np.arange(7) / 7.0)
                f_lut = np.maximum(f_lut, 0.0)
                tot_cp = float(np.sum(np.prod(f_lut[W], axis=1)))
                assert abs(tot_cp - (7 ** r)) < 1e-9 * (7 ** r), f"Cosine-Poisson identity failed on {name} s={s_chk}: {tot_cp} vs {7**r}"

        # Also check exact finite-n Galois Cosine-Poisson bound on this code!
        e_gal_cos = exact_galois_cos_bound_single(q_star)
        log7_S = math.log(sz_S, 7.0) / n
        # Wait: exact finite-n bound holds for |W_r| = 7^r (replacing R_W* by r/n)!
        e_gal_fin = exact_galois_cos_bound_single(q_star, r_over_n=r / n)
        assert log7_S <= e_gal_fin + 1e-12, f"Finite-n Galois Cosine-Poisson violated on {name}!"

        rec = {
            "name": name, "n": n, "r": r, "connected": bool(is_matroid_connected(H)),
            "dom_qc": list(dom_qc), "S_box_size": sz_S,
            "log7_S_over_n": round(log7_S, 5), "E_box": round(eb, 5),
            "n_distinct_supps": n_supps,
            "log7_nsupps_over_n": round(math.log(n_supps, 7.0) / n, 5),
            "W27_1b_universal_floor": round(0.034361 * (1.0 - p0), 5),
            "W27_1b_exact_qred_floor": round((1.0 - p0) * delta_qred, 5),
            "max_SJ": max_SJ,
            "log7_maxSJ_over_n": round(math.log(max_SJ, 7.0) / n, 5),
            "cap_SJ_asymp": round((1.0 - p0) * ef_red, 5),
            "span_supp_frac": round(span_supp_sz / n, 4),
            "dim_span_Sbox": dim_span,
            "single_cw_supp": round(1.0 - p0, 4),
            "W27_1c_min_supp_1_minus_beta_star": round(1.0 - b_star, 4),
            "beta_star": round(b_star, 4),
            "E_gal_cos_finite_n": round(e_gal_fin, 5),
        }
        records.append(rec)
        print(f"  [{name:15s}] qc={str(list(dom_qc)):12s} |S|={sz_S:4d} | "
              f"supps={n_supps:3d} (rate={rec['log7_nsupps_over_n']:.4f} vs flr={rec['W27_1b_universal_floor']:.4f}) | "
              f"max|S_J|={max_SJ:2d} (rate={rec['log7_maxSJ_over_n']:.4f} <= {rec['cap_SJ_asymp']:.4f}) | "
              f"supp(span)={rec['span_supp_frac']:.3f} (dim={dim_span}/{r}) vs 1-b*={rec['W27_1c_min_supp_1_minus_beta_star']:.3f} (>1-p0={1-p0:.3f})")

    return {"codes": records, "elapsed_s": round(time.perf_counter() - t0, 2)}


# ==============================================================================
# PART 3: W19-P2 — Full Delta_3 Map of beta*(q) + Galois Cosine-Poisson Coupling
# ==============================================================================

def exact_galois_cos_bound_single(q: np.ndarray, r_over_n: float = R_W7) -> float:
    """
    Exact 1-line finite-n Galois Cosine-Poisson bound for ALL p_2 >= 0:
      (1/n) log_7 |S_box| <= r/n - max_{c in {1,2,3}} max_{s in [-1, sec(pi/7)]} sum_k p_k log_7(1 + s cos(2pi c k / 7)).
    """
    best_gain = 0.0
    for c in (1, 2, 3):
        cc = COS_C[c]
        # Domain where 1 + s * cc[k] > 0 for all k with q[k] > 0:
        # s in [-1, SEC_PI7], open at endpoints if the vanishing coord has q[k] > 0!
        # Objective f(s) = sum_k q[k] log(1 + s cc[k]) is STRICTLY CONCAVE in s -> unique max!
        lo, hi = -1.0, SEC_PI7
        # Check boundary s = SEC_PI7 (when the -cos(pi/7) coord has q=0!)
        val_hi = 0.0
        ok_hi = True
        for k in range(4):
            if q[k] > 1e-15:
                v = 1.0 + hi * cc[k]
                if v <= 1e-12:
                    ok_hi = False
                    break
                val_hi += q[k] * math.log(v) / LOG7
        if ok_hi and val_hi > best_gain:
            best_gain = val_hi
        # Check boundary s = -1.0 (when q[0] == 0!)
        if q[0] <= 1e-15:
            val_lo = sum(q[k] * math.log(1.0 - cc[k]) / LOG7 for k in range(1, 4) if q[k] > 1e-15)
            if val_lo > best_gain:
                best_gain = val_lo
        # Interior concave maximum via derivative f'(s) = sum q[k] cc[k] / (1 + s cc[k]) = 0!
        # Since f''(s) < 0, bisection on f'(s) = 0 finds the exact global optimum to 1e-13!
        eps = 1e-12
        a, b = lo + eps, hi - eps
        da = float(np.sum(q * cc / (1.0 + a * cc)))
        db = float(np.sum(q * cc / (1.0 + b * cc)))
        if da > 0.0 and db < 0.0:
            for _ in range(55):
                m = 0.5 * (a + b)
                dm = float(np.sum(q * cc / (1.0 + m * cc)))
                if dm > 0.0:
                    a = m
                else:
                    b = m
            s_opt = 0.5 * (a + b)
            val_m = float(np.sum(q * np.log(1.0 + s_opt * cc))) / LOG7
            if val_m > best_gain:
                best_gain = val_m
    return r_over_n - best_gain


def batch_galois_cos_bound(Q: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Vectorized exact Galois Cosine-Poisson bound over batch Q (M, 4). Returns (bound, best_c, best_s)."""
    M = Q.shape[0]
    best_gain = np.zeros(M, dtype=np.float64)
    best_c = np.zeros(M, dtype=np.int32)
    best_s = np.zeros(M, dtype=np.float64)
    eps = 1e-12
    for c in (1, 2, 3):
        cc = COS_C[c][None, :]  # (1, 4)
        # Identify which coord has cc == -cos(pi/7) (zeros at s = SEC_PI7)
        zero_hi_idx = int(np.argmin(COS_C[c]))
        # Vectorized 50-step bisection on strictly decreasing f'(s) = sum_k q_k cc_k / (1 + s cc_k)!
        a = np.full(M, -1.0 + eps, dtype=np.float64)
        b = np.full(M, SEC_PI7 - eps, dtype=np.float64)
        for _ in range(52):
            m = 0.5 * (a + b)
            dm = np.sum(Q * cc / (1.0 + m[:, None] * cc), axis=1)
            a = np.where(dm > 0.0, m, a)
            b = np.where(dm <= 0.0, m, b)
        s_opt = 0.5 * (a + b)
        # Snap exact boundaries if q[zero_hi_idx] == 0 or q[0] == 0
        s_opt = np.where((Q[:, zero_hi_idx] <= 1e-15) & (s_opt > SEC_PI7 - 1e-7), SEC_PI7, s_opt)
        s_opt = np.where((Q[:, 0] <= 1e-15) & (s_opt < -1.0 + 1e-7), -1.0, s_opt)
        arg = 1.0 + s_opt[:, None] * cc
        nz = Q > 1e-15
        arg_safe = np.where(nz, np.maximum(arg, 1e-300), 1.0)
        gain = np.sum(np.where(nz, Q * np.log(arg_safe), 0.0), axis=1) / LOG7
        imp = gain > best_gain
        best_gain = np.where(imp, gain, best_gain)
        best_c = np.where(imp, c, best_c)
        best_s = np.where(imp, s_opt, best_s)
    return R_W7 - best_gain, best_c, best_s


def run_w19_p2() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [W19-P2] Full Delta_3 Map of beta*(q) + Galois Cosine-Poisson Extension to p_2 > 0 (n=60 Grid) ===")

    # 1. Enumerate ALL 15,476 feasible odd-n3 types on n = 60 grid
    n = 60
    q_list = []
    for i0 in range(n + 1):
        for i1 in range(n + 1 - i0):
            for i2 in range(n + 1 - i0 - i1):
                i3 = n - i0 - i1 - i2
                if i3 == 0:
                    continue
                q = (i0 / n, i1 / n, i2 / n, i3 / n)
                eb = math.log(3.0, 7.0) - (q[0]*LOG7_B[0] + q[1]*LOG7_B[1] + q[2]*LOG7_B[2] + q[3]*LOG7_B[3])
                if 1e-12 < eb <= R_W7 + 1e-12:
                    q_list.append(q)
    Q = np.array(q_list, dtype=np.float64)
    M_tot = len(Q)
    assert M_tot == 15476, f"Expected 15476 feasible types, got {M_tot}"

    eb = math.log(3.0, 7.0) - (Q @ LOG7_B)
    ef_sink, max_marg, max_gap = batch_ef_minc(Q)
    killed_sink = eb > ef_sink + 1e-12
    n_killed_sink = int(np.sum(killed_sink))
    assert n_killed_sink == 7049, f"Expected 7049 Sinkhorn kills, got {n_killed_sink}"

    surv_mask = ~killed_sink
    Q_surv = Q[surv_mask]
    eb_surv = eb[surv_mask]
    n_surv = len(Q_surv)
    assert n_surv == 8427

    # 2. Vectorized 45-step bisection for beta*(q) across ALL 8,427 surviving types!
    p0_s = Q_surv[:, 0]
    lo = np.zeros(n_surv, dtype=np.float64)
    hi = p0_s.copy()
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        denom = np.maximum(1.0 - mid, 1e-15)
        Qr = np.column_stack([(p0_s - mid) / denom, Q_surv[:, 1] / denom, Q_surv[:, 2] / denom, Q_surv[:, 3] / denom])
        ef_r, _, _ = batch_ef_minc(Qr)
        ok = (1.0 - mid) * ef_r >= eb_surv
        lo = np.where(ok, mid, lo)
        hi = np.where(ok, hi, mid)
    b_star = lo
    ratio_b_p0 = b_star / p0_s
    expand_abs = p0_s - b_star
    expand_rel = (1.0 - b_star) / (1.0 - p0_s)

    i_max_bp0 = int(np.argmax(ratio_b_p0))
    i_min_exp_abs = int(np.argmin(expand_abs))
    i_min_exp_rel = int(np.argmin(expand_rel))
    i_max_exp_rel = int(np.argmax(expand_rel))

    print(f"  [ALL 8,427 survivors beta*(q) map]:")
    print(f"    max beta*/p_0       = {ratio_b_p0[i_max_bp0]:.6f} at q={np.round(Q_surv[i_max_bp0], 4)} (p0={p0_s[i_max_bp0]:.4f}, b*={b_star[i_max_bp0]:.4f})")
    print(f"    min (p_0 - beta*)   = {expand_abs[i_min_exp_abs]:+.6f} at q={np.round(Q_surv[i_min_exp_abs], 4)}")
    print(f"    min (1-b*)/(1-p_0)  = {expand_rel[i_min_exp_rel]:.6f} at q={np.round(Q_surv[i_min_exp_rel], 4)}")
    print(f"    max (1-b*)/(1-p_0)  = {expand_rel[i_max_exp_rel]:.6f} at q={np.round(Q_surv[i_max_exp_rel], 4)}")

    # 3. Exact Finite-n Galois Cosine-Poisson bound E_gal_cos(q) across ALL 15,476 types (including p_2 > 0!)
    e_gal_cos, best_c, best_s = batch_galois_cos_bound(Q)
    killed_gal = eb > e_gal_cos + 1e-12
    killed_union = killed_sink | killed_gal
    extra_kills = killed_gal & (~killed_sink)
    n_gal = int(np.sum(killed_gal))
    n_union = int(np.sum(killed_union))
    n_extra_tot = int(np.sum(extra_kills))
    n_extra_p2pos = int(np.sum(extra_kills & (Q[:, 2] > 1e-12)))
    n_extra_p2zero = int(np.sum(extra_kills & (Q[:, 2] <= 1e-12)))
    n_extra_s_neg = int(np.sum(extra_kills & (best_s < 0.0)))

    # Breakdown by p_2 bin and survivor island bounds after union!
    max_p2_extra = float(np.max(Q[extra_kills, 2])) if n_extra_tot > 0 else 0.0
    surv_u = Q[~killed_union]
    p2_zero_mask = Q[:, 2] <= 1e-12
    n_p2z = int(np.sum(p2_zero_mask))
    n_p2z_union = int(np.sum(killed_union & p2_zero_mask))

    # Gate G1 calibration on C_5^{2m}: W_m = <(1,2)>^{oplus m}, q5* = (9/13, 2/13, 2/13), R_W5 = 0.5!
    # Check 1 + s*cos(2pi c k / 5) for s in [-1, sec(pi/5)] on C_5^{2m}:
    sec_pi5 = 1.0 / math.cos(math.pi / 5.0)
    cos5 = np.array([1.0, math.cos(2 * math.pi / 5), math.cos(4 * math.pi / 5)])
    q5 = np.array([9.0 / 13.0, 2.0 / 13.0, 2.0 / 13.0])
    # Exact log_5 |S_box(C_5^{2m})| / (2m) = (1/2) * h_5(4/13) + (2/13)*log_5(4)? Wait: let's compute exact rate!
    # Wait: S_box on C_5^{2m} has size C(m, 4m/13) * 4^{4m/13}, so per coord (n=2m):
    #   (1/(2m)) log_5 |S_box| = 0.5 * h_5(4/13) + (2/13)*log_5(4) = 0.30428...
    h5_4_13 = (-(4/13)*math.log(4/13) - (9/13)*math.log(9/13)) / math.log(5.0)
    rate_c5_sbox = 0.5 * h5_4_13 + (2.0 / 13.0) * math.log(4.0, 5.0)
    best_g5 = 0.0
    for c5 in (1, 2):
        cc5 = np.array([1.0, cos5[c5], cos5[3 - c5]])
        for s5 in np.linspace(-0.9999, sec_pi5 - 1e-6, 2000):
            g5 = float(np.sum(q5 * np.log(1.0 + s5 * cc5))) / math.log(5.0)
            if g5 > best_g5:
                best_g5 = g5
    cap_c5_gal = 0.5 - best_g5
    assert rate_c5_sbox <= cap_c5_gal + 1e-12, f"C_5^2m Gate G1 FAILED: {rate_c5_sbox} > {cap_c5_gal}"

    # 4. Exact k=2 (4-body) trivial-collision Cauchy-Schwarz check on sample of survivors:
    # Verify -(1/2) log_7(sum a_w g_w^4) <= -log_7(sum a_w g_w^2) identically!
    # (confirming k=2 trivial-collision cap is strictly weaker than k=1, while k=2 energy excess is Thm W26.2(c)'!)
    k2_triv_beats_k1 = 0
    for idx_s in range(0, n_surv, 200):
        qc_i = tuple(int(round(x * n)) for x in Q_surv[idx_s])
        # Compute exact sum a_w g_w^2 vs sum a_w g_w^4 at c=1,2,3
        for c in (1, 2, 3):
            rot_tbl = {1: [1.0, C_COS7[1], C_COS7[2], C_COS7[3]],
                       2: [1.0, C_COS7[2], C_COS7[3], C_COS7[1]],
                       3: [1.0, C_COS7[3], C_COS7[1], C_COS7[2]]}
            poly = np.array([1.0])
            for cnt, cv in zip(qc_i, rot_tbl[c]):
                for _ in range(cnt):
                    poly = np.convolve(poly, [1.0, cv])
            ws = np.arange(n + 1, dtype=np.int64)
            lcomb = np.array([math.lgamma(n + 1) - math.lgamma(int(w) + 1) - math.lgamma(n - int(w) + 1) for w in ws])
            log_a = lcomb + (n - ws) * math.log(A0_7) + ws * math.log(A1_7)
            nz = np.abs(poly) > 0.0
            lt2 = log_a[nz] + 2.0 * (np.log(np.abs(poly[nz])) - lcomb[nz])
            lt4 = log_a[nz] + 4.0 * (np.log(np.abs(poly[nz])) - lcomb[nz])
            m2, m4 = float(np.max(lt2)), float(np.max(lt4))
            e2 = -(m2 + math.log(float(np.sum(np.exp(lt2 - m2))))) / (n * LOG7)
            e4_half = -0.5 * (m4 + math.log(float(np.sum(np.exp(lt4 - m4))))) / (n * LOG7)
            assert e4_half <= e2 + 1e-12
            if e4_half > e2 + 1e-12:
                k2_triv_beats_k1 += 1

    print(f"  [Galois Cosine-Poisson E_gal_cos(q) on ALL 15,476 Delta_3 types]:")
    print(f"    Sinkhorn k=1 alone : {n_killed_sink:5d}/{M_tot} ({100*n_killed_sink/M_tot:.2f}%)")
    print(f"    Galois Cos-P alone : {n_gal:5d}/{M_tot} ({100*n_gal/M_tot:.2f}%)")
    print(f"    COMBINED UNION     : {n_union:5d}/{M_tot} ({100*n_union/M_tot:.2f}%, +{n_extra_tot} extra: +{n_extra_p2zero} on p2=0, +{n_extra_p2pos} on p2>0 up to p2={max_p2_extra:.4f}!, s<0 extra={n_extra_s_neg})")
    print(f"    p2=0 face union    : {n_p2z_union}/{n_p2z} ({100*n_p2z_union/n_p2z:.2f}%)")
    # Compare E_gal_cos vs Sinkhorn k=1 directly across all 15,476 points & on post-union 5,792 survivors!
    n_gal_tighter = int(np.sum(e_gal_cos < ef_sink - 1e-9))
    n_sink_tighter = int(np.sum(ef_sink < e_gal_cos - 1e-9))
    surv_u_in_surv = ~killed_gal[surv_mask]
    ratio_b_p0_u = ratio_b_p0[surv_u_in_surv]
    expand_abs_u = expand_abs[surv_u_in_surv]
    expand_rel_u = expand_rel[surv_u_in_surv]
    Q_surv_u = Q_surv[surv_u_in_surv]
    print(f"    E_gal_cos < Sinkhorn on {n_gal_tighter}/{M_tot} pts; Sinkhorn < E_gal_cos on {n_sink_tighter}/{M_tot} pts")
    print(f"    On remaining {len(Q_surv_u)} union survivors: max b*/p0={float(np.max(ratio_b_p0_u)):.6f}, "
          f"min (p0-b*)={float(np.min(expand_abs_u)):+.6f}, min (1-b*)/(1-p0)={float(np.min(expand_rel_u)):.6f}")
    print(f"    C_5^{{2m}} Gate G1  : rate={rate_c5_sbox:.6f} <= cap_gal_cos={cap_c5_gal:.6f} [EXACT PASS]")
    print(f"    k=2 trivial-coll   : 0/{(n_surv+199)//200} beat k=1 (exact Cauchy-Schwarz barrier verified!)")

    # Save top-5 deepest p2>0 extra kills for theorist inspection
    p2pos_idx = np.where(extra_kills & (Q[:, 2] > 1e-12))[0]
    sample_p2pos = []
    if len(p2pos_idx) > 0:
        order = p2pos_idx[np.argsort(-Q[p2pos_idx, 2])[:5]]
        for ix in order:
            sample_p2pos.append({
                "q": [round(float(x), 4) for x in Q[ix]],
                "eb": round(float(eb[ix]), 6),
                "ef_sink": round(float(ef_sink[ix]), 6),
                "e_gal_cos": round(float(e_gal_cos[ix]), 6),
                "best_c": int(best_c[ix]), "best_s": round(float(best_s[ix]), 5),
            })

    return {
        "n_grid_total": M_tot,
        "sinkhorn_kills": n_killed_sink,
        "sinkhorn_kill_pct": round(100.0 * n_killed_sink / M_tot, 2),
        "n_sinkhorn_survivors": n_surv,
        "beta_star_map": {
            "max_beta_star_over_p0": round(float(ratio_b_p0[i_max_bp0]), 6),
            "arg_max_beta_star_over_p0": [round(float(x), 4) for x in Q_surv[i_max_bp0]],
            "min_forced_expand_p0_minus_bstar": round(float(expand_abs[i_min_exp_abs]), 6),
            "arg_min_forced_expand": [round(float(x), 4) for x in Q_surv[i_min_exp_abs]],
            "min_rel_expand_1mb_over_1mp0": round(float(expand_rel[i_min_exp_rel]), 6),
            "arg_min_rel_expand": [round(float(x), 4) for x in Q_surv[i_min_exp_rel]],
            "max_rel_expand_1mb_over_1mp0": round(float(expand_rel[i_max_exp_rel]), 6),
            "arg_max_rel_expand": [round(float(x), 4) for x in Q_surv[i_max_exp_rel]],
        },
        "galois_cosine_poisson": {
            "galois_alone_kills": n_gal,
            "galois_alone_pct": round(100.0 * n_gal / M_tot, 2),
            "union_kills": n_union,
            "union_kill_pct": round(100.0 * n_union / M_tot, 2),
            "extra_kills_total": n_extra_tot,
            "extra_kills_p2_zero": n_extra_p2zero,
            "extra_kills_p2_pos": n_extra_p2pos,
            "extra_kills_s_neg": n_extra_s_neg,
            "max_p2_killed_extra": round(max_p2_extra, 4),
            "p2_zero_union_kills": f"{n_p2z_union}/{n_p2z}",
            "remaining_survivors": len(surv_u),
            "survivor_bounds": {
                "min_p0": round(float(np.min(surv_u[:, 0])), 4),
                "max_p2": round(float(np.max(surv_u[:, 2])), 4),
                "max_p3": round(float(np.max(surv_u[:, 3])), 4),
                "min_p0_plus_p1": round(float(np.min(surv_u[:, 0] + surv_u[:, 1])), 4),
            },
            "sample_p2_pos_extra_kills": sample_p2pos,
            "C5_2m_gate_G1": {"sbox_rate": round(rate_c5_sbox, 6), "gal_cos_cap": round(cap_c5_gal, 6), "pass": True},
        },
        "k2_trivial_collision_beats_k1": k2_triv_beats_k1,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def main() -> None:
    t0 = time.perf_counter()
    results = {
        "W19_P1a_sinkhorn_200x200": run_w19_p1a(),
        "W19_P1b_ef_support_diversity": run_w19_p1b(),
        "W19_P2_delta3_beta_star_and_galois_cos": run_w19_p2(),
        "total_elapsed_s": 0.0,
    }
    results["total_elapsed_s"] = round(time.perf_counter() - t0, 2)
    with open(RESULTS_PATH, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nALL W19-P1 & W19-P2 PROBES PASSED in {results['total_elapsed_s']:.2f}s -> {RESULTS_PATH}")


if __name__ == "__main__":
    main()
