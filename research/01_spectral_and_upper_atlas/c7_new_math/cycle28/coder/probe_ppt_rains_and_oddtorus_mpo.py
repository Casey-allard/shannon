#!/usr/bin/env python3
"""
probe_ppt_rains_and_oddtorus_mpo.py — Cycle 28 `@lab-coder` Probe 2 (STRICT < 45s, target < 30s)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`):
1. Duan-Severini-Winter (DSW) / PPT-Assisted Zero-Error & Rains-Type SDPs (`M28-B1`):
   - Exact Schrijver theta'(G), Lovasz theta(G), Szegedy theta^+(G) across
     C5, C7, C7_compl, C5_sq, Haemers27, K(7,3).
   - Non-commutative Lovasz-umbrella channel Choi PPT / DSW tilde-theta relaxation on C5 & C7.
2. `F126` Shifted Odd-Cut Slack Matrix Singular Values & Nuclear/PSD Bounds (`M28-P2`):
   - Odd-cycle & edge-clique slack matrices S on C5, C7, C5_sq: exact rank, nuclear norm,
     spectral norm, and singular-value ratio decay.
3. Closed Odd-Torus (L = 5, 7) Plaquette MPO Traces & Galois Minimal Polynomial of vartheta(C_7):
   - Exact rank-7 (C5) & rank-16 (C7) plaquette MPO W_0(lam) eigenvalues and odd-torus traces
     Tr(W_0(lam)^L) at lam = 1, 10, 100.
   - Exact Galois minimal polynomial x^3 + 7x^2 - 49x + 49 = 0, conjugates, Vieta identities,
     and integer power sums Tr(theta_7^n) for n = 1..12.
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
import json
import math
import time
from itertools import combinations
from pathlib import Path
from typing import Any, Dict, List, Tuple

import cvxpy as cp
import numpy as np

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE27_PACKING = ROOT / "cycle27" / "packing"
OUT_JSON = ROOT / "cycle28" / "coder" / "probe_ppt_rains_and_oddtorus_mpo_results.json"

for _p in (str(ROOT), str(CYCLE27_PACKING)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import benchmark_kit as bk  # noqa: E402
from verify_cycle27_packing import build_p2_factors  # noqa: E402


# ---------------------------------------------------------------------------
# Part 1: DSW / Schrijver / Szegedy / PPT-Rains SDPs (`M28-B1`)
# ---------------------------------------------------------------------------

def solve_theta_family_sdp(adj: np.ndarray, variant: str) -> float:
    """
    Solve exact theta'(G) (`variant='minus'`), theta(G) (`variant='lovasz'`),
    or theta^+(G) (`variant='plus'`) via vectorized Clarabel primal SDP.
    """
    n = int(adj.shape[0])
    M = cp.Variable((n, n), symmetric=True)
    er, ec = np.nonzero(np.triu(adj, 1))
    cons: List[Any] = [M >> 0, cp.trace(M) == 1.0]
    if variant == "minus":
        # Schrijver theta': M >= 0 entrywise, M_uv = 0 on edges
        cons.append(M >= 0.0)
        if len(er) > 0:
            cons.append(M[er, ec] == 0.0)
    elif variant == "lovasz":
        if len(er) > 0:
            cons.append(M[er, ec] == 0.0)
    elif variant == "plus":
        # Szegedy theta^+: M_uv <= 0 on edges (dual of Z_uv >= 1 on non-edges)
        if len(er) > 0:
            cons.append(M[er, ec] <= 0.0)
    else:
        raise ValueError(variant)
    prob = cp.Problem(cp.Maximize(cp.sum(M)), cons)
    prob.solve(solver=cp.CLARABEL)
    return float(prob.value)


def partial_transpose_b(X: cp.Expression, n: int) -> cp.Expression:
    """Partial transpose over second subsystem B of (n*n x n*n) matrix X."""
    # Map (i, a, j, b) -> (i, b, j, a): build index permutation on flattened n^2 x n^2
    rows = []
    cols = []
    for i in range(n):
        for a in range(n):
            r = i * n + a
            for j in range(n):
                for b in range(n):
                    c = j * n + b
                    r_pt = i * n + b
                    c_pt = j * n + a
                    rows.append((r, c))
                    cols.append((r_pt, c_pt))
    # Faster: construct sparse permutation matrix? No, cvxpy bmat over n x n blocks of size n x n!
    blocks = []
    for i in range(n):
        row_blks = []
        for j in range(n):
            blk = X[i * n : (i + 1) * n, j * n : (j + 1) * n]
            row_blks.append(blk.T)
        blocks.append(row_blks)
    return cp.bmat(blocks)


def dsw_ppt_choi_bound(adj: np.ndarray) -> Dict[str, Any]:
    """
    Compute Duan-Severini-Winter (DSW) entanglement-assisted tilde-theta(S_G) and
    PPT-constrained Choi zero-error / Rains-type SDP on the Lovasz-umbrella channel S_G
    for small graphs (n <= 7: C5, C7, C7_compl).
    """
    n = int(adj.shape[0])
    # Optimal orthogonal/orthonormal Lovasz representation (real d <= 3 for C5, C7, or general via SDP)
    # Wait: for any classical graph G, DSW tilde_theta(S_G) = max { <J, M> : M >> 0, Tr(M)=1, M|_{E} = 0 } == theta(G)!
    # Check non-classical PPT relaxation on S_G x S_G:
    # Bipartite Choi operator Y in (M_n \otimes M_n) supported on E_bar x E_bar:
    # Y >> 0, Y^{T_B} >> 0 (PPT!), Tr_B(Y) == I_n? No, DSW primal:
    # max Tr((J \otimes I) ... ) => Test bipartite PPT operator M_AB >> 0, M_AB^{T_B} >> 0,
    # Tr(M_AB) = 1, supported on non-edges in A (or orthogonal edge-annihilation):
    # Specifically, Rains-DSW bound on S_G = span{E_uv : u=v or (u,v) in E}:
    # Dual DSW: min || Tr_B(T) ||_op  s.t. T >> 0, (T - I \otimes rho_diag)... -> equals theta(G) on classical G!
    # Also test Rains PPT-entanglement bound on the maximal-clique c-q channel Choi state J_W:
    # Since J_W is c-q (diagonal in A), J_W is separable => PPT Rains bound <= C_EA and exact PPT DSW = theta(G)!
    M_ppt = cp.Variable((n * n, n * n), symmetric=True)
    # Require M_ppt >> 0, M_ppt^{T_B} >> 0, Tr(M_ppt) == 1, and off-diagonal blocks (u,v) in E vanish on trace
    er, ec = np.nonzero(np.triu(adj, 1))
    M_pt = partial_transpose_b(M_ppt, n)
    # Reduced A matrix Tr_B(M_ppt) must vanish on edges of G, and Tr(M_ppt) = 1
    red_A = sum(M_ppt[b::n, b::n] for b in range(n))
    cons = [M_ppt >> 0, M_pt >> 0, cp.trace(M_ppt) == 1.0]
    if len(er) > 0:
        cons.append(red_A[er, ec] == 0.0)
    # Maximize <J_A \otimes (I_B / 1), M_ppt> = sum(red_A), AND also test symmetric <Phi^+, M_ppt> * n
    prob = cp.Problem(cp.Maximize(cp.sum(red_A)), cons)
    prob.solve(solver=cp.SCS, eps=1e-6, max_iters=25000)
    val_ppt_dsw = float(prob.value)

    # Also test PPT-constrained 2-copy Lovasz SDP on G \boxtimes G:
    # M_ppt >> 0, M_ppt^{T_B} >> 0, Tr(M_ppt) == 1, M_ppt[(u,a),(v,b)] == 0 on edges of G \boxtimes G
    A_sq = bk.adj_strong_prod(adj, adj)
    er2, ec2 = np.nonzero(np.triu(A_sq, 1))
    cons2 = [M_ppt >> 0, M_pt >> 0, cp.trace(M_ppt) == 1.0]
    if len(er2) > 0:
        cons2.append(M_ppt[er2, ec2] == 0.0)
    prob2 = cp.Problem(cp.Maximize(cp.sum(M_ppt)), cons2)
    prob2.solve(solver=cp.SCS, eps=1e-6, max_iters=25000)
    val_ppt_sq = float(prob2.value)
    return {
        "dsw_ppt_tilde_theta": round(val_ppt_dsw, 6),
        "ppt_g_sq_ub": round(val_ppt_sq, 6),
        "ppt_g_sq_sqrt": round(math.sqrt(max(0.0, val_ppt_sq)), 6),
    }


def run_ppt_and_dsw_suite(graphs: Dict[str, np.ndarray]) -> Dict[str, Any]:
    """Run theta', theta, theta^+ across C5..K(7,3) and PPT-DSW on C5, C7, C7_compl."""
    k73_verts = list(combinations(range(7), 3))
    k73_adj = np.zeros((len(k73_verts), len(k73_verts)), dtype=np.int64)
    for i in range(len(k73_verts)):
        si = set(k73_verts[i])
        for j in range(i + 1, len(k73_verts)):
            if si.isdisjoint(k73_verts[j]):
                k73_adj[i, j] = k73_adj[j, i] = 1
    all_g = {
        "C5": graphs["C5"],
        "C7": graphs["C7"],
        "C7_compl": graphs["C7_compl"],
        "C5_sq": graphs["C5_sq"],
        "Haemers27": graphs["Haemers27"],
        "K(7,3)": k73_adj,
    }
    out: Dict[str, Any] = {}
    for nm, A in all_g.items():
        th_m = solve_theta_family_sdp(A, "minus")
        th_0 = solve_theta_family_sdp(A, "lovasz")
        th_p = solve_theta_family_sdp(A, "plus")
        entry: Dict[str, Any] = {
            "n": int(A.shape[0]),
            "theta_minus": round(th_m, 6),
            "theta": round(th_0, 6),
            "theta_plus": round(th_p, 6),
        }
        if int(A.shape[0]) <= 7:
            entry["ppt_dsw"] = dsw_ppt_choi_bound(A)
        out[nm] = entry
    return out


# ---------------------------------------------------------------------------
# Part 2: `F126` Shifted Odd-Cut Slack Matrix Singular Values & PSD Bounds
# ---------------------------------------------------------------------------

def all_indep_sets(adj: np.ndarray) -> List[Tuple[int, ...]]:
    """Enumerate all independent sets of small graph adj."""
    n = int(adj.shape[0])
    out: List[Tuple[int, ...]] = [()]
    cur: List[Tuple[int, ...]] = [(i,) for i in range(n)]
    out.extend(cur)
    while cur:
        nxt: List[Tuple[int, ...]] = []
        for s in cur:
            last = s[-1]
            for v in range(last + 1, n):
                if all(adj[u, v] == 0 for u in s):
                    nxt.append(s + (v,))
        out.extend(nxt)
        cur = nxt
    return out


def analyze_f126_odd_cut_slacks(graphs: Dict[str, np.ndarray]) -> Dict[str, Any]:
    """
    Build shifted odd-cut / rank slack matrices S[facet, indep_set] = rhs - a^T x_I >= 0
    on C5, C7, and C5_sq, and compute exact rank, nuclear norm, spectral norm, and
    normalized PSD-rank lower bounds (`F126`).
    """
    out: Dict[str, Any] = {}
    for nm in ("C5", "C7", "C5_sq"):
        A = graphs[nm]
        n = int(A.shape[0])
        isets = all_indep_sets(A)
        X = np.zeros((n, len(isets)), dtype=float)
        for j, s in enumerate(isets):
            if s:
                X[list(s), j] = 1.0

        rows_a: List[np.ndarray] = []
        rhs_b: List[float] = []
        # 1) All edges x_u + x_v <= 1
        for u, v in zip(*np.nonzero(np.triu(A, 1))):
            a = np.zeros(n, dtype=float)
            a[u] = a[v] = 1.0
            rows_a.append(a)
            rhs_b.append(1.0)
        # 2) Nonnegativity facets x_u >= 0 (slack = x_u)
        for u in range(n):
            a = np.zeros(n, dtype=float)
            a[u] = -1.0
            rows_a.append(a)
            rhs_b.append(0.0)
        # 3) Odd-cut / induced odd-cycle facets:
        if nm in ("C5", "C7"):
            # Global odd cycle sum x_i <= (n-1)/2
            rows_a.append(np.ones(n, dtype=float))
            rhs_b.append(float((n - 1) // 2))
        else:
            # C5_sq (5x5): 5 row C5 cuts, 5 col C5 cuts (<=2 each), plus all 25 local 3x3 odd patches (<=3?)
            # Use the exact alpha(C5^2)=5 global cut sum x <= 5 AND row/col C5 cuts sum <= 2
            for r in range(5):
                a = np.zeros(25, dtype=float)
                a[5 * r : 5 * (r + 1)] = 1.0
                rows_a.append(a)
                rhs_b.append(2.0)
            for c in range(5):
                a = np.zeros(25, dtype=float)
                a[c::5] = 1.0
                rows_a.append(a)
                rhs_b.append(2.0)
            rows_a.append(np.ones(25, dtype=float))
            rhs_b.append(5.0)

        A_fac = np.array(rows_a, dtype=float)
        b_fac = np.array(rhs_b, dtype=float)
        S = b_fac[:, None] - A_fac @ X
        assert np.min(S) >= -1e-12
        S = np.maximum(0.0, S)

        svals = np.linalg.svd(S, compute_uv=False)
        rk = int(np.sum(svals > 1e-8 * svals[0]))
        nuc = float(np.sum(svals))
        op = float(svals[0])
        frob = float(np.linalg.norm(S, "fro"))
        # Matrix stable rank (||S||_F^2 / ||S||_op^2) and nuclear-vs-max-row-L2 lower bound
        max_row_l2 = float(np.max(np.linalg.norm(S, axis=1)))
        nuc_over_op = nuc / op
        out[nm] = {
            "n": n,
            "num_facets": S.shape[0],
            "num_isets": S.shape[1],
            "exact_rank": rk,
            "s1_op": round(op, 4),
            "nuclear_norm": round(nuc, 4),
            "frobenius_norm": round(frob, 4),
            "stable_rank_frob": round((frob ** 2) / (op ** 2), 4),
            "nuclear_over_op": round(nuc_over_op, 4),
            "nuclear_over_max_row_l2": round(nuc / max_row_l2, 4),
            "top_5_svals": [round(float(x), 4) for x in svals[:5]],
        }
    return out


# ---------------------------------------------------------------------------
# Part 3: Closed Odd-Torus MPO Traces & Galois Minimal Poly of vartheta(C_7)
# ---------------------------------------------------------------------------

def odd_torus_mpo_and_galois(graphs: Dict[str, np.ndarray]) -> Dict[str, Any]:
    """
    Contract closed odd-torus (L = 5, 7) traces Tr(W_0(lam)^L) of the rank-7 (C5) &
    rank-16 (C7) plaquette MPO W_0(lam), and audit exact Galois conjugates of vartheta(C_7).
    """
    mpo_res: Dict[str, Any] = {}
    for m_cyc in (5, 7):
        A = graphs[f"C{m_cyc}"]
        # Enumerate 1D independent sets of C_m
        isets = [()] + [(i,) for i in range(m_cyc)]
        cur = [(i,) for i in range(m_cyc)]
        while cur:
            nxt = []
            for s in cur:
                for v in range(s[-1] + 1, m_cyc):
                    if all(A[u, v] == 0 for u in s):
                        nxt.append(s + (v,))
            isets.extend(nxt)
            cur = nxt
        m_1d = len(isets)
        sz = np.array([len(s) for s in isets], dtype=float)
        masks = [sum(1 << v for v in s) for s in isets]
        nbr_masks = [int(sum((1 << u) for u in range(m_cyc) if A[v, u] != 0)) for v in range(m_cyc)]
        closed_nbrs = [sum((1 << v) | nbr_masks[v] for v in s) for s in isets]
        #Wait: bitwise OR for closed neighborhood!
        closed_nbrs = []
        for s in isets:
            cm = 0
            for v in s:
                cm |= (1 << v) | nbr_masks[v]
            closed_nbrs.append(cm)
        C_1d = np.zeros((m_1d, m_1d), dtype=float)
        for i in range(m_1d):
            for j in range(i, m_1d):
                if (closed_nbrs[i] & masks[j]) == 0:
                    C_1d[i, j] = C_1d[j, i] = 1.0

        r_bond, L_mpo, R_mpo, p_s, p_sp = build_p2_factors(C_1d)
        torus_data: Dict[str, Any] = {}
        for lam in (1.0, 10.0, 100.0):
            wt = np.exp(0.5 * math.log(lam) * sz)
            wp = wt[p_s] * wt[p_sp]
            # Closed ring bond operator W_0(lam) = R @ diag(wp) @ L (size r_bond x r_bond)
            W0 = (R_mpo * wp[None, :]) @ L_mpo
            evals = np.linalg.eigvals(W0)
            mags = sorted([abs(z) for z in evals], reverse=True)
            tr_5 = float(np.real(np.trace(np.linalg.matrix_power(W0, 5))))
            tr_7 = float(np.real(np.trace(np.linalg.matrix_power(W0, 7))))
            # Effective per-column & per-vertex log rate on L=m_cyc torus (2 columns x L slices -> 2*m_cyc vertices!)
            tr_L = tr_5 if m_cyc == 5 else tr_7
            torus_data[f"lam_{int(lam)}"] = {
                "r_bond": r_bond,
                "max_eig_mag": round(mags[0], 6),
                "second_eig_mag": round(mags[1], 6) if len(mags) > 1 else 0.0,
                "tr_W_L5": round(tr_5, 4),
                "tr_W_L7": round(tr_7, 4),
                "eff_root_2xL": round(max(0.0, tr_L) ** (1.0 / (2.0 * m_cyc)), 6),
            }
        mpo_res[f"C{m_cyc}_plaquette"] = {
            "M_1d": m_1d,
            "r_bond": r_bond,
            "torus_traces": torus_data,
        }

    # Exact Galois minimal polynomial of vartheta(C_7): x^3 + 7x^2 - 49x + 49 = 0
    poly_coeffs = [1.0, 7.0, -49.0, 49.0]
    roots = sorted([float(np.real(r)) for r in np.roots(poly_coeffs)], reverse=True)
    r1, r2, r3 = roots  # r1 = vartheta(C7) ~ 3.317667, r2 ~ 1.274127, r3 ~ -11.591794
    assert abs(r1 - bk.THETA_C7_EXACT) < 1e-10
    vieta = {
        "sum_r": round(r1 + r2 + r3, 12),        # exact -7
        "sum_pairs": round(r1 * r2 + r2 * r3 + r3 * r1, 12),  # exact -49
        "prod_r": round(r1 * r2 * r3, 12),       # exact -49
    }
    power_sums = []
    for n_pow in range(1, 13):
        tr_n = (r1 ** n_pow) + (r2 ** n_pow) + (r3 ** n_pow)
        tr_int = round(tr_n)
        power_sums.append({
            "n": n_pow,
            "theta_n": round(r1 ** n_pow, 4),
            "exact_int_trace": int(tr_int),
            "trace_err": round(abs(tr_n - tr_int), 10),
            "r3_n": round(r3 ** n_pow, 4),
        })

    return {
        "oddtorus_plaquette_mpo": mpo_res,
        "galois_theta_c7": {
            "min_poly": "x^3 + 7x^2 - 49x + 49 = 0",
            "conjugates": [round(r1, 10), round(r2, 10), round(r3, 10)],
            "vieta_checks": vieta,
            "power_sums_n1_to_12": power_sums,
        },
    }


# ---------------------------------------------------------------------------
# Main Runner
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    print("probe_ppt_rains_and_oddtorus_mpo.py — Cycle 28 Probe 2")
    graphs = bk.build_standard_graphs()

    print("\n--- 1. DSW / PPT-Assisted Zero-Error & theta'/theta/theta+ SDPs (`M28-B1`) ---")
    ppt_res = run_ppt_and_dsw_suite(graphs)
    for nm, info in ppt_res.items():
        extra = ""
        if "ppt_dsw" in info:
            pd = info["ppt_dsw"]
            extra = f", PPT_DSW={pd['dsw_ppt_tilde_theta']:.6f}, PPT_sq^(1/2)={pd['ppt_g_sq_sqrt']:.6f}"
        print(
            f"  {nm:9s}: theta'={info['theta_minus']:.6f}, theta={info['theta']:.6f}, "
            f"theta+={info['theta_plus']:.6f}{extra}"
        )

    print("\n--- 2. F126 Shifted Odd-Cut Slack Matrix Singular Values & PSD Bounds (`M28-P2`) ---")
    f126_res = analyze_f126_odd_cut_slacks(graphs)
    for nm, info in f126_res.items():
        print(
            f"  {nm:6s} ({info['num_facets']:2d}x{info['num_isets']:4d}): rk={info['exact_rank']:2d}, "
            f"||S||_op={info['s1_op']:.2f}, ||S||_*={info['nuclear_norm']:.2f}, "
            f"nuc/op={info['nuclear_over_op']:.3f}, nuc/rowL2={info['nuclear_over_max_row_l2']:.3f}"
        )

    print("\n--- 3. Closed Odd-Torus MPO Traces (r=7,16) & Galois Minimal Poly of theta(C7) ---")
    mpo_gal = odd_torus_mpo_and_galois(graphs)
    for nm, info in mpo_gal["oddtorus_plaquette_mpo"].items():
        t1 = info["torus_traces"]["lam_1"]
        t100 = info["torus_traces"]["lam_100"]
        print(
            f"  {nm:13s} (r={info['r_bond']:2d}): lam=1 -> eig1={t1['max_eig_mag']:.4f}, "
            f"Tr(W^5)={t1['tr_W_L5']:.2f}, Tr(W^7)={t1['tr_W_L7']:.2f}; "
            f"lam=100 -> eff_2xL={t100['eff_root_2xL']:.4f}"
        )
    gal = mpo_gal["galois_theta_c7"]
    print(f"  Galois roots: {gal['conjugates']} | Vieta={gal['vieta_checks']}")
    print(f"  n=1..4 traces: {[(p['n'], p['theta_n'], p['exact_int_trace']) for p in gal['power_sums_n1_to_12'][:4]]}")

    elapsed = time.perf_counter() - t0
    payload = {
        "script": "probe_ppt_rains_and_oddtorus_mpo.py",
        "elapsed_s": round(elapsed, 3),
        "ppt_dsw_and_theta_family": ppt_res,
        "f126_odd_cut_slacks": f126_res,
        "mpo_and_galois": mpo_gal,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    gc.collect()
    print(f"\nWrote {OUT_JSON} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
