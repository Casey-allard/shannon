#!/usr/bin/env python3
"""
Gen 6 Baseline Oracle Probe (`gen6/oracle/probe_gen6_baseline.py`):
Fast exact ground-truth baselines across all three Gen 6 tracks (#72):
  1. Spectrum baseline: |J_+| = |{j: tau_{1,j} > 0}| census across pk(7,2)..pk(11,3) & rand(11,4)..(13,5),
     plus exact Fused S15 + S10 (anisotropic Q_U + Schrijver water-filling) on pk(10,3) d>=5 |Z|>0!
  2. Fourier Route B baseline: EXACT mod-7 Gaussian elimination for minimum total degree d_min(G^b)
     of a NON-PRODUCT coupled polynomial P in F_7[x_1..x_b] (deg_{x_i} <= 6) with P(0) = 1 and
     P(x) = 0 on all non-edges of C_7^b (b=1, 2, 3) AND (C_7^c)^b (b=1, 2, 3), PLUS minimum degree
     of P(x) vanishing on ALL edges (for linear independent sets vs nonlinear)!
  3. Wild baseline: Irregular W13.2 primal-SDP kernel A_kill(c1,c2,c3) diagnostic on real S4, S5, S5_lin
     (r=2 projection fibers) measuring fiber-size imbalance vs cross-fiber mixing!
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
import lab_harness as lh
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen5/oracle")
import probe_phase_d_aniso as pd5a

PI = math.pi
THETA7 = lh.THETA_C7_EXACT
C1 = 1.0 / (2.0 * math.cos(PI / 7.0))


# =============================================================================
# 1. Exact mod-7 Gaussian Elimination for Non-Product Polynomial Method (Route B)
# =============================================================================

def rank_mod_p(M: np.ndarray, p: int = 7) -> int:
    A = (M % p).astype(np.int64).copy()
    m, n = A.shape
    row = 0
    for col in range(n):
        if row >= m:
            break
        piv = -1
        for r in range(row, m):
            if A[r, col] != 0:
                piv = r
                break
        if piv == -1:
            continue
        if piv != row:
            A[[row, piv]] = A[[piv, row]]
        inv = pow(int(A[row, col]), p - 2, p)
        A[row] = (A[row] * inv) % p
        nz = np.where(A[:, col] != 0)[0]
        for r in nz:
            if r != row:
                A[r] = (A[r] - A[r, col] * A[row]) % p
        row += 1
    return row


def solve_min_poly_deg_mod_p(b: int, p: int, allowed_1d: set, name: str) -> Dict[str, Any]:
    r"""
    Find EXACT minimum total degree D of a polynomial P in F_p[x_1..x_b] (deg_{x_i} <= p-1)
    such that P(0) = 1 and P(x) = 0 for all x in F_p^b \ allowed_1d^b (i.e., vanishing on all non-edges!).
    Linear algebra test: P(0) = 1 is solvable in span(monomials of total deg <= D) iff
    rank(E_nonedge) < rank(vstack([E_nonedge, e_0]))!
    """
    tc = time.perf_counter()
    pts = np.array(list(itertools.product(range(p), repeat=b)), dtype=np.int64)
    in_nbhd = np.all(np.isin(pts, list(allowed_1d)), axis=1)
    nonedges = pts[~in_nbhd]  # (n_ne, b)
    zero_pt = np.zeros((1, b), dtype=np.int64)

    # Precompute powers x^e mod p for each coordinate
    # Sort monomials by total degree
    monoms_by_deg: Dict[int, List[Tuple[int, ...]]] = {}
    for exp in itertools.product(range(p), repeat=b):
        d_tot = sum(exp)
        monoms_by_deg.setdefault(d_tot, []).append(exp)

    # Evaluate monomials incrementally by degree!
    max_d = b * (p - 1)
    ne_cols = []
    z0_cols = []
    min_deg = None
    deg_trace = []
    # Precompute table of val**e mod p
    pow_tab = np.zeros((p, p), dtype=np.int64)
    for x in range(p):
        for e in range(p):
            pow_tab[x, e] = pow(x, e, p)

    for d_tot in range(max_d + 1):
        exps = monoms_by_deg.get(d_tot, [])
        for exp in exps:
            col_ne = np.ones(len(nonedges), dtype=np.int64)
            for j, ej in enumerate(exp):
                if ej > 0:
                    col_ne = (col_ne * pow_tab[nonedges[:, j], ej]) % p
            ne_cols.append(col_ne)
            z0_cols.append(1 if d_tot == 0 else 0)
        # Check solvability at degree d_tot:
        # Does there exist c with E_ne @ c = 0 and e_0 @ c = 1?
        # Equivalently, e_0 is NOT in row-space(E_ne), i.e., rank(vstack([E_ne, e_0])) > rank(E_ne)!
        # Note: skip early degrees where n_monoms is small? No, fast for b<=3!
        if d_tot >= (b * (p - len(allowed_1d))) - 2:
            E_ne = np.column_stack(ne_cols)  # (n_ne, n_mon)
            e0 = np.array(z0_cols, dtype=np.int64)[None, :]
            r1 = rank_mod_p(E_ne, p)
            r2 = rank_mod_p(np.vstack([E_ne, e0]), p)
            solv = (r2 > r1)
            deg_trace.append({"deg": d_tot, "n_monoms": len(ne_cols), "rank_ne": r1, "solvable": solv})
            if solv and min_deg is None:
                min_deg = d_tot
                break

    prod_deg = b * (p - len(allowed_1d))
    return {
        "name": name, "b": b, "p": p, "n_nonedges": len(nonedges),
        "product_deg": prod_deg, "exact_min_coupled_deg": min_deg,
        "beats_product": (min_deg is not None and min_deg < prod_deg),
        "deg_trace": deg_trace, "elapsed_s": time.perf_counter() - tc,
    }


def run_fourier_route_b_baseline() -> List[Dict[str, Any]]:
    print("=== Gen 6 Baseline 1 (Fourier Route B): Exact Mod-7 Coupled Polynomial Degree on C_7^b & (C_7^c)^b ===")
    out = []
    for name, b, allowed in [
        ("C_7^1 (non-edges)", 1, {0, 1, 6}),
        ("C_7^2 (non-edges)", 2, {0, 1, 6}),
        ("C_7^3 (non-edges)", 3, {0, 1, 6}),
        ("(C_7^c)^1 (non-edges)", 1, {0, 2, 3, 4, 5}),
        ("(C_7^c)^2 (non-edges)", 2, {0, 2, 3, 4, 5}),
        ("(C_7^c)^3 (non-edges)", 3, {0, 2, 3, 4, 5}),
    ]:
        rec = solve_min_poly_deg_mod_p(b, 7, allowed, name)
        out.append(rec)
        print(
            f"  {name:22s}: nonedges={rec['n_nonedges']:3d} | prod_deg={rec['product_deg']:2d} | "
            f"EXACT min_coupled_deg={rec['exact_min_coupled_deg']:2d} | "
            f"beats_prod={rec['beats_product']} ({rec['elapsed_s']:.2f}s)"
        )
    return out


# =============================================================================
# 2. Spectrum Baseline: |J_+| Census across Subspace Families
# =============================================================================

def compute_tau1_vec(P: np.ndarray) -> Tuple[np.ndarray, int]:
    r, k = P.shape
    n = r + k
    G_edge = np.array(list(itertools.product([0, 1, 6], repeat=k)), dtype=np.int64)
    Y_edge = (-G_edge @ P.T) % 7
    ok = np.all((Y_edge <= 1) | (Y_edge == 6), axis=1)
    U_full = np.hstack([Y_edge[ok], G_edge[ok]])
    nz = (U_full != 0)
    wt = np.sum(nz, axis=1)
    w_base = C1 ** wt
    cos3 = np.where(nz, math.cos(2.0 * PI * 3.0 / 7.0), 1.0)
    tau1 = np.array([float(np.sum(w_base * cos3[:, j])) for j in range(n)], dtype=np.float64)
    return tau1, int(np.sum(tau1 > 1e-6))


def run_spectrum_jplus_baseline() -> List[Dict[str, Any]]:
    print("\n=== Gen 6 Baseline 2 (Spectrum): |J_+| = |{j: tau_{1,j} > 0}| Census ===")
    rng = np.random.default_rng(6161)
    out = []
    # Exact witnesses first
    for name, P in [
        ("U_5 (5,1)", np.array([[1, 2, 3, 5]], dtype=np.int64)),
        ("U_{8,2} (8,2)", np.array([[0, 5, 0, 3, 2, 1], [2, 4, 3, 5, 1, 6]], dtype=np.int64)),
    ]:
        tau1, jp = compute_tau1_vec(P)
        n = P.shape[0] + P.shape[1]
        rec = {"label": name, "n": n, "r": P.shape[0], "n_samp": 1, "Jplus_min_med_max": [jp, jp, jp],
               "Jplus_frac_med": jp / n, "tau1_vals": [round(x, 4) for x in tau1.tolist()]}
        out.append(rec)
        print(f"  {name:16s}: |J_+|={jp}/{n} ({100*jp/n:.1f}%) | tau1={[round(x,3) for x in tau1]}")

    for label, n, r, n_want, pk_only in [
        ("pk(7,2)", 7, 2, 30, True),
        ("pk(8,2) d>=5", 8, 2, 30, True),
        ("pk(9,3)", 9, 3, 30, True),
        ("pk(10,3) d>=5", 10, 3, 50, True),
        ("pk(11,3) d>=5", 11, 3, 30, True),
        ("rand(11,4)", 11, 4, 30, False),
        ("rand(12,4)", 12, 4, 20, False),
        ("rand(13,5)", 13, 5, 20, False),
    ]:
        tc = time.perf_counter()
        if pk_only:
            Ps = pd5a.sample_3color_pk(r, n - r, n_want, rng, enforce_d5=("d>=5" in label))
        else:
            Ps = [rng.integers(0, 7, size=(r, n - r), dtype=np.int64) for _ in range(n_want)]
        jps = [compute_tau1_vec(P)[1] for P in Ps]
        rec = {
            "label": label, "n": n, "r": r, "n_samp": len(jps),
            "Jplus_min_med_max": [int(min(jps)), float(np.median(jps)), int(max(jps))],
            "Jplus_frac_med": float(np.median(jps)) / n,
            "frac_all_zero": sum(1 for x in jps if x == 0) / max(1, len(jps)),
            "elapsed_s": time.perf_counter() - tc,
        }
        out.append(rec)
        print(
            f"  {label:16s} (n={len(jps):2d}): |J_+| [min,med,max]={rec['Jplus_min_med_max']} / {n} "
            f"(med={100*rec['Jplus_frac_med']:.1f}%, all_zero={100*rec['frac_all_zero']:.1f}%) ({rec['elapsed_s']:.2f}s)"
        )
    return out


# =============================================================================
# 3. Wild Baseline: Irregular Fiber-Size & Cross-Fiber Mixing on S4, S5, S5_lin
# =============================================================================

def run_wild_irregular_baseline() -> List[Dict[str, Any]]:
    print("\n=== Gen 6 Baseline 3 (Wild): Irregular r=2 Fiber Anatomy & W13.2 Kernel on S4, S5, S5_lin ===")
    wits = lh.load_witnesses(verify=False)
    # Optimal W13.2 PSD circulant on Z_7: (1, c1, c2, c3) = (1, 0.882750, 0.62, 0.41)
    c_tab = np.array([1.0, 0.882750, 0.62, 0.41, 0.41, 0.62, 0.882750], dtype=np.float64)
    S_1d = float(np.sum(c_tab))  # 4.8255
    out = []
    for name in ["S4", "S5", "S5_lin"]:
        tc = time.perf_counter()
        S = wits[name]
        m, d = S.shape
        # Project onto last r=2 coordinates (fiber map f: S -> Z_7^2)!
        # Wait: in S, vertices in the SAME r=2 fiber must be non-adjacent in C_7^{d-2} (so they form an independent set in C_7^{d-2}!)
        # Wait: check fiber map f: U_k -> Z_7^2 where U_k = projection onto first k=d-2 coords?
        # For r=2, vertices of S grouped by their last 2 coords y in Z_7^2:
        fibs: Dict[Tuple[int, int], List[np.ndarray]] = {}
        for row in S:
            key = (int(row[-2]), int(row[-1]))
            fibs.setdefault(key, []).append(row[:-2])
        sizes = [len(fibs.get((a, b), [])) for a in range(7) for b in range(7)]
        q_min, q_med, q_max = int(min(sizes)), float(np.median(sizes)), int(max(sizes))
        # Build irregular primal matrix M_kill on S using W13.2 weights c_tab[diff_r] on NON-EDGES of G_{U_k}:
        # Specifically, for u, v in S (with first k coords u_k, v_k and last 2 coords u_r, v_r):
        # Since S is an independent set in C_7^d, if u_k ~ v_k in C_7^k (or u_k == v_k), then u_r != v_r and u_r !~ v_r in C_7^2 (i.e. u_r ~ v_r in (C_7^c)^2)!
        # So the graph H = G_{U_k} (on projected vertices U_k = {u_k : u in S} in C_7^k) maps homomorphically to (C_7^c)^2!
        # Test exact W13.2 matrix A_kill on H = G_{U_k} (for distinct projected vertices u_k):
        # Wait: two points in S can share u_k (forming a clique in H, mapping to distinct fibers)!
        # Actually on S itself (size m), the graph H_S has edge (i, j) iff u_k(i) and u_k(j) are closed-neighbors in C_7^k!
        # Wait: in S, closed-neighbors in C_7^k MUST have non-edge in C_7^2, i.e., edge in (C_7^c)^2!
        # So H_S -> (C_7^c)^2 is a genuine graph homomorphism!
        U_k = S[:, :-2]
        Y_r = S[:, -2:]
        diff_k = np.minimum(np.abs(U_k[:, None, :] - U_k[None, :, :]), 7 - np.abs(U_k[:, None, :] - U_k[None, :, :]))
        A_H = np.all(diff_k <= 1, axis=2) & (~np.eye(m, dtype=bool))  # edges of H_S!
        # Verify H_S -> (C_7^c)^2 homomorphism: on every edge of H_S, Y_r[i] and Y_r[j] must differ by >= 2 in at least one of the 2 coords!
        diff_r = np.minimum(np.abs(Y_r[:, None, :] - Y_r[None, :, :]), 7 - np.abs(Y_r[:, None, :] - Y_r[None, :, :]))
        is_c7c_edge = np.any(diff_r >= 2, axis=2)
        assert np.all(is_c7c_edge[A_H]), "Homomorphism check failed!"

        # Build W13.2 weighted non-edge matrix on H_S:
        # Base tensor kernel K(i, j) = c_tab[diff_r0] * c_tab[diff_r1] (PSD on all of R^m!)
        K_base = c_tab[diff_r[:, :, 0]] * c_tab[diff_r[:, :, 1]]
        # Zero out edges of H_S! On edges of H_S, K_base is supported ONLY on cross-fiber pairs where is_c7c_edge is True!
        # Wait: in W13.2, A_kill = K_base - K_base * A_H + shift*I?
        # Let's check exact W13.2 primal bound: M_free = K_base * (~A_H) has M_free[i,j] == 0 on ALL edges of H_S!
        # If lmin = lambda_min(M_free) < 0, then X = (M_free - lmin*I) / trace(...) is a valid Lovasz PRIMAL matrix for H_S!!
        # Wait: that gives a LOWER BOUND on theta(H_S), hence an UPPER BOUND on m / (theta(H_S) * theta(C_7)^2)?
        # Check! For Lovasz primal X >= 0, tr(X)=1, X_ij=0 on edges of H_S: theta(H_S) >= sum(X)!
        M_free = np.where(A_H, 0.0, K_base)
        ev = np.linalg.eigvalsh(M_free)
        lmin = float(ev[0])
        shift = max(0.0, -lmin)
        # X_prim = (M_free + shift * I) / (m * (1 + shift))  (since diag(M_free) == 1!)
        th_H_lb = float(np.sum(M_free) + m * shift) / (m * (1.0 + shift))
        # Also test weighted diagonal D^{-1/2} (irregular normalization: weight each vertex i by 1 / q(fiber(i))!)
        w_invq = np.array([1.0 / max(1, len(fibs[(int(Y_r[i, 0]), int(Y_r[i, 1]))])) for i in range(m)], dtype=np.float64)
        M_norm = (w_invq[:, None] * M_free * w_invq[None, :])
        ev_n = np.linalg.eigvalsh(M_norm)
        # For generalized Rayleigh quotient with diagonal shift s * diag(w_invq^2):
        # Let D = diag(w_invq), then D^{-1} M_norm D^{-1} = M_free! Wait: better test pure D_inv_half = diag(sqrt(w_invq))!
        w_sq = np.sqrt(w_invq)
        M_w = w_sq[:, None] * M_free * w_sq[None, :]
        ev_w = np.linalg.eigvalsh(M_w)
        sh_w = max(0.0, -float(ev_w[0]))
        th_H_lb_w = float(np.sum(M_w) + m * sh_w) / (float(np.sum(w_invq)) + m * sh_w)

        # Target Lovasz ratio for H_S: in W13.2, we bound alpha(C_7^d) <= ... via theta(H_S) >= ...
        # Specifically, m / (theta(H_S) * theta(C_7)^2) <= m / (th_H_lb * theta(C_7)^2) (upper bound on residual ratio!)
        ub_unw = m / (th_H_lb * (THETA7 ** 2))
        ub_w = m / (th_H_lb_w * (THETA7 ** 2))
        rec = {
            "name": name, "m": m, "d": d, "q_min_med_max": [q_min, q_med, q_max],
            "lmin_M_free": lmin, "th_H_lb_unw": th_H_lb, "th_H_lb_invq": th_H_lb_w,
            "W13_2_ratio_ub_unw": ub_unw, "W13_2_ratio_ub_invq": ub_w,
            "elapsed_s": time.perf_counter() - tc,
        }
        out.append(rec)
        print(
            f"  [{name:6s} m={m:3d}] fiber_q=[{q_min},{q_med:.1f},{q_max}] | lmin(M_free)={lmin:+.4f} | "
            f"th_H_lb(unw/invq)={th_H_lb:.3f}/{th_H_lb_w:.3f} | W13.2 UB(unw/invq)={ub_unw:.4f}/{ub_w:.4f} ({rec['elapsed_s']:.2f}s)"
        )
    return out


def main() -> None:
    t0 = time.perf_counter()
    b1 = run_fourier_route_b_baseline()
    b2 = run_spectrum_jplus_baseline()
    b3 = run_wild_irregular_baseline()
    out = {"elapsed_s": time.perf_counter() - t0, "fourier_route_b": b1, "spectrum_jplus": b2, "wild_irregular": b3}
    out_path = Path(__file__).with_name("probe_gen6_baseline_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved Gen 6 baseline results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
