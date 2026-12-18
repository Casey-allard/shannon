r"""Step 17 Probe 3: Exact Zero-Slack (eps=0) Non-Core Clique-Packing & Higher-Order
Obstruction Test on C_7^1, C_7^2, C_7^3, C_7^4 vs. Gate G1 C_5^2!

Mathematical question (directly from (P1)-(P5) at eps = 0):
  If alpha_tr(C_q^{box n}) = vartheta_q^n (eps = 0), then the 2-point trace correlation
  c(delta) = tau(Q(0) Q(delta)) / gamma_n MUST satisfy:
    (1) c(0) = 1, 0 <= c(delta) <= 1
    (2) c(delta) = 0 for all delta in Core_q^n \ {0}
    (3) c_hat(s) = 0 for all s in E(C_q^{box n}) = {-1,0,1}^n \ {0}, and c_hat(s) >= 0 for all s
    (4) For EVERY clique K of H_n = (C_q^c)^{box n} (where delta - delta' in Core_q^n \ {0}),
          sum_{delta in K} c(delta) <= 1!
    (5) Even stronger: sum_{delta in Z_q^n} c(delta) = (q/vartheta_q)^n = thbar_q^n,
        and in fact c is an independent-set-like correlation of H_n: for EVERY subset S
        with alpha_tr(H_n[S]) <= A, sum_{delta in S} c(delta) <= A!

  On Gate G1 (C_5^2), c(delta) = 1 on the 4 mixed (+-2, +-1) frequencies DODGES the
  clique {+-2}^2 (which has Lovasz sum 1.236^2 = 1.528 > 1) and achieves max_clique_sum = 1.000!
  WHAT HAPPENS ON C_7^1, C_7^2, C_7^3, C_7^4?!
  Can ANY non-product c(delta) on C_7^2, C_7^3, C_7^4 dodge ALL cliques of H_n = (C_7^c)^{box n}
  while staying strictly on {0} U (Z_7^n \ Core_7^n) with c_hat >= 0, c_hat|_E = 0?!
  AND what is the minimum possible max_{clique K} sum_{delta in K} c(delta) (the EXACT
  operator clique-packing violation at eps = 0!) as a function of n = 1, 2, 3, 4?!
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

import cvxpy as cp
import numpy as np

OUT_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step17_theta_tr_c7")


def build_bn_orbits(q: int, n: int):
    """Build B_n (signed permutation) orbits of Z_q^n."""
    # Canonical rep of x in Z_q^n under B_n: sorted tuple of min(x_j, q - x_j)
    orbs = {}
    for x in itertools.product(range(q), repeat=n):
        canon = tuple(sorted(min(v, q - v) for v in x))
        orbs.setdefault(canon, []).append(x)
    keys = sorted(orbs.keys())
    return keys, orbs


def orbit_dft_matrix(q: int, n: int, keys: list[tuple[int, ...]], orbs: dict) -> np.ndarray:
    """Compute real matrix F[i, j] = sum_{delta in orb_j} cos(2pi (rep_i . delta)/q)."""
    m = len(keys)
    F = np.zeros((m, m), dtype=np.float64)
    for i, ki in enumerate(keys):
        rep = np.array(ki, dtype=np.int64)
        for j, kj in enumerate(keys):
            pts = np.array(orbs[kj], dtype=np.int64)
            dots = (pts @ rep) % q
            F[i, j] = float(np.sum(np.cos(2.0 * np.pi * dots / q)))
    return F


def is_core(q: int, x: tuple[int, ...]) -> bool:
    bad = q // 2
    return all(min(v, q - v) < bad for v in x)


def solve_min_clique_violation(q: int, n: int) -> dict:
    r"""Minimize t = max_{clique K of H_n \ {0}} sum_{delta in K} c(delta) over all
    B_n-invariant eps=0 Lovasz primals c(delta) (c(0)=1, c|_{Core\{0}}=0, c>=0, c_hat|_E=0, c_hat>=0).
    Note: by B_n-averaging, any non-symmetric feasible c averages to a B_n-invariant feasible c
    with <= max clique sum! So B_n-invariance is 100% LOSSLESS for this LP!
    """
    keys, orbs = build_bn_orbits(q, n)
    m = len(keys)
    F = orbit_dft_matrix(q, n, keys, orbs)
    bad = q // 2

    # Identify core\{0} orbits (forced c = 0) and edge orbits (forced c_hat = 0)
    zero_c_idx = [j for j, k in enumerate(keys) if any(v > 0 for v in k) and max(k) < bad]
    edge_s_idx = [i for i, k in enumerate(keys) if any(v > 0 for v in k) and max(k) <= 1]
    noncore_idx = [j for j, k in enumerate(keys) if max(k) == bad]

    c_var = cp.Variable(m, nonneg=True)
    t_var = cp.Variable()
    cons = [c_var[0] == 1.0]
    for j in zero_c_idx:
        cons.append(c_var[j] == 0.0)
    # c_hat = F @ c_var
    c_hat = F @ c_var
    for i in edge_s_idx:
        cons.append(c_hat[i] == 0.0)
    cons.append(c_hat >= 0.0)

    # Generate structured maximal cliques K of H_n \ {0} (inside non-Core):
    # Recall delta ~_{H_n} delta' iff delta - delta' in Core_q^n \ {0}.
    # Class 1 (Cartesian product of 1D cliques!):
    # On Z_q (q=7): what are the maximal cliques of H_1 = C_7^c (edges +-1, +-2)?
    #   {0, 1, 2}, {1, 2, 3}, {2, 3, 4}, {3, 4, 5}, {4, 5, 6}, {5, 6, 0}, {6, 0, 1}!
    #   Every clique of H_1 has size <= 3, specifically ANY 3 consecutive residues {a, a+1, a+2}!
    #   WAIT A SECOND!! For q=7, {2, 3, 4} (or {3, 4, 5}) contains BOTH 3 AND 4 PLUS 2 (or 5)!!
    #   Even better: on Z_7^n, ANY product K = K_1 x K_2 x ... x K_n where each K_j is a 3-clique
    #   of H_1 (size 3^n!) is a CLIQUE OF H_n = (C_7^c)^{box n}!!
    #   AND any product K_1 x ... x K_n that avoids 0 (i.e., at least one K_j avoids 0, e.g. K_1 = {2,3,4}!)
    #   is a CLIQUE OF H_n \ {0} (and its intersection with non-Core has ONLY non-Core vertices, since c=0 on Core\{0}!)
    #   Check q=5: maximal cliques of H_1 = C_5 (edges +-1) are 2-cliques {a, a+1}!
    #   On C_5^2: K = {2, 3} x {0, 1} = {(2,0),(2,1),(3,0),(3,1)}:
    #     contains (2,1) and (3,1)=(-2,1) -> wait! For C_5^2 I^\perp = {(0,0),(2,4),(4,3),(1,2),(3,1)}:
    #     (3,1) is in K, (2,1) is NOT in I^\perp! So sum_K c = 1!
    #   CHECK ALL PRODUCTS OF 1D MAXIMAL CLIQUES (size <= 3^n on C_7^n, 2^n on C_5^n)!!
    if q == 5:
        clqs_1d = [(a, (a + 1) % 5) for a in range(5)]
    else:
        clqs_1d = [(a, (a + 1) % 7, (a + 2) % 7) for a in range(7)]

    # Deduplicate clique orbit-count vectors (up to B_n, we only need non-decreasing choices of 1D clique types!)
    # Actually up to B_n, a 1D clique on Z_7 is equivalent (via sign flip) to one of:
    #   type A: {0, 1, 2} (contains 0, no +-3)
    #   type B: {1, 2, 3} (no 0, one +-3)
    #   type C: {2, 3, 4} (no 0, BOTH +-3!)
    #   type D: {6, 0, 1} = {-1, 0, 1} (contains 0, no +-3)
    # On Z_5, up to sign flip:
    #   type A: {0, 1} (contains 0, no +-2)
    #   type B: {1, 2} (no 0, one +-2)
    #   type C: {2, 3} = {+2, -2} (no 0, BOTH +-2!)
    if q == 5:
        clq_types = [(0, 1), (1, 2), (2, 3)]
    else:
        clq_types = [(0, 1, 2), (6, 0, 1), (1, 2, 3), (2, 3, 4)]

    key_to_idx = {k: j for j, k in enumerate(keys)}
    seen_vecs = set()
    clique_rows = []
    for combo in itertools.combinations_with_replacement(range(len(clq_types)), n):
        # Must NOT contain 0 = (0,...,0)! i.e., at least one factor avoids 0!
        factors = [clq_types[t] for t in combo]
        if all(0 in f for f in factors):
            continue
        counts = np.zeros(m, dtype=np.float64)
        for pt in itertools.product(*factors):
            canon = tuple(sorted(min(v, q - v) for v in pt))
            counts[key_to_idx[canon]] += 1.0
        # Restrict to non-core (since c=0 on core\{0})
        counts_nc = counts.copy()
        for j in zero_c_idx:
            counts_nc[j] = 0.0
        sig = tuple(int(x) for x in counts_nc)
        if sig not in seen_vecs and any(x > 0 for x in sig):
            seen_vecs.add(sig)
            clique_rows.append((combo, counts_nc))

    for _, row in clique_rows:
        cons.append(row @ c_var <= t_var)

    # Also add the pure non-product cliques if n <= 2 (check all maximal cliques of H_2[non-Core] via exact search!)
    extra_clqs = 0
    if q == 7 and n == 2:
        # Non-core vertices of Z_7^2: 24 vertices. Find ALL maximal cliques of H_2[non-Core]!
        nc_pts = [pt for pt in itertools.product(range(7), repeat=2) if not is_core(7, pt)]
        adj = {u: set() for u in nc_pts}
        for i, u in enumerate(nc_pts):
            for j in range(i + 1, len(nc_pts)):
                v = nc_pts[j]
                diff = tuple((u[k] - v[k]) % 7 for k in range(2))
                if is_core(7, diff):
                    adj[u].add(v)
                    adj[v].add(u)
        # Bron-Kerbosch on 24 vertices (instant!)
        max_clqs = []
        def bk(R, P, X):
            if not P and not X:
                max_clqs.append(R)
                return
            u = next(iter(P | X))
            for v in list(P - adj[u]):
                bk(R | {v}, P & adj[v], X & adj[v])
                P.remove(v)
                X.add(v)
        bk(set(), set(nc_pts), set())
        for clq in max_clqs:
            counts = np.zeros(m, dtype=np.float64)
            for pt in clq:
                canon = tuple(sorted(min(v, 7 - v) for v in pt))
                counts[key_to_idx[canon]] += 1.0
            sig = tuple(int(x) for x in counts)
            if sig not in seen_vecs:
                seen_vecs.add(sig)
                cons.append(counts @ c_var <= t_var)
                extra_clqs += 1

    # Solve exact LP via HIGHS first, then cross-check with CLARABEL (1e-9 tol for n=5 cleanliness)
    prob = cp.Problem(cp.Minimize(t_var), cons)
    prob.solve(solver=cp.HIGHS)
    assert prob.status == cp.OPTIMAL, f"HIGHS failed q={q}, n={n}: status={prob.status}"
    t_highs = float(t_var.value)

    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status == cp.OPTIMAL, f"CLARABEL failed q={q}, n={n}: status={prob.status}"
    t_cl = float(t_var.value)
    assert abs(t_cl - t_highs) < 1e-7, f"Solver mismatch: {t_cl} vs {t_highs}"

    c_opt = {str(keys[j]): round(float(c_var.value[j]), 6) for j in noncore_idx if c_var.value[j] > 1e-6}
    # Check sum(c) == thbar_q^n
    th_q = -q * math.cos(2 * math.pi * bad / q) / (1.0 - math.cos(2 * math.pi * bad / q))
    thbar_q = q / th_q
    c_sum = float(sum(len(orbs[keys[j]]) * c_var.value[j] for j in range(m)))
    assert abs(c_sum - thbar_q ** n) < 1e-8

    # Also compute Lovasz product value of max clique for comparison
    beta0 = -1.0 / (2.0 * math.cos(2 * math.pi * bad / q))
    lov_clq = (2.0 * beta0) ** n
    rec = {
        "q": q,
        "n": n,
        "n_orbits": m,
        "n_product_cliques": len(clique_rows),
        "n_extra_nonprod_cliques": extra_clqs,
        "min_max_clique_sum": t_cl,
        "root_per_copy": t_cl ** (1.0 / n),
        "lovasz_product_clique_sum": lov_clq,
        "highs_diff": abs(t_cl - t_highs),
        "c_sum": c_sum,
        "thbar_n": thbar_q ** n,
        "c_opt_nonzero": c_opt,
    }
    print(
        f"  q={q}, n={n}: min_max_clique_sum = {t_cl:.8f} (root={t_cl**(1/n):.6f} vs Lov={2*beta0:.6f}, "
        f"clqs={len(clique_rows)}+{extra_clqs}, diff={abs(t_cl-t_highs):.1e})"
    )
    if n <= 3:
        print(f"    c_opt nonzero: {c_opt}")
    return rec


def main() -> None:
    print("=== Step 17 Probe 3: Exact eps=0 Clique-Packing Obstruction on C_7^{1..5} vs Gate G1 C_5^{1..4} ===")
    results = []
    for n in (1, 2, 3, 4):
        results.append(solve_min_clique_violation(5, n))
    for n in (1, 2, 3, 4, 5):
        results.append(solve_min_clique_violation(7, n))

    out_path = OUT_DIR / "probe3_eps0_clique_dodge_out.json"
    out_path.write_text(json.dumps(results, indent=2))
    print(f"\nSaved {len(results)} exact LP records to {out_path}")


if __name__ == "__main__":
    main()
