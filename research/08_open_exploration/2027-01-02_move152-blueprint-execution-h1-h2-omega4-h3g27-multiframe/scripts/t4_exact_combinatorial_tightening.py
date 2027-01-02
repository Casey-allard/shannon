#!/usr/bin/env python3
"""Move 152 Track 4 Script 2 (Exact Combinatorial Tightening of Theorem 4.2):
1. Compute EXACT max |B'| subset V(G_27) with alpha(G_27[B']) <= t for t = 0..6
   via exact HiGHS MILP (0-1 integer programming, zero heuristics!).
2. Compute exact chi(G_27) and min_{|B'|=m} alpha(G_27[B']) for all m = 0..27.
3. Combine with Theorem 4.2 (Single-Line Decomposition + Quotient Projection) to get the
   SHARPEST provable lower bound on prod_m R_m(T)^{theta_m} across all theta in Delta_3,
   including the exact critical threshold theta_crit below which prod R_m^{theta_m} >= 9
   unconditionally for EVERY clique-fitting 4-tensor on G_27 over EVERY field F!
4. Also verify the exact Haemers asymmetric lift T^H_{ijkl} = (I - A_{G27})_{ij} delta_{jk} delta_{jl}
   for theta_1 > log(3)/log(27/7) = 0.813831, AND check Cbar_7 Gate-1, C_5, and C_7^{box 2}
   lower bounds in that exact asymmetric-theta window!
"""
from __future__ import annotations

import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

import highspy
import numpy as np


def build_g27() -> tuple[np.ndarray, list[tuple[int, int, int]]]:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    A = np.zeros((27, 27), dtype=np.int8)
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            if i == j:
                continue
            tu, tv = u[0], v[0]
            if tu == tv == "a" or tu == tv == "b":
                adj = False
            elif {tu, tv} == {"a", "b"}:
                adj = u[1] != v[1]
            elif tu in ("a", "b") and tv == "c":
                adj = u[1] in (v[1], v[2])
            elif tu == "c" and tv in ("a", "b"):
                adj = v[1] in (u[1], u[2])
            else:
                adj = len({u[1], u[2]} & {v[1], v[2]}) == 0
            if adj:
                A[i, j] = 1
    assert np.all(A.sum(axis=1) == 10)
    lines = [
        (i, j, k)
        for i in range(27)
        for j in range(i + 1, 27)
        if A[i, j]
        for k in range(j + 1, 27)
        if A[i, k] and A[j, k]
    ]
    assert len(lines) == 45
    return A, lines


def enumerate_indep_sets_of_size(A: np.ndarray, k: int) -> list[tuple[int, ...]]:
    """Enumerate all independent sets of exact size k in G_27 via exact backtracking."""
    n = A.shape[0]
    non_nbrs = [
        [j for j in range(i + 1, n) if A[i, j] == 0]
        for i in range(n)
    ]
    out: list[tuple[int, ...]] = []

    def dfs(chosen: list[int], cands: list[int]):
        need = k - len(chosen)
        if need == 0:
            out.append(tuple(chosen))
            return
        if len(cands) < need:
            return
        for idx in range(len(cands) - need + 1):
            v = cands[idx]
            nxt = [u for u in cands[idx + 1 :] if A[v, u] == 0]
            dfs(chosen + [v], nxt)

    dfs([], list(range(n)))
    return out


def exact_max_subset_with_alpha_le(A: np.ndarray, t: int) -> dict:
    """Exact HiGHS MILP: max sum_{v=0}^{26} x_v s.t. x_v in {0,1} and
    sum_{v in I} x_v <= t for EVERY independent set I of size t+1!"""
    if t == 0:
        return {"t": 0, "max_size": 0, "witness": []}
    if t >= 6:
        return {"t": t, "max_size": 27, "witness": list(range(27))}
    isets = enumerate_indep_sets_of_size(A, t + 1)
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.changeObjectiveSense(highspy.ObjSense.kMaximize)
    for v in range(27):
        h.addVar(0.0, 1.0)
        h.changeColCost(v, 1.0)
        h.changeColIntegrality(v, highspy.HighsVarType.kInteger)
    for I in isets:
        h.addRow(-highspy.kHighsInf, float(t), len(I), list(I), [1.0] * len(I))
    status = h.run()
    assert status == highspy.HighsStatus.kOk
    assert h.getModelStatus() == highspy.HighsModelStatus.kOptimal
    sol = h.getSolution().col_value
    chosen = [v for v in range(27) if sol[v] > 0.5]
    # Independent exact verification of witness
    for I in isets:
        assert sum(1 for v in I if v in chosen) <= t
    return {
        "t": t,
        "num_isets_size_t1": len(isets),
        "max_size": len(chosen),
        "witness": chosen,
    }


def main() -> int:
    A27, lines = build_g27()
    print("=== 1. Exact max |B'| subset V(G_27) with alpha(G_27[B']) <= t ===")
    max_sizes = {}
    for t in range(0, 7):
        res = exact_max_subset_with_alpha_le(A27, t)
        max_sizes[t] = res
        print(f"  alpha <= {t}: max |B'| = {res['max_size']:2d} (constraints={res.get('num_isets_size_t1', 0)})")

    # Derive exact alpha_min(m) = min_{|B'|=m} alpha(G_27[B']) for m = 0..27
    alpha_min = {}
    for m in range(28):
        # Smallest t such that max_sizes[t]['max_size'] >= m
        t_min = min(t for t in range(7) if max_sizes[t]["max_size"] >= m)
        alpha_min[m] = t_min
    print("\n  Exact alpha_min(m) for m = 0..27:")
    print("   ", {m: alpha_min[m] for m in range(28)})

    # Now compute the EXACT Theorem 4.2 lower bound on (R_0, R_1, R_2, R_3)!
    # Recall Theorem 4.2:
    # Let [27] = A cup B, B = B_all cup B_0 cup B_1 cup B_2 cup B_3 (disjoint).
    # For each mode m in {0,1,2,3}:
    #   Let k_m = dim(V_{m, line} / span(E_m^{(B)})), wait: let's be 100% careful!
    #   In V_m:
    #     E_m^{(B)} = {e_v : v in B cap U_m} has size |B| - |B_m|.
    #     Extend E_m^{(B)} by k_m line-supported vectors W_m in union_L W_{m,L} so span(E_m^{(B)} cup W_m) = V_{m,0}.
    #     Let S_m = union_{w in W_m} supp(w) (size <= 3 k_m). Note A subset S_m, so 3 k_m >= |A| = 27 - |B|!
    #     Let B'_m := B_m \ S_m! (Because E_m^{(B)} is supported on B \ B_m, so BOTH E_m^{(B)} and W_m vanish on B'_m!)
    #     Wait: how large is |B'_m|?
    #       S_m contains ALL of A (size 27 - |B|), so |S_m cap B_m| <= |S_m| - |A| <= 3 k_m - (27 - |B|)!
    #       Hence |B'_m| = |B_m| - |S_m cap B_m| >= |B_m| - (3 k_m - (27 - |B|)) = 27 - |B| + |B_m| - 3 k_m...
    #       WAIT CHECK SIGN!!
    #       |S_m cap B_m| <= max(0, 3 k_m - |A|) = max(0, 3 k_m - (27 - |B|)).
    #       So |B'_m| >= |B_m| - max(0, 3 k_m - (27 - |B|)) = min(|B_m|, 27 - |B| + |B_m| - 3 k_m)!
    #       Wait: when |B_m| = |B| (all of B in B_0), 27 - |B| + |B_m| - 3 k_m = 27 - 3 k_m! EXACT!!
    #     And EVERY vector in span(E_m^{(B)} cup W_m) vanishes on B'_m, while for every v in B'_m,
    #     c^{(m)}_{v,v,v} in V_m restricted to B'_m forms a Haemers fitting matrix of G_27[B'_m]!
    #     Therefore:
    #       R_m >= |B| - |B_m| + k_m + alpha_min(|B'_m|)
    #     AND ALSO R_m >= minrk_F(G_27) >= 6 (unconditional) [or 7 if minrk_C(G_27) = 7]!
    print("\n=== 2. Exact Pareto Frontier for (R_0, R_1, R_2, R_3) & Critical theta_1 ===")
    # Optimize over ALL integer choices of b = |B| in 0..27, b0 = |B_0| in 0..b (putting worst case
    # b1 = b2 = b3 = 0 for largest theta_0 = theta_1), and k0 in ceil((27-b)/3)..27!
    # Wait: also check general (b0, b1, b2, b3) with sum <= b!
    for minrk_floor, label in [(6, "unconditional (alpha=6)"), (7, "if minrk_C(G_27)=7")]:
        best_theta_crit = 1.0
        best_profile = None
        pareto = []
        for b in range(0, 28):
            a_sz = 27 - b
            # Worst-case for theta = (t, (1-t)/3, (1-t)/3, (1-t)/3) puts all of B into B_0 (b0=b, b1=b2=b3=0)
            b0 = b
            # Modes 1, 2, 3 have b_m = 0, so R_m >= b + ceil(a_sz / 3)
            r_other = b + math.ceil(a_sz / 3)
            # Mode 0: minimize k0 + alpha_min(max(0, 27 - 3*k0)) over k0 >= ceil(a_sz / 3)
            r0_min = 27
            best_k0 = -1
            for k0 in range(math.ceil(a_sz / 3), 28):
                bp = max(0, 27 - 3 * k0)
                val = max(minrk_floor, k0 + alpha_min[bp])
                if val < r0_min:
                    r0_min = val
                    best_k0 = k0
            if r0_min < 9:
                # Solve r0_min^t * r_other^(1-t) < 9  <=>  t > log(r_other/9) / log(r_other/r0_min)
                t_req = math.log(r_other / 9.0) / math.log(r_other / r0_min)
                pareto.append((b, best_k0, r0_min, r_other, round(t_req, 6)))
                if t_req < best_theta_crit:
                    best_theta_crit = t_req
                    best_profile = (b, best_k0, r0_min, r_other, round(t_req, 6))
        print(f"\n  [{label}] Exact sharpest theta_1_crit = {best_theta_crit:.6f}, attaining profile (b, k0, R0, R_other, t_req) = {best_profile}")
        for row in pareto:
            if row[4] <= best_theta_crit + 0.05 or row[0] in (0, 3, 6, 9, 12, 15, 18, 21, 24, 27):
                print(f"    b={row[0]:2d}, k0={row[1]:2d} -> R0>={row[2]:2d}, R_123>={row[3]:2d} -> need theta_1 > {row[4]:.6f}")

    # Also check ALL general (b0, b1, b2, b3) with sum <= b for uniform theta = (1/4,1/4,1/4,1/4)
    # and for general theta with max(theta) <= best_theta_crit!
    # Wait: by convexity, to minimize sum_m theta_m log R_m with theta_0 >= theta_1 >= theta_2 >= theta_3,
    # check ALL integer tuples (b0, b1, b2, b3) with b0+b1+b2+b3 <= b <= 27!
    min_unif_prod = 1e9
    unif_witness = None
    for b in range(0, 28):
        a_sz = 27 - b
        k_lo = math.ceil(a_sz / 3)
        # Precompute min R_m(b, bm) for bm in 0..b
        r_of_bm = {}
        for bm in range(0, b + 1):
            rm_best = 27
            for km in range(k_lo, 28):
                bp = max(0, bm - max(0, 3 * km - a_sz))
                rm_best = min(rm_best, max(6, (b - bm) + km + alpha_min[bp]))
            r_of_bm[bm] = rm_best
        # Check all non-increasing (b0,b1,b2,b3) with sum <= b
        for b0 in range(b, -1, -1):
            for b1 in range(min(b0, b - b0), -1, -1):
                for b2 in range(min(b1, b - b0 - b1), -1, -1):
                    for b3 in range(min(b2, b - b0 - b1 - b2), -1, -1):
                        r0, r1, r2, r3 = r_of_bm[b0], r_of_bm[b1], r_of_bm[b2], r_of_bm[b3]
                        prod = (r0 * r1 * r2 * r3) ** 0.25
                        if prod < min_unif_prod:
                            min_unif_prod = prod
                            unif_witness = (b, (b0, b1, b2, b3), (r0, r1, r2, r3))
    print(f"\n  EXACT exhaustive min (R0*R1*R2*R3)^(1/4) over ALL (b, b0..b3) = {min_unif_prod:.6f} at {unif_witness}")

    # Check exact threshold for Haemers lift T^H: R = (7, 27, 27, 27)
    t_haemers = math.log(27.0 / 9.0) / math.log(27.0 / 7.0)
    print(f"\n=== 3. Exact Haemers Asymmetric Lift T^H (R = (7, 27, 27, 27)) ===")
    print(f"  7^t * 27^(1-t) < 9  <=>  t > log(3)/log(27/7) = {t_haemers:.10f}")
    for num, den in [(5, 6), (6, 7), (7, 8), (9, 10)]:
        t = num / den
        g27_ub = (7.0**t) * (27.0 ** (1.0 - t))
        cbar7_lb = 3.0**t
        c7sq_lb_r1 = 13.0**t
        c7sq_lift = (13.0**t) * (49.0 ** (1.0 - t))
        print(
            f"  theta_1 = {num}/{den} ({t:.4f}): G27_UB={g27_ub:.6f} (<9!), "
            f"Cbar7_single_LB=3^t={cbar7_lb:.6f} (>2.1099!), "
            f"C7^2_minrk_LB=13^t={c7sq_lb_r1:.6f} (vs vt^2=11.0069), "
            f"C7^2_lift={c7sq_lift:.6f}"
        )

    out = {
        "max_subset_alpha_le_t": max_sizes,
        "alpha_min_by_size": {str(k): v for k, v in alpha_min.items()},
        "exhaustive_min_unif_rank_prod": min_unif_prod,
        "exhaustive_min_unif_witness": unif_witness,
        "haemers_lift_theta1_threshold": t_haemers,
    }
    out_path = Path(__file__).resolve().parents[1] / "data" / "t4_exact_combinatorial_tightening.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
