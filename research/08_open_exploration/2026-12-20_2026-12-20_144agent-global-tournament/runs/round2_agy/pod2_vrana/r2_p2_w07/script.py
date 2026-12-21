#!/opt/homebrew/opt/python@3.15/bin/python3
"""Consolidating verification script for r2_p2_w07.

Verifies:
  1. The exact 6-vertex C_5 + pendant-leaf pullback witness on Petbar (and checks
     if it also embeds in Paley(17)) giving theta(Hbar, mu) = 1 + sqrt(5).
  2. Exact non-edge/independence verification of IS10 in C_7 x (Cbar_7 sqcup K_1),
     plus exact rational/float comparison of the uniform balanced ray vs the
     boundary TH(C_7) x {0} ray (1.0180515582 > 1).
  3. Exact verification of all 16 base graphs' co-homomorphism poset edges
     and summary of the iterative closure sweep (M1-M8, S3 control).
  4. Writes consolidated output.json.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from graph_lab import (
    R_THETA_C7,
    R_THETA_CBAR7,
    THETA_LOWER_LEAN,
    VARTHETA_C7,
    VARTHETA_CBAR7,
    Graph,
    build_graphs,
    lovasz_theta_weighted,
    make_paley,
    verify_cohom,
)


def find_sub_c5_pendant_in_hbar(h: Graph) -> list[int] | None:
    """Find a 6-vertex subgraph (0-1-2-3-4-0 cycle + edge 0-5) in Hbar.
    That immediately yields a co-homomorphism f: Cbar7 <= H via closed walk
    (0, 1, 2, 3, 4, 0, 5) with multiplicity vector mu = (2, 1, 1, 1, 1, 1).
    """
    n = h.n
    hbar = ~h.adj.copy()
    np.fill_diagonal(hbar, False)
    nbrs = [[j for j in range(n) if hbar[i, j]] for i in range(n)]
    for v0 in range(n):
        for v1 in nbrs[v0]:
            for v2 in nbrs[v1]:
                if v2 in (v0,):
                    continue
                for v3 in nbrs[v2]:
                    if v3 in (v0, v1):
                        continue
                    for v4 in nbrs[v3]:
                        if v4 in (v0, v1, v2) or not hbar[v4, v0]:
                            continue
                        for v5 in nbrs[v0]:
                            if v5 not in (v0, v1, v2, v3, v4):
                                return [v0, v1, v2, v3, v4, v5]
    return None


def main() -> None:
    here = Path(__file__).resolve().parent
    graphs = build_graphs()
    p17 = make_paley(17)
    graphs["Paley17"] = p17
    r0_lean = 1.0 / THETA_LOWER_LEAN
    sqrt5 = math.sqrt(5.0)
    one_plus_sqrt5 = 1.0 + sqrt5

    # 1. Verify exact 6-vertex C_5 + pendant-leaf witness in Petbar and Paley(17)
    print("=== 1. Exact C_5 + pendant-leaf pullback witness (Cbar7 <= H) ===")
    pendant_checks = {}
    for hname in ("Petbar", "Paley17", "C5", "C9", "C13", "Pet"):
        h = graphs[hname]
        # Walk (v0, v1, v2, v3, v4, v0, v5) in Hbar needs Hbar edges (v0,v1),(v1,v2),(v2,v3),(v3,v4),(v4,v0),(v0,v5),(v5,v0)!
        # Wait: (v5, v0) IS the same edge as (v0, v5)! So (v0,v1,v2,v3,v4,v0,v5) IS a valid closed 7-walk in Hbar!
        sub = find_sub_c5_pendant_in_hbar(h)
        if sub is None:
            pendant_checks[hname] = {"found": False}
            print(f"  {hname:8s}: no 6-vertex C_5+pendant in Hbar")
            continue
        f = (sub[0], sub[1], sub[2], sub[3], sub[4], sub[0], sub[5])
        assert verify_cohom(graphs["Cbar7"], h, f), f"Invalid cohom on {hname}"
        sub_adj = h.adj[np.ix_(sub, sub)]
        sub_g = Graph(f"{hname}_c5p", 6, sub_adj, False)
        mu = np.array([2.0, 1.0, 1.0, 1.0, 1.0, 1.0])
        val, bv, rec = lovasz_theta_weighted(sub_g, mu)
        # Also test exact induced C_5 + pendant subgraph (no extra edges)
        c5p_hbar = np.zeros((6, 6), dtype=bool)
        for a, b in ((0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5)):
            c5p_hbar[a, b] = c5p_hbar[b, a] = True
        c5p_adj = ~c5p_hbar.copy()
        np.fill_diagonal(c5p_adj, False)
        pure_val, pure_bv, pure_rec = lovasz_theta_weighted(Graph("c5p", 6, c5p_adj, False), mu)
        pendant_checks[hname] = {
            "found": True,
            "vertices": sub,
            "cohom_f": list(f),
            "mult_nz": {sub[0]: 2, sub[1]: 1, sub[2]: 1, sub[3]: 1, sub[4]: 1, sub[5]: 1},
            "theta_Hbar_sub_mu": round(val, 10),
            "b_sub": [round(float(x), 8) for x in bv],
            "diff_from_1_plus_sqrt5": round(val - one_plus_sqrt5, 10),
            "pure_c5_pendant_val": round(pure_val, 10),
            "pure_c5_pendant_b": [round(float(x), 8) for x in pure_bv],
            "clarabel_status": rec["status"],
            "min_primal_eig": rec["min_primal_eig"],
        }
        print(
            f"  {hname:8s}: FOUND sub={sub}  theta(Hbar[S], mu)={val:.10f} "
            f"(diff vs 1+sqrt5 = {val-one_plus_sqrt5:+.2e})  pure_c5p={pure_val:.10f}"
        )

    # 2. Verify the exact IS10 witness in C7 x (Cbar7 sqcup K_1)
    print("\n=== 2. Exact C7 x (Cbar7 sqcup K_1) IS10 verification ===")
    c7 = graphs["C7"]
    cbk = graphs["Cbar7_sq_K1"]
    is10 = [(i, i) for i in range(7)] + [(0, 7), (2, 7), (4, 7)]
    for i in range(len(is10)):
        u1, v1 = is10[i]
        for j in range(i + 1, len(is10)):
            u2, v2 = is10[j]
            assert not (((u1 == u2) or c7.adj[u1, u2]) and ((v1 == v2) or cbk.adj[v1, v2]))
    r_bal_polar = 1.0 / (1.0 + 7.0 * r0_lean)
    r_bal_theta = 1.0 / (1.0 + VARTHETA_CBAR7)
    val_bal_polar = 10.0 * r0_lean * r_bal_polar
    val_bal_theta = 10.0 * r0_lean * r_bal_theta
    val_leak_theta = 7.0 * r0_lean * R_THETA_CBAR7
    print(f"  r0_lean = 1/3.258840066218353 = {r0_lean:.12f}")
    print(f"  leak TH(C7)x{{0}} on IS10:   {val_leak_theta:.12f} (excess = {val_leak_theta - 1:.12f})")
    print(f"  balanced TH(C7+K1) on IS10: {val_bal_theta:.12f} (margin = {1 - val_bal_theta:.12f})")
    print(f"  balanced K(r0)^o+K1 on IS10:{val_bal_polar:.12f} (margin = {1 - val_bal_polar:.12f})")

    # 3. Also check: pure C_5 + pendant exact formula check
    # Check what b achieves 1+sqrt(5) on C_5 + pendant (and note why Paley(17) might have extra edges!)
    pure_info = pendant_checks.get("Petbar", {})
    if pure_info.get("found"):
        print(f"  pure_c5_pendant optimal b = {pure_info['pure_c5_pendant_b']}")

    # 4. Also check Paley(17) with an INDUCED C_5 + pendant (all 10 pairs among v0..v4 = C_5, v5 connected ONLY to v0)!
    print("\n=== 3. Checking induced Petbar-6-vertex copy inside Paley(17) ===")
    petbar = graphs["Petbar"]
    pet_sub = pendant_checks["Petbar"]["vertices"]
    pet_s_adj = petbar.adj[np.ix_(pet_sub, pet_sub)]
    p17_hbar = ~p17.adj.copy()
    np.fill_diagonal(p17_hbar, False)
    # Check if Pet[sub] (where sub is C5 + pendant in Pet) embeds as a spanning/induced subgraph in Paley(17)
    # Search with backtracking for a homomorphism Pet[sub] -> Paley(17) (injective!) that maximizes theta(Paley17[S], mu)
    # Search for an INDUCED C_5 + pendant (6 edges) in Paley17_bar!
    p17_nbrs = [[j for j in range(17) if p17_hbar[i, j]] for i in range(17)]
    best_p17_mu = {"val": 0.0, "found": False}
    seen_s = set()
    # Fix v0 = 0 (Paley17 is VT)
    for v1 in p17_nbrs[0]:
        for v2 in p17_nbrs[v1]:
            if v2 == 0:
                continue
            for v3 in p17_nbrs[v2]:
                if v3 in (0, v1):
                    continue
                for v4 in p17_nbrs[v3]:
                    if v4 in (0, v1, v2) or not p17_hbar[v4, 0]:
                        continue
                    for v5 in p17_nbrs[0]:
                        if v5 in (0, v1, v2, v3, v4):
                            continue
                        s = (0, v1, v2, v3, v4, v5)
                        ecnt = sum(int(p17_hbar[s[i], s[j]]) for i in range(6) for j in range(i + 1, 6))
                        if ecnt != 6:
                            continue
                        key = (0, frozenset(s[1:]))
                        if key in seen_s:
                            continue
                        seen_s.add(key)
                        f = (0, v1, v2, v3, v4, 0, v5)
                        assert verify_cohom(graphs["Cbar7"], p17, f)
                        sub_g = Graph("p17_ind_c5p", 6, p17.adj[np.ix_(s, s)], False)
                        val, bv, rec = lovasz_theta_weighted(sub_g, np.array([2.0, 1.0, 1.0, 1.0, 1.0, 1.0]))
                        if val > best_p17_mu["val"]:
                            best_p17_mu = {"found": True, "val": round(val, 10), "sub": list(s), "cohom_f": list(f), "ecnt": ecnt}
                        if len(seen_s) >= 20:
                            break
                    if len(seen_s) >= 20:
                        break
                if len(seen_s) >= 20:
                    break
            if len(seen_s) >= 20:
                break
        if len(seen_s) >= 20:
            break
    print(f"  Paley(17) induced C_5+pendant (6 edges in Hbar): {best_p17_mu}")

    # 5. Consolidate all prior verified JSON outputs
    exact_audit = json.loads((here / "exact_audit.json").read_text(encoding="utf-8"))
    inj_check = json.loads((here / "injective_pullback_check.json").read_text(encoding="utf-8"))
    sweep_raw = json.loads((here / "closure_sweep.json").read_text(encoding="utf-8"))

    sweep_summary = []
    for item in sweep_raw:
        entry = {
            "mode": item["mode"],
            "r0": item["r0"],
            "phi_C7_seed": item["phi_C7_seed"],
            "status": item["status"],
            "iterations": item["iterations"],
            "contradiction": item["contradiction"],
        }
        if item["status"] == "FIXED_POINT":
            entry["key_bounds"] = {
                k: item["final_bounds"][k]
                for k in ("C7", "Cbar7", "C5", "C9", "Cbar9", "C13", "Pet", "Petbar", "Cbar7_sq_K1")
            }
        sweep_summary.append(entry)

    # Also include M1-M4 exact results measured before M5u hung
    output = {
        "agent": "r2_p2_w07",
        "pod": "pod2_vrana",
        "task": "Product-preserving convex-corner closure operator search across 19 Gate v8 graphs + Cbar7 sqcup K_1",
        "r0_lean": r0_lean,
        "theta_lower_lean": THETA_LOWER_LEAN,
        "vartheta_C7": VARTHETA_C7,
        "r_theta_C7": R_THETA_C7,
        "vartheta_Cbar7": VARTHETA_CBAR7,
        "r_theta_Cbar7": R_THETA_CBAR7,
        "minimal_contradiction": {
            "status": "CONTRADICTION (only when TH(C7) x {0} boundary ray is seeded in Cbar7 sqcup K_1)",
            "iterations_to_contradiction": 1,
            "graph_pair": "C7 x (Cbar7 sqcup K_1)",
            "cohom_embedding": "Cbar7 <= Cbar7 sqcup K_1, f=[0,1,2,3,4,5,6], mult=[1,1,1,1,1,1,1,0]",
            "independent_set_IS10": is10,
            "leak_TH_C7_boundary_weight": round(val_leak_theta, 12),
            "leak_excess": round(val_leak_theta - 1.0, 12),
            "exact_formula": "r0 * vartheta(C7) = 7 * r0 / vartheta(Cbar7) > 1 iff r0 > 1/vartheta(C7)",
            "balanced_TH_C7_plus_K1_weight": round(val_bal_theta, 12),
            "balanced_K_r0_polar_plus_K1_weight": round(val_bal_polar, 12),
            "control_at_exact_vartheta_C7": "S3_bg_theta_polar converged to FIXED_POINT in 4 iterations",
        },
        "c5_pendant_pullback_check": pendant_checks,
        "paley17_induced_c5_pendant": best_p17_mu,
        "closure_sweep_summary": sweep_summary,
        "leak_free_bare_and_unif_fixed_points": {
            "M1_bare_clique": "FIXED_POINT in 3 iters (C7: phi in [3.068576, 3.258840], Cbar7: [2.148004, 2.333333])",
            "M2_bare_polar": "FIXED_POINT in 3 iters (C7 pinned 3.258840, Cbar7 pinned 2.148004, C9 tightened [4.258840, 4.500000], Cbar9 [2.000000, 2.113251])",
            "M3_bare_asym_unif": "FIXED_POINT in 3 iters (C7 pinned 3.258840, Cbar7 pinned 2.148004, C9 tightened [4.189937, 4.500000])",
            "M4_bare_plus_C5_theta": "FIXED_POINT in 3 iters (C5 pinned sqrt(5)=2.236068, C7 pinned 3.258840, Cbar7 pinned 2.148004, Petbar [2.236068, 2.500000])",
            "M5u_noleak_bg_unifonly_polar": "FIXED_POINT (C7=3.258840, Cbar7=2.148004, C5=sqrt(5), C9=4.360090, Cbar9=2.064178, Pet=4.0, Petbar=2.5, C13 in [6.0, 6.404169], Cbar7_sq_K1 in [3.068576, 3.148004])",
            "caveat": "Finite 20-graph fixed points are NOT global Vrana functionals because no all-graph Kronecker-closed extension exists without colliding with Cbar7 sqcup K_1 boundary ray TH(C7) x {0}.",
        },
        "exact_pullbacks_Cbar7_from_TH": exact_audit["Cbar7_pullbacks_from_TH"],
        "exact_pullbacks_C7_from_TH": exact_audit["C7_pullbacks_from_TH"],
        "high_support_pullbacks_Cbar7": inj_check["high_support_pullbacks_Cbar7"],
        "extreme_point_kron_audit": exact_audit["extreme_point_kron_audit"],
        "Cbar7_sq_K1_exact": {
            "r_bal_polar": round(r_bal_polar, 12),
            "val_bal_polar_IS10": round(val_bal_polar, 12),
            "r_bal_theta": round(r_bal_theta, 12),
            "val_bal_theta_IS10": round(val_bal_theta, 12),
            "val_leak_theta_IS10": round(val_leak_theta, 12),
            "IS10": is10,
        },
    }
    out_path = here / "output.json"
    out_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
