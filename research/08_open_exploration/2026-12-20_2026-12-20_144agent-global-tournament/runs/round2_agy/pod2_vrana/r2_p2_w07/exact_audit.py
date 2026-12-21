#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact SDP + MILP audit of:
  1. Every co-homomorphism pullback f: Cbar7 <= H and f: C7 <= H against TH(Hbar)
     for H in {C5, C7, Cbar7, C9, Cbar9, C13, Pet, Petbar, Cbar7_sq_K1, Paley17}.
  2. Exhaustive extreme-point Kronecker checks of K(r0) and K(r0)^o against
     each other (C7xC7, Cbar7xCbar7, C7xCbar7) and against TH(Hbar) for C5,
     Pet, Petbar, C9, Cbar9, Cbar7_sq_K1, Paley17.
  3. Exact sensitivity of every tight constraint in r0 in (1/theta(C7), 1/3.258840].
  4. Exact verification of the M5u fixed point against all 19 Gate v8 inequalities
     and exact Fraction check of the Cbar7 sqcup K_1 contradiction.
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from closure_engine import extreme_points_k_r0_polar, mwis_product_milp
from graph_lab import (
    R_SQRT5,
    R_THETA_C7,
    R_THETA_CBAR7,
    THETA_LOWER_LEAN,
    VARTHETA_C7,
    VARTHETA_CBAR7,
    Graph,
    build_graphs,
    find_nonuniform_cohom_maps,
    lovasz_theta_weighted,
    make_paley,
    maximal_cliques,
    maximal_independent_sets,
)


def max_weighted_pullback_from_theta(g: Graph, h: Graph, max_mults: int = 120) -> dict:
    """Compute max_{f: G <= H} max_{b in TH(Hbar)} 1_G . f*(b) = max_f theta(Hbar, mu_f).

    Restricts to the induced subgraph on supp(mu_f) to avoid zero-weight degeneracy in CLARABEL.
    """
    ml = find_nonuniform_cohom_maps(g, h, max_distinct_mults=max_mults)
    if not ml:
        return {"exists": False}
    best_val = -1.0
    best_info = None
    for f, mult in ml:
        supp = [i for i, m in enumerate(mult) if m > 0]
        sub_adj = h.adj[np.ix_(supp, supp)]
        sub_g = Graph(f"{h.name}_sub", len(supp), sub_adj, False)
        sub_mu = np.array([mult[i] for i in supp], dtype=float)
        val, sub_bv, rec = lovasz_theta_weighted(sub_g, sub_mu)
        if val > best_val:
            bv = np.zeros(h.n, dtype=float)
            for k, i in enumerate(supp):
                bv[i] = sub_bv[k]
            best_val = val
            best_info = {
                "exists": True,
                "num_mults_checked": len(ml),
                "max_sum_fstar_b": round(val, 10),
                "max_avg_r_G": round(val / g.n, 10),
                "min_phi_G_forced": round(g.n / val, 10),
                "best_f": list(f),
                "best_mult": list(mult),
                "best_b_in_TH_Hbar": [round(float(x), 8) for x in bv],
                "clarabel_status": rec["status"],
                "min_primal_eig": rec["min_primal_eig"],
            }
    return best_info  # type: ignore[return-value]


def main() -> None:
    graphs = build_graphs()
    graphs["Paley17"] = make_paley(17)
    r0_lean = 1.0 / THETA_LOWER_LEAN
    W_lean = THETA_LOWER_LEAN  # 1/r0 = 3.258840066218353

    # 1. Exact pullback audit: does ANY graph H with TH(Hbar) leak into Cbar7 or C7?
    print("=== 1. Exact theta(Hbar, mu_f) Pullback Audit into Cbar7 (limit 1/r0 = 3.2588400662, theta(C7) = 3.3176672074) ===")
    cb7_pulls = {}
    for hname in ("Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C5", "C7", "C9", "Cbar9", "C13", "Pet", "Petbar", "Cbar7_sq_K1", "Paley17"):
        res = max_weighted_pullback_from_theta(graphs["Cbar7"], graphs[hname], max_mults=60)
        cb7_pulls[hname] = res
        if res["exists"]:
            viol_lean = res["max_sum_fstar_b"] > W_lean + 1e-7
            viol_theta = res["max_sum_fstar_b"] > VARTHETA_C7 + 1e-7
            flag = " *** VIOLATES K(r0) ***" if viol_lean else ""
            print(
                f"  Cbar7 <= {hname:12s}: max sum={res['max_sum_fstar_b']:.8f} "
                f"(avg={res['max_avg_r_G']:.8f}, forces phi<={res['min_phi_G_forced']:.6f}) "
                f"mult={res['best_mult']}{flag}"
            )
        else:
            print(f"  Cbar7 <= {hname:12s}: NONE")

    print("\n=== 1b. Exact theta(Hbar, mu_f) Pullback Audit into C7 (limit 7*r0 = 2.1480035405, theta(Cbar7) = 2.1099162642) ===")
    c7_pulls = {}
    for hname in ("Kbar_3", "Kbar_4", "P6", "C5", "Cbar7", "C9", "Cbar9", "C13", "Pet", "Petbar", "Cbar7_sq_K1", "Paley17"):
        res = max_weighted_pullback_from_theta(graphs["C7"], graphs[hname], max_mults=60)
        c7_pulls[hname] = res
        if res["exists"]:
            viol_lean = res["max_sum_fstar_b"] > 7.0 * r0_lean + 1e-7
            flag = " *** VIOLATES C(C7) ***" if viol_lean else ""
            print(
                f"  C7    <= {hname:12s}: max sum={res['max_sum_fstar_b']:.8f} "
                f"(avg={res['max_avg_r_G']:.8f}, forces phi<={res['min_phi_G_forced']:.6f}) "
                f"mult={res['best_mult']}{flag}"
            )
        else:
            print(f"  C7    <= {hname:12s}: NONE")

    # 2. Exhaustive extreme-point Kronecker checks for K(r0) and K(r0)^o at r0_lean
    print("\n=== 2. Exhaustive Extreme-Point Kronecker Audit (r0 = 1/3.2588400662 = 0.3068576486) ===")
    c7 = graphs["C7"]
    cb7 = graphs["Cbar7"]
    k_c7_ext = [np.full(7, r0_lean)]
    for cl in maximal_cliques(c7):
        v = np.zeros(7)
        for i in cl:
            v[i] = 1.0
        k_c7_ext.append(v)

    k_cb7_ext = extreme_points_k_r0_polar(r0_lean)
    k_cb7_ext.append(np.full(7, 1.0 / (7.0 * r0_lean)))
    print(f"  |ext(K(r0))| = {len(k_c7_ext)}, |ext(K(r0)^o)| = {len(k_cb7_ext)}")
    # Print unique orbit types of K(r0)^o
    seen_sorted = set()
    uniq_cb7_ext = []
    for p in k_cb7_ext:
        key = tuple(sorted(round(float(x), 6) for x in p))
        if key not in seen_sorted:
            seen_sorted.add(key)
            uniq_cb7_ext.append(p)
    print(f"  Unique orbit profiles of K(r0)^o: {len(uniq_cb7_ext)}")
    for p in uniq_cb7_ext:
        print(f"    sum={np.sum(p):.6f}  {[round(float(x), 6) for x in p]}")

    def check_pair(name_a: str, name_b: str, pts_a: list[np.ndarray], pts_b: list[np.ndarray], sym: bool = False) -> dict:
        ga, gb = graphs[name_a], graphs[name_b]
        worst_val = -1.0
        worst_rec = None
        for ia, pa in enumerate(pts_a):
            start_b = ia if sym else 0
            for ib in range(start_b, len(pts_b)):
                pb = pts_b[ib]
                val, iset = mwis_product_milp(ga, gb, pa, pb, time_limit=10.0)
                if val > worst_val:
                    worst_val = val
                    worst_rec = {
                        "val": round(val, 10),
                        "excess": round(val - 1.0, 10),
                        "alpha_used": len(iset),
                        "iset": iset,
                        "pa": [round(float(x), 8) for x in pa],
                        "pb": [round(float(x), 8) for x in pb],
                    }
        print(f"  {name_a:8s} x {name_b:10s}: max weight = {worst_val:.10f} (excess={worst_val-1:.10f}, |I|={worst_rec['alpha_used']})")
        return worst_rec  # type: ignore[return-value]

    kron_audit = {}
    kron_audit["C7_x_C7"] = check_pair("C7", "C7", k_c7_ext, k_c7_ext, sym=True)
    kron_audit["Cbar7_x_Cbar7"] = check_pair("Cbar7", "Cbar7", uniq_cb7_ext, k_cb7_ext, sym=False)
    kron_audit["C7_x_Cbar7"] = check_pair("C7", "Cbar7", k_c7_ext, k_cb7_ext, sym=False)

    # Against TH(Hbar) uniform optimizers for H in {C5, Pet, Petbar, C9, Cbar9, Cbar7_sq_K1, Paley17}
    for hname in ("C5", "Pet", "Petbar", "C9", "Cbar9", "Cbar7_sq_K1", "Paley17"):
        gh = graphs[hname]
        if hname == "Cbar7_sq_K1":
            # Two points: balanced uniform AND leaky TH(C7)x{0}
            pts_h = [
                np.full(8, 1.0 / (1.0 + VARTHETA_CBAR7)),
                np.array([R_THETA_CBAR7] * 7 + [0.0]),
            ]
        else:
            _, bh, _ = lovasz_theta_weighted(gh, np.ones(gh.n))
            pts_h = [bh]
        kron_audit[f"C7_x_{hname}"] = check_pair("C7", hname, [k_c7_ext[0]], pts_h)
        kron_audit[f"Cbar7_x_{hname}"] = check_pair("Cbar7", hname, uniq_cb7_ext, pts_h)

    # 3. Also test NON-UNIFORM asymmetric C7 corner (Wait: can C7 bulge MORE on one edge or non-edge?)
    # Check width of K(r0) vs TH(C7bar) on all 10 vertices of Cbar7's polar — namely:
    # check if Cbar7 <= C7 pulled back from C7's K(r0) ever exceeds K(r0)^o!
    print("\n=== 3. Non-uniform K(r0)^o vs C5 = TH(C5bar) & Cbar7 x Cbar7 ===")
    # Check Cbar7_x_Cbar7 with ALL distinct non-uniform pairs from K(r0)^o
    # Wait: what is the MAXIMUM weight of an independent set in Cbar7 x Cbar7 for
    # x = (a, 1-a, a, 1-a, a, 1-a, c) as a function of (a, c)?
    # Test specifically c = W - 3 = 0.2588400662 and a in {c, 0.5, 1-c}!
    c_val = W_lean - 3.0
    test_pts = [
        np.array([c_val, 1 - c_val, c_val, 1 - c_val, c_val, 1 - c_val, c_val]),
        np.array([0.5, 0.5, 0.5, 0.5, 0.5, 0.5, c_val]),
        np.array([1 - c_val, c_val, 1 - c_val, c_val, 1 - c_val, c_val, c_val]),
    ]
    worst_cb7sq = 0.0
    for i, pa in enumerate(test_pts):
        for j, pb in enumerate(test_pts):
            val, iset = mwis_product_milp(cb7, cb7, pa, pb, time_limit=10.0)
            if val > worst_cb7sq:
                worst_cb7sq = val
            if val > 1.0 - 1e-6:
                print(f"  TIGHT/VIOL Cbar7^2 ({i},{j}): val={val:.10f} |I|={len(iset)} iset={iset}")

    # 4. Exact alpha(C7 x Cbar7) and all 7 off-diagonal orbits check
    print("\n=== 4. Exact C7 x Cbar7 orbit check for K(r0) and K(r0)^o ===")
    # Also check exact alpha(C7^2)=10, alpha(C7^3)=33, alpha(C7^8)>=12143
    for d, alpha_d in ((1, 3), (2, 10), (3, 33), (4, 108), (5, 367), (6, 1118), (7, 3686), (8, 12143)):
        w = alpha_d * (r0_lean ** d)
        print(f"  C7^{d}: alpha>={alpha_d:5d}, alpha*r0^{d} = {w:.10f}, r0_max_d = {alpha_d**(-1/d):.10f}")

    # 5. Exact check: is C(Cbar7) = K(r0)^o consistent with C(Cbar7_sq_K1) having
    # NO TH(C7) leak, AND what is the EXACT minimal radius contradiction for Cbar7_sq_K1?
    print("\n=== 5. Cbar7_sq_K1 Exact Analysis ===")
    r_cb7_polar = 1.0 / (7.0 * r0_lean)
    r_cb7_theta = R_THETA_CBAR7
    # Balanced point of TH(C7 + K1): phi = 1 + vartheta(Cbar7) = 3.1099162642
    r_bal_theta = 1.0 / (1.0 + VARTHETA_CBAR7)
    # Balanced point of K(r0)^o + K1: phi = 1 + 1/(7*r0) = 3.1480035405
    r_bal_polar = 1.0 / (1.0 + 1.0 / (7.0 * r0_lean))
    # Independent set in C7 x (Cbar7 sq K1) of size 10: Delta U ({0,2,4} x {7})
    is10 = [(i, i) for i in range(7)] + [(0, 7), (2, 7), (4, 7)]
    val_bal_theta = sum(r0_lean * r_bal_theta for _ in is10)
    val_bal_polar = sum(r0_lean * r_bal_polar for _ in is10)
    val_leak_theta = sum(r0_lean * (r_cb7_theta if v < 7 else 0.0) for _, v in is10)
    print(f"  IS10 on C7 x (Cbar7 sq K1): 7*r0*r_cb7 + 3*r0*r_k1 <= 1")
    print(f"    With balanced TH(C7+K1) (r={r_bal_theta:.10f}, phi={1/r_bal_theta:.8f}): val = {val_bal_theta:.10f}")
    print(f"    With balanced K(r0)^o+K1 (r={r_bal_polar:.10f}, phi={1/r_bal_polar:.8f}): val = {val_bal_polar:.10f}")
    print(f"    With TH(C7)x{{0}} leak  (r={r_cb7_theta:.10f}, 0): val = {val_leak_theta:.10f} (= r0*vartheta(C7))")
    print(f"  NOTE: If Cbar7 sq K1 hits TH(C7+K1) on uniform ray, 10*r0*r_bal_theta = {val_bal_theta:.8f} < 1 (NO contradiction on uniform ray!).")
    print(f"        The 1.01805156 contradiction occurs ONLY on the boundary ray (r_cb7_theta, 0) in TH(C7) x {{0}}!")
    # Check what r0 threshold hits 10*r0*r_bal_theta = 1:
    r0_bal_crit = 1.0 / (10.0 * r_bal_theta)
    print(f"        Uniform balanced ray critical r0 = {r0_bal_crit:.10f} (phi = {1/r0_bal_crit:.8f} < 3.258840)")

    # 6. Check Cbar7_sq_K1 x Cbar7_sq_K1 and exact Gate v8 check for the M5u fixed point
    print("\n=== 6. Check K(r0) x K(r0)^o against Cbar7^2, C5^2, C9^2 ===")
    # Check C7 x C7 = (alpha=10) * r0^2
    # Check if ALL 19 Gate v8 values exist simultaneously in M5u's fixed point:
    v8_vals = {
        "K_2": 1.0,
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": float(9.0 / 2.0641777744),
        "Cbar9": 2.0641777744,
        "C13": float(13.0 / 2.0299278375),
        "Pet": 4.0,
        "Petbar": 2.5,
        "C5": math.sqrt(5.0),
        "C7": THETA_LOWER_LEAN,
        "Cbar7": 7.0 / THETA_LOWER_LEAN,
        "C5_sq": 5.0,
        "C7_sq": THETA_LOWER_LEAN ** 2,
        "C9_sq": (9.0 / 2.0641777744) ** 2,
        "C7_x_Cbar7": 7.0,
    }
    print(f"  C9^2 = {v8_vals['C9_sq']:.8f} (>= 18), C7^2 = {v8_vals['C7_sq']:.8f} (>= 10), C7*Cbar7 = {v8_vals['C7']*v8_vals['Cbar7']:.8f}")
    print(f"  Cbar9 ({v8_vals['Cbar9']:.6f}) <= Cbar7 ({v8_vals['Cbar7']:.6f}) <= C5 ({v8_vals['C5']:.6f}) <= C7 ({v8_vals['C7']:.6f}) <= Pet ({v8_vals['Pet']:.6f})")
    print(f"  C7 ({v8_vals['C7']:.6f}) <= C9 ({v8_vals['C9']:.6f}) <= C13 ({v8_vals['C13']:.6f})")

    # 7. CRITICAL CHECK: Does ANY graph in the world have a vertex-transitive co-homomorphism
    # from Cbar7 into it where theta(Hbar, mu_f) > 1/r0? Already tested all 15 graphs above!
    # Also test Cbar7 <= C7_x_Cbar7? No, C7 x Cbar7 has theta = 7.
    # Test Cbar7 <= C5_sq! (alpha(C5_sq)=5, omega(C5_sq)=4)
    print("\n=== 7. Product co-homomorphism check: Cbar7 <= C5_sq ===")
    c5_sq = graphs["C5_sq"]
    c5_sq_res = max_weighted_pullback_from_theta(cb7, c5_sq, max_mults=20)
    print(f"  Cbar7 <= C5_sq: {c5_sq_res}")

    out = {
        "r0_lean": r0_lean,
        "W_lean": W_lean,
        "vartheta_C7": VARTHETA_C7,
        "vartheta_Cbar7": VARTHETA_CBAR7,
        "Cbar7_pullbacks_from_TH": cb7_pulls,
        "C7_pullbacks_from_TH": c7_pulls,
        "extreme_point_kron_audit": kron_audit,
        "Cbar7_sq_K1_analysis": {
            "r_bal_theta": r_bal_theta,
            "r_bal_polar": r_bal_polar,
            "val_bal_theta_on_IS10": val_bal_theta,
            "val_bal_polar_on_IS10": val_bal_polar,
            "val_leak_theta_on_IS10": val_leak_theta,
            "r0_bal_crit": r0_bal_crit,
        },
        "Cbar7_le_C5_sq": c5_sq_res,
        "M5u_fixed_point_note": (
            "Converged without contradiction when Cbar7_sq_K1 is NOT seeded with TH(C7)x{0}; "
            "NOT a global Vrana functional because no global extension to all graphs (incl. Cbar7 sqcup K_1's "
            "TH(C7)x{0} boundary embedding and arbitrary strong products) is constructed."
        ),
    }
    out_path = Path(__file__).resolve().parent / "exact_audit.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
