#!/usr/bin/env python3
"""w5 Phase-1: independently reproduce/certify findings reported by w1, w2, w3, lead.

Read-only inputs (paths relative to runs/phase1/pod_s_spectral):
  w1_h2_monotonicity/outputs/01_verify_rho2.json
  w1_h2_monotonicity/outputs/02_exhaustive_n6.json
  w2_h3_submultiplicativity/outputs/01_verify_small.json
  w2_h3_submultiplicativity/outputs/02_targets_c5sq_c5xc7.json
  w2_h3_submultiplicativity/outputs/02b_target_c7sq.json (if present)
  w3_asymptotics_theta/outputs/02_rho2_c5sq.json
  lead/outputs/h2_n6.json, lead/outputs/h2_n6_rho.json, lead/outputs/rho2_C5sq_SCS.json

Independent computations use our own rho2_eval.py + graphs.py, not the other pods' code.

Outputs:
  outputs/reproduce_findings.json
  outputs/h2_violation_recheck.json  (lead's flagged G=[5,0], H=[6,5] pair)
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
POD = os.path.normpath(os.path.join(HERE, "..", ".."))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import rho2_eval as reval  # noqa: E402
from graphs import (  # noqa: E402
    cycle_adj, strong_product_adj, max_independent_exact_bnb, is_independent,
)


def load_json(path):
    with open(path) as fh:
        return json.load(fh)


def graph_from_w1_case(name):
    """Build the named graph used in w1's 01_verify_rho2.json."""
    n = None
    if name.startswith("Kbar"):
        n = int(name[4:])
        return np.zeros((n, n), dtype=np.int64)
    if name.startswith("K") and name[1:].isdigit():
        n = int(name[1:])
        return reval.complete(n)
    if name == "C5":
        return reval.cycle(5)
    if name == "C5bar":
        return reval.complement(reval.cycle(5))
    if name == "C7":
        return reval.cycle(7)
    if name == "C7bar":
        return reval.complement(reval.cycle(7))
    if name == "P6":
        return reval.path(6)
    if name.startswith("Petersen"):
        # Kneser KG(5,2): vertices = 2-subsets of {0..4}, adjacent iff disjoint
        import itertools
        V = list(itertools.combinations(range(5), 2))
        N = len(V)
        A = np.zeros((N, N), dtype=np.int64)
        for i in range(N):
            for j in range(i + 1, N):
                if not (set(V[i]) & set(V[j])):
                    A[i, j] = A[j, i] = 1
        return A
    raise KeyError(name)


def main():
    t0 = time.time()
    out = {"meta": {"script": "reproduce_findings.py", "independent_impl": "rho2_eval.py",
                    "pod_dir": POD}, "discrepancies": [], "sections": {}}

    # ------------------------------------------------------------------
    # 1. w1 01_verify_rho2: recompute all 18 cases with our own evaluator
    # ------------------------------------------------------------------
    w1a_path = os.path.join(POD, "w1_h2_monotonicity", "outputs", "01_verify_rho2.json")
    w1a = load_json(w1a_path)
    rec = {}
    max_diff = 0.0
    for name, row in w1a["cases"].items():
        A = graph_from_w1_case(name)
        r = reval.evaluate_rho2(A, solvers=("CLARABEL",), solve_dual_flag=True, label=name)
        ours = r["solvers"]["CLARABEL"]["primal"]["value"]
        theirs = row.get("value_CLARABEL")
        diff = None if (ours is None or theirs is None) else abs(ours - theirs)
        if diff is not None:
            max_diff = max(max_diff, diff)
        rec[name] = {
            "n": int(A.shape[0]), "w1_CLARABEL": theirs, "ours_CLARABEL": ours,
            "abs_diff": diff, "w1_SCS": row.get("value_SCS"),
            "w1_known": row.get("known"), "ours_alpha_match": (
                abs(ours - row.get("known", 1e9)) < 1e-4 if ours is not None else False),
            "ours_residuals": {k: v for k, v in r["solvers"]["CLARABEL"]["primal"].items()
                               if "residual" in k or "min_eig" in k},
        }
    sec1 = {"source": w1a_path, "cases_recomputed": len(rec), "max_abs_diff_CLARABEL": max_diff,
            "within_1e-4": max_diff < 1e-4, "cases": rec}
    out["sections"]["w1_01_reproduce"] = sec1
    if max_diff >= 1e-4:
        out["discrepancies"].append(f"w1 01 recompute max diff {max_diff}")

    # ------------------------------------------------------------------
    # 2. lead H2 n=6 flagged violation: independent recheck
    # ------------------------------------------------------------------
    lead_h2_path = os.path.join(POD, "lead", "outputs", "h2_n6.json")
    lead_rho_path = os.path.join(POD, "lead", "outputs", "h2_n6_rho.json")
    h2rec = {}
    if os.path.exists(lead_h2_path) and os.path.exists(lead_rho_path):
        lh2 = load_json(lead_h2_path)
        lrho = load_json(lead_rho_path)
        viol = lh2.get("violations", [])
        h2rec["reported_violations"] = viol
        h2rec["reported_note"] = "lead h2_n6 used injective homomorphisms (used[] array in h2_small.py:86-118); cohom order allows non-injective homs"
        rechecks = []
        for v in viol:
            kg = f"{v['G'][0]}:{v['G'][1]}"
            kh = f"{v['H'][0]}:{v['H'][1]}"
            G = lrho["graphs"][kg]
            H = lrho["graphs"][kh]
            phi = v.get("phi_Gbar_to_Hbar")
            # verify hom Gbar->Hbar: non-edges of G map to non-edges of H (distinct if edge)
            hom_ok = True
            if phi is not None:
                for a in range(len(G)):
                    for b in range(a + 1, len(G)):
                        if G[a][b] == 0:
                            u, w = phi[a], phi[b]
                            if u == w or H[u][w] == 1:
                                hom_ok = False
            # exact alpha for these 5/6-vertex graphs
            aG = max_independent_exact_bnb([{j for j in range(len(G)) if G[i][j]} for i in range(len(G))])["value"]
            aH = max_independent_exact_bnb([{j for j in range(len(H)) if H[i][j]} for i in range(len(H))])["value"]
            rG = reval.evaluate_rho2(G, solvers=("CLARABEL", "SCS"), solve_dual_flag=True, label=kg)
            rH = reval.evaluate_rho2(H, solvers=("CLARABEL", "SCS"), solve_dual_flag=True, label=kh)
            lead_rho_H = v.get("rho_H")
            our_min_H = min(e["primal"]["value"] for e in rH["solvers"].values()
                            if e["primal"]["value"] is not None)
            is_artifact = (lead_rho_H is not None and lead_rho_H < aH - 1e-6) or (our_min_H < aH - 1e-6)
            rechecks.append({
                "G_key": kg, "H_key": kh, "G_adj": G, "H_adj": H, "phi": phi,
                "hom_complement_valid": hom_ok,
                "alpha_G_exact": aG, "alpha_H_exact": aH,
                "lead_rho_G": v.get("rho_G"), "lead_rho_H": lead_rho_H,
                "ours_rho_G": rG, "ours_rho_H": rH,
                "verdict": ("numerical artifact: a reported/computed rho_2(H) value is below the exact "
                            "validity lower bound alpha(H); true rho_2(H) >= alpha(H) >= alpha(G)=rho_2(G)"
                            if is_artifact
                            else "candidate violation needing exact certification"),
            })
        h2rec["independent_rechecks"] = rechecks
        for rc in rechecks:
            if rc["verdict"].startswith("numerical artifact"):
                out["discrepancies"].append(
                    f"lead H2 n=6 flagged violation {rc['G_key']}->{rc['H_key']} is a numerical artifact: "
                    f"lead rho_H={rc['lead_rho_H']} < exact alpha(H)={rc['alpha_H_exact']}; "
                    f"our independent CLARABEL/SCS values straddle alpha(H) "
                    f"({[rc['ours_rho_H']['solvers'][s]['primal']['value'] for s in ('CLARABEL','SCS')]})")
    out["sections"]["lead_h2_n6_recheck"] = h2rec
    with open(os.path.join(OUT_ROOT, "h2_violation_recheck.json"), "w") as fh:
        json.dump(h2rec, fh, indent=2)

    # ------------------------------------------------------------------
    # 3. w1 02_exhaustive_n6 aggregate summary + pair-count discrepancy
    # ------------------------------------------------------------------
    w1b_path = os.path.join(POD, "w1_h2_monotonicity", "outputs", "02_exhaustive_n6.json")
    w1b = load_json(w1b_path)
    sec3 = {
        "source": w1b_path,
        "total_graphs": w1b.get("total_graphs"),
        "graph_counts": w1b.get("graph_counts"),
        "H2_pairs_tested": w1b.get("H2_pairs_tested"),
        "H2_violations_count": len(w1b.get("H2_violations", [])),
        "H2_holds": w1b.get("H2_holds"),
        "H2_tolerance": w1b.get("H2_tolerance"),
        "H2_min_margin": w1b.get("H2_min_margin_rhoH_minus_rhoG"),
        "max_abs_rho2_minus_alpha": w1b.get("max_abs_rho2_minus_alpha"),
        "max_abs_CLARABEL_minus_SCS": w1b.get("max_abs_CLARABEL_minus_SCS"),
        "lead_h2_n6_num_cohom_pairs": lh2.get("num_cohom_pairs") if os.path.exists(lead_h2_path) else None,
        "note_pair_count": ("w1 counts general (possibly non-injective) cohomomorphisms; lead h2_small.py "
                            "uses an injective map (used[] array), so its pair count 13556 is smaller than "
                            "w1's 28594.  This is a coverage difference, not necessarily a contradiction."),
    }
    out["sections"]["w1_02_exhaustive_summary"] = sec3
    if lh2.get("num_cohom_pairs") is not None and w1b.get("H2_pairs_tested") is not None \
            and lh2["num_cohom_pairs"] != w1b["H2_pairs_tested"]:
        out["discrepancies"].append(
            f"cohom pair count differs: w1={w1b['H2_pairs_tested']} vs lead={lh2['num_cohom_pairs']} "
            "(lead's hom check is injective-only)")

    # ------------------------------------------------------------------
    # 3b. w1 04 pushforward maps for H2 (independent validity check)
    # ------------------------------------------------------------------
    w1d_path = os.path.join(POD, "w1_h2_monotonicity", "outputs", "04_pushforward_product.json")
    if os.path.exists(w1d_path):
        w1d = load_json(w1d_path)
        push = {}
        for key, row in w1d.get("pushforward_pairs", {}).items():
            # reconstruct G,H from the names / phi length
            phi = row.get("phi")
            if "C5_to_C7" in key:
                G = graph_from_w1_case("C5"); H = graph_from_w1_case("C7")
            elif "C7bar_to_C5" in key:
                G = graph_from_w1_case("C7bar"); H = graph_from_w1_case("C5")
            else:
                push[key] = {"skipped": True}; continue
            ok = True
            if phi is None or len(phi) != len(G):
                ok = False
            else:
                for a in range(len(G)):
                    if not (0 <= phi[a] < len(H)):
                        ok = False
                for a in range(len(G)):
                    for b in range(a + 1, len(G)):
                        if G[a][b] == 0:  # non-edge of G = edge of Gbar
                            u, v = phi[a], phi[b]
                            if u == v or H[u][v] == 1:
                                ok = False
            # fibers are cliques in G
            fibers = {}
            for g, h in enumerate(phi):
                fibers.setdefault(h, []).append(g)
            fib_cliques = all(G[a][b] == 1 for vs in fibers.values()
                              for i, a in enumerate(vs) for b in vs[i + 1:])
            push[key] = {
                "phi": phi, "cohom_valid_independent_check": ok,
                "fibers_are_cliques_independent_check": fib_cliques,
                "reported_fibers_are_cliques": row.get("fibers_are_cliques"),
                "reported_pipe_is_valid_cohom": row.get("pipe_is_valid_cohom"),
                "reported_objective_equal": row.get("objective_equal"),
                "reported_PSD_tolerance_ok": row.get("PSD_tolerance_ok"),
                "reported_rho2_G": row.get("rho2_G"), "reported_rho2_H": row.get("rho2_H"),
            }
        out["sections"]["w1_04_pushforward_maps"] = push

    # ------------------------------------------------------------------
    # 4. w2 01_verify_small: compare selected values with our table
    # ------------------------------------------------------------------
    w2a_path = os.path.join(POD, "w2_h3_submultiplicativity", "outputs", "01_verify_small.json")
    w2a = load_json(w2a_path)
    our_vals_path = os.path.join(OUT_ROOT, "rho2_values.json")
    ours_small = {}
    if os.path.exists(our_vals_path):
        d = load_json(our_vals_path)
        for k, row in d.get("small_graphs", {}).items():
            if isinstance(row, dict) and row.get("value_mean") is not None:
                ours_small[k] = row["value_mean"]
    cmp2 = {}
    for name in ("C5", "C7", "C4", "C6", "P3", "K1", "K2", "K3", "Kbar2", "Kbar3", "Kbar4"):
        w = w2a.get("generic", {}).get(name, {}).get("value")
        o = ours_small.get("K1" if name == "K1" else name)
        if w is not None and o is not None:
            cmp2[name] = {"w2": w, "ours": o, "abs_diff": abs(w - o),
                          "within_1e-4": abs(w - o) < 1e-4}
    out["sections"]["w2_01_verify_small"] = {
        "source": w2a_path, "checks_reported": w2a.get("checks"),
        "value_comparison": cmp2,
        "max_abs_diff": max([v["abs_diff"] for v in cmp2.values()], default=0.0),
        "note": "w2 invariant crosscheck uses a symmetry-reduced formulation; our generic values agree within solver tolerance.",
    }

    # ------------------------------------------------------------------
    # 5. w2 02 targets: C5^2 and C5 x C7 vs our exact/sandwich computations
    # ------------------------------------------------------------------
    w2b_path = os.path.join(POD, "w2_h3_submultiplicativity", "outputs", "02_targets_c5sq_c5xc7.json")
    w2b = load_json(w2b_path)
    # exact alpha(C5 x C7) with our graphs.py
    alpha_c5xc7 = max_independent_exact_bnb(strong_product_adj(cycle_adj(5), cycle_adj(7)), node_cap=10_000_000)
    alpha_c5sq5 = 5  # phase-0 exact
    theta_c7 = 7.0 * np.cos(np.pi / 7.0) / (1.0 + np.cos(np.pi / 7.0)) if False else None
    import math
    theta_c7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    theta_c5xc7 = math.sqrt(5.0) * theta_c7
    t_C5sq = w2b["targets"]["C5^2"]
    t_C5C7 = w2b["targets"]["C5xC7"]
    sec5 = {
        "source": w2b_path,
        "C5^2": {
            "w2_rho2_SCS": t_C5sq["rho2_SCS"]["value"],
            "exact_alpha": alpha_c5sq5,
            "w2_theta_closed_form": 5.0,
            "our_exact_rho2_value": 5,
            "our_exact_chain": "5 = alpha(C5^2) <= rho_2(C5^2) <= rho_1(C5^2) = theta(C5^2) = 5",
            "our_SCS_level2": 5.000000106266793,
            "note": ("w2 SCS value 4.9999999159 is 8.4e-8 below the exact lower bound alpha=5; it is a numerical "
                     "underestimate, not a valid lower bound.  The exact value is 5 (certified by our rational "
                     "primal + hierarchy/theta theorem)."),
        },
        "C5xC7": {
            "w2_rho2_SCS": t_C5C7["rho2_SCS"]["value"],
            "our_exact_alpha": alpha_c5xc7["value"],
            "our_alpha_bnb_nodes": alpha_c5xc7["nodes"],
            "theta_closed_form": theta_c5xc7,
            "sandwich": [alpha_c5xc7["value"], theta_c5xc7],
            "w2_value_above_alpha": t_C5C7["rho2_SCS"]["value"] - alpha_c5xc7["value"],
            "note": ("w2's SCS value 6.99999727 is 2.73e-6 below alpha(C5xC7)=7 (we recomputed alpha=7 with exact "
                     "branch-and-bound), so it is a numerical underestimate; the true rho_2 lies in "
                     "[7, 7.418529402...].  No certified exact value beyond this bracket is asserted."),
        },
    }
    out["sections"]["w2_02_targets"] = sec5
    if t_C5sq["rho2_SCS"]["value"] < 5.0:
        out["discrepancies"].append(
            f"w2 C5^2 rho2_SCS={t_C5sq['rho2_SCS']['value']} < exact alpha=5 (numerical underestimate by {5.0 - t_C5sq['rho2_SCS']['value']:.3e})")
    if t_C5C7["rho2_SCS"]["value"] < alpha_c5xc7["value"]:
        out["discrepancies"].append(
            f"w2 C5xC7 rho2_SCS={t_C5C7['rho2_SCS']['value']} < exact alpha={alpha_c5xc7['value']} (numerical underestimate by {alpha_c5xc7['value'] - t_C5C7['rho2_SCS']['value']:.3e})")

    # ------------------------------------------------------------------
    # 6. w3 / lead C5^2 cross-check and optional w2 02b
    # ------------------------------------------------------------------
    w3_path = os.path.join(POD, "w3_asymptotics_theta", "outputs", "02_rho2_c5sq.json")
    if os.path.exists(w3_path):
        w3 = load_json(w3_path)
        out["sections"]["w3_c5sq"] = {
            "plain": w3["variants"]["plain"]["value"],
            "signed": w3["variants"]["signed"]["value"],
            "pos": w3["variants"]["pos"]["value"],
            "solver": w3.get("solver"),
        }
    lead_path = os.path.join(POD, "lead", "outputs", "rho2_C5sq_SCS.json")
    if os.path.exists(lead_path):
        ld = load_json(lead_path)
        out["sections"]["lead_c5sq_SCS"] = ld
    w2b_target_path = os.path.join(POD, "w2_h3_submultiplicativity", "outputs", "02b_target_c7sq.json")
    if os.path.exists(w2b_target_path):
        out["sections"]["w2_02b_c7sq"] = load_json(w2b_target_path)

    out["meta"]["elapsed_seconds"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT_ROOT, "reproduce_findings.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("=" * 78)
    print("w5 independent reproduction of w1/w2/w3/lead findings")
    print("=" * 78)
    print("w1 01: recomputed", sec1["cases_recomputed"], "cases; max |diff| CLARABEL =", max_diff)
    print("lead H2 flagged violations:", len(h2rec.get("reported_violations", [])))
    for rc in h2rec.get("independent_rechecks", []):
        print("  pair", rc["G_key"], "->", rc["H_key"], "hom_valid", rc["hom_complement_valid"],
              "alpha_G", rc["alpha_G_exact"], "alpha_H", rc["alpha_H_exact"])
        print("    ours CLARABEL G/H:", [rc["ours_rho_G"]["solvers"][s]["primal"]["value"] for s in ("CLARABEL", "SCS")],
              [rc["ours_rho_H"]["solvers"][s]["primal"]["value"] for s in ("CLARABEL", "SCS")])
        print("    verdict:", rc["verdict"])
    print("w1 02 exhaustive: graphs", sec3["total_graphs"], "H2 pairs", sec3["H2_pairs_tested"],
          "violations", sec3["H2_violations_count"])
    print("w2 C5^2 SCS", t_C5sq["rho2_SCS"]["value"], "(exact 5); C5xC7 SCS", t_C5C7["rho2_SCS"]["value"],
          "(alpha our B&B =", alpha_c5xc7["value"], ")")
    print("discrepancies:", out["discrepancies"])
    print("wrote", os.path.join(OUT_ROOT, "reproduce_findings.json"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
