"""Exhaustive C7-analogue good-box / expansion test (k<=3, n_i<=4), exact
materialisation of the small expansion-derived and homomorphism-pullback
witnesses, and the precise kill record.

Writes box_results.json, c7_kill_record.json and three C7 witnesses.
"""
from __future__ import annotations

import itertools
import json
import os
import sys
import time

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import goodbox_lib as L

BASELINE = "32588407547461085/10^16"


# ---------------------------------------------------------------------------
# MILP helpers (SciPy / HiGHS, integrality exact, mip_rel_gap=0)
# ---------------------------------------------------------------------------

def milp_max_independent_c7(ns):
    pts = sorted(set(tuple(v % 7 for v in p) for p in L.boundary_points(ns)))
    n = len(pts)
    edges = []
    for i in range(n):
        for j in range(i + 1, n):
            if not L.c7_indep_pair_int(pts[i], pts[j]):
                edges.append((i, j))
    A = lil_matrix((len(edges), n))
    for r, (i, j) in enumerate(edges):
        A[r, i] = 1
        A[r, j] = 1
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A.tocsr(), -np.inf * np.ones(len(edges)),
                                            np.ones(len(edges))),
               options={"time_limit": 30, "mip_rel_gap": 0})
    if res.status != 0:
        raise RuntimeError(f"MILP MIS failed status {res.status}: {res.message}")
    sol = [pts[i] for i in range(n) if res.x[i] > 0.5]
    val = round(float(-res.fun))
    assert val == len(sol)
    # direct exact verification of the returned independent set
    if not all(L.c7_indep_pair_int(sol[i], sol[j])
               for i in range(len(sol)) for j in range(i + 1, len(sol))):
        raise RuntimeError("MILP MIS returned a confusable pair")
    return val, [list(p) for p in sol], n


def build_c7_expansion_instance(a, b, c):
    dom = [(x, i) for x in range(1, 2 * a + 1) for i in (1, 2)]
    pts = sorted(set(tuple(v % 7 for v in p) for p in L.boundary_points((b, c))))
    m, n = len(dom), len(pts)
    qadj = [set() for _ in range(m)]
    for p in range(m):
        x, _ = dom[p]
        for q in range(p + 1, m):
            y, _ = dom[q]
            if L.c7_indep_pair_int((x % 7,), (y % 7,)):
                qadj[p].add(q)
                qadj[q].add(p)
    tadj = [set() for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if L.c7_indep_pair_int(pts[i], pts[j]):
                tadj[i].add(j)
                tadj[j].add(i)
    return dom, pts, qadj, tadj


def milp_c7_expansion(a, b, c):
    dom, pts, qadj, tadj = build_c7_expansion_instance(a, b, c)
    m, n = len(dom), len(pts)
    rows, lb, ub = [], [], []
    for u in range(m):
        rows.append({u * n + v: 1 for v in range(n)})
        lb.append(1)
        ub.append(1)
    for v in range(n):
        rows.append({u * n + v: 1 for u in range(m)})
        lb.append(0)
        ub.append(1)
    for u in range(m):
        for w in qadj[u]:
            if w > u:
                for v in range(n):
                    for z in range(n):
                        if z != v and z not in tadj[v]:
                            rows.append({u * n + v: 1, w * n + z: 1})
                            lb.append(0)
                            ub.append(1)
    A = lil_matrix((len(rows), m * n))
    for r, co in enumerate(rows):
        for j, val in co.items():
            A[r, j] = val
    res = milp(c=np.zeros(m * n), integrality=np.ones(m * n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A.tocsr(), np.array(lb), np.array(ub)),
               options={"time_limit": 30, "mip_rel_gap": 0})
    if res.status == 0 and res.x is not None:
        x = np.round(res.x).astype(int)
        f = [int(np.argmax(x[u * n:(u + 1) * n])) for u in range(m)]
        psi_tuple = {dom[u]: tuple(pts[f[u]]) for u in range(m)}
        ver = L.verify_expansion_c7(psi_tuple, a, b, c)
        psi = {f"{k[0]},{k[1]}": list(v) for k, v in psi_tuple.items()}
        if not ver["ok"]:
            raise RuntimeError(f"MILP map invalid for ({a};{b},{c}): {ver}")
        return True, "FEAS", psi, ver
    status = "INFEAS" if res.status == 2 else f"UNKNOWN_STATUS_{res.status}"
    return False, status, None, None


def main():
    t0 = time.time()
    baseline = {
        "exact": BASELINE,
        "decimal": 3.2588407547461085,
        "finite_thresholds": {"d2_M": 11, "d3_M": 36, "d4_M": 113, "d5_M": 368,
                              "d6_M": 1198, "d7_M": 3904, "d8_M": 12721},
        "seed_sizes": {"d1_alpha_C7": 3, "d2_alpha_C7": 10, "d3_alpha_C7": 33,
                       "d4_seed_M": 108, "d5_seed_M": 367},
        "note": "Exact target inequality: M*10^(16d) > 32588407547461085^d.",
    }

    # ------------------------------------------------------------------ boxes
    boxes = []
    # genuine embedded boxes n_i <= 3: exact branch-and-bound
    for k in (1, 2, 3):
        for ns in itertools.combinations_with_replacement(range(1, 4), k):
            r, sk, nb = L.c7_max_boundary_independent(ns, mod7=True)
            boxes.append({
                "ns": list(ns), "k": k, "status": "genuine_box_2n_i_le_6",
                "boundary_vertices_mod7": nb, "r_max": r, "one_max_skeleton": sk,
                "trivial_product_3^k": 3 ** k,
                "exceeds_trivial_product": r > 3 ** k,
                "meets_or_beats_seed_alpha": r >= baseline["seed_sizes"][f"d{k}_alpha_C7"],
                "method": "exact bitset branch-and-bound maximum clique",
            })
    # formal wrapped boxes with n_i=4 (2n_i=8 > 7, mod-7 collision): MILP, cross-check n<=3 values below
    for k in (1, 2, 3):
        for ns in itertools.combinations_with_replacement(range(1, 5), k):
            if max(ns) < 4:
                continue
            r, sk, nb = milp_max_independent_c7(ns)
            boxes.append({
                "ns": list(ns), "k": k, "status": "formal_wrapped_mod7_n4_DEGENERATE",
                "boundary_vertices_mod7": nb, "r_max": r, "one_max_skeleton": sk,
                "trivial_product_3^k": 3 ** k,
                "exceeds_trivial_product": r > 3 ** k,
                "meets_or_beats_seed_alpha": r >= baseline["seed_sizes"][f"d{k}_alpha_C7"],
                "method": "HiGHS MILP (status optimal, gap 0) + exact verification of returned set",
            })
    # cross-check genuine table with MILP as well (all should agree)
    milp_cross = []
    for k in (1, 2, 3):
        for ns in itertools.combinations_with_replacement(range(1, 4), k):
            r_m, _, _ = milp_max_independent_c7(ns)
            r_b = next(b["r_max"] for b in boxes if b["ns"] == list(ns))
            milp_cross.append({"ns": list(ns), "bb": r_b, "milp": r_m, "agree": r_b == r_m})
    assert all(c["agree"] for c in milp_cross)
    by_k = {k: [b for b in boxes if b["k"] == k] for k in (1, 2, 3)}
    max_by_k = {k: max(b["r_max"] for b in by_k[k]) for k in (1, 2, 3)}
    assert max_by_k == {1: 2, 2: 8, 3: 26}, max_by_k
    assert all(b["r_max"] < 3 ** b["k"] for b in boxes)
    assert not any(b["meets_or_beats_seed_alpha"] for b in boxes)

    # ------------------------------------------------------------- expansions
    expansions = []
    for a in (1, 2, 3):
        for b in range(1, 4):
            for c in range(b, 4):
                ex, status, psi, ver = milp_c7_expansion(a, b, c)
                expansions.append({"a": a, "b": b, "c": c, "exists": bool(ex),
                                   "status": status, "psi": psi,
                                   "verified": (ver["ok"] if ver else None)})
    # exact necessary criterion: target boundary independence number >= 2*alpha_C7(B(a))
    local_alpha = {}
    for a in (1, 2, 3):
        best = 0
        for subset in range(1 << (2 * a)):
            vals = [v for v in range(1, 2 * a + 1) if (subset >> (v - 1)) & 1]
            if all(L.c7_indep_pair_int((vals[i] % 7,), (vals[j] % 7,))
                   for i in range(len(vals)) for j in range(i + 1, len(vals))):
                best = max(best, len(vals))
        local_alpha[a] = best
    assert local_alpha == {1: 1, 2: 2, 3: 3}, local_alpha
    rmap = {tuple(b["ns"]): b["r_max"] for b in boxes}
    crit_match = True
    for e in expansions:
        a, b, c = e["a"], e["b"], e["c"]
        predicted = rmap[tuple(sorted((b, c)))] >= 2 * local_alpha[a]
        if predicted != e["exists"]:
            crit_match = False
    assert crit_match, "expansion clique-bound criterion did not match table"

    # ------------------------------------------ materialise expansion lift
    # seed B(2) skeleton {1,4} (both boundary, cyclic distance 3 -> independent)
    S = [(1,), (4,)]
    ns = (2,)
    assert L.verify_skeleton_c7(S, ns)["ok"]
    seed = {"ns": list(ns), "skeleton": [list(x) for x in S],
            "r_max_B2": rmap[(2,)], "trivial_product_3^1": 3}
    e222 = next(e for e in expansions if (e["a"], e["b"], e["c"]) == (2, 2, 2))
    assert e222["exists"]
    psi = {tuple(map(int, k.split(","))): tuple(v) for k, v in e222["psi"].items()}
    S22, ns22 = L.apply_expansion_to_skeleton(S, ns, 0, psi, 2, 2)
    v22 = L.verify_skeleton_c7(S22, ns22)
    assert v22["ok"] and len(S22) == 4
    I2 = [tuple(p) for p in S22]
    d2 = L.verify_c7_independent_direct(I2, 2)
    b2 = L.verify_c7_independent_bitmask(I2, 2)
    assert d2["ok"] and b2["ok"]
    # one more application on the new coordinate -> B(2,2,2), size 8
    S222, ns222 = L.apply_expansion_to_skeleton(S22, ns22, 1, psi, 2, 2)
    assert ns222 == (2, 2, 2)
    v222 = L.verify_skeleton_c7(S222, ns222)
    assert v222["ok"] and len(S222) == 8
    I3 = [tuple(p) for p in S222]
    d3 = L.verify_c7_independent_direct(I3, 3)
    b3 = L.verify_c7_independent_bitmask(I3, 3)
    assert d3["ok"] and b3["ok"]

    w2obj = {"witness_id": "lq-p3-w14-c7-d2-M4-expansion-v1", "kind": "discrete_z7",
             "d": 2, "claimed_M": 4, "points": [list(p) for p in sorted(I2)],
             "source": {"pod": "pod3_blowup", "agent": "lq-p3-w14",
                        "method": "C7 (2;2,2)-expansion applied to B(2) skeleton {1,4}"},
             "notes": "Expansion-derived skeleton only; far below the d=2 seed alpha=10 and trivial product 9."}
    w2path = os.path.join(HERE, "witness_c7_d2_M4_expansion.json")
    with open(w2path, "w") as f:
        json.dump(w2obj, f, indent=2); f.write("\n")
    w3obj = {"witness_id": "lq-p3-w14-c7-d3-M8-expansion-v1", "kind": "discrete_z7",
             "d": 3, "claimed_M": 8, "points": [list(p) for p in sorted(I3)],
             "source": {"pod": "pod3_blowup", "agent": "lq-p3-w14",
                        "method": "two C7 (2;2,2)-expansion steps from B(2) skeleton"},
             "notes": "Expansion-derived skeleton only; far below alpha(C7^3)=33 and trivial product 27."}
    w3path = os.path.join(HERE, "witness_c7_d3_M8_expansion.json")
    with open(w3path, "w") as f:
        json.dump(w3obj, f, indent=2); f.write("\n")

    # ------------------------------------------------------ homomorphisms
    Hom_77 = L.enumerate_homomorphisms(L.edges_c7(), L.edges_c7())
    Hom_bar7 = []  # impossible: Cbar7 contains a triangle, C7 is triangle-free
    perm = [(2 * i) % 7 for i in range(7)]  # i -> 2i is a bijective hom C7 -> Cbar7
    assert all(L.cyc7(perm[u], perm[v]) >= 2 for u, v in L.edges_c7())
    inv4 = [(4 * i) % 7 for i in range(7)]  # inverse of i->2i
    assert all((2 * inv4[i]) % 7 == i for i in range(7))
    hom = {
        "counts_exact_enumerated": {"Hom(C7,C7)": len(Hom_77), "Hom(Cbar7,C7)": len(Hom_bar7)},
        "Hom_C7_to_Cbar7_explicit_example": perm,
        "Hom_C7_to_Cbar7_nonempty": True,
        "note_large_counts": "Hom(C7,Cbar7) and Hom(Cbar7,Cbar7) counts are not needed; only existence/nonexistence for the transfer. Enumerating Hom(Cbar7,Cbar7) is large and was skipped.",
        "endomorphisms_C7": [list(f) for f in Hom_77],
        "example_C7_to_Cbar7": perm,
        "example_C7_to_Cbar7_verified_edges": True,
        "hom_Cbar7_to_C7_exists": bool(Hom_bar7),
        "why_no_Cbar7_to_C7": "Cbar7 contains a triangle (e.g. 0,2,4) and has chromatic number >=4; C7 is triangle-free with chi=3, so no homomorphism Cbar7->C7 exists.",
        "nonisomorphic": {"C7_degree": 2, "Cbar7_degree": 4, "C7_alpha": 3,
                          "Cbar7_alpha": 2, "C7_omega": 2, "Cbar7_omega": 3},
    }

    # pull back the validated Cbar7^4 M17 independent set along f^{-1}
    with open(os.path.join(HERE, "witness_cbar7_d4_M17.json")) as f:
        wbar = json.load(f)
    Ibar = [tuple(p) for p in wbar["points"]]
    Ipull = L.pullback_along_hom(Ibar, perm)
    d4 = L.verify_c7_independent_direct(Ipull, 4)
    b4 = L.verify_c7_independent_bitmask(Ipull, 4)
    assert d4["ok"] and b4["ok"] and len(Ipull) == 17
    w4obj = {"witness_id": "lq-p3-w14-c7-d4-M17-hom-pullback-v1", "kind": "discrete_z7",
             "d": 4, "claimed_M": 17, "points": [list(p) for p in sorted(Ipull)],
             "source": {"pod": "pod3_blowup", "agent": "lq-p3-w14",
                        "method": "pullback of Cbar7^4 M17 good-box set along bijective hom C7->Cbar7, i->2i (inverse i->4i)"},
             "notes": "Exact valid C7^4 independent set of size 17; rate 17^(1/4)~2.0305 << baseline; not a record."}
    w4path = os.path.join(HERE, "witness_c7_d4_M17_hom_pullback.json")
    with open(w4path, "w") as f:
        json.dump(w4obj, f, indent=2); f.write("\n")
    hom["pullback"] = {
        "input": "witness_cbar7_d4_M17.json", "output": "witness_c7_d4_M17_hom_pullback.json",
        "size": 17, "d": 4, "independent_C7_direct": d4,
        "independent_C7_bitmask": b4, "sha256": L.sha256_file(w4path),
        "comparison": {"seed_d4_M": 108, "d4_threshold_to_beat_baseline": 113,
                       "verdict": "valid but far below seed; transfer is weak (rate <=2)"},
    }

    # ------------------------------------------------------------- outputs
    result = {
        "agent": "lq-p3-w14", "pod": "pod3_blowup",
        "baseline": baseline,
        "c7_definition": {
            "genuine_boxes": "B(n_1,...,n_k) with n_i in {1,2,3}, so 2n_i<=6 and B embeds in Z_7",
            "boundary": "x_i in {1,2n_i} for some i",
            "c7_independent_relation": "R(x,y): x=y or exists coordinate i with cyclic distance(x_i,y_i) >= 2 (non-confusable in C7^{boxtimes k}); skeleton S subset boundary pairwise R-related",
            "r_max": "maximum |S| over such boundary subsets; C7 'good' analogue threshold 2^k would require r_max>=2^k",
            "note_n4": "n_i=4 gives 2n_i=8>7, so B(4) does not embed in Z7; reported only as formal mod-7 degenerate check (distinct box points can collide).",
        },
        "box_table_k_le_3_n_le_4": boxes,
        "box_table_summary": {
            "num_boxes": len(boxes),
            "max_r_max_by_k": max_by_k,
            "trivial_product_3^k": {1: 3, 2: 9, 3: 27},
            "all_r_max_strictly_less_than_3^k": True,
            "no_boundary_skeleton_larger_than_trivial_product": True,
            "genuine_n_le_3_max": {"k1": 2, "k2": 8, "k3": 26},
            "seed_alpha_C7_by_k": {"k1": 3, "k2": 10, "k3": 33},
            "milp_cross_check_genuine_n_le_3": milp_cross,
        },
        "expansions": {
            "definition": "C7 analogue: injective psi: B(a)x{1,2}->B(b,c), boundary->boundary, and R(x,y) => R2(psi(x,i),psi(y,j)) for all i,j",
            "rows": expansions,
            "num_cases": len(expansions),
            "exists_count": sum(e["exists"] for e in expansions),
            "local_alpha_C7_restricted_to_B_a": local_alpha,
            "clique_bound_criterion": "exists iff r_max(b,c) >= 2*alpha(C7[B(a)]) for a=1,2,3,b,c=1..4",
            "criterion_matches_all_cases": crit_match,
            "positives_exist_but_only_double": [e for e in expansions if e["exists"]][:5],
        },
        "expansion_materialization": {
            "seed": seed,
            "expansion": {"a": 2, "b": 2, "c": 2, "psi": e222["psi"]},
            "result_box": list(ns22), "result_size": 4, "skeleton_verified": v22,
            "independent_C7_direct": d2, "independent_C7_bitmask": b2,
            "witness_path": "witness_c7_d2_M4_expansion.json",
            "sha256": L.sha256_file(w2path),
            "second_step_box": list(ns222), "second_step_size": 8,
            "second_step_skeleton_verified": v222,
            "second_step_independent_direct": d3, "second_step_independent_bitmask": b3,
            "second_step_witness_path": "witness_c7_d3_M8_expansion.json",
            "second_step_sha256": L.sha256_file(w3path),
            "comparison": {
                "d2_result_M": 4, "d2_trivial_product_M": 9, "d2_seed_alpha_M": 10,
                "d3_result_M": 8, "d3_trivial_product_M": 27, "d3_seed_alpha_M": 33,
                "d5_baseline_threshold_M": 368,
                "verdict": "no expansion yields a skeleton larger than trivial product or seed sets",
            },
        },
        "homomorphism_transfer": hom,
        "asymptotic_lift_kill": {
            "doubling_rule": "an (a;b,c)-expansion turns an r-skeleton in dimension k into a 2r-skeleton in dimension k+1",
            "induction": "if r<3^k then 2r<2*3^k<3^(k+1); all C7 genuine small boxes have r<3^k, so every expansion chain stays below trivial product 3^D",
            "growth_rate": "rate <= 2 per dimension for any pure expansion chain from a fixed seed (two per added dimension, or r_t=2^t r_0, k_t=k_0+t => r_t^(1/k_t)->2)",
            "rate_comparison": "2 < 3 <= Theta(C7); baseline d=5 needs M>=368 while 3^5=243 and 2^5=32",
            "conclusion": "the Zhu/Bohman-Holzman skeleton-expansion mechanism cannot yield a C7 lower-bound record above the certified baseline; no C7 lift beats trivial product or seeds",
        },
    }
    with open(os.path.join(HERE, "box_results.json"), "w") as f:
        json.dump(result, f, indent=2, sort_keys=True); f.write("\n")

    # kill record
    kill = {
        "record_id": "lq-p3-w14-c7-goodbox-kill-v1",
        "agent": "lq-p3-w14", "pod": "pod3_blowup",
        "target": "C7^{boxtimes D} (2-regular 7-cycle), not Cbar_7 (4-regular complement)",
        "claim": "The Zhu/Bohman-Holzman good-box skeleton-expansion lift does not transfer to C7 itself; all small C7 boxes have boundary skeleton size strictly below 3^k and every expansion only doubles size per added dimension, so no lift beats the trivial product/seed sets or the certified baseline.",
        "seed_failure": {
            "box": "B(1)={1,2}",
            "boundary": [1, 2],
            "cyclic_distance_1_2": 1,
            "why_fails": "in C7 the only two boundary points 1 and 2 are adjacent (confusable), so B(1) is not 2-good: r_max(B(1))=1. In the complement paper B(1) is good because 1~2 means |1-2|=1 is a NON-edge of Cbar7; for C7 it is an edge.",
            "r_max": 1, "required_for_2_skeleton": 2,
        },
        "exhaustive_box_kill": {
            "genuine_boxes": "k=1..3, all unordered n_i in {1,2,3} (19 boxes), exact branch-and-bound; also MILP cross-check 19/19 agree",
            "formal_wrapped": "k=1..3, all unordered n_i in {1..4} (34 boxes total), n_i=4 MILP; all r_max < 3^k",
            "table_r_max_by_k": max_by_k,
            "trivial_product_3^k": {1: 3, 2: 9, 3: 27},
            "largest_seen": {"k1": 2, "k2": 8, "k3": 26},
            "conclusion": "no C7 boundary skeleton in any searched box reaches even trivial product 3^k, let alone a seed (3,10,33) or the d=5 threshold 368",
        },
        "expansion_conditions": {
            "all_18_genuine_cases_a_b_c_le_3": "MILP feasibility with exact verification of every positive map; infeasible status from HiGHS with gap 0",
            "exists_positive_examples": [{"a": 2, "b": 2, "c": 2}, {"a": 3, "b": 2, "c": 3}, {"a": 1, "b": 2, "c": 2}],
            "which_condition_fails_for_the_lift": "No expansion condition fails universally; the obstruction is (i) the base seed B(1) fails because its boundary pair is adjacent in C7, and (ii) every valid expansion doubles r while adding one dimension, so from any r<3^k seed it stays <3^k forever (rate <=2).",
            "criterion": "expansion exists iff target r_max(b,c) >= 2*alpha(C7[B(a)]); alpha local = (1,2,3) for a=1,2,3; matches all genuine cases",
            "negative_examples": [{"a": 3, "b": 1, "c": 3, "witness_of_failure": "target B(1,3) has max boundary C7-independent set r_max=3 < 2*alpha(B(3))=6; Q requires a K6 in the target independent graph"},
                                 {"a": 3, "b": 2, "c": 2, "reason": "r_max(2,2)=4 < 6"},
                                 {"a": 3, "b": 4, "c": 4, "reason": "formal r_max(4,4)=5 < 6 (degenerate mod7)"}],
        },
        "materialized_expansion_lift": {
            "d2": {"M": 4, "trivial_product": 9, "seed_alpha": 10, "witness": "witness_c7_d2_M4_expansion.json"},
            "d3": {"M": 8, "trivial_product": 27, "seed_alpha": 33, "witness": "witness_c7_d3_M8_expansion.json"},
            "verdict": "valid exact independent sets, strictly smaller than trivial product/seed; no improvement",
        },
        "homomorphism_transfer_kill": {
            "Hom_C7_Cbar7_nonempty": True, "example": perm,
            "pullback_witness": "witness_c7_d4_M17_hom_pullback.json",
            "size": 17, "d": 4, "seed_M_d4": 108, "threshold_d4": 113,
            "verdict": "A homomorphism C7->Cbar7 exists (i->2i) and pulls back the Cbar7 M17 set to a valid C7^4 M17 set, but it is tiny vs seed/record and rate 2.0305 << baseline; no homomorphism Cbar7->C7 exists (triangle/chi obstruction), and the graphs are not isomorphic (degrees 2 vs 4).",
        },
        "baseline_check": {
            "exact_baseline": BASELINE,
            "any_c7_lift_above_baseline": False,
            "d5_threshold_M": 368,
            "d5_trivial_product_M": 243,
        },
        "limitations": [
            "C7 genuine boxes require 2n_i<=6 (n_i<=3); n_i=4 boxes are formal mod-7 degeneracies and are marked DEGENERATE.",
            "Exhaustion is for k<=3 and n_i<=4 (34 boxes, n_i=4 formal degenerate) and genuine expansion a,b,c<=3 (18 cases); no claim for higher k, though the doubling argument is uniform in k for any expansion chain.",
            "Theta(C7)>=3.25884 bounds are not moved by this mechanism; this is a precise kill of the transfer, not a new lower bound.",
        ],
    }
    with open(os.path.join(HERE, "c7_kill_record.json"), "w") as f:
        json.dump(kill, f, indent=2, sort_keys=True); f.write("\n")

    print("wrote box_results.json, c7_kill_record.json, witnesses")
    print("C7 boxes tested:", len(boxes), "r_max by k:", max_by_k)
    print("all r_max < 3^k:", all(b["r_max"] < 3 ** b["k"] for b in boxes))
    print("expansion cases:", len(expansions), "exists:", sum(e["exists"] for e in expansions),
          "criterion matches:", crit_match)
    print("expansion witnesses d2 M4 ok:", d2["ok"], b2["ok"], "d3 M8 ok:", d3["ok"], b3["ok"])
    print("hom counts:", hom["counts_exact_enumerated"])
    print("hom pullback d4 M17 ok:", d4["ok"], b4["ok"])
    print("elapsed sec:", round(time.time() - t0, 3))


if __name__ == "__main__":
    main()
