"""Finite exact checks of Zhu arXiv:2402.10025 / Bohman-Holzman good boxes
for the complement Cbar_7 (n=3, 4-regular).  Writes complement_check_log.json
and the Cbar_7^4 independent-set validation witness.
"""
from __future__ import annotations

import itertools
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import goodbox_lib as L

OUT = {}


def main():
    OUT["source"] = {
        "paper": "Daniel G. Zhu, An improved lower bound on the Shannon capacities of complements of odd cycles, arXiv:2402.10025",
        "source_retrieved_to": "/tmp/zhu_src/shannoncoc.tex (arXiv e-print)",
        "definitions": {
            "B": "B(n_1,...,n_k) = [2n_1] x ... x [2n_k], [n]={1,...,n}",
            "boundary": "x in B with x_i in {1,2n_i} for some i",
            "relation": "x ~ y iff x=y or |x_i-y_i|=1 for some i",
            "good": "exists S subseteq partial B with |S|=2^k and x~y for all x,y in S (skeleton)",
            "expansion": "(a;b,c)-expansion: injective psi: B(a) x [2] -> B(b,c), maps partial B(a) x [2] into partial B(b,c), and x~y => psi(x,i)~psi(y,j) for all i,j in [2]",
            "graph": "Cbar_{2n+1} on Z/(2n+1)Z with edges between cyclic distance >=2; for C7: n=3, 4-regular",
        },
    }

    # ---- 1. B(1) is good ------------------------------------------------
    b1 = L.boundary_points((1,))
    OUT["B1_trivial_good"] = {
        "box": [1],
        "boundary": [list(p) for p in b1],
        "skeleton": [[1], [2]],
        "size": 2,
        "pair_related": L.comp_related((1,), (2,)),
        "good": True,
    }

    # ---- 2. expansions: formula checks ---------------------------------
    exp_checks = []
    for n in (1, 2, 3, 4):
        psi = L.bh_expansion(n)
        v = L.verify_expansion_comp(psi, n, n + 1, n + 1)
        exp_checks.append({
            "formula": "Bohman-Holzman Remark 4.2",
            "n": n, "expansion": f"({n};{n+1},{n+1})",
            "ok": v["ok"], "detail": v,
            "psi": {f"{x},{i}": list(y) for (x, i), y in sorted(psi.items())},
        })
    for n in (1, 2, 3, 4):
        psi = L.zhu_expansion(n)
        v = L.verify_expansion_comp(psi, n, n + 1, 2 * n)
        exp_checks.append({
            "formula": "Zhu Proposition 2.6",
            "n": n, "expansion": f"({n};{n+1},{2*n})",
            "ok": v["ok"], "detail": v,
            "psi": {f"{x},{i}": list(y) for (x, i), y in sorted(psi.items())},
        })
    OUT["expansion_formula_checks"] = exp_checks
    assert all(e["ok"] for e in exp_checks), "formula expansion failed"
    # explicitly record the requested (3;4,4)
    e344 = L.verify_expansion_comp(L.bh_expansion(3), 3, 4, 4)
    OUT["expansion_3_4_4"] = {"ok": e344["ok"], "detail": e344,
                              "psi": {f"{x},{i}": list(y) for (x, i), y in sorted(L.bh_expansion(3).items())}}
    assert e344["ok"]

    # ---- 3. complete box table k<=3, n_i<=4 ----------------------------
    rows = []
    for k in (1, 2, 3):
        for ns in itertools.combinations_with_replacement(range(1, 5), k):
            omega, sk, nb = L.complement_max_skeleton(ns)
            good = omega >= 2 ** k
            rows.append({"ns": list(ns), "k": k, "boundary_size": nb,
                         "max_skeleton_size": omega, "is_good": good,
                         "one_skeleton": sk})
    OUT["box_table_k_le_3_n_le_4"] = {
        "method": "exact branch-and-bound maximum clique on boundary relation graph",
        "rows": rows,
        "num_boxes": len(rows),
        "good_count": sum(r["is_good"] for r in rows),
        "good_boxes": [r["ns"] for r in rows if r["is_good"]],
        "not_good_boxes": [r["ns"] for r in rows if not r["is_good"]],
        "check_against_Zhu_listing": {
            "k1": "only B(1) among n<=4",
            "k2": "B(1,*), B(2,2) and smaller",
            "k3": "B(1,*,*), B(2,2,*), B(2,3,4) and smaller; B(3,3,3) has max skeleton 7 < 8",
        },
        "matches_listing_restricted_to_n_le_4": bool(
            sorted([r["ns"] for r in rows if r["is_good"]]) ==
            sorted([[1]] + [[1, a] for a in range(1, 5)] + [[2, 2]] +
                   [[1, a, b] for a in range(1, 5) for b in range(a, 5)] +
                   [[2, 2, a] for a in range(2, 5)] +
                   [[2, 3, 3], [2, 3, 4]])
        ),
    }
    # fix: expected has duplicates for [1,a,b]? build clean expected set below
    exp_good = set()
    exp_good.add((1,))
    for a in range(1, 5):
        exp_good.add(tuple(sorted((1, a))))
    exp_good.add((2, 2))
    for a in range(1, 5):
        for b in range(a, 5):
            exp_good.add(tuple(sorted((1, a, b))))
    for a in range(2, 5):
        exp_good.add(tuple(sorted((2, 2, a))))
    exp_good.add((2, 3, 3))
    exp_good.add((2, 3, 4))
    got_good = set(tuple(r["ns"]) for r in rows if r["is_good"])
    OUT["box_table_k_le_3_n_le_4"]["matches_listing_restricted_to_n_le_4"] = (got_good == exp_good)
    assert got_good == exp_good, (sorted(got_good), sorted(exp_good))

    # ---- 4. build B(3,3,4,4) skeleton then descend to B(3^4) -----------
    S = [(1,), (2,)]
    ns = (1,)
    stages = [{"stage": "start B(1)", "ns": list(ns), "size": len(S),
               "skeleton_ok": L.verify_skeleton_comp(S, ns)["ok"], "skeleton": [list(x) for x in S]}]

    psi1 = L.zhu_expansion(1)  # (1;2,2)
    S, ns = L.apply_expansion_to_skeleton(S, ns, 0, psi1, 2, 2)
    stages.append({"stage": "apply (1;2,2) at coord0", "ns": list(ns), "size": len(S),
                   "skeleton_ok": L.verify_skeleton_comp(S, ns)["ok"], "skeleton": [list(x) for x in S]})

    psi2 = L.zhu_expansion(2)  # (2;3,4)
    S, ns = L.apply_expansion_to_skeleton(S, ns, 0, psi2, 3, 4)
    stages.append({"stage": "apply (2;3,4) at coord0", "ns": list(ns), "size": len(S),
                   "skeleton_ok": L.verify_skeleton_comp(S, ns)["ok"]})
    S, ns = L.apply_expansion_to_skeleton(S, ns, 2, psi2, 3, 4)
    stages.append({"stage": "apply (2;3,4) at coord2", "ns": list(ns), "size": len(S),
                   "skeleton_ok": L.verify_skeleton_comp(S, ns)["ok"]})
    # ns should be (3,4,3,4)
    assert ns == (3, 4, 3, 4), ns
    S3344 = list(S)
    S1, ns1 = L.down_map_skeleton(S3344, ns, 1)
    S2, ns2 = L.down_map_skeleton(S1, ns1, 3)
    stages.append({"stage": "down-closure n=4->3 at coord1", "ns": list(ns1), "size": len(S1),
                   "skeleton_ok": L.verify_skeleton_comp(S1, ns1)["ok"]})
    stages.append({"stage": "down-closure n=4->3 at coord3 -> B(3^4)", "ns": list(ns2), "size": len(S2),
                   "skeleton_ok": L.verify_skeleton_comp(S2, ns2)["ok"]})
    assert ns2 == (3, 3, 3, 3)
    assert L.verify_skeleton_comp(S2, ns2)["ok"]
    OUT["B3344_to_B3333_skeleton_construction"] = {
        "stages": stages,
        "B3344_skeleton_verified": L.verify_skeleton_comp(S3344, (3, 3, 4, 4)),
        "B3333_skeleton_size": len(S2),
        "B3333_skeleton": [list(x) for x in S2],
    }

    # ---- 5. independent set S union {0} in Cbar_7^4 --------------------
    I = sorted([(0, 0, 0, 0)] + [tuple(x) for x in S2])
    direct = L.verify_cbar7_independent_direct(I, 4)
    bitm = L.verify_cbar7_independent_bitmask(I, 4)
    assert direct["ok"] and bitm["ok"]
    witness = {
        "witness_id": "lq-p3-w14-cbar7-d4-M17-v1",
        "kind": "discrete_z7_complement",
        "target_graph": "Cbar_7",
        "d": 4,
        "claimed_M": 17,
        # NOTE: independent in Cbar_7^{boxtimes 4}, NOT in C7^{boxtimes 4}.
        "points": [list(p) for p in I],
        "source": {"pod": "pod3_blowup", "agent": "lq-p3-w14",
                   "method": "Zhu (1;2,2),(2;3,4) expansions + Prop 2.2 down-closure + S union {0}"},
        "notes": "Validates the good-box lift on the complement side.  It certifies Theta(Cbar_7) >= 17^(1/4) only; not a C7 lower-bound witness.",
    }
    wpath = os.path.join(HERE, "witness_cbar7_d4_M17.json")
    with open(wpath, "w") as f:
        json.dump(witness, f, indent=2)
        f.write("\n")
    OUT["Cbar7_d4_M17_witness"] = {
        "path": "witness_cbar7_d4_M17.json",
        "sha256": L.sha256_file(wpath),
        "independent_Cbar7_direct": direct,
        "independent_Cbar7_bitmask_5^4_neighbourhoods": bitm,
        "certified": "Theta(Cbar_7) >= 17^(1/4) (not a C7 claim)",
    }

    # ---- 6. BH-only path to B(3^4) -------------------------------------
    S = [(1,), (2,)]
    ns = (1,)
    bh_ok = True
    S, ns = L.apply_expansion_to_skeleton(S, ns, 0, L.bh_expansion(1), 2, 2)
    bh_ok &= L.verify_skeleton_comp(S, ns)["ok"]
    S, ns = L.apply_expansion_to_skeleton(S, ns, 0, L.bh_expansion(2), 3, 3)
    bh_ok &= L.verify_skeleton_comp(S, ns)["ok"]
    S, ns = L.apply_expansion_to_skeleton(S, ns, 2, L.bh_expansion(2), 3, 3)
    bh_ok &= L.verify_skeleton_comp(S, ns)["ok"]
    assert ns == (3, 3, 3, 3) and bh_ok and len(S) == 16
    I_bh = sorted([(0, 0, 0, 0)] + [tuple(x) for x in S])
    d_bh = L.verify_cbar7_independent_direct(I_bh, 4)
    assert d_bh["ok"]
    OUT["BH_only_path"] = {
        "chain": "B(1) --(1;2,2)--> B(2,2) --(2;3,3)--> B(3,3,2) --(2;3,3)--> B(3,3,3,3)",
        "skeleton_ok": bool(bh_ok), "size": len(S), "ns": list(ns),
        "I_size": len(I_bh), "independent_Cbar7": d_bh,
        "same_set_as_zhu_path": (I_bh == I),
        "sha256_sorted_points": L.digest_json([list(p) for p in I_bh]),
    }

    # ---- 7. why the C7 transfer is not available ------------------------
    OUT["graph_note"] = {
        "Cbar7": {"degree": 4, "alpha": 2, "omega": 3, "has_triangle": True},
        "C7": {"degree": 2, "alpha": 3, "omega": 2, "has_triangle": False},
        "isomorphic": False,
        "consequence": "B(3^k) good only gives an independent set in the complement strong power, not in C7^{boxtimes k}.",
    }

    outpath = os.path.join(HERE, "complement_check_log.json")
    with open(outpath, "w") as f:
        json.dump(OUT, f, indent=2, sort_keys=True)
        f.write("\n")
    print("wrote", outpath)
    print("B(1) good:", OUT["B1_trivial_good"]["good"])
    print("formula expansions ok:", all(e["ok"] for e in exp_checks),
          "count:", len(exp_checks), "(3;4,4) ok:", e344["ok"])
    print("box table k<=3 n<=4:", len(rows), "boxes; good:", len(OUT["box_table_k_le_3_n_le_4"]["good_boxes"]))
    print("matches Zhu listing:", OUT["box_table_k_le_3_n_le_4"]["matches_listing_restricted_to_n_le_4"])
    print("B(3^4) skeleton size:", len(S2), "I size:", len(I),
          "Cbar independent direct/bitmask:", direct["ok"], bitm["ok"])
    print("BH-only path ok:", bh_ok, "same set:", I_bh == I)


if __name__ == "__main__":
    main()
