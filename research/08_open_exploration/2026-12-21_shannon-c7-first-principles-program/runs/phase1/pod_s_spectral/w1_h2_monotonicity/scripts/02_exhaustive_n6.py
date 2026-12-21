"""02_exhaustive_n6.py -- exhaustive H2 (cohomomorphism monotonicity) test of rho_2
on ALL unlabeled graphs with n <= 6 vertices.

Counts (check): 1,2,4,11,34,156 unlabeled simple graphs on 1..6 vertices.

Cohomomorphism order used (consistent with alpha-monotonicity):
    G <=_c H   iff   hom( complement(G) -> complement(H) )
i.e. a map V(G)->V(H) sending NON-edges of G to NON-edges of H.
H2 asks: rho_2(G) <= rho_2(H).

(The Phase-1 prose parenthetical "hom Hbar -> Gbar" has the Hom direction reversed:
with that direction and the required rho(G)<=rho(H), G=C7, H=C5 would already be a
counterexample since hom(C5 -> C7bar) exists while rho_2(C7)=3>2=rho_2(C5).
We test the mathematically correct direction; both orientations are covered by
running all ordered pairs (G,H).)

Every graph: rho_2 by CLARABEL and SCS; exact alpha by brute force (n<=6).
Every ordered cohom-comparable pair among all 208 graphs is checked.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
"""
import json
import os
import time

import numpy as np

import rho2lib as r

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
TOL = 1e-4


def alpha_bruteforce(A):
    A = np.asarray(A, dtype=int)
    n = A.shape[0]
    best = 0
    for mask in range(1 << n):
        if mask.bit_count() <= best:
            continue
        verts = [i for i in range(n) if (mask >> i) & 1]
        ok = True
        for a in range(len(verts)):
            for b in range(a + 1, len(verts)):
                if A[verts[a], verts[b]]:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            best = len(verts)
    return best


def adj_bits(A):
    n = A.shape[0]
    return [int(sum(int(A[i, j]) << j for j in range(n))) for i in range(n)]


def main():
    t0 = time.time()
    graphs = []  # list of dict
    for n in range(1, 7):
        reps = r.all_unlabeled_graphs(n)
        print(f"n={n}: {len(reps)} unlabeled graphs", flush=True)
        for A in reps:
            st_c, val_c, det_c = r.rho2(A, solver="CLARABEL", return_details=True)
            st_s, val_s = r.rho2(A, solver="SCS")
            a = alpha_bruteforce(A)
            graphs.append({
                "n": n,
                "adj": A.tolist(),
                "adj_bits": adj_bits(A),
                "edges": int(A.sum() // 2),
                "alpha": a,
                "rho2_CLARABEL": val_c,
                "rho2_SCS": val_s,
                "CLARABEL_status": st_c,
                "SCS_status": st_s,
                "basis_size": det_c.get("basis_size"),
                "n_variables_mu": det_c.get("n_variables_mu"),
                "rho2_minus_alpha": None if val_c is None else val_c - a,
            })
        print(f"  done n={n}, total {len(graphs)} graphs, elapsed {time.time()-t0:.1f}s", flush=True)

    # complement adjacency for hom tests
    comps = []
    for g in graphs:
        A = np.array(g["adj"], dtype=int)
        comps.append(r.complement(A))

    # all ordered pairs (i,j), i!=j, with hom(Gbar_i -> Gbar_j) => cohom i <=_c j
    violations = []
    tested = 0
    counts_by_n = {}
    min_margin = None
    max_margin = None
    for i, gi in enumerate(graphs):
        for j, gj in enumerate(graphs):
            if i == j:
                continue
            if r.hom_exists(comps[i], comps[j]):
                tested += 1
                key = f"{gi['n']}->{gj['n']}"
                counts_by_n[key] = counts_by_n.get(key, 0) + 1
                ri = gi["rho2_CLARABEL"]
                rj = gj["rho2_CLARABEL"]
                if ri is None or rj is None:
                    continue
                margin = rj - ri
                if min_margin is None or margin < min_margin:
                    min_margin = margin
                if max_margin is None or margin > max_margin:
                    max_margin = margin
                if margin < -TOL:
                    violations.append({
                        "i": i, "j": j, "nG": gi["n"], "nH": gj["n"],
                        "rhoG": ri, "rhoH": rj, "margin": margin,
                        "alphaG": gi["alpha"], "alphaH": gj["alpha"],
                        "adjG": gi["adj"], "adjH": gj["adj"],
                    })

    rho_vals = [g["rho2_CLARABEL"] for g in graphs if g["rho2_CLARABEL"] is not None]
    max_rho_minus_alpha = max(g["rho2_minus_alpha"] for g in graphs)
    min_rho_minus_alpha = min(g["rho2_minus_alpha"] for g in graphs)
    max_clarabel_minus_scs = max(abs(g["rho2_CLARABEL"] - g["rho2_SCS"]) for g in graphs)

    out = {
        "definition": "rho_2: basis independent subsets |S|<=2, mu_empty=1, moment M>=0, rho_2=max sum_v mu({v})",
        "cohom_order": "G <=_c H iff hom(complement(G) -> complement(H)); H2: rho2(G)<=rho2(H)",
        "graph_counts": {str(n): sum(1 for g in graphs if g["n"] == n) for n in range(1, 7)},
        "total_graphs": len(graphs),
        "all_rho2_clarabel": [g["rho2_CLARABEL"] for g in graphs],
        "max_abs_rho2_minus_alpha": max(abs(g["rho2_minus_alpha"]) for g in graphs),
        "max_rho2_minus_alpha": max_rho_minus_alpha,
        "min_rho2_minus_alpha": min_rho_minus_alpha,
        "count_rho2_above_alpha_by_1e4": sum(1 for g in graphs if g["rho2_minus_alpha"] > 1e-4),
        "max_abs_CLARABEL_minus_SCS": max_clarabel_minus_scs,
        "H2_pairs_tested": tested,
        "H2_pairs_by_n": dict(sorted(counts_by_n.items())),
        "H2_tolerance": TOL,
        "H2_min_margin_rhoH_minus_rhoG": min_margin,
        "H2_max_margin_rhoH_minus_rhoG": max_margin,
        "H2_violations": violations,
        "H2_holds": len(violations) == 0,
        "graphs": graphs,
    }
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "02_exhaustive_n6.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(f"total graphs {len(graphs)}; pairs tested {tested}; violations {len(violations)}")
    print(f"max|rho2-alpha|={out['max_abs_rho2_minus_alpha']:.3e}; "
          f"max|CLARABEL-SCS|={max_clarabel_minus_scs:.3e}")
    print("pairs by n:", out["H2_pairs_by_n"])
    print("wrote", os.path.join(OUT, "02_exhaustive_n6.json"))


if __name__ == "__main__":
    main()
