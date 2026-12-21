#!/usr/bin/env python3
"""Phase-2 exact/authoritative computation for the eight Q_H quotient graphs.

Outputs outputs/qh_exact.json and outputs/qh_exact.txt.
"""
import itertools
import json
import sys
import time
from fractions import Fraction as F
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import qh_engine as qe


def theta_bracket(D=40):
    B = 10 ** D

    def ps(n):
        return n ** 3 + 7 * n ** 2 * B - 49 * n * B ** 2 + 49 * B ** 3
    lo, hi = 3 * B, (7 * B) // 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if ps(mid) < 0:
            lo = mid
        else:
            hi = mid
    return F(lo, B), F(hi, B)


def main():
    t0 = time.time()
    lo, hi = theta_bracket(40)
    res = {
        "vertex_order": "lexicographic (x,y) in Z7 x Z7; index = x*7+y",
        "lines": [list(B) for B in qe.LINES],
        "theta_exact_interval_D40": [float(lo), float(hi)],
        "theta_cubed_over_7_interval": [float(lo ** 3 / 7), float(hi ** 3 / 7)],
        "theta_cubed_over_7_decimal": 5.216754752740535,
    }
    graphs = []
    S_list = []
    for B in qe.LINES:
        g = qe.build_QH(B)
        sym = qe.symmetry_checks(B)
        assert sym["size"] == 26 and sym["no_zero"] and sym["symmetric"]
        edges = g["edges"]
        # exact alpha by integer bitset counting
        ac = qe.exact_alpha_and_counts(g["adj"], 49, kmax=6)
        assert ac["alpha"] == 4
        # MILP cross-check
        milp = qe.mwis_milp_edges(49, edges, time_limit=20.0)
        # triangle count exact int
        A = np.zeros((49, 49), dtype=np.int64)
        for a, b in edges:
            A[a, b] = A[b, a] = 1
        tri = int(np.trace(A @ A @ A) // 6)
        spec = qe.numeric_spectrum(edges, 49)
        # theta SDP
        th = qe.theta_sdp(49, edges)
        th_summary = {k: v for k, v in th.items() if not k.startswith("_")}
        item = {
            "H": list(B),
            "S": [list(x) for x in g["S"]],
            "S_size": g["S_size"], "degree": len(edges) * 2 // 49,
            "num_edges": len(edges), "triangles": tri,
            "symmetry_checks": sym,
            "spectrum_groups": spec["eigenvalues_groups"],
            "spectrum_trace": spec["trace"],
            "alpha_exact": ac["alpha"],
            "independent_set_counts": ac["counts_independent_k"],
            "independent4_witness_indices": ac["witness_indices"],
            "independent4_witness_words": ac["witness_words"],
            "MILP": milp,
            "theta_sdp": th_summary,
            "adjacency_matrix": A.tolist(),
        }
        graphs.append(item)
        S_list.append(frozenset(g["S"]))
        print("H", B, "Ssize", len(g["S"]), "edges", len(edges), "tri", tri,
              "alpha", ac["alpha"], "ind4", ac["counts_independent_k"]["4"],
              "ind5", ac["counts_independent_k"]["5"], "theta", th_summary["value_primal"],
              "status", th_summary["status"], flush=True)
    res["graphs"] = graphs

    # ---------------- isomorphism classes under GL(2,7)
    distinct = {}
    for i, S in enumerate(S_list):
        distinct.setdefault(S, []).append(i)
    res["distinct_connection_sets"] = {
        "count": len(distinct),
        "classes_by_identical_S": [v for v in distinct.values()],
    }
    # find explicit linear maps i -> 0 for all i
    maps_to0 = {}
    for i, S in enumerate(S_list):
        found = qe.linear_equiv_check(set(S), set(S_list[0]), limit=None)
        maps_to0[str(i)] = {
            "H_i": list(qe.LINES[i]),
            "num_GL_maps_to_H0": len(found),
            "example_matrix": list(found[0]) if found else None,
            "verified": len(found) > 0,
        }
    # stabilizer of S0
    stab = qe.linear_equiv_check(set(S_list[0]), set(S_list[0]), limit=None)
    # linear equivalence all pairs
    all_pairs = {}
    for i in range(8):
        for j in range(8):
            found = qe.linear_equiv_check(set(S_list[i]), set(S_list[j]), limit=None)
            all_pairs[f"{i},{j}"] = len(found)
    res["isomorphism"] = {
        "group": "GL(2,7), order 2016",
        "all_eight_one_linear_equivalence_class": all(v > 0 for v in all_pairs.values()),
        "counts_by_pair_i_j": all_pairs,
        "maps_i_to_0": maps_to0,
        "linear_stabilizer_of_S0_size": len(stab),
        "affine_automorphism_subgroup_order": 49 * len(stab),
        "note": "Explicit GL maps give graph isomorphisms (linear, fixing 0). Full non-affine automorphism group not separately computed.",
    }
    print("distinct S", len(distinct), "stabilizer", len(stab),
          "affine aut order", 49 * len(stab), flush=True)

    # ---------------- rational dual certificate for representative H0
    print("starting rational dual certificate for H=(1,2,3)...", flush=True)
    t = time.time()
    cert = qe.rational_dual_certificate(49, graphs[0]["theta_sdp"]["n_edges"] and
                                        [(a, b) for a, b in qe.build_QH(qe.LINES[0])["edges"]],
                                        eps=1e-5, den=10 ** 8, exact_store=False)
    cert["elapsed_seconds"] = round(time.time() - t, 3)
    res["rational_theta_dual_certificate_H0"] = cert
    print("rational cert", cert["exact_PSD_of_rational_S"], "y0", cert["rational_y0_float"],
          "elapsed", cert["elapsed_seconds"], flush=True)

    res["elapsed_seconds"] = round(time.time() - t0, 3)
    payload = {"generated_by": "scripts/01_qh_exact.py",
               "arithmetic": "exact integer/Fraction for structure, alpha counts and rational dual; theta SDP/spectrum numeric CLARABEL/numpy",
               "results": res}
    (OUT / "qh_exact.json").write_text(json.dumps(payload, indent=2) + "\n")

    lines = ["Q_H QUOTIENT GRAPHS (8 lines H=<(1,b,c)>, bc=+-1)", "=" * 88]
    lines.append(f"theta^3/7 interval [{float(lo**3/7):.12f}, {float(hi**3/7):.12f}]")
    for it in graphs:
        lines.append(f"H={it['H']}: |S|={it['S_size']} degree={it['degree']} edges={it['num_edges']} triangles={it['triangles']}")
        lines.append(f"  alpha={it['alpha_exact']} counts={it['independent_set_counts']} witness={it['independent4_witness_words']}")
        lines.append(f"  MILP status={it['MILP']['solver_status']} obj={it['MILP']['objective_max']} size={it['MILP']['selected_size']} verified={it['MILP']['independent_verified']}")
        lines.append(f"  theta_SDP={it['theta_sdp']['value_primal']:.12f} dual_y0={it['theta_sdp']['dual_y0']:.12f} min_eigZ={it['theta_sdp']['primal_min_eig_Z']:.3e} min_eigS={it['theta_sdp']['dual_slack_min_eig_numeric']:.3e} residuals=({it['theta_sdp']['residual_Z00_minus_1']:.2e},{it['theta_sdp']['residual_max_Zii_minus_Z0i']:.2e},{it['theta_sdp']['residual_max_edge_Zij']:.2e})")
        lines.append(f"  spectrum groups: {[(round(v,9), m) for v,m in it['spectrum_groups']]}")
    lines.append("")
    lines.append(f"distinct S sets: {len(distinct)}; all8 GL-equivalent: {res['isomorphism']['all_eight_one_linear_equivalence_class']}")
    lines.append(f"linear stabilizer order={len(stab)}, affine automorphism subgroup order={49*len(stab)}")
    lines.append(f"H0 rational dual cert: y0={cert['rational_y0_float']} ({cert['rational_y0_numerator']}/{cert['rational_y0_denominator']}) exact_PSD={cert['exact_PSD_of_rational_S']} eps={cert['eps_margin']} den={cert['denominator_limit']} time={cert['elapsed_seconds']}s")
    (OUT / "qh_exact.txt").write_text("\n".join(lines) + "\n")
    print("elapsed", round(time.time() - t0, 3))


if __name__ == "__main__":
    main()
