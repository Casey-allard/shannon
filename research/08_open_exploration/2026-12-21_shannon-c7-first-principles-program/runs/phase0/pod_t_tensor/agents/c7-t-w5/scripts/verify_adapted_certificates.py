#!/usr/bin/env python3
"""Verify adapted P3 / K3 monomial degenerations and the true-diagonal no-go counts."""
import sys
sys.dont_write_bytecode = True
import os, json, itertools
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
sys.path.insert(0, HERE)
from lib_exact import cycle_adj, is_clique

A = cycle_adj(7)
def adj(u, v):
    return bool(u == v or A[u, v])
def P3(t):
    return adj(t[0], t[1]) and adj(t[0], t[2])
def K3(t):
    return adj(t[0], t[1]) and adj(t[0], t[2]) and adj(t[1], t[2])

def cert_record(name, diag, al, be, ga, pat):
    A_ = [t[0] for t in diag]; B_ = [t[1] for t in diag]; C_ = [t[2] for t in diag]
    triples = []
    for i in range(4):
        for j in range(4):
            for l in range(4):
                t = (A_[i], B_[j], C_[l])
                e = al[i] + be[j] + ga[l]
                triples.append({"i": i, "j": j, "l": l, "tuple": list(t), "exp": int(e),
                                "diag": i == j == l, "allowed": bool(pat(t)),
                                "true_diag": bool(t[0] == t[1] == t[2])})
    off_allowed = [t for t in triples if (not t["diag"]) and t["allowed"]]
    bad = [t for t in off_allowed if t["exp"] <= 0]
    mind = [min([t["exp"] for t in off_allowed if t["i"] == i] or [None]) for i in range(4)]
    return {
        "name": name, "diag_tuples": [list(t) for t in diag],
        "diag_allowed": [bool(pat(t)) for t in diag],
        "diag_true_diagonal": [bool(t[0] == t[1] == t[2]) for t in diag],
        "omega": {"alpha": list(al), "beta": list(be), "gamma": list(ga)},
        "diag_exponent_sums": [int(al[i] + be[i] + ga[i]) for i in range(4)],
        "num_non_diag_allowed_triples": len(off_allowed),
        "min_exponent_per_i": mind,
        "violations_exp_le_0": bad,
        "all_64_triples": triples,
        "valid_for_all_tensors_nonzero_on_diag_tuples": bool(
            all(al[i] + be[i] + ga[i] == 0 for i in range(4)) and len(bad) == 0),
    }

diagP3 = [(2, 2, 1), (3, 4, 2), (6, 6, 0), (4, 5, 5)]
alP3 = [0, -60, 60, 0]; beP3 = [60, 59, -60, -59]; gaP3 = [-60, 1, 0, 59]
recP3 = cert_record("adapted_P3_certificate", diagP3, alP3, beP3, gaP3, P3)
recP3_under_K3 = cert_record("adapted_P3_certificate_under_K3", diagP3, alP3, beP3, gaP3, K3)
diagK3 = [(0, 0, 0), (4, 5, 4), (1, 1, 2), (5, 6, 5)]
alK3 = [0, 0, 1, 1]; beK3 = [-60, 60, 59, 58]; gaK3 = [60, -60, -60, -59]
recK3 = cert_record("K3_certificate", diagK3, alK3, beK3, gaK3, K3)
recK3_under_P3 = cert_record("K3_certificate_under_P3", diagK3, alK3, beK3, gaK3, P3)

# universal true-diagonal impossibility: count 7^4 tuples; classify
n_total = 0; n_repeat = 0; n_distinct = 0; n_distinct_with_edge = 0; n_distinct_independent = 0
for u in itertools.product(range(7), repeat=4):
    n_total += 1
    if len(set(u)) < 4:
        n_repeat += 1
    else:
        n_distinct += 1
        has_edge = any(A[u[i], u[j]] for i in range(4) for j in range(i + 1, 4))
        if has_edge:
            n_distinct_with_edge += 1
        else:
            n_distinct_independent += 1
out = {
    "adapted_P3": recP3,
    "adapted_P3_under_K3": recP3_under_K3,
    "K3_certificate": recK3,
    "K3_certificate_under_P3": recK3_under_P3,
    "true_diagonal_universal_no_go_counts": {
        "ordered_4_tuples_from_7": n_total,
        "with_repeated_vertex": n_repeat,
        "all_distinct": n_distinct,
        "distinct_containing_an_edge_of_C7": n_distinct_with_edge,
        "distinct_independent_4sets": n_distinct_independent,
        "alpha_C7": 3,
        "analytic_reason_repeats": "if a value u repeats with multiplicity m>=2, summing e_ijl over the m^3 selected triples in that value class gives 0 on the left, but m diagonal zeros + (m^3-m) constraints >=1 gives a contradiction",
        "analytic_reason_distinct": "any 4 distinct vertices contain an edge (u_i,u_j); constraints on (u_i,u_j,u_j) and (u_j,u_i,u_i) are alpha_i-alpha_j>=1 and alpha_j-alpha_i>=1, whose sum is 0",
    },
}
with open(os.path.join(OUT, "verify_adapted_certificates.json"), "w") as f:
    json.dump(out, f, indent=1)
print("P3 valid:", recP3["valid_for_all_tensors_nonzero_on_diag_tuples"], "min per i", recP3["min_exponent_per_i"],
      "violations", len(recP3["violations_exp_le_0"]))
print("P3 under K3:", recP3_under_K3["valid_for_all_tensors_nonzero_on_diag_tuples"],
      "violations", [(t["i"], t["j"], t["l"], t["tuple"], t["exp"]) for t in recP3_under_K3["violations_exp_le_0"]])
print("K3 valid:", recK3["valid_for_all_tensors_nonzero_on_diag_tuples"], "min per i", recK3["min_exponent_per_i"],
      "violations", len(recK3["violations_exp_le_0"]))
print("K3 under P3:", recK3_under_P3["valid_for_all_tensors_nonzero_on_diag_tuples"],
      "violations", [(t["i"], t["j"], t["l"], t["tuple"], t["exp"]) for t in recK3_under_P3["violations_exp_le_0"]])
print("counts:", out["true_diagonal_universal_no_go_counts"])
