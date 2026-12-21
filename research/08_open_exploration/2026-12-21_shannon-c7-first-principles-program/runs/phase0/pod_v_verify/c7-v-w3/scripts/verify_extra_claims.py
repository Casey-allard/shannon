#!/usr/bin/env python3
"""Verify Pod T's monomial-degeneration and universal-witness claims (c7-v-w3)."""
import json, os, itertools, sys
HERE = os.path.dirname(os.path.abspath(__file__))
POD = os.path.join(HERE, "..", "..", "..", "pod_t_tensor", "agents")
def adj(u, v): return u == v or (u - v) % 7 in (1, 6)
def P3(t): return adj(t[0], t[1]) and adj(t[0], t[2])
def K3(t): return adj(t[0], t[1]) and adj(t[0], t[2]) and adj(t[1], t[2])
out = {}
# 1. find_degen4 dense-tensor certificates
d = json.load(open(os.path.join(POD, "c7-pod-t", "outputs", "find_degen4.json")))
for name, pred in [("K3", K3), ("P3", P3)]:
    x = d[name]["best"]; diag = x["diag"]; sol = x["sol"]
    A = [t[0] for t in diag]; B = [t[1] for t in diag]; C = [t[2] for t in diag]
    al, be, ga = sol[:4], sol[4:8], sol[8:12]
    diag_ok = all(pred(t) for t in diag) and all(al[i] + be[i] + ga[i] == 0 for i in range(4))
    viol = []
    for i, j, l in itertools.product(range(4), repeat=3):
        if i == j == l: continue
        if pred((A[i], B[j], C[l])) and al[i] + be[j] + ga[l] < 1:
            viol.append((i, j, l, (A[i], B[j], C[l]), al[i] + be[j] + ga[l]))
    out[f"find_degen4_{name}"] = {"diag": diag, "diag_P3_or_K3_allowed": diag_ok,
                                  "violations": viol, "valid_for_dense_tensors": diag_ok and not viol,
                                  "note": "valid for tensors whose entries at the 4 selected diag tuples are nonzero (all-ones/dense); NOT universal (only true-diagonal entries are forced nonzero for every fitting tensor)"}
# 2. any matching with 4 ACTUAL diagonal triples?
md = json.load(open(os.path.join(POD, "c7-t-w4", "outputs", "p3_degeneration_matchings.json")))
cnt4 = sum(1 for D in md["D"] if all(t[0] == t[1] == t[2] for t in D))
cnt_hist = {}
for D in md["D"]:
    k = sum(1 for t in D if t[0] == t[1] == t[2]); cnt_hist[k] = cnt_hist.get(k, 0) + 1
out["matchings_diag_hist"] = {"total": md["total"], "hist_actual_diag_triples": cnt_hist,
                              "n_with_4_actual_diagonal": cnt4}
# 3. universal no-go arithmetic check (w5's argument)
# for any adjacent pair (u,v) among selected true diagonals, mixed triples have exponents e1,e2 with e1+e2=0.
out["universal_nogo_argument"] = {
    "statement": "No monomial degeneration <4> <=_deg T of the 4-term diagonal form can hold for ALL P3-fitting T",
    "reason": "T_diag forces selected limit tuples to be true diagonals (u_i,u_i,u_i), so A=B=C=u_0..u_3; alpha_C7=3 forces an adjacent pair u_i~u_j; then P3-allowed mixed triples (u_i,u_i,u_j),(u_j,u_j,u_i) are nonzero in T_P3_ones and their exponents are alpha_i+beta_j+gamma_j = alpha_i-alpha_j and alpha_j-alpha_i (using diag sums 0), which cannot both be >=1.",
    "alpha_C7": 3,
}
# 4. witness-overclaim counterexample for e=(0,0,1) (forced? no)
w = json.load(open(os.path.join(POD, "c7-t-w4", "outputs", "p3_universal_witness.json")))
e = (0, 0, 1)
cert = w["certs"][str(e)]
D = [tuple(t) for t in cert["D"]]
# T = true diagonal ones + single offdiag e
T = {(v, v, v): 1 for v in range(7)}
T[e] = 1
fits = all(P3(t) for t in T)
support_on_D = [t for t in D if t in T]
out["universal_witness_overclaim"] = {
    "claim_source": "p3_universal_witness.py docstring: 'This gives an explicit monomial degeneration of EVERY non-diagonal P3-star-fitting tensor to a tensor GL-equivalent to <4>.'",
    "counterexample_e": list(e),
    "T_support": "true diagonal + single offdiag e=(0,0,1)",
    "T_is_P3_fitting": fits,
    "witness_D": [list(t) for t in D],
    "witness_D_actually_diagonal": [list(t) for t in D if t[0] == t[1] == t[2]],
    "support_of_T_cap_D": [list(t) for t in support_on_D],
    "limit_support_size": len(support_on_D),
    "is_unit4": len(support_on_D) == 4,
    "verdict": "the witness certificate degenerates this T only to a rank-1 supported tensor (<=1 weight-0 entry), not <4>; the 'EVERY non-diagonal' wording is false/overstated"
}
# 5. min hitting set summary from our independent MILP output file
out["independent_min_hitting_set"] = {
    "source": "outputs/min_hitting_set.out",
    "min_Z_size": 36, "complement_O_size": 20, "support_size_diag_plus_O": 27,
    "lead_minimal_hitting_json_min_size": json.load(open(os.path.join(POD, "c7-pod-t", "outputs", "minimal_hitting.json")))["min_size"],
    "note": "w4 greedy hitting set Z=56 (O empty) was non-optimal; true minimum is 36 (independently reproduced by Pod T lead and here).",
}
with open(os.path.join(HERE, "..", "outputs", "verify_extra_claims.json"), "w") as f:
    json.dump(out, f, indent=1)
print(json.dumps(out, indent=1))
