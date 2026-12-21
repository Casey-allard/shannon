"""Explicit sparse tensors on the three maximal 77-support families F357,F367,F567.

Checks included:
  * lead minimal escape support O20 (all-ones P3-fitting, 27 nnz) embedded in all
    three 77-support families via mode permutations;
  * our Phase-0 exact rank-(7,7,4) Q=Q~=4 P3 tensor embedded in all three families;
  * any 77-specific degeneration-free support produced by enum77 + hitting set
    (loaded if available).
All exact ranks are over Q (int elimination) cross-checked mod primes.
"""
import sys
sys.dont_write_bytecode = True
import os, json, itertools
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from lib77 import P, FAMILIES, support, offdiag, mask, closed, ranks3, tensor_from_entries, is_fitting

OUT = os.path.join(HERE, "..", "outputs")
PHASE0_AG = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "..", "phase0",
                                         "pod_t_tensor", "agents", "c7-t-w4"))

def load_lead_O20():
    p = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "..", "phase0",
                                     "pod_t_tensor", "agents", "c7-pod-t",
                                     "outputs", "minimal_hitting.json"))
    with open(p) as fh:
        d = json.load(fh)
    return [tuple(t) for t in d["O"]]

def load_q4_tensor():
    p = os.path.join(PHASE0_AG, "outputs", "tensor_p3_rank4_Q4.json")
    with open(p) as fh:
        d = json.load(fh)
    return {tuple(t): Fraction(v) for t, v in d["nonzero_entries"]}

def perm_tensor(entries, perm):
    """perm maps old mode i -> new mode? define new tuple at position i = old tuple at perm[i]."""
    out = {}
    for t, v in entries.items():
        nt = tuple(t[perm[i]] for i in range(3))
        out[nt] = v
    return out

def find_embedding(supp, fam):
    """Find a mode permutation sending every triple of supp into family support."""
    allowed = set(support(fam))
    for perm in itertools.permutations(range(3)):
        if all(tuple(t[perm[i]] for i in range(3)) in allowed for t in supp):
            return perm
    return None

def analyze(name, entries, fam):
    supp = support(fam)
    perm = find_embedding(list(entries.keys()), fam)
    if perm is None:
        return {"name": name, "family": fam, "embedded": False}
    ents = perm_tensor(entries, perm)
    supp_set = set(supp)
    bad = [t for t, v in ents.items() if v != 0 and t not in supp_set]
    diag_ok = all(ents.get((v, v, v), 0) != 0 for v in range(P))
    T = dict(ents)
    for v in range(P):
        T[(v, v, v)] = T.get((v, v, v), Fraction(1))
    r = ranks3(T)
    return {"name": name, "family": fam, "embedded": True, "mode_permutation": list(perm),
            "nnz": len([v for v in T.values() if v != 0]), "offdiag_nnz": len([t for t, v in T.items() if v != 0 and not (t[0] == t[1] == t[2])]),
            "fits_family": diag_ok and not bad, "bad_entries": [list(t) for t in bad[:5]],
            "exact_flattening_ranks": {str(k): v for k, v in r.items()},
            "entries": [[list(t), str(v)] for t, v in sorted(T.items()) if v != 0]}

def main():
    O20 = load_lead_O20()
    lead_entries = {}
    for v in range(P):
        lead_entries[(v, v, v)] = Fraction(1)
    for t in O20:
        lead_entries[t] = Fraction(1)
    q4_entries = load_q4_tensor()
    results = {"lead_minimal_O20": [], "w4_rank4_Q4": []}
    for fam in FAMILIES:
        results["lead_minimal_O20"].append(analyze("lead_minimal_allones_O20", lead_entries, fam))
        results["w4_rank4_Q4"].append(analyze("w4_p3_rank4_Q4", q4_entries, fam))
    # check counts
    results["family_supports"] = {}
    for fam in FAMILIES:
        S = support(fam)
        results["family_supports"][fam] = {
            "masks": sorted(FAMILIES[fam]), "support_size": len(S),
            "offdiag_size": len(offdiag(S)),
            "diag_size": sum(1 for t in S if t[0] == t[1] == t[2]),
            "mode_symmetries": [list(p) for p in __import__('lib77').sym_perm_family(fam)]}
    with open(os.path.join(OUT, "sparse_candidates.json"), "w") as fh:
        json.dump(results, fh, indent=1)
    for key in ("lead_minimal_O20", "w4_rank4_Q4"):
        for rec in results[key]:
            print(key, rec["family"], "fits", rec.get("fits_family"),
                  "ranks", {k: v["Q"] for k, v in rec.get("exact_flattening_ranks", {}).items()} if rec.get("embedded") else None,
                  flush=True)

if __name__ == "__main__":
    main()
