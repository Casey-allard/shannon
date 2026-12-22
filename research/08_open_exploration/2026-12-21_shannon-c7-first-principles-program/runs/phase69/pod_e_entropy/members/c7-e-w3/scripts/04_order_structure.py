#!/usr/bin/env python3
"""Phase 69 c7-e-w3: fine structure of the coordinate-order landscape.

Facts recorded (float trie; exact values in 01_verify_records.json):
  * identity-order separating prefix length ell*: smallest ell such that all
    rows of D have distinct length-ell prefixes.  For ell >= ell*, every trie
    conditional distribution is degenerate (C_i=1, phi=0, -ln C=0), so R_phi,
    R2 and R_J receive zero contribution from positions ell >= ell*.
  * therefore any permutation of the trailing positions >= ell* is an exact
    symmetry of R_phi/R2/RJ at the identity prefix (tested by full suffix
    reversal and 4 random suffix permutations).
  * adjacent-swap deltas are nonzero only for swaps inside the first ell*
    positions; these deltas for n18 are exactly the n15 deltas (product law).
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(6904)

K15 = np.array([
    [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
    [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
    [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3],
], dtype=np.int64)
K18 = L.block_diag_product(K15, np.array([[1, 2, 3]], dtype=np.int64))
D15 = L.mitm_D(K15)
D18 = L.mitm_D(K18)


def main():
    t0 = time.time()
    out = {"phase": 69, "member": "c7-e-w3"}
    checks = []

    def chk(name, cond, detail=None):
        checks.append({"check": name, "ok": bool(cond), "detail": detail})
        return bool(cond)

    res = {}
    for tag, D in [("n15", D15), ("n18", D18)]:
        n = D.shape[1]
        base = L.trie_float(D)
        # unique prefix counts by length
        counts = []
        ell_star = None
        for ell in range(1, n + 1):
            u = int(np.unique(D[:, :ell], axis=0).shape[0])
            counts.append(u)
            if u == D.shape[0] and ell_star is None:
                ell_star = ell
        # adjacent swap deltas
        adj = []
        for i in range(n - 1):
            o = list(range(n))
            o[i], o[i + 1] = o[i + 1], o[i]
            m = L.trie_float(D, o)
            adj.append({"i": i, "dRphi": m["R_phi"] - base["R_phi"],
                        "dR2": m["R2"] - base["R2"], "dRJ": m["R_J"] - base["R_J"]})
        nonzero_adj = [i for i, a in enumerate(adj) if abs(a["dRphi"]) > 1e-13]
        zero_adj = [i for i, a in enumerate(adj) if abs(a["dRphi"]) <= 1e-13]
        # suffix reversal and random suffix permutations
        suffix_tests = []
        for name, o in [("reverse_suffix_from_ellstar",
                         list(range(ell_star)) + list(range(n - 1, ell_star - 1, -1)))] + \
                       [(f"rand_suffix_perm_{t}",
                         list(range(ell_star)) + rng.permutation(np.arange(ell_star, n)).tolist())
                        for t in range(4)]:
            m = L.trie_float(D, o)
            ds = max(abs(m[k] - base[k]) for k in ("R_phi", "R2", "R_J", "R_full", "HminusL"))
            suffix_tests.append({"case": name, "order": o, "max_abs_metric_diff": ds})
        # prefix-only changes: swap two positions inside first ell* (i<j<ell*)
        prefix_swap_changes = 0
        prefix_swap_tested = 0
        for i in range(ell_star):
            for j in range(i + 1, ell_star):
                o = list(range(n))
                o[i], o[j] = o[j], o[i]
                m = L.trie_float(D, o)
                prefix_swap_tested += 1
                if abs(m["R_phi"] - base["R_phi"]) > 1e-13:
                    prefix_swap_changes += 1
        res[tag] = {
            "n": n, "D": int(D.shape[0]),
            "unique_prefix_counts_by_length": counts,
            "ell_star": ell_star,
            "levels_with_nonzero_Ephi": [len(L.trie_float(D)["Ephi_levels"]) -
                                         sum(1 for x in reversed(base["Ephi_levels"]) if x == 0.0)],
            "base_R_phi": base["R_phi"], "base_R2": base["R2"], "base_RJ": base["R_J"],
            "base_Ephi_by_level": base["Ephi_levels"],
            "base_EC_by_level": base["EC"],
            "adjacent_swap_deltas": adj,
            "adjacent_swaps_that_change_Rphi": nonzero_adj,
            "adjacent_swaps_with_zero_Rphi_delta": zero_adj,
            "suffix_permutation_tests": suffix_tests,
            "prefix_swaps_tested": prefix_swap_tested,
            "prefix_swaps_that_change_Rphi": prefix_swap_changes,
        }
        chk(f"{tag}_ell_star_found", ell_star is not None, ell_star)
        chk(f"{tag}_suffix_perm_symmetry",
            all(s["max_abs_metric_diff"] < 1e-12 for s in suffix_tests),
            max(s["max_abs_metric_diff"] for s in suffix_tests))
        # For BOTH records only swaps inside the first 8 positions of the n15
        # block (i = 0..6) change R_phi.  For n18 the extra levels up to
        # ell_star=16 are needed to separate the line label but are product
        # (n15 trailing coords are already determined by the first 8; the line
        # symbol contributes its constant .15249066295 wherever it sits).
        chk(f"{tag}_adjacent_changes_only_first8_block_coords",
            nonzero_adj == list(range(7)) and len(zero_adj) == len(adj) - 7,
            {"nonzero": nonzero_adj, "zero_count": len(zero_adj), "ell_star": ell_star})

    # n15 vs n18: the first-block adjacent deltas coincide for i < ell*_15
    e15 = res["n15"]["ell_star"]
    d15 = [a["dRphi"] for a in res["n15"]["adjacent_swap_deltas"][:e15 - 1]]
    d18 = [a["dRphi"] for a in res["n18"]["adjacent_swap_deltas"][:e15 - 1]]
    maxdiff = max(abs(a - b) for a, b in zip(d15, d18))
    res["n18_first8_adjacent_deltas_equal_n15"] = bool(maxdiff < 1e-12)
    res["n18_n15_baseline_adjacent_delta_maxdiff"] = maxdiff
    chk("n18_first8_adjacent_deltas_equal_n15", maxdiff < 1e-12, maxdiff)

    out["records"] = res
    out["all_checks_ok"] = all(c["ok"] for c in checks)
    out["n_checks"] = len(checks)
    out["checks"] = checks
    out["secs"] = time.time() - t0
    with open(os.path.join(OUT, "04_order_structure.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps({"all_checks_ok": out["all_checks_ok"], "n_checks": out["n_checks"],
                      "n15_ell_star": res["n15"]["ell_star"], "n18_ell_star": res["n18"]["ell_star"],
                      "n15_changed_adj": res["n15"]["adjacent_swaps_that_change_Rphi"],
                      "n18_changed_adj": res["n18"]["adjacent_swaps_that_change_Rphi"],
                      "secs": round(out["secs"], 2)}, indent=1))
    if not out["all_checks_ok"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
