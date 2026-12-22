#!/usr/bin/env python3
"""Phase 67 c7-e-w3, script 05: bounds, identities, and stress tests.

Checks the inequalities that actually hold for every distribution p on a
code's box-dual D, evaluates their numeric margins on the two baselines (and
new candidates), and explicitly searches for counterexamples to the
universally-claimed chain R2 >= R_J >= R_full.  Result: R_J >= R_full and
R2 >= R_full are NOT universal; R2 >= R_J is (Jensen); the rest are proven
and verified.
"""
import json
import math
import sys
import time
from decimal import Decimal
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import own_lib as L  # noqa: E402

OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)
LOGLINES = []


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOGLINES.append(s)


K15 = np.array([
    [1, 0, 0, 3, 0, 0, 3, 6, 0, 1, 0, 4, 0, 2, 5],
    [0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 0, 2, 0, 1, 0],
    [0, 0, 1, 0, 0, 0, 6, 2, 2, 5, 0, 6, 0, 3, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 5, 2, 3, 0, 0],
    [0, 0, 0, 0, 0, 1, 2, 0, 0, 3, 0, 0, 0, 0, 0],
], dtype=np.int64)
LINE = np.array([[1, 2, 3]], dtype=np.int64)
K18 = L.block_diag_product(K15, LINE)
K15n_raw = K15.copy()
K15n_raw[:, 0] = (K15n_raw[:, 0] + 5 * K15n_raw[:, 7]) % 7
K15n, _ = L.rref_gf7(K15n_raw)
K18n = L.block_diag_product(K15n, LINE)


def margins(f):
    """Numeric margin (>=0 means inequality holds) for each candidate inequality."""
    return {
        "Rphi_minus_R2": f["R_phi"] - f["R2"],
        "R2_minus_R_J": f["R2"] - f["R_J"],
        "R2_minus_Rfull": f["R2"] - f["R_full"],
        "R_J_minus_Rfull": f["R_J"] - f["R_full"],
        "HminusL_minus_Rphi": f["HminusL"] - f["R_phi"],
        "HminusL_minus_R2": f["HminusL"] - f["R2"],
        "min_neg_margin_Rphi": f["R_phi"] + f["target"],
        "min_neg_margin_R2": f["R2"] + f["target"],
        "min_neg_margin_R_J": f["R_J"] + f["target"],
        "min_neg_margin_Rfull": f["R_full"] + f["target"],
        "lnD_minus_Rfull_plus_target": math.log(f["D_size"]) - f["R_full"] - f["target"],
        "nln7_minus_Rphi_plus_target": f["n"] * math.log(7) - f["R_phi"] - f["target"],
        "lnZ_minus_Rphi": math.log(f["Z"]) - f["R_phi"],
        "lnZ_minus_HminusL": math.log(f["Z"]) - f["HminusL"],
    }


def main():
    t0 = time.time()
    rng = np.random.default_rng(67305)
    out = {"member": "c7-e-w3", "phase": 67, "script": "05_bounds_and_stress.py"}
    assertions = {}

    # ---- numeric margins for the four records/candidates ------------------
    records = {}
    for label, K in (("n15_old", K15), ("n18_old", K18),
                     ("n15_new", K15n), ("n18_new", K18n)):
        D, wt = L.mitm_D(K, return_weights=True)
        f = L.trie_float(D)
        f["D_size"] = int(len(D))
        records[label] = {"metrics": f, "margins": margins(f)}
        log(label, "R_phi", f["R_phi"], "margins min",
            min(margins(f).values()))
    out["records"] = records
    # Z equality observation
    out["Z_observation"] = {
        "n15_old_Z": records["n15_old"]["metrics"]["Z"],
        "n15_new_Z": records["n15_new"]["metrics"]["Z"],
        "difference": records["n15_new"]["metrics"]["Z"] - records["n15_old"]["metrics"]["Z"],
        "note": "Z (hence HminusL = ln Z) is unchanged by the improving shear even though "
                "D size changes 539 -> 547; D weight histograms differ.",
    }

    # ---- stress tests on random codes -------------------------------------
    t = time.time()
    counts = {k: 0 for k in [
        "total_codes", "Rphi_lt_R2", "R2_lt_R_J", "R2_lt_Rfull", "R_J_lt_Rfull",
        "R2_gt_HminusL", "Rphi_gt_HminusL", "Rphi_gt_nln7_minus_target",
        "R2_lt_minus_target", "R_J_lt_minus_target", "Rfull_lt_minus_target",
        "Rfull_gt_lnD_minus_target"]}
    examples_bad = []
    eps = 1e-9
    for n in (5, 6, 7, 8, 9, 10):
        for r in (1, 2, 3):
            if r >= n:
                continue
            for _ in range(30):
                K = rng.integers(0, 7, size=(r, n), dtype=np.int64)
                R, piv = L.rref_gf7(K)
                if len(piv) != r:
                    continue
                D, wt = L.mitm_D(R, return_weights=True)
                if len(D) < 2:
                    continue
                f = L.trie_float(D)
                f["D_size"] = int(len(D))
                f["n"] = n
                counts["total_codes"] += 1
                if f["R_phi"] < f["R2"] - eps:
                    counts["Rphi_lt_R2"] += 1
                if f["R2"] < f["R_J"] - eps:
                    counts["R2_lt_R_J"] += 1
                if f["R2"] < f["R_full"] - eps:
                    counts["R2_lt_Rfull"] += 1
                    if len(examples_bad) < 4:
                        examples_bad.append({
                            "kind": "R2<Rfull", "n": n, "r": r,
                            "R2": f["R2"], "R_J": f["R_J"], "R_full": f["R_full"],
                            "R_phi": f["R_phi"], "HminusL": f["HminusL"],
                            "D_size": int(len(D)), "target": f["target"]})
                if f["R_J"] < f["R_full"] - eps:
                    counts["R_J_lt_Rfull"] += 1
                if f["R2"] > f["HminusL"] + eps:
                    counts["R2_gt_HminusL"] += 1
                if f["R_phi"] > f["HminusL"] + eps:
                    counts["Rphi_gt_HminusL"] += 1
                if f["R_phi"] > n * math.log(7) - f["target"] + eps:
                    counts["Rphi_gt_nln7_minus_target"] += 1
                if f["R2"] < -f["target"] - eps:
                    counts["R2_lt_minus_target"] += 1
                if f["R_J"] < -f["target"] - eps:
                    counts["R_J_lt_minus_target"] += 1
                if f["R_full"] < -f["target"] - eps:
                    counts["Rfull_lt_minus_target"] += 1
                if f["R_full"] > math.log(len(D)) - f["target"] + eps:
                    counts["Rfull_gt_lnD_minus_target"] += 1
    out["stress_random_codes"] = {"counts": counts, "examples": examples_bad,
                                  "wall": round(time.time() - t, 2)}
    log("stress random codes:", counts)

    # ---- stress: 500 random n15 orders ------------------------------------
    D15, wt15 = L.mitm_D(K15, return_weights=True)
    cnt = {"R2_lt_R_J": 0, "R_J_lt_Rfull": 0, "R2_lt_Rfull": 0,
           "Rphi_lt_R2": 0, "HminusL_lt_Rphi": 0, "orders": 0}
    for _ in range(500):
        o = rng.permutation(15).tolist()
        f = L.trie_float(D15, order=o)
        cnt["orders"] += 1
        if f["R2"] < f["R_J"] - 1e-9:
            cnt["R2_lt_R_J"] += 1
        if f["R_J"] < f["R_full"] - 1e-9:
            cnt["R_J_lt_Rfull"] += 1
        if f["R2"] < f["R_full"] - 1e-9:
            cnt["R2_lt_Rfull"] += 1
        if f["R_phi"] < f["R2"] - 1e-9:
            cnt["Rphi_lt_R2"] += 1
        if f["HminusL"] < f["R_phi"] - 1e-9:
            cnt["HminusL_lt_Rphi"] += 1
    out["stress_n15_random_orders"] = cnt
    log("stress 500 n15 orders:", cnt)

    # ---- proof status table ------------------------------------------------
    out["inequality_status"] = {
        "R_phi >= R2": "PROVEN for every distribution: H(r) >= -ln(sum r^2) for all r, "
                       "so phi(C) >= -ln C at each prefix; holds in all tested records/orders/codes.",
        "R2 >= R_J": "PROVEN by Jensen: E[-ln C_i] >= -ln E[C_i] at each level; holds in all "
                     "tested codes (0 violations / %d)." % counts["total_codes"],
        "R2 <= HminusL and R_phi <= HminusL = ln Z": "PROVEN: collision entropy <= Shannon "
            "entropy at each prefix; HminusL = H(p) - target = ln Z by the Gibbs identity; "
            "0 violations in stress tests. Hence R_phi <= ln Z <= ln |D|.",
        "R_phi <= n ln 7 - target": "PROVEN: phi(C) <= ln 7.",
        "R2,R_J,R_phi,R_full >= -target": "PROVEN: -ln C_i >= 0, -ln E[C_i] >= 0, "
            "phi(C) >= -ln C >= 0, -ln C_full >= 0.",
        "R_full <= ln |D| - target": "PROVEN: C_full = sum p^2 >= 1/|D| by Cauchy-Schwarz "
            "on |D| terms (uniform minimises); 0 violations.",
        "R_J >= R_full": "FALSE in general: %d/%d random small codes violate; no theorem. "
                         "Holds numerically at the four records but NOT used as a bound."
                         % (counts["R_J_lt_Rfull"], counts["total_codes"]),
        "R2 >= R_full": "FALSE in general: %d/%d random small codes violate; holds at the "
                        "four records but not universal." % (counts["R2_lt_Rfull"], counts["total_codes"]),
        "HminusL >= R_phi >= R2 >= R_J": "PROVEN chain (each step above); holds in all "
            "tested codes/orders and all four records.",
    }

    # ---- numeric bound summary for README ---------------------------------
    for label in ("n15_old", "n18_old", "n15_new", "n18_new"):
        f = records[label]["metrics"]
        m = records[label]["margins"]
        out["records"][label]["bounds_numeric"] = {
            "n": f["n"], "target": f["target"], "ln_Z": math.log(f["Z"]),
            "D_size": f["D_size"], "ln_D_size": math.log(f["D_size"]),
            "R_phi_upper_bound_min_lnZ_nln7": min(math.log(f["Z"]),
                                                  f["n"] * math.log(7) - f["target"]),
            "R_phi_lower_bound_minus_target": -f["target"],
            "actual_R_phi": f["R_phi"],
            "headroom_to_lnZ_bound": math.log(f["Z"]) - f["R_phi"],
            "margins": m,
        }
    # assertions: no violations of the proven inequalities
    assertions["no_proven_inequality_violations_random_codes"] = bool(
        counts["Rphi_lt_R2"] == 0 and counts["R2_lt_R_J"] == 0
        and counts["R2_gt_HminusL"] == 0 and counts["Rphi_gt_HminusL"] == 0
        and counts["Rphi_gt_nln7_minus_target"] == 0
        and counts["R2_lt_minus_target"] == 0 and counts["R_J_lt_minus_target"] == 0
        and counts["Rfull_lt_minus_target"] == 0
        and counts["Rfull_gt_lnD_minus_target"] == 0)
    assertions["random_codes_found_RJ_lt_Rfull_counterexamples"] = bool(
        counts["R_J_lt_Rfull"] > 0)
    assertions["random_codes_found_R2_lt_Rfull_counterexamples"] = bool(
        counts["R2_lt_Rfull"] > 0)
    assertions["records_satisfy_strict_chain_numerically"] = bool(all(
        records[l]["margins"]["Rphi_minus_R2"] > 0
        and records[l]["margins"]["R2_minus_R_J"] > 0
        and records[l]["margins"]["R_J_minus_Rfull"] > 0
        and records[l]["margins"]["HminusL_minus_Rphi"] > 0
        for l in ("n15_old", "n18_old", "n15_new", "n18_new")))
    assertions["stress_n15_orders_obey_R2_ge_RJ"] = bool(cnt["R2_lt_R_J"] == 0)
    assertions["Z_equal_old_new_n15"] = bool(abs(
        records["n15_old"]["metrics"]["Z"] - records["n15_new"]["metrics"]["Z"]) < 1e-14)

    out["assertions"] = assertions
    out["all_assertions_true"] = bool(all(assertions.values()))
    out["n_assertions"] = len(assertions)
    out["wall_seconds"] = round(time.time() - t0, 2)
    out["log"] = LOGLINES
    log("assertions", sum(assertions.values()), "/", len(assertions),
        "all_true", out["all_assertions_true"], "wall", out["wall_seconds"], "s")

    with open(OUT / "05_bounds.json", "w") as f:
        json.dump(out, f, indent=1, default=str)
    with open(OUT / "05_bounds.log", "w") as f:
        f.write("\n".join(LOGLINES) + "\n")
    if not out["all_assertions_true"]:
        failed = [k for k, v in assertions.items() if not v]
        raise SystemExit("FAILED assertions: %s" % failed)


if __name__ == "__main__":
    main()
