#!/usr/bin/env python3
"""Phase 73 c7-e-w3: standalone exact verification of the order-move candidate.

Candidate = canonical RREF of baseline K[:, order] with
  order = [0, 2, 3, 1, 5, 4, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20]
i.e. the coordinate permutation obtained by the adjacent-swap/wide order
hillclimb (composition of 4-cycle on columns 1,2,3 and swap 4,5).

Verifies directly from the printed candidate RREF rows:
  * rank 7, pivots [0,1,2,3,5,8,12], canonical RREF, nullspace dim 14
  * equals canonical RREF of baseline K[:, order]
  * hitting brute: bad 0 / 823,542 nonzero codewords, per-coord uniform
  * D by own MITM (7317) and fast MITM at splits, kernel-exact/negation/zero
  * D equals column relabel of baseline D; Decimal-80 direct trie metrics;
    Decimal-80 vs Decimal-100 convergence; proven inequalities; positivity.
  * equality with Decimal-80 trie of baseline D at the stated order.
Writes outputs/04_candidate.json.  Reports only the order-move candidate; no
all-n/Theta claim.  Independent audit still required.
"""
import json
import os
import sys
import time
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import baseline as B  # noqa: E402
import hit_lib as H  # noqa: E402
import mitm_lib as M  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CHECKS = []
METRIC_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]
ORDER = [0, 2, 3, 1, 5, 4, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20]
K_CAND = np.array([
    [1, 0, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 1, 2, 0, 0, 5, 3, 0, 0],
    [0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 6, 0, 0, 0, 0, 2, 3, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 5, 5, 0, 0, 0, 0, 0],
    [0, 0, 0, 1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 3],
    [0, 0, 0, 0, 0, 1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 2, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 2, 1, 0, 0, 0, 0, 4, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 0, 0, 0, 3, 0],
], dtype=np.int64)


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def dstr(x, digits=80):
    return format(x, "." + str(digits) + "g")


def main():
    t_all = time.time()
    getcontext().prec = 100
    K = K_CAND
    n = 21
    r = 7
    R, piv = L.rref_gf7(K)
    chk("cand_shape_7x21", K.shape == (7, 21), list(K.shape))
    chk("cand_rank_7", len(piv) == 7, len(piv))
    chk("cand_pivots_0_1_2_3_5_8_12", [int(p) for p in piv] == [0, 1, 2, 3, 5, 8, 12],
        [int(p) for p in piv])
    chk("cand_canonical_RREF", bool(np.array_equal(R, K)))
    chk("cand_unit_pivots",
        all(int(K[i, p]) == 1 and int(np.count_nonzero(K[:, p])) == 1
            for i, p in enumerate(piv)))
    Bn, _, _, _ = L.nullspace_gf7(K, n)
    chk("cand_nullspace_dim_14", Bn.shape[0] == 14, list(Bn.shape))
    chk("cand_K_nullspace_zero", not np.any((K @ Bn.T) % 7))
    # equals RREF of baseline K[:, order]
    Kp = B.K21_D7317[:, ORDER]
    Rp, pivp = L.rref_gf7(Kp)
    chk("cand_equals_RREF_baseline_col_order", bool(np.array_equal(Rp, K)),
        {"order": ORDER, "pivots_of_permuted": [int(p) for p in pivp]})

    t0 = time.time()
    hit = H.scan_hitting(K, chunk=300000)
    chk("cand_hitting_bad_0", hit["bad"] == 0, hit["bad"])
    chk("cand_hitting_nonzero_823542", hit["nonzero"] == 823542, hit["nonzero"])
    exp_per = 2 * 7 ** 6
    chk("cand_hits_by_coord_uniform",
        bool(np.all(hit["hits_by_coord"] == exp_per)),
        {"expected": exp_per, "min": int(hit["hits_by_coord"].min()),
         "max": int(hit["hits_by_coord"].max())})
    chk("cand_hit_exact_sum_expected", hit["hit_exact_sum"] == 21 * exp_per)
    chk("cand_single_hit_words_720", len(hit["crit_col"]) == 720,
        len(hit["crit_col"]))
    t_hit = time.time() - t0

    t0 = time.time()
    D, wt = L.mitm_D(K, return_weights=True)
    chk("cand_D_size_7317", D.shape[0] == 7317, int(D.shape[0]))
    chk("cand_D_kernel", not np.any((D.astype(np.int64) @ K.T) % 7))
    chk("cand_D_weights", np.array_equal(np.count_nonzero(D, axis=1), wt))
    Dset = set(map(tuple, D.tolist()))
    chk("cand_D_zero_present", tuple([0] * n) in Dset)
    chk("cand_D_negation_closed", all(tuple(-x for x in d) in Dset for d in Dset))
    chk("cand_D_no_duplicates", len(Dset) == D.shape[0])
    Db = L.mitm_D(B.K21_D7317, return_weights=True)[0]
    Drel = Db[:, ORDER]
    ka = np.sort(L.row_keys_int(D))
    kb = np.sort(L.row_keys_int(Drel))
    chk("cand_D_equals_baseline_D_relabelled", bool(np.array_equal(ka, kb)))
    for sp in [(10, 11), (11, 10)]:
        Df, wtf = M.mitm_D_fast(K, split=sp)
        chk(f"cand_fast_MITM_split_{sp[0]}_{sp[1]}_equal",
            M.set_equal_rows(D, Df) and np.array_equal(wt, wtf))
    w_hist = {str(k): int(v) for k, v in L.weight_hist(wt, n).items()}
    t_d = time.time() - t0

    t0 = time.time()
    tf = L.trie_float(D)
    td80 = L.trie_decimal(D, prec=80)
    t_dec80 = time.time() - t0
    t0 = time.time()
    td100 = L.trie_decimal(D, prec=100)
    t_dec100 = time.time() - t0
    tdb80 = L.trie_decimal(Db, order=ORDER, prec=80)
    chk("cand_Rphi_equals_baseline_D_at_order_decimal80",
        abs(td80["R_phi"] - tdb80["R_phi"]) < Decimal("1e-70"),
        dstr(td80["R_phi"] - tdb80["R_phi"], 12))
    chk("cand_R2_equals_baseline_D_at_order_decimal80",
        abs(td80["R2"] - tdb80["R2"]) < Decimal("1e-70"),
        dstr(td80["R2"] - tdb80["R2"], 12))
    conv = {}
    for k in METRIC_KEYS:
        conv[k] = dstr(abs(td80[k] - td100[k]), 12)
        chk(f"cand_decimal80_vs_100_{k}", abs(td80[k] - td100[k]) < Decimal("1e-70"),
            conv[k])
    ep, e2, ej, ef = td80["R_phi"], td80["R2"], td80["R_J"], td80["R_full"]
    ehl, et = td80["HminusL"], td80["target"]
    chk("cand_Rphi_ge_R2", ep >= e2, dstr(ep - e2, 12))
    chk("cand_R2_ge_RJ", e2 >= ej, dstr(e2 - ej, 12))
    chk("cand_Rphi_le_HminusL", ep <= ehl, dstr(ehl - ep, 12))
    for key, val in [("R_phi", ep), ("R2", e2), ("R_J", ej), ("R_full", ef)]:
        chk(f"cand_{key}_ge_minus_target", val >= -et, dstr(val + et, 12))
    chk("cand_Rfull_le_lnD_minus_target", ef <= Decimal(7317).ln() - et)
    chk("cand_Rphi_le_nln7_minus_target", ep <= Decimal(n) * Decimal(7).ln() - et)
    chk("cand_Rphi_strictly_below_brief_lo",
        ep < Decimal("0.9694505041325705"),
        {"cand": dstr(ep, 80), "brief_lo": "0.9694505041325705"})
    chk("cand_Rphi_strictly_below_swap45_record",
        ep < Decimal("0.9689125033620027368462569545359614155090104230992994379652105406043094841447186"),
        {"cand": dstr(ep, 80)})
    chk("cand_Rphi_positive_above_n9", ep > Decimal("0.429682791149"))
    chk("cand_R2_positive", e2 > 0)

    dec80 = {k: dstr(td80[k], 80) for k in METRIC_KEYS}
    out = {
        "phase": 73, "member": "c7-e-w3", "script": "04_verify_candidate.py",
        "python": sys.version.split()[0],
        "candidate": {
            "status": ("order-move candidate (coordinate permutation of n21 D7317 "
                       "baseline); verified exactly; independent audit still required"),
            "order": ORDER,
            "order_cycle": "new col order [0,2,3,1,5,4,6,...,20]; inverse moves old coords 1->3,2->1,3->2 and swaps 4,5",
            "K_RREF": K.tolist(),
            "rank": 7, "pivots": [int(p) for p in piv],
            "nullspace_dim": 14, "RREF_canonical": True,
            "hitting_bad": int(hit["bad"]),
            "hitting_nonzero": int(hit["nonzero"]),
            "hitting_hit_min_max": [int(hit["hit_min"]), int(hit["hit_max"])],
            "hitting_hits_by_coord": [int(x) for x in hit["hits_by_coord"]],
            "single_hit_words": int(len(hit["crit_col"])),
            "hit_hist": {str(i): int(c) for i, c in enumerate(hit["hit_hist"]) if c},
            "D_size": int(D.shape[0]),
            "D_weight_hist": w_hist,
            "D_kernel_exact": True, "D_zero_present": True,
            "D_negation_closed": True, "D_no_duplicates": True,
            "D_equals_baseline_D_relabelled": True,
            "float": {k: float(tf[k]) for k in METRIC_KEYS},
            "decimal80": dec80,
            "decimal80_vs_100_abs_diff": conv,
        },
        "checks_all_ok": all(c["ok"] for c in CHECKS),
        "n_checks": len(CHECKS),
        "checks": CHECKS,
        "secs": {"hitting": t_hit, "D": t_d, "decimal80": t_dec80,
                 "decimal100": t_dec100, "total": time.time() - t_all},
        "no_overclaim": ("Finite order-move candidate only: same rank/hitting/|D| "
                         "as the baseline under a coordinate permutation; lower "
                         "natural-order R_phi.  No all-n proof, no Theta bound, "
                         "corridor unchanged."),
        "corridor_unchanged": B.CORRIDOR,
    }
    # fix baseline_natural block cleanly
    tdb = L.trie_decimal(Db, prec=80)
    out["candidate"]["baseline_natural_decimal80"] = {
        k: dstr(tdb[k], 80) for k in METRIC_KEYS}
    out["candidate"]["deltas_vs_baseline_natural"] = {
        "R_phi": dstr(td80["R_phi"] - tdb["R_phi"], 30),
        "R2": dstr(td80["R2"] - tdb["R2"], 30),
        "R_J": dstr(td80["R_J"] - tdb["R_J"], 30),
        "R_full": dstr(td80["R_full"] - tdb["R_full"], 30),
    }
    with open(os.path.join(OUT, "04_candidate.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("ALL", out["checks_all_ok"], "n", out["n_checks"],
          "Rphi", dstr(td80["R_phi"], 80), flush=True)
    print("R2", dstr(td80["R2"], 80), flush=True)
    print("R_J", dstr(td80["R_J"], 80), flush=True)
    print("R_full", dstr(td80["R_full"], 80), flush=True)
    print("secs", round(time.time() - t_all, 2), flush=True)
    return 0 if out["checks_all_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
