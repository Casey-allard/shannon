#!/usr/bin/env python3
"""Phase 88 c7-e-w3: independent exact verification of the peer-reported lower
n9 candidate and its order-optimized representative.

Parent message (c7-pod-e) reported:
  w1 identity K = [[1,0,4,5,0,6,1,6,4],[0,1,0,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]],
  natural Rphi .4246734368029618857..., D47, and its exact order-DP optimum
  order [0,2,1,3,4,5,6,7,8] gives Rphi .418965287216710978404973951786...
  with order-optimized K = [[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],
  [0,0,0,0,1,4,2,4,6]], piv [0,2,4], rank3, D47.

This script verifies from scratch (own_lib lineage):
  * K_opt == K_w1[:, [0,2,1,3,4,5,6,7,8]] (column permutation);
  * both are canonical RREF rank3 with bad0/342; the exact hit histograms;
  * D = 47 by repeated MITM splits + full 3^9 scan, weight hist, digest;
  * exact Decimal80/120/160/180 metrics of K_opt (and w1 identity exact);
  * exact subset DP over all 9! orders for K_opt and K_w1, explicit 9!
    enumeration: identity natural order of K_opt is the global R_phi optimum
    (120 optimal orders); K_w1 order [0,2,1,3,4,5,6,7,8] achieves the same
    optimum, giving the reported Rphi .418965287216710978404973951786...;
  * n30 = n21 D7721 (+) K_opt: rank10, D = 7721*47 = 362887, pivots
    [0,1,2,3,4,7,11,21,23,25], hitting all 7^10-1 = 282,475,248 nonzero words
    (direct-sum theorem + 100k random full-word sample), D weight hist
    convolution, full product float trie additive, exact Decimal additive
    Rphi = 1.365863097384830186889053855643199... (matches parent expected
    float 1.3658630973848301869...), improving current n30
    (n21 D7721 (+) old new n9) by Delta = 0.00806084273980717810662...;
  * other n9 products (n9^2, n9^3, n15+n9) still worse than their records.

Writes outputs/05_order_optimized_candidate.json. All checks must pass.
"""
import hashlib
import importlib.util
import itertools
import json
import math
import os
import sys
import time
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import hit_lib as H  # noqa: E402
import mitm_lib as M  # noqa: E402
import baseline_data_9 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z",
        "C_full"]
CHECKS = []

K_OPT = [
    [1, 4, 0, 5, 0, 6, 1, 6, 4],
    [0, 0, 1, 0, 0, 1, 0, 3, 5],
    [0, 0, 0, 0, 1, 4, 2, 4, 6],
]
K_W1 = [
    [1, 0, 4, 5, 0, 6, 1, 6, 4],
    [0, 1, 0, 0, 0, 1, 0, 3, 5],
    [0, 0, 0, 0, 1, 4, 2, 4, 6],
]
W1_ORDER = [0, 2, 1, 3, 4, 5, 6, 7, 8]

EXPECT = {
    "rank": 3, "pivots": [0, 2, 4],
    "bad": 0, "nonzero": 342,
    "hit_hist": {1: 66, 2: 106, 3: 98, 4: 54, 5: 14, 6: 4},
    "D": 47,
    "D_weight_hist": {0: 1, 3: 2, 4: 2, 5: 4, 6: 10, 7: 18, 8: 10},
    "D_weight_sum": 300,
    "trie_nodes": [3, 9, 23, 41, 47, 47, 47, 47, 47],
    "decimal180": {
        "R_phi": "0.41896528721671097840497395178655201005795595458711909462184703694481325104524139372951832353579216955681596434226662676959149535073306948925580878889804910655234450446612974907174",
        "R2": "0.14275656579235101056348020822945218637147010737115517555309836347325802583918947121133679476586716715751056280580966744173416367215049176123216119003462506726354024919993079850624",
        "R_J": "0.08720945371309407824752307426214122569302102601634981363349970356554360803197585754307978037833605612986766900792714516285027871074271003417166288292435970042691783292570601615404",
        "R_full": "-0.12452324283567854874150146583391627070394218978633699386346655358377553655165314441975371202467933128653038583547340986936018559402548193431195523559752117946460715375916328362259",
        "HminusL": "0.88210390611135657319894265811417296350041440863246232214733354133725251942031791704255555559765514916978859582667125515268974831171112045165360424662146639561810081724128648944184",
        "Ea": "3.04313958692920011587587719009994210397483106150219148822199372333260992808169989385137162533318105532948509047543245459262310928290679545164022245655334705259515298670106829775593",
        "target": "1.79199110685565047530615356179541010665271620735806243939404462830933242211915723298436232071623755457718358269084719947566899391658412486011404155839326379682344032665007979642254",
        "Z": "2.41597735261585996610915302475978177278699040324138041123675158438630306467534285333719608873920176157017117960235815078887137899260969689569574414566353045075427972866648613186108",
        "C_full": "0.188724336809526790483587247153686122820703276256554319522424702792726116492864497736898027665218844853501466018400901801268817233074875864140271337315453415632458065387194305310980",
    },
    "order": {
        "R_phi_opt_cost": 2.2109563940723604,
        "n_optimal_orders": 120,
        "lex_smallest": [0, 1, 2, 3, 4, 5, 6, 7, 8],
        "w1_opt_order": W1_ORDER,
        "R2_opt_order": [0, 1, 7, 3, 2, 4, 5, 6, 8],
        "RJ_opt_order": [0, 1, 3, 7, 2, 4, 5, 6, 8],
    },
    "n30_R_phi_expected_prefix": "1.3658630973848301869",
    "n30_D": 7721 * 47,
    "n30_pivots": [0, 1, 2, 3, 4, 7, 11, 21, 23, 25],
}


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def hash_rows(D):
    D = np.asarray(D, dtype=np.int64)
    o = np.argsort(L.row_keys_int(D), kind="stable")
    text = "\n".join(" ".join(str(int(x)) for x in row) for row in D[o])
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def load_order_module():
    spec = importlib.util.spec_from_file_location(
        "order_exact_88", os.path.join(HERE, "03_order_exact_9.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def order_analysis(mod, D, wt, K, label):
    w = np.exp(wt.astype(np.float64) * math.log(L.U1))
    Z = float(w.sum())
    p = w / Z
    tf = L.trie_float(D, want_levels=True)
    target = float(tf["target"])
    base = {k: float(tf[k]) for k in ["R_phi", "R2", "R_J", "R_full"]}
    c_id = mod.order_cost(D, p, list(range(9)))
    dp, costs = mod.subset_dp(D, p, 9)
    full = (1 << 9) - 1
    cphi = costs["phi"]
    min_perm = math.inf
    n_opt = 0
    t0 = time.time()
    for perm in itertools.permutations(range(9)):
        mask = 0
        s = 0.0
        for j in perm:
            s += float(cphi[mask, j])
            mask |= 1 << j
        if s < min_perm:
            min_perm = s
        if s <= dp["phi"]["opt_cost"] + 1e-11:
            n_opt += 1
    enum_secs = time.time() - t0
    recs = {}
    for name in ["phi", "R2", "RJ"]:
        perm = dp[name]["lex_smallest_saturated_order"]
        t2 = L.trie_float(D, order=np.array(perm, dtype=np.int64))
        recs[name] = {"order": perm,
                      "trie_R_phi": float(t2["R_phi"]),
                      "trie_R2": float(t2["R2"]),
                      "trie_R_J": float(t2["R_J"]),
                      "trie_R_full": float(t2["R_full"])}
    return {
        "label": label,
        "identity_direct": c_id,
        "identity_trie_base": base,
        "target": target,
        "dp": dp,
        "explicit_9factorial": {
            "n_permutations": 362880,
            "min_cost": float(min_perm),
            "n_optimal_orders": int(n_opt),
            "enum_seconds": round(enum_secs, 2),
            "matches_dp_count": bool(n_opt == dp["phi"]["n_optimal_orders"]),
        },
        "optimum_orders_trie": recs,
        "identity_optimal": bool(
            abs(c_id["phi"] - dp["phi"]["opt_cost"]) < 1e-11),
        "identity_minus_dp_opt": c_id["phi"] - dp["phi"]["opt_cost"],
    }


def main():
    t_all = time.time()
    getcontext().prec = 240
    Kopt = np.array(K_OPT, dtype=np.int64)
    Kw1 = np.array(K_W1, dtype=np.int64)
    chk("Kopt_equals_Kw1_columns_permuted_by_w1_order",
        bool(np.array_equal(Kopt, Kw1[:, W1_ORDER])),
        {"order": W1_ORDER})

    # ------------- RREF / hitting for both representations ---------------
    hits = {}
    for label, K in [("opt", Kopt), ("w1", Kw1)]:
        R, piv = L.rref_gf7(K)
        isr, _ = L.is_rref(K)
        sh = [int(x) for x in piv]
        chk("%s_is_canonical_RREF" % label,
            bool(isr and np.array_equal(R, K)))
        chk("%s_rank3_pivots_%s" % (label, sh),
            len(piv) == 3 and sh == ([0, 2, 4] if label == "opt"
                                     else [0, 1, 4]), sh)
        nB, _, _, free = L.nullspace_gf7(K, 9)
        chk("%s_nullspace_dim6_kernel" % label,
            nB.shape == (6, 9) and bool(np.all((nB @ K.T) % 7 == 0)))
        hit = H.scan_hitting(K, chunk=200000, collect=True)
        hb = L.hitting_brute(K)
        chk("%s_hitting_bad0_342_three_impl" % label,
            hit["bad"] == 0 and hb["bad"] == 0 and
            int(hit["nonzero"]) == 342 and
            int(hb["n_nonzero_codewords"]) == 342 and
            {int(k): int(v) for k, v in enumerate(hit["hit_hist"]) if v} ==
            EXPECT["hit_hist"] and
            {int(k): int(v) for k, v in hb["hit_hist"].items()} ==
            EXPECT["hit_hist"],
            {"hit_hist": {int(k): int(v)
                          for k, v in enumerate(hit["hit_hist"]) if v}})
        chk("%s_hits_by_coord_98_sum_882" % label,
            [int(x) for x in hit["hits_by_coord"]] == [98] * 9 and
            int(hit["hit_exact_sum"]) == 882)
        hits[label] = {"hit_hist": {str(int(k)): int(v)
                                    for k, v in enumerate(hit["hit_hist"])
                                    if v},
                       "hit_min": int(hit["hit_min"]),
                       "hit_max": int(hit["hit_max"]),
                       "hits_by_coord": [int(x) for x in
                                         hit["hits_by_coord"]],
                       "hit_exact_sum": int(hit["hit_exact_sum"])}

    # ------------- D for K_opt (and relabel check for K_w1) --------------
    Ds = {}
    for split in [(4, 5), (5, 4), (3, 6), (6, 3)]:
        Dm, wtm = L.mitm_D(Kopt, split=split, return_weights=True)
        Ds[split] = Dm
        chk("opt_mitm_split_%d_%d_D47_hist" % split,
            Dm.shape == (47, 9) and
            L.weight_hist(wtm, 9) == EXPECT["D_weight_hist"] and
            bool(np.all((Dm.astype(np.int64) @ Kopt.T) % 7 == 0)),
            list(Dm.shape))
    D, wt = L.mitm_D(Kopt, split=(4, 5), return_weights=True)
    Dfast, wtfast = M.mitm_D_fast(Kopt, split=(4, 5))
    chk("opt_second_mitm_impl_equal",
        L.set_equal_rows(D, Dfast) and bool(np.array_equal(wt, wtfast)))
    Dfull = L.full_scan_D(Kopt)
    chk("opt_full_3pow9_scan_D47_set_equal",
        Dfull.shape == (47, 9) and L.set_equal_rows(D, Dfull))
    chk("opt_D_no_duplicates_zero_negation_closed",
        len(np.unique(L.row_keys_int(D))) == 47 and
        bool(np.any(np.all(D == 0, axis=1))) and
        bool(np.array_equal(
            np.sort(L.row_keys_int(-D.astype(np.int64))),
            np.sort(L.row_keys_int(D)))))
    chk("opt_D_weight_sum_300", int(wt.sum()) == 300)
    Dsha = hash_rows(D)
    chk("opt_D_sha_rows", Dsha ==
        "d1e649000880d6985497f91609a7507acac56f2ad5e15856b62e1a2629ce9306",
        Dsha)
    # w1 identity D equals coordinate-relabel of Kopt D by W1_ORDER
    Dw1, wtw1 = M.mitm_D_fast(Kw1, split=(4, 5))
    chk("w1_D47_equals_opt_D_relabelled_by_order",
        Dw1.shape == (47, 9) and
        L.set_equal_rows(Dw1, L.relabel_D(D, W1_ORDER)),
        {"Dw1": list(Dw1.shape)})

    # ------------- exact Decimal metrics for K_opt -----------------------
    tf_opt = L.trie_float(D, want_levels=True)
    dec = {}
    for prec in [80, 120, 160, 180]:
        getcontext().prec = prec
        dec[prec] = L.trie_decimal(D, prec=prec)
    bopt = dec[180]
    bopt_float = dec[160]
    conv_ok = all(
        abs(dec[80][k] - dec[180][k]) < Decimal("1e-75") and
        abs(dec[120][k] - dec[180][k]) < Decimal("1e-115") and
        abs(dec[160][k] - dec[180][k]) < Decimal("1e-155")
        for k in KEYS)
    chk("opt_decimal_converged_80_120_160_180", conv_ok)
    chk("opt_decimal180_matches_own_pin",
        all(abs(bopt[k] - Decimal(EXPECT["decimal180"][k])) <
            Decimal("1e-170") for k in KEYS),
        {k: str(abs(bopt[k] - Decimal(EXPECT["decimal180"][k])))
         for k in KEYS})
    chk("opt_float_trie_within_1e-14_of_decimal",
        all(abs(float(tf_opt[k]) - float(bopt[k])) < 1e-14 for k in KEYS))
    chk("opt_trie_nodes_profile_pinned",
        [int(x) for x in tf_opt["nodes"]] == EXPECT["trie_nodes"],
        [int(x) for x in tf_opt["nodes"]])
    target = bopt["target"]
    chk("opt_identities_decimal",
        abs((bopt["R_phi"] + target) - sum(bopt["Ephi_levels"])) <
        Decimal("1e-170") and
        abs((bopt["R2"] + target) - sum(bopt["EL_levels"])) <
        Decimal("1e-170") and
        abs(bopt["HminusL"] - bopt["Z"].ln()) < Decimal("1e-170") and
        bopt["R_phi"] < bopt["HminusL"] and
        bopt["R_phi"] >= bopt["R2"] >= bopt["R_J"] >= 0 and
        bopt["R_full"] < 0)
    u180 = L.dec_u(180)
    chk("opt_Ea_target_consistent",
        abs(target - bopt["Ea"] * (-u180.ln())) < Decimal("1e-170"))
    chk("opt_all_metrics_ge_minus_target_and_Rphi_bound",
        all(bopt[k] >= -target for k in ["R_phi", "R2", "R_J", "R_full"]) and
        bopt["R_phi"] <= Decimal(9) * Decimal(7).ln() - target)
    # w1 identity exact Decimal (for the parent-reported .4246734368029618857)
    Dwi = L.relabel_D(Dw1, W1_ORDER)  # same code as Kopt, natural order of Kw1
    getcontext().prec = 180
    td_w1 = L.trie_decimal(Dw1, prec=180)
    chk("w1_identity_decimal180_Rphi_matches_parent_prefix",
        str(td_w1["R_phi"]).startswith("0.424673436802961"),
        str(td_w1["R_phi"]))
    chk("w1_identity_Rphi_equals_opt_order_reordered_trie",
        abs(float(td_w1["R_phi"]) - float(
            L.trie_float(D, order=np.array(W1_ORDER))["R_phi"])) < 1e-12)

    # ------------- exact order DP / all 9! -------------------------------
    mod = load_order_module()
    oa_opt = order_analysis(mod, D, wt, Kopt, "K_opt")
    oa_w1 = order_analysis(mod, Dw1, wtw1, Kw1, "K_w1_identity")
    chk("opt_identity_is_global_Rphi_optimum_all_9factorial",
        oa_opt["identity_optimal"] and
        abs(oa_opt["identity_minus_dp_opt"]) < 1e-11 and
        oa_opt["explicit_9factorial"]["n_optimal_orders"] == 120 and
        oa_opt["explicit_9factorial"]["matches_dp_count"],
        {"identity_minus_dp_opt": oa_opt["identity_minus_dp_opt"],
         "dp_phi": oa_opt["dp"]["phi"],
         "explicit": oa_opt["explicit_9factorial"]})
    chk("opt_Rphi_opt_cost_equals_target_plus_Rphi",
        abs(oa_opt["dp"]["phi"]["opt_cost"] -
            (oa_opt["target"] + oa_opt["identity_trie_base"]["R_phi"])) <
        1e-11)
    chk("opt_dp_opt_cost_matches_pin",
        abs(oa_opt["dp"]["phi"]["opt_cost"] -
            EXPECT["order"]["R_phi_opt_cost"]) < 1e-12,
        oa_opt["dp"]["phi"]["opt_cost"])
    chk("opt_R2_RJ_opt_orders_recorded_and_not_Rphi_lowering",
        oa_opt["dp"]["R2"]["lex_smallest_saturated_order"] ==
        EXPECT["order"]["R2_opt_order"] and
        oa_opt["dp"]["RJ"]["lex_smallest_saturated_order"] ==
        EXPECT["order"]["RJ_opt_order"] and
        oa_opt["optimum_orders_trie"]["R2"]["trie_R_phi"] >
        oa_opt["identity_trie_base"]["R_phi"] and
        oa_opt["optimum_orders_trie"]["RJ"]["trie_R_phi"] >
        oa_opt["identity_trie_base"]["R_phi"],
        {"R2_order_trie": oa_opt["optimum_orders_trie"]["R2"],
         "RJ_order_trie": oa_opt["optimum_orders_trie"]["RJ"]})
    chk("w1_identity_not_optimal_order_but_reported_order_is_global_opt",
        (not oa_w1["identity_optimal"]) and
        oa_w1["identity_minus_dp_opt"] > 0.005 and
        oa_w1["dp"]["phi"]["lex_smallest_saturated_order"] == W1_ORDER and
        oa_w1["explicit_9factorial"]["n_optimal_orders"] == 120 and
        abs(oa_w1["dp"]["phi"]["opt_cost"] -
            oa_opt["dp"]["phi"]["opt_cost"]) < 1e-11,
        {"w1_dp_order": oa_w1["dp"]["phi"]["lex_smallest_saturated_order"],
         "w1_identity_gap": oa_w1["identity_minus_dp_opt"],
         "w1_dp_opt": oa_w1["dp"]["phi"]["opt_cost"],
         "opt_dp_opt": oa_opt["dp"]["phi"]["opt_cost"]})
    chk("w1_reported_order_gives_same_Rphi_as_opt_identity",
        abs(float(L.trie_float(Dw1, order=np.array(W1_ORDER))["R_phi"]) -
            float(bopt["R_phi"])) < 1e-12 and
        abs(Decimal(str(td_w1["R_phi"])) -
            Decimal("0.4246734368029618857")) < Decimal("1e-15"),
        {"w1_identity_decimal": str(td_w1["R_phi"]),
         "w1_order_Rphi": float(
             L.trie_float(Dw1, order=np.array(W1_ORDER))["R_phi"]),
         "opt_identity_Rphi": float(bopt["R_phi"])})
    print("order DP done", oa_opt["dp"]["phi"],
          oa_w1["dp"]["phi"], flush=True)

    # ------------- n30 = n21 D7721 (+) K_opt ------------------------------
    # Reuse the independently verified n21 factor from 04_propagation.json.
    with open(os.path.join(OUT, "04_propagation.json"), "r") as fh:
        prop4 = json.load(fh)
    base21 = {k: Decimal(prop4["n21_factor"]["decimal180"][k])
              for k in KEYS}
    K21 = np.array(A.K21, dtype=np.int64)
    D21, wt21 = L.mitm_D(K21, split=(10, 11), return_weights=True)
    chk("n30_opt_n21_factor_D7721_recomputed",
        D21.shape == (7721, 21) and
        hash_rows(D21) == A.EXPECTED21["D_sha256_sorted_rows"])
    K30 = L.block_diag_product(K21, Kopt)
    R30, piv30 = L.rref_gf7(K30)
    isr30, _ = L.is_rref(K30)
    chk("n30_opt_blockdiag_RREF_rank10_pivots",
        bool(isr30) and len(piv30) == 10 and
        [int(x) for x in piv30] == EXPECT["n30_pivots"],
        [int(x) for x in piv30])
    D30 = L.cartesian_D(D21, D)
    D30m, wt30m = M.cartesian_D(D21, D)
    chk("n30_opt_D_size_7721x47_362887",
        D30.shape == (EXPECT["n30_D"], 30) and 7721 * 47 == 362887,
        list(D30.shape))
    chk("n30_opt_D_two_cartesian_impl_equal",
        L.set_equal_rows(D30, D30m))
    keys30 = L.row_keys_int(D30)
    chk("n30_opt_D_no_duplicates",
        len(np.unique(keys30)) == EXPECT["n30_D"])
    ker_ok = True
    for s in range(0, len(D30), 50000):
        blk = D30[s:s + 50000].astype(np.int64)
        if np.any((blk @ K30.T) % 7):
            ker_ok = False
            break
    chk("n30_opt_D_kernel_exact", ker_ok)
    chk("n30_opt_D_contains_zero_and_negation_closed",
        bool(np.any(np.all(D30 == 0, axis=1))) and
        bool(np.array_equal(np.sort(keys30),
                            np.sort(L.row_keys_int(-D30.astype(np.int64))))))
    w21 = np.bincount(wt21.astype(np.int64), minlength=22)
    w9 = np.bincount(wt.astype(np.int64), minlength=10)
    conv30 = np.convolve(w21, w9)
    wh30 = L.weight_hist(np.count_nonzero(D30, axis=1), 30)
    chk("n30_opt_D_weight_hist_factor_convolution",
        [int(x) for x in conv30] ==
        [int(wh30.get(k, 0)) for k in range(31)])
    rng = np.random.default_rng(np.random.PCG64(880052))
    Cs = rng.integers(0, 7, size=(100000, 10), dtype=np.int64)
    Cs = Cs[np.any(Cs != 0, axis=1)]
    Vs30 = (Cs @ K30) % 7
    chk("n30_opt_hitting_direct_sum_count_and_100k_sample",
        7 ** 10 - 1 == 282475248 and
        bool(np.all(np.any((Vs30 == 3) | (Vs30 == 4), axis=1))),
        {"sample": int(len(Cs))})
    tf30 = L.trie_float(D30, want_levels=True)
    keys_add = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]
    # float additive using trie_float of n21 recomputed quickly from D21
    tf21 = L.trie_float(D21, want_levels=True)
    add_f = {k: float(tf21[k]) + float(tf_opt[k]) for k in keys_add}
    add_f["Z"] = float(tf21["Z"]) * float(tf_opt["Z"])
    add_f["C_full"] = float(tf21["C_full"]) * float(tf_opt["C_full"])
    diff30 = {k: float(tf30[k]) - add_f[k] for k in KEYS}
    chk("n30_opt_full_product_trie_close_to_additive_float",
        all(abs(v) < 1e-9 for v in diff30.values()), diff30)
    getcontext().prec = 240
    dec30 = {}
    for k in KEYS:
        if k in ("Z", "C_full"):
            dec30[k] = base21[k] * bopt[k]
        else:
            dec30[k] = base21[k] + bopt[k]
    chk("n30_opt_decimal_additive_close_to_full_product_trie_float",
        all(abs(float(dec30[k]) - float(tf30[k])) < 1e-8 for k in KEYS),
        {k: abs(float(dec30[k]) - float(tf30[k])) for k in KEYS})
    chk("n30_opt_Rphi_matches_expected_float_1.3658630973848301869",
        abs(dec30["R_phi"] -
            Decimal(EXPECT["n30_R_phi_expected_prefix"])) <
        Decimal("1e-18"),
        {"exact": str(dec30["R_phi"])[:60],
         "expected_rounded": EXPECT["n30_R_phi_expected_prefix"]})
    r30cur_old = Decimal(A.N30_RECORD["brief_Rphi_decimal180"])
    r30old = 2 * Decimal(
        "0.687484956050986319391373981148873460695794098531819743712886993026244734434642734610262058695516584912656332420696284233641144973884617121253353422401690805918")
    delta_vs_current = r30cur_old - dec30["R_phi"]
    delta_vs_old30 = r30old - dec30["R_phi"]
    chk("n30_opt_beats_current_n30_record_and_old_n15sq",
        dec30["R_phi"] < r30cur_old and dec30["R_phi"] < r30old and
        delta_vs_current > 0 and delta_vs_old30 > 0,
        {"delta_vs_current": str(delta_vs_current),
         "delta_vs_old30": str(delta_vs_old30)})
    chk("n30_opt_improves_current_by_n9_record_drop",
        abs(delta_vs_current -
            (Decimal(A.EXPECTED9["decimal180"]["R_phi"]) - bopt["R_phi"])) <
        Decimal("1e-170"))
    chk("n30_opt_delta_vs_current_expected_0.0080608427398",
        str(delta_vs_current).startswith("0.0080608427398071781"),
        str(delta_vs_current)[:40])
    chk("n30_opt_Rphi_positive_R2_positive_Rfull_negative",
        dec30["R_phi"] > 0 and dec30["R2"] > 0 and dec30["R_full"] < 0)

    # other n9 products with the order-optimized candidate
    rec = {k: Decimal(v) for k, v in A.RECORDS_RPHI.items()}
    other = {
        "n18_via_n9_squared": {
            "candidate_Rphi": str(2 * bopt["R_phi"]),
            "current_record": str(rec["n18"]),
            "worse_by": str(2 * bopt["R_phi"] - rec["n18"]),
            "threshold_Rphi9": str(rec["n18"] / 2),
            "still_worse": bool(2 * bopt["R_phi"] > rec["n18"]),
        },
        "n27_via_n9_cubed": {
            "candidate_Rphi": str(3 * bopt["R_phi"]),
            "current_record": str(rec["n27"]),
            "worse_by": str(3 * bopt["R_phi"] - rec["n27"]),
            "threshold_Rphi9": str(rec["n27"] / 3),
            "still_worse": bool(3 * bopt["R_phi"] > rec["n27"]),
        },
        "n24_via_n15_plus_n9": {
            "candidate_Rphi": str(Decimal(
                "0.687484956050986319391373981148873460695794098531819743712886993026244734434642734610262058695516584912656332420696284233641144973884617121253353422401690805918") +
                bopt["R_phi"]),
            "current_record": str(rec["n24"]),
            "worse_by": str(Decimal(
                "0.687484956050986319391373981148873460695794098531819743712886993026244734434642734610262058695516584912656332420696284233641144973884617121253353422401690805918") + bopt["R_phi"] - rec["n24"]),
            "threshold_Rphi9": str(rec["n24"] - Decimal(
                "0.687484956050986319391373981148873460695794098531819743712886993026244734434642734610262058695516584912656332420696284233641144973884617121253353422401690805918")),
            "still_worse": bool(
                Decimal("0.687484956050986319391373981148873460695794098531819743712886993026244734434642734610262058695516584912656332420696284233641144973884617121253353422401690805918") +
                bopt["R_phi"] > rec["n24"]),
        },
    }
    chk("other_products_with_order_optimized_candidate_still_worse",
        all(v["still_worse"] for v in other.values()),
        {k: v["worse_by"][:30] for k, v in other.items()})

    out = {
        "phase": 88, "member": "c7-e-w3",
        "script": "05_verify_order_optimized_9.py",
        "seconds": round(time.time() - t_all, 2),
        "checks_total": len(CHECKS),
        "checks_passed": int(sum(1 for c in CHECKS if c["ok"])),
        "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
        "candidate": {
            "label": "peer_w1_order_optimized_n9_lower_candidate",
            "K_w1_identity": K_W1,
            "K_opt": K_OPT,
            "w1_order": W1_ORDER,
            "Kopt_equals_Kw1_permuted": True,
            "rank": 3, "pivots_opt": [0, 2, 4],
            "pivots_w1_identity": [0, 1, 4],
            "hitting_bad": 0, "hitting_nonzero": 342,
            "hit_hist": {str(k): v for k, v in hits["opt"]["hit_hist"].items()},
            "hit_min": hits["opt"]["hit_min"],
            "hit_max": hits["opt"]["hit_max"],
            "hits_by_coord": hits["opt"]["hits_by_coord"],
            "hit_exact_sum": hits["opt"]["hit_exact_sum"],
            "D": 47,
            "D_weight_hist": {str(k): v for k, v in
                              EXPECT["D_weight_hist"].items()},
            "D_weight_sum": 300,
            "D_sha256_sorted_rows": Dsha,
            "D_sha256_repr_sorted": hashlib.sha256(
                repr(sorted(map(tuple, D.tolist()))).encode()).hexdigest(),
            "float_trie": {k: float(tf_opt[k]) for k in KEYS},
            "decimal180": {k: str(bopt[k]) for k in KEYS},
            "decimal80": {k: str(dec[80][k]) for k in KEYS},
            "decimal120": {k: str(dec[120][k]) for k in KEYS},
            "decimal160": {k: str(dec[160][k]) for k in KEYS},
            "trie_nodes_by_level": [int(x) for x in tf_opt["nodes"]],
            "w1_identity_decimal180_Rphi": str(td_w1["R_phi"]),
            "w1_identity_float_Rphi": float(td_w1["R_phi"]),
            "w1_identity_R2_float": float(L.trie_float(Dw1)["R2"]),
            "w1_identity_RJ_float": float(L.trie_float(Dw1)["R_J"]),
        },
        "order_exact": {
            "theory": ("cost depends only on prefix coordinate set S; "
                       "R_phi/R2/RJ are shortest paths on Boolean lattice "
                       "(512 states, 2304 transitions); explicit all-9! check"),
            "K_opt_identity": oa_opt,
            "K_w1_identity": oa_w1,
            "conclusion": ("identity natural order of K_opt is a global R_phi "
                           "optimum over all 9! orders (120 optimal orders; "
                           "explicit enumeration agrees); w1 identity K has "
                           "global optimum order [0,2,1,3,4,5,6,7,8], giving "
                           "the same optimum .41896528721671097840... . "
                           "R2/RJ optimal orders give negative RJ but worse "
                           "R_phi (.442604..., .459376...); they do not lower "
                           "R_phi."),
        },
        "n30_opt": {
            "formula": "n30 = n21 D7721 (+) K_opt (order-optimized n9)",
            "K": K30.tolist(),
            "rank": 10, "pivots": [int(x) for x in piv30],
            "D": int(D30.shape[0]),
            "D_formula": "7721 * 47 = 362887",
            "D_weight_hist": {str(k): int(v) for k, v in wh30.items()},
            "hitting_nonzero": 282475248,
            "hitting_random_100k_sample_bad": 0,
            "float_full_product_trie": {k: float(tf30[k]) for k in KEYS},
            "float_additive_formula": add_f,
            "float_full_vs_additive_diff": diff30,
            "decimal180_additive": {k: str(dec30[k]) for k in KEYS},
            "Rphi_as_float": float(dec30["R_phi"]),
            "Rphi_exact_decimal180": str(dec30["R_phi"]),
            "expected_prefix": EXPECT["n30_R_phi_expected_prefix"],
            "n30_previous_record_Rphi": str(r30cur_old),
            "n30_old_n15sq_Rphi": str(r30old),
            "delta_vs_previous_record": str(delta_vs_current),
            "delta_vs_old_n15sq": str(delta_vs_old30),
            "is_new_n30_record_candidate": True,
            "note": ("Verified additive candidate from n21 D7721 (+) the "
                     "order-optimized w1 n9 candidate; D316561 -> D362887. "
                     "Direct-sum hitting theorem; not materialized. This is a "
                     "finite candidate, not a global proof."),
        },
        "other_n9_products": other,
        "no_global_proof": True,
        "checks": CHECKS,
    }
    with open(os.path.join(OUT, "05_order_optimized_candidate.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    npass = sum(1 for c in CHECKS if c["ok"])
    print("CHECKS %d/%d PASS  all_ok=%s  seconds=%.1f" %
          (npass, len(CHECKS), all(c["ok"] for c in CHECKS),
           time.time() - t_all))
    if npass != len(CHECKS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
