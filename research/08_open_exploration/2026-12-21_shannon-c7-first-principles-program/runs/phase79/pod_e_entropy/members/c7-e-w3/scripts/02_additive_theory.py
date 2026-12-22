#!/usr/bin/env python3
"""Phase 79 c7-e-w3: independent verification of the additive tensor theory.

Block-diagonal contiguous product K = blockdiag(K_A,K_B) has row space
C_A x C_B (Cartesian product of codewords).  Consequences checked here:

  hitting      : C_A,C_B hitting  =>  C_A x C_B hitting (bad count product)
  D set        : D(K) = D(K_A) x D(K_B)            (exact)
  weight enum  : W_K(z) = W_A(z) W_B(z)
  Z            : multiplicative
  C_full       : multiplicative
  Ea, target   : additive (product probability measure)
  R_phi,R2,RJ,Rfull,HminusL : additive for ANY coordinate ordering of the
                 product (contiguous, reversed block, or interleaved); checked
                 directly.  Individual factor metrics can depend on their own
                 internal coordinate order (documented in order_sensitivity_demo).
  rank/n       : additive; pivots concatenate for canonical RREF factors.
"""
from __future__ import annotations
import json
import os
import sys
import time
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)

import own_lib as oL  # noqa: E402
import factors_data as FD  # noqa: E402

PREC = 80
KEYS_ADD = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]
KEYS_MULT = ["Z", "C_full"]

PAIRS = [
    ("line", "n6", True),
    ("n6", "n6", True),
    ("line", "n12", True),
    ("n6", "n12", True),
    ("line", "n15", True),
    ("line", "n18", True),
    ("n6", "n18", False),
    ("n12", "n12", False),
    ("n12", "n15", False),   # reproduces the old n27 record factor pair
]


def main():
    t0 = time.time()
    getcontext().prec = PREC
    u_dec = oL.dec_u(PREC)
    report = {
        "worker": "c7-pod-e/p79-w3", "phase": 79, "script": "02_additive_theory.py",
        "theorem": {
            "statement": (
                "For contiguous block-diagonal K=blockdiag(K_A,K_B): rowspace(C)=C_A x C_B; "
                "D(K)=D(K_A) x D(K_B); |D|,rank,n additive; Z,C_full multiplicative; "
                "Ea,target,R_phi,R2,R_J,R_full,HminusL additive under ANY coordinate ordering "
                "of the factors (contiguous, reversed block, or interleaved); C_full,Z multiplicative. "
                "This is order-independent for products; individual factor metrics can still depend "
                "on their own internal coordinate order."
            ),
            "proof_sketch": [
                "C=rowspace(K)={(c_A,0)}x{(0,c_B)}: a word (c_A,c_B) hits iff c_A hits or c_A=0, and c_B hits or c_B=0; if each factor has bad=0 among nonzero words, only (0,0) is bad.",
                "K d=0 iff K_A d_A=0 and K_B d_B=0; the ternary cube is a Cartesian product -> D(K)=D_A x D_B exactly; weights add -> W=W_A W_B, Z=Z_A Z_B, p=p_A p_B, C_full=C_full_A C_full_B.",
                "Ea and target=Ea*ln(1/u) are expectations/additive under a product measure.",
                "Any coordinate ordering of the product: at a step that adds a coordinate of factor A, the prefix is (prefix_A,prefix_B). Since p=p_A p_B, the conditional distribution of the new A coordinate depends only on prefix_A; its collision C_L and conditional entropy are exactly factor A's value at that depth, and summing over all prefix_B masses gives 1. Hence sum_L E[-ln C_L], sum_L E[phi(C_L)] and sum_L -ln E[C_L] split into the two factor sums (each factor depth counted once); subtract additive target -> R2,R_phi,R_J additive. R_full=-ln C_full - target additive too.",
                "The interleaving cancels: each factor's conditional-collision sequence is unchanged. A single factor's own metrics do depend on its internal coordinate ordering, so reordering coordinates inside a factor can change its R_phi/R2/RJ; the product then changes by the same additive amount.",
            ],
            "scope_note": "Exact structural identities; numerical checks below are on actual factor D sets for n<=27. No claim of global optimality or Theta(C7).",
        },
        "pairs": {},
        "order_sensitivity_demo": {},
        "checks": [],
        "timings": {},
    }

    def chk(name, cond, detail=None):
        report["checks"].append({"check": name, "ok": bool(cond), "detail": detail})
        return bool(cond)

    # factor D sets and float metrics (cached)
    Dcache = {}
    Fcache = {}

    def getD(fname):
        if fname not in Dcache:
            K = np.asarray(FD.FACTORS[fname]["K"], dtype=np.int64)
            D, wt = oL.mitm_D(K, return_weights=True)
            Dcache[fname] = (D.astype(np.int64), wt)
            if fname in ("line", "n6", "n12"):
                assert len(D) == FD.FACTORS[fname]["D"]
            else:
                assert len(D) == FD.FACTORS[fname]["D"]
        return Dcache[fname]

    def getF(fname):
        if fname not in Fcache:
            D, wt = getD(fname)
            Fcache[fname] = oL.trie_float(D)
        return Fcache[fname]

    for ia, ib, do_decimal in PAIRS:
        tp = time.time()
        FA, FB = FD.FACTORS[ia], FD.FACTORS[ib]
        KA = np.asarray(FA["K"], dtype=np.int64)
        KB = np.asarray(FB["K"], dtype=np.int64)
        nA, nB = FA["n"], FB["n"]
        n = nA + nB
        DA, wtA = getD(ia)
        DB, wtB = getD(ib)
        Dcart = oL.cartesian_D(DA, DB)
        wcart = (np.count_nonzero(Dcart, axis=1)).astype(np.int64)
        Kprod = oL.block_diag_product(KA, KB)
        r, piv = oL.rref_gf7(Kprod)
        isr = bool(np.array_equal(r, Kprod)) and piv == list(FA["pivots"]) + [nA + p for p in FB["pivots"]]
        entry = {
            "pair": [ia, ib], "nA": nA, "nB": nB, "n": n, "rank": int(len(piv)),
            "pivots": [int(x) for x in piv], "is_canonical_rref_and_pivots_concat": isr,
            "D_expected_product": int(len(DA) * len(DB)), "D_cartesian": int(len(Dcart)),
            "D_product_equals_cartesian_by_construction": bool(len(Dcart) == len(DA) * len(DB)),
            "weight_hist_matches_convolution": bool(
                np.array_equal(np.bincount(wcart, minlength=n + 1),
                               np.convolve(np.bincount(wtA, minlength=nA + 1),
                                           np.bincount(wtB, minlength=nB + 1))[:n + 1])),
        }
        chk(f"{ia}x{ib}: block-diag is canonical RREF with concatenated pivots", isr, piv)
        chk(f"{ia}x{ib}: |D| multiplicative", len(Dcart) == len(DA) * len(DB))
        chk(f"{ia}x{ib}: weight histogram convolution", entry["weight_hist_matches_convolution"])

        # direct MITM on product K for n<=24 -> exact D set equality
        if n <= 24:
            Dm = oL.mitm_D(Kprod, split=(n // 2, n - n // 2))
            eq = oL.set_equal_rows(np.asarray(Dm, dtype=np.int64), Dcart)
            entry["D_mitm_on_product"] = int(len(Dm))
            entry["D_mitm_equals_cartesian"] = bool(eq)
            chk(f"{ia}x{ib}: product MITM D == Cartesian D", eq)
        else:
            entry["D_mitm_on_product"] = None
            entry["D_mitm_equals_cartesian"] = None

        # hitting brute for small ranks; structural factor counts otherwise
        rA = FA["rank"]; rB = FB["rank"]
        if rA + rB <= 7:
            hb = oL.hitting_brute(Kprod)
            entry["hitting_brute"] = {"nonzero": hb["n_nonzero_codewords"], "bad": hb["bad"]}
            chk(f"{ia}x{ib}: product hitting brute bad==0", hb["bad"] == 0)
        else:
            # exact count argument: bad_product = bad_A * bad_B (all bad words including 0)
            hA = oL.hitting_brute(KA); hB = oL.hitting_brute(KB)
            expected_bad = (hA["bad"] + (1 if False else 0)) * (hB["bad"])
            # all words = 7^r; bad words incl zero = bad_nonzero + 1
            bad_incl_zero = (hA["bad"] + 1) * (hB["bad"] + 1)
            entry["hitting_structural"] = {"bad_incl_zero_product": int(bad_incl_zero),
                                           "nonzero_bad_expected": int(bad_incl_zero - 1)}
            chk(f"{ia}x{ib}: structural product bad count == 0", bad_incl_zero == 1)

        # float trie on Cartesian D (contiguous A-then-B order)
        st = oL.trie_float(Dcart)
        entry["direct_float"] = {k: st[k] for k in KEYS_ADD + KEYS_MULT}
        entry["sum_float"] = {k: float(getF(ia)[k] + getF(ib)[k]) for k in KEYS_ADD}
        entry["prod_float"] = {k: float(getF(ia)[k] * getF(ib)[k]) for k in KEYS_MULT}
        dmax_add = max(abs(st[k] - (getF(ia)[k] + getF(ib)[k])) for k in KEYS_ADD)
        dmax_mul = max(abs(st[k] / (getF(ia)[k] * getF(ib)[k]) - 1) for k in KEYS_MULT)
        entry["max_abs_diff_additive"] = float(dmax_add)
        entry["max_rel_diff_multiplicative"] = float(dmax_mul)
        chk(f"{ia}x{ib}: float additive diffs <= 2e-12", dmax_add <= 2e-12, dmax_add)
        chk(f"{ia}x{ib}: float multiplicative rel diffs <= 2e-12", dmax_mul <= 2e-12, dmax_mul)

        # Decimal-80 direct check for selected small products
        if do_decimal:
            sd = oL.trie_decimal(Dcart, prec=PREC, u_dec=u_dec)
            fA_dec = oL.trie_decimal(DA, prec=PREC, u_dec=u_dec)
            fB_dec = oL.trie_decimal(DB, prec=PREC, u_dec=u_dec)
            dd_add = {k: abs(sd[k] - (fA_dec[k] + fB_dec[k])) for k in KEYS_ADD}
            dd_mul = {k: abs(sd[k] - (fA_dec[k] * fB_dec[k])) for k in KEYS_MULT}
            entry["decimal80_direct"] = {k: format(sd[k], ".60g") for k in KEYS_ADD + KEYS_MULT}
            entry["decimal80_max_abs_diff_additive"] = {k: float(v) if v != 0 else 0.0 for k, v in dd_add.items()}
            entry["decimal80_max_abs_diff_multiplicative"] = {k: float(v) if v != 0 else 0.0 for k, v in dd_mul.items()}
            chk(f"{ia}x{ib}: Decimal80 additive identity <= 1e-60",
                all(v <= Decimal("1e-60") for v in dd_add.values()),
                {k: str(v) for k, v in dd_add.items()})
            chk(f"{ia}x{ib}: Decimal80 multiplicative identity <= 1e-60",
                all(v <= Decimal("1e-60") for v in dd_mul.values()),
                {k: str(v) for k, v in dd_mul.items()})
        else:
            entry["decimal80_direct"] = None

        # Special: old n27 pair must reproduce old reported record
        if (ia, ib) == ("n12", "n15"):
            entry["old_n27_record_reproduced_Rphi"] = st["R_phi"]
            entry["old_n27_record_value"] = 1.2465732363406032
            chk("n12xn15 direct product reproduces old reported n27 Rphi (1e-12)",
                abs(st["R_phi"] - 1.2465732363406032) <= 1e-12, st["R_phi"])

        entry["time_s"] = round(time.time() - tp, 3)
        report["pairs"][f"{ia}x{ib}"] = entry
        print("[pair]", ia, "x", ib, "n", n, "D", len(Dcart), "Rphi", st["R_phi"],
              "dadd", entry["max_abs_diff_additive"], "t", entry["time_s"], flush=True)

    # ---- ordering tests on products, and single-factor order sensitivity
    demo = {}
    # (1) n6 x n6 interleaved coordinates
    ia, ib = "n6", "n6"
    nA, nB = 6, 6
    DA, _ = getD(ia); DB, _ = getD(ib)
    Dcart = oL.cartesian_D(DA, DB)
    F_A, F_B = getF(ia), getF(ib)
    sum_metrics = {k: F_A[k] + F_B[k] for k in KEYS_ADD}
    prod_metrics = {k: F_A[k] * F_B[k] for k in KEYS_MULT}
    rev = oL.trie_float(Dcart, order=list(range(nA, nA + nB)) + list(range(nA)))
    inter_perm = [0, 6, 1, 7, 2, 8, 3, 9, 4, 10, 5, 11]
    inter = oL.trie_float(Dcart, order=inter_perm)
    demo["n6xn6"] = {
        "sum_metrics": sum_metrics, "interleaved_order": inter_perm,
        "reversed_contiguous": {k: rev[k] for k in KEYS_ADD + KEYS_MULT},
        "interleaved": {k: inter[k] for k in KEYS_ADD + KEYS_MULT},
        "reversed_minus_sum": {k: rev[k] - sum_metrics[k] for k in KEYS_ADD},
        "interleaved_minus_sum": {k: inter[k] - sum_metrics[k] for k in KEYS_ADD},
    }
    chk("n6 x n6 reversed contiguous order: additive/multiplicative (<=2e-12)",
        max(abs(demo["n6xn6"]["reversed_minus_sum"][k]) for k in KEYS_ADD) <= 2e-12)
    chk("n6 x n6 interleaved order: additive/multiplicative (<=2e-12)",
        max(abs(demo["n6xn6"]["interleaved_minus_sum"][k]) for k in KEYS_ADD) <= 2e-12)

    # (2) n6 x n12 interleaved coordinates (n=18, D=1683, both nondegenerate)
    DA, _ = getD("n6"); DB, _ = getD("n12")
    Dcart2 = oL.cartesian_D(DA, DB)
    F_A, F_B = getF("n6"), getF("n12")
    sum2 = {k: F_A[k] + F_B[k] for k in KEYS_ADD}
    inter2_perm = [0, 6, 1, 7, 2, 8, 3, 9, 4, 10, 5, 11, 12, 13, 14, 15, 16, 17]
    inter2 = oL.trie_float(Dcart2, order=inter2_perm)
    d2 = {k: inter2[k] - sum2[k] for k in KEYS_ADD}
    demo["n6xn12_interleaved"] = {"order": inter2_perm, "minus_sum": d2}
    chk("n6 x n12 interleaved order: additive (<=2e-12)",
        max(abs(d2[k]) for k in KEYS_ADD) <= 2e-12)

    # (3) single-factor order sensitivity: n21 identity vs reversed left-right
    D21, _ = getD("n21")
    f21_id = oL.trie_float(D21)
    f21_rev = oL.trie_float(D21, order=list(range(20, -1, -1)))
    demo["n21_factor_order"] = {
        "identity": {k: f21_id[k] for k in KEYS_ADD + KEYS_MULT},
        "reversed": {k: f21_rev[k] for k in KEYS_ADD + KEYS_MULT},
        "reversed_minus_identity": {k: f21_rev[k] - f21_id[k] for k in ["R_phi", "R2", "R_J", "R_full"]},
    }
    chk("n21 single-factor metrics change under internal coordinate reversal (Rphi > 1e-6)",
        abs(demo["n21_factor_order"]["reversed_minus_identity"]["R_phi"]) > 1e-6,
        demo["n21_factor_order"]["reversed_minus_identity"]["R_phi"])

    # (4) product with internally reversed first factor n6_rev x n6: still additive
    K6 = np.asarray(FD.K6, dtype=np.int64)
    K6rev = K6[:, ::-1]
    D6rev, _ = oL.mitm_D(K6rev, return_weights=True)
    D6rev = D6rev.astype(np.int64)
    F6rev = oL.trie_float(D6rev)
    Dprod3 = oL.cartesian_D(D6rev, getD("n6")[0])
    st3 = oL.trie_float(Dprod3)
    d3 = {k: st3[k] - (F6rev[k] + getF("n6")[k]) for k in KEYS_ADD}
    demo["n6rev_x_n6"] = {"sum": {k: F6rev[k] + getF("n6")[k] for k in KEYS_ADD},
                          "direct": {k: st3[k] for k in KEYS_ADD},
                          "minus_sum": d3}
    chk("n6(reversed internal order) x n6: still additive (<=2e-12)",
        max(abs(v) for v in d3.values()) <= 2e-12)
    demo["note"] = ("Order sensitivity is a property of an individual factor's internal coordinate order, "
                    "not of interleaving factors in a product; additive identities hold for any interleaving "
                    "and any fixed internal factor orders.")
    report["order_sensitivity_demo"] = demo

    report["timings"]["total_s"] = round(time.time() - t0, 3)
    report["all_checks_ok"] = all(c["ok"] for c in report["checks"])
    report["n_checks"] = len(report["checks"])
    report["n_checks_failed"] = sum(1 for c in report["checks"] if not c["ok"])
    report["failed_checks"] = [c for c in report["checks"] if not c["ok"]]
    out = os.path.join(ROOT, "outputs", "02_additive_theory.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=1)
    print("all_checks_ok", report["all_checks_ok"], "checks", report["n_checks"],
          "failed", report["n_checks_failed"], "time", report["timings"]["total_s"])
    if report["failed_checks"]:
        for c in report["failed_checks"]:
            print("FAIL", c["check"], c.get("detail"))
        sys.exit(1)


if __name__ == "__main__":
    main()
