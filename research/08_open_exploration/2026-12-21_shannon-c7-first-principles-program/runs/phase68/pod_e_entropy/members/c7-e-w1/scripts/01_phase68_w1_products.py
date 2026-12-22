#!/usr/bin/env python3
r"""Phase 68 / Pod E / c7-e-w1: exact tensor products from n15 D563.

Constructs via block_diag:
  K21 = K15(D563) (+) K6min     rank 7, D = 563*11 = 6193
  K24 = K15(D563) (+) K9(C1)    rank 8, D = 563*41 = 23083
and verifies, on the exact full product-D trie (not an additive shortcut):
  D size, rank, pivots, kernel membership,
  R_phi, R2, R_J, R_full, Ea, target, C_full, Z, H-L,
  additivity vs factor stats (including EC/EL/EP coordinate arrays),
  brute-force hitting over every nonzero rowspace coefficient
  (7^7-1 = 823542 and 7^8-1 = 5764800), plus the block-diagonal structural argument.
It also recomputes the incumbent records in the same harness:
  n21 old = D153 (+) n9C1   (rank 7, D 6273)
  n24 old = D153 (+) D153   (rank 8, D 23409)
and reports the predicted improvements.

Reuses Phase66 w1 tensor/product evaluator (see tensor_lib.py provenance).
"""
from __future__ import annotations
import json
import math
import os
import sys
import time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUTDIR = MEMBER / "outputs"
OUTDIR.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import tensor_lib as TL  # noqa: E402

u1, ln1u = TL.u1, TL.ln1u
CHECKS = []
T0 = time.time()


def record(cid, ok, detail):
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": TL.clean(detail)})
    print(f"[{'PASS' if ok else 'FAIL'}] {cid}", flush=True)


# ---------------------------------- factors ---------------------------------
K15 = [
    [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
    [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
    [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3],
]
# brief K6_Rphimin / K6min (rank2, D11)
K6 = [[1, 0, 3, 4, 6, 2], [0, 1, 0, 3, 2, 0]]
# brief n9 C1 (rank3, D41)
K9 = [
    [1, 0, 4, 3, 5, 1, 0, 6, 0],
    [0, 1, 2, 0, 0, 4, 0, 5, 3],
    [0, 0, 0, 0, 0, 0, 1, 2, 3],
]
# incumbent n12 D153 factor (Phase66 w1 pod_e c7-e-w1 01_phase66_w1_products.json)
K12 = [
    [1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
    [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
    [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0],
]

BRIEF_FACTORS = {
    "n15_D563": {
        "rank": 5, "pivots": [0, 1, 2, 5, 9], "D": 563, "nonzero_total": 16806,
        "stats": {
            "R_phi": 0.6874849560509868, "R2": 0.42503544806341464,
            "R_J": 0.30796384157479, "R_full": -0.2749749750577495,
            "HminusL": 1.4701731768522612, "Ea": 5.228641366336081,
            "target": 3.0789513795739736, "C_full": 0.0605687373390242,
            "Z": 4.349988393135243,
        },
    },
    "K6min": {
        "rank": 2, "pivots": [0, 1], "D": 11, "nonzero_total": 48,
        "stats": {
            "R_phi": 0.29684740434135826, "R2": 0.17195478994956326,
            "R_J": 0.14589101945006488, "R_full": 0.04817111107854677,
            "HminusL": 0.5880692707409045, "Z": 1.8005087623960396,
        },
    },
    "n9_C1": {
        "rank": 3, "pivots": [0, 1, 6], "D": 41, "nonzero_total": 342,
        # brief gives intervals for R_phi / R2 / R_J across evaluation variants
        "stats_ranges": {
            "R_phi": [0.42968279114913055, 0.429682791149131],
            "R2": [0.2614514876514813, 0.2614514876514815],
            "R_J": [0.20262957313767127, 0.2026295731376715],
        },
        "stats": {
            "R_full": -0.047144442520557384,
            "HminusL": 0.8821039061113567, "Z": 2.4159773526158603,
        },
    },
    "n12_D153": {
        "rank": 4, "pivots": [0, 1, 2, 3], "D": 153, "nonzero_total": 2400,
        "stats": {  # Phase66 w1 verified values
            "R_phi": 0.5590882802896195, "R2": 0.3340663669789712,
            "R_J": 0.2517945674526372, "R_full": -0.1444046802902026,
            "HminusL": 1.1761385414818089, "Ea": 4.029036883450887,
            "target": 2.372549157898806, "C_full": 0.10772813676838937,
            "Z": 3.241831803464918,
        },
    },
}
FACTOR_KEYS = {"n15_D563": K15, "K6min": K6, "n9_C1": K9, "n12_D153": K12}

STAT_KEYS = ["R_phi", "R2", "R_J", "R_full", "Ea", "target", "C_full", "Z"]
ADD_KEYS = ["R_phi", "R2", "R_J", "R_full", "Ea", "target"]

factors = {}
fD = {}
for nm, Kraw in FACTOR_KEYS.items():
    K = [[int(x) % 7 for x in r] for r in Kraw]
    R, piv = TL.rref(K)
    n = len(K[0])
    assert R == K, f"{nm} not in RREF"
    D = TL.kernel_D(K)
    wt = np.sum(D != 0, axis=1).astype(np.int64)
    uniq = len(set(map(tuple, D.tolist())))
    # membership / exactness checks on the directly enumerated kernel
    Km = np.array(K, dtype=np.int16)
    membership_ok = bool(np.all((D.astype(np.int16) @ Km.T) % 7 == 0))
    entries_ok = bool(np.all(np.isin(D, [-1, 0, 1])))
    st_np = TL.trie_stats_np(D, wt, n)
    st_ref = TL.trie_stats_ref(D, wt, n)
    st_np["HminusL"] = math.log(st_np["Z"])
    st_ref["HminusL"] = math.log(st_ref["Z"])
    trie_diff = max(abs(st_np[k] - st_ref[k]) for k in STAT_KEYS + ["HminusL"])
    hc = TL.brute_hitcheck(K)
    brief = BRIEF_FACTORS[nm]
    brief_diffs = {}
    for k, v in brief.get("stats", {}).items():
        brief_diffs[k] = float(abs(st_np[k] - v))
    for k, (lo, hi) in brief.get("stats_ranges", {}).items():
        v = st_np[k]
        brief_diffs[k] = float(max(0.0, lo - v, v - hi))
    fac_rec = {
        "K": K, "n": n, "rank": len(R), "pivots": piv,
        "D": int(len(D)), "D_unique": int(uniq),
        "direct_enumeration_total_3_pow_n": int(3 ** n),
        "kernel_membership_all_zero": membership_ok,
        "entries_in_minus1_0_1": entries_ok,
        "hit": hc,
        "stats": {k: st_np[k] for k in STAT_KEYS + ["HminusL", "EC", "EL", "EP"]},
        "stats_scalar_ref": {k: st_ref[k] for k in STAT_KEYS + ["HminusL"]},
        "trie_np_vs_scalar_max_abs_diff": float(trie_diff),
        "brief_expected": brief,
        "brief_abs_diffs": brief_diffs,
        "brief_max_abs_diff": float(max(brief_diffs.values())) if brief_diffs else None,
    }
    factors[nm] = fac_rec
    fD[nm] = (D, wt)
    print(f"FACTOR {nm}: rank {len(R)} piv {piv} D {len(D)} unique {uniq} "
          f"Rphi {st_np['R_phi']:.16f} R2 {st_np['R2']:.16f} RJ {st_np['R_J']:.16f} "
          f"Rfull {st_np['R_full']:.16f} H-L {st_np['HminusL']:.16f} "
          f"bad {hc['bad']}/{hc['nonzero_total']} refdiff {trie_diff:.2e} "
          f"briefdiff {max(brief_diffs.values()):.2e} t={time.time()-T0:.1f}s", flush=True)

ok_n15 = (factors["n15_D563"]["rank"] == 5 and factors["n15_D563"]["pivots"] == [0, 1, 2, 5, 9]
          and factors["n15_D563"]["D"] == 563 and factors["n15_D563"]["D_unique"] == 563
          and factors["n15_D563"]["kernel_membership_all_zero"]
          and factors["n15_D563"]["hit"]["bad"] == 0
          and factors["n15_D563"]["hit"]["nonzero_total"] == 16806
          and factors["n15_D563"]["brief_max_abs_diff"] < 1e-12)
record("factor.n15_D563", ok_n15, {k: factors["n15_D563"][k] for k in
       ["rank", "pivots", "D", "hit", "brief_abs_diffs", "trie_np_vs_scalar_max_abs_diff"]})
ok_k6 = (factors["K6min"]["rank"] == 2 and factors["K6min"]["pivots"] == [0, 1]
         and factors["K6min"]["D"] == 11 and factors["K6min"]["hit"]["bad"] == 0
         and factors["K6min"]["hit"]["nonzero_total"] == 48
         and factors["K6min"]["brief_max_abs_diff"] < 1e-12)
record("factor.K6min", ok_k6, {k: factors["K6min"][k] for k in
       ["rank", "pivots", "D", "hit", "brief_abs_diffs", "trie_np_vs_scalar_max_abs_diff"]})
ok_k9 = (factors["n9_C1"]["rank"] == 3 and factors["n9_C1"]["pivots"] == [0, 1, 6]
         and factors["n9_C1"]["D"] == 41 and factors["n9_C1"]["hit"]["bad"] == 0
         and factors["n9_C1"]["hit"]["nonzero_total"] == 342
         and factors["n9_C1"]["brief_max_abs_diff"] < 1e-12)
record("factor.n9_C1", ok_k9, {k: factors["n9_C1"][k] for k in
       ["rank", "pivots", "D", "hit", "brief_abs_diffs", "trie_np_vs_scalar_max_abs_diff"]})
ok_k12 = (factors["n12_D153"]["rank"] == 4 and factors["n12_D153"]["D"] == 153
          and factors["n12_D153"]["hit"]["bad"] == 0
          and factors["n12_D153"]["brief_max_abs_diff"] < 1e-12)
record("factor.n12_D153_incumbent", ok_k12, {k: factors["n12_D153"][k] for k in
       ["rank", "pivots", "D", "hit", "brief_abs_diffs", "trie_np_vs_scalar_max_abs_diff"]})


# ---------------------------------- products ---------------------------------
def build_product_D(fnames):
    D, wt = fD[fnames[0]]
    D = D.copy()
    wt = wt.copy()
    for nm in fnames[1:]:
        D2, wt2 = fD[nm]
        D = np.hstack([np.repeat(D, len(D2), axis=0), np.tile(D2, (len(D), 1))])
        wt = np.add.outer(wt, wt2).ravel()
    return D, wt


def eval_product(name, fnames, expect_rank, expect_D, expect_nonzero_total, expect_brief=None, ref_trie=True):
    K = TL.block_diag([factors[nm]["K"] for nm in fnames])
    R, piv = TL.rref(K)
    rank = len(R)
    n = len(K[0])
    rref_equals_K = (R == K)
    D, wt = build_product_D(fnames)
    D = np.asarray(D, dtype=np.int8)
    wt = wt.astype(np.int64)
    Km = np.array(K, dtype=np.int16)
    membership_ok = bool(np.all((D.astype(np.int16) @ Km.T) % 7 == 0))
    entries_ok = bool(np.all(np.isin(D, [-1, 0, 1])))
    uniq = len(set(map(tuple, D.tolist())))
    # D is exactly the Cartesian product of factor D sets (order: factor columns in sequence)
    if len(fnames) == 2:
        d1, d2 = fD[fnames[0]][0], fD[fnames[1]][0]
        cart = set()
        for a in map(tuple, d1.tolist()):
            for b in map(tuple, d2.tolist()):
                cart.add(a + b)
        cart_exact = (cart == set(map(tuple, D.tolist())))
    else:
        cart_exact = None

    st = TL.trie_stats_np(D, wt, n)
    st["HminusL"] = math.log(st["Z"])
    st_ref = TL.trie_stats_ref(D, wt, n) if ref_trie else None
    if st_ref is not None:
        st_ref["HminusL"] = math.log(st_ref["Z"])
        ref_diff = {k: float(abs(st[k] - st_ref[k])) for k in STAT_KEYS + ["HminusL"]}
        ref_max = max(ref_diff.values())
    else:
        ref_diff = None
        ref_max = None

    # exact additive prediction from independently evaluated factor stats
    pred = {"Z": 1.0, "C_full": 1.0}
    for k in ADD_KEYS:
        pred[k] = 0.0
    pred["HminusL"] = 0.0
    for nm in fnames:
        fs = factors[nm]["stats"]
        pred["Z"] *= fs["Z"]
        pred["C_full"] *= fs["C_full"]
        pred["HminusL"] += fs["HminusL"]
        for k in ADD_KEYS:
            pred[k] += fs[k]
    add_diff = {k: float(abs(st[k] - pred[k])) for k in STAT_KEYS + ["HminusL"]}
    add_max = max(add_diff.values())
    # EC / EL / EP coordinate arrays are also additive-concatenated under block_diag
    eccat = {"EC": [], "EL": [], "EP": []}
    for nm in fnames:
        for k in eccat:
            eccat[k].extend(factors[nm]["stats"][k])
    coord_diff = {k: float(np.max(np.abs(np.asarray(st[k]) - np.asarray(eccat[k])))) for k in eccat}

    # hitting: brute all nonzero rowspace codewords + structural block-diagonal argument
    hc = TL.brute_hitcheck(K)
    structural = {
        "argument": "K=block_diag(K1,K2): every nonzero (x,y) in rowspace has x!=0 or y!=0; "
                    "each factor rowspace is hitting (brute bad=0); disjoint coordinate supports "
                    "=> x's hit coordinates persist in (x,y)",
        "factor_hitting_bad": {nm: factors[nm]["hit"]["bad"] for nm in fnames},
        "applies": all(factors[nm]["hit"]["bad"] == 0 for nm in fnames),
    }

    brief_cmp = {}
    if expect_brief:
        brief_cmp = {k: float(abs(st[k] - v)) for k, v in expect_brief.items()}

    rec = {
        "name": name, "factors": fnames, "length": n, "rank": rank, "pivots": piv,
        "rref_equals_K": bool(rref_equals_K),
        "K_rows": K,
        "D": int(len(D)), "D_expected_product": int(np.prod([factors[nm]["D"] for nm in fnames])),
        "D_unique": int(uniq),
        "D_cartesian_exact": bool(cart_exact) if cart_exact is not None else None,
        "kernel_membership_all_zero": membership_ok,
        "entries_in_minus1_0_1": entries_ok,
        "stats": {k: st[k] for k in STAT_KEYS + ["HminusL", "EC", "EL", "EP"]},
        "stats_scalar_ref": ({k: st_ref[k] for k in STAT_KEYS + ["HminusL"]} if st_ref else None),
        "trie_np_vs_scalar_max_abs_diff": ref_max,
        "trie_np_vs_scalar_diffs": ref_diff,
        "additive_prediction": pred,
        "additive_diffs": add_diff,
        "additive_max_abs_diff": float(add_max),
        "coord_concat_max_abs_diff": coord_diff,
        "hitting_brute": hc,
        "hitting_structural": structural,
        "brief_predicted": expect_brief,
        "brief_abs_diffs": brief_cmp,
        "brief_max_abs_diff": (max(brief_cmp.values()) if brief_cmp else None),
    }
    print(f"PRODUCT {name}: len {n} factors {fnames} rank {rank} piv {piv} D {len(D)} "
          f"unique {uniq} Rphi {st['R_phi']:.16f} R2 {st['R2']:.16f} RJ {st['R_J']:.16f} "
          f"Rfull {st['R_full']:.16f} H-L {st['HminusL']:.16f} Z {st['Z']:.16f} "
          f"bad {hc['bad']}/{hc['nonzero_total']} hit {hc['hit']} "
          f"refdiff {ref_max} adddiff {add_max:.2e} coorddiff {max(coord_diff.values()):.2e} "
          f"briefdiff {rec['brief_max_abs_diff']} t={time.time()-T0:.1f}s", flush=True)
    return rec


N21_BRIEF = {
    "R_phi": 0.984332360392345, "R2": 0.596990238012978, "R_J": 0.453854861024855,
    "R_full": -0.226803863979203, "HminusL": 2.058242447593166,
}
N24_BRIEF = {
    "R_phi": 1.117167747200118, "R2": 0.686486935714896, "R_J": 0.510593414712461,
    "R_full": -0.322119417578307, "HminusL": 2.352277082963618,
}
OLD_N21_BRIEF = 0.9887710714387481
OLD_N24_BRIEF = 1.1181765605792
OLD_N21_P66 = 0.9887710714387712
OLD_N24_P66 = 1.1181765605792942

results = {}
st21 = eval_product("n21_n15_D563_oplus_K6min", ["n15_D563", "K6min"],
                    expect_rank=7, expect_D=6193, expect_nonzero_total=823542,
                    expect_brief=N21_BRIEF, ref_trie=True)
results["n21_new"] = st21
st24 = eval_product("n24_n15_D563_oplus_n9_C1", ["n15_D563", "n9_C1"],
                    expect_rank=8, expect_D=23083, expect_nonzero_total=5764800,
                    expect_brief=N24_BRIEF, ref_trie=True)
results["n24_new"] = st24
st21old = eval_product("n21_old_D153_oplus_n9_C1", ["n12_D153", "n9_C1"],
                       expect_rank=7, expect_D=6273, expect_nonzero_total=823542, ref_trie=True)
results["n21_old"] = st21old
st24old = eval_product("n24_old_D153_oplus_D153", ["n12_D153", "n12_D153"],
                       expect_rank=8, expect_D=23409, expect_nonzero_total=5764800, ref_trie=True)
results["n24_old"] = st24old


def product_checks(rec, expect_rank, expect_D, expect_nonzero_total, name):
    hc = rec["hitting_brute"]
    ok_struct = (rec["rank"] == expect_rank and rec["length"] == len(rec["K_rows"][0])
                 and rec["rref_equals_K"] and rec["D"] == expect_D and rec["D_unique"] == expect_D
                 and rec["D_expected_product"] == expect_D and rec["D_cartesian_exact"] is True
                 and rec["kernel_membership_all_zero"] and rec["entries_in_minus1_0_1"]
                 and rec["trie_np_vs_scalar_max_abs_diff"] is not None
                 and rec["trie_np_vs_scalar_max_abs_diff"] < 1e-11)
    record(f"product.{name}.structure_D_rank", ok_struct,
           {k: rec[k] for k in ["length", "rank", "pivots", "D", "D_unique", "D_cartesian_exact",
                                "kernel_membership_all_zero", "trie_np_vs_scalar_max_abs_diff"]})
    ok_hit = (hc["rank"] == expect_rank and hc["nonzero_total"] == expect_nonzero_total
              and hc["bad"] == 0 and hc["all_hit"] and hc["hit"] == expect_nonzero_total
              and rec["hitting_structural"]["applies"])
    record(f"product.{name}.hitting_brute_all_{expect_nonzero_total}", ok_hit,
           {"brute": hc, "structural": rec["hitting_structural"]})
    ok_add = (rec["additive_max_abs_diff"] < 1e-11
              and max(rec["coord_concat_max_abs_diff"].values()) < 1e-11)
    record(f"product.{name}.additivity", ok_add,
           {"additive_diffs": rec["additive_diffs"], "coord_concat_max_abs_diff": rec["coord_concat_max_abs_diff"],
            "additive_prediction": {k: v for k, v in rec["additive_prediction"].items()}})
    if rec["brief_predicted"]:
        ok_brief = rec["brief_max_abs_diff"] < 1e-12
        record(f"product.{name}.brief_predicted", ok_brief,
               {"brief_abs_diffs": rec["brief_abs_diffs"]})


product_checks(st21, 7, 6193, 823542, "n21_new")
product_checks(st24, 8, 23083, 5764800, "n24_new")
product_checks(st21old, 7, 6273, 823542, "n21_old")
product_checks(st24old, 8, 23409, 5764800, "n24_old")

# old-record reproduction vs brief / Phase66
old_n21_repro = {
    "computed_R_phi": st21old["stats"]["R_phi"],
    "brief_value": OLD_N21_BRIEF,
    "phase66_w1_value": OLD_N21_P66,
    "abs_diff_vs_brief": abs(st21old["stats"]["R_phi"] - OLD_N21_BRIEF),
    "abs_diff_vs_phase66": abs(st21old["stats"]["R_phi"] - OLD_N21_P66),
}
old_n24_repro = {
    "computed_R_phi": st24old["stats"]["R_phi"],
    "brief_value": OLD_N24_BRIEF,
    "phase66_w1_value": OLD_N24_P66,
    "abs_diff_vs_brief": abs(st24old["stats"]["R_phi"] - OLD_N24_BRIEF),
    "abs_diff_vs_phase66": abs(st24old["stats"]["R_phi"] - OLD_N24_P66),
}
record("old_records.reproduce_brief", (
    old_n21_repro["abs_diff_vs_brief"] < 1e-12 and old_n24_repro["abs_diff_vs_brief"] < 1e-12
), {"n21_old": old_n21_repro, "n24_old": old_n24_repro})

new21 = st21["stats"]["R_phi"]
new24 = st24["stats"]["R_phi"]
old21 = st21old["stats"]["R_phi"]
old24 = st24old["stats"]["R_phi"]
improvements = {
    "n21": {
        "old_R_phi_computed": old21, "old_R_phi_brief": OLD_N21_BRIEF,
        "new_R_phi": new21,
        "improvement_vs_computed": old21 - new21,
        "improvement_vs_brief": OLD_N21_BRIEF - new21,
        "brief_predicted_improvement": OLD_N21_BRIEF - N21_BRIEF["R_phi"],
        "predicted_new_R_phi": N21_BRIEF["R_phi"],
        "new_beats_old": bool(new21 < old21),
        "abs_diff_new_vs_brief_prediction": abs(new21 - N21_BRIEF["R_phi"]),
        "other_stats_new": {k: st21["stats"][k] for k in ["R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z"]},
        "other_stats_old": {k: st21old["stats"][k] for k in ["R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z"]},
        "delta_other_stats_vs_old": {k: st21["stats"][k] - st21old["stats"][k]
                                     for k in ["R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z"]},
    },
    "n24": {
        "old_R_phi_computed": old24, "old_R_phi_brief": OLD_N24_BRIEF,
        "new_R_phi": new24,
        "improvement_vs_computed": old24 - new24,
        "improvement_vs_brief": OLD_N24_BRIEF - new24,
        "brief_predicted_improvement": OLD_N24_BRIEF - N24_BRIEF["R_phi"],
        "predicted_new_R_phi": N24_BRIEF["R_phi"],
        "new_beats_old": bool(new24 < old24),
        "abs_diff_new_vs_brief_prediction": abs(new24 - N24_BRIEF["R_phi"]),
        "other_stats_new": {k: st24["stats"][k] for k in ["R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z"]},
        "other_stats_old": {k: st24old["stats"][k] for k in ["R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z"]},
        "delta_other_stats_vs_old": {k: st24["stats"][k] - st24old["stats"][k]
                                     for k in ["R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z"]},
    },
}
record("improvements.n21_n24_predicted", (
    improvements["n21"]["new_beats_old"] and improvements["n24"]["new_beats_old"]
    and abs(improvements["n21"]["improvement_vs_computed"] - improvements["n21"]["brief_predicted_improvement"]) < 1e-9
    and abs(improvements["n24"]["improvement_vs_computed"] - improvements["n24"]["brief_predicted_improvement"]) < 1e-9
), improvements)

out = {
    "task": "Phase68 c7-e-w1: n21=n15(D563) (+) K6min and n24=n15(D563) (+) n9C1 exact tensor products",
    "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
    "constants": {"u1": u1, "ln1u": ln1u, "theta": TL.theta},
    "factor_definitions": {"n15_D563": K15, "K6min": K6, "n9_C1": K9, "n12_D153": K12},
    "factors": factors,
    "products": results,
    "old_record_reproduction": {"n21_old": old_n21_repro, "n24_old": old_n24_repro},
    "improvements": improvements,
    "checks": CHECKS,
    "wall_seconds": time.time() - T0,
}
with open(OUTDIR / "01_phase68_w1_products.json", "w", encoding="utf-8") as f:
    json.dump(TL.clean(out), f, indent=2)
with open(OUTDIR / "01_console.log", "w", encoding="utf-8") as f:
    f.write(f"c7-e-w1 PHASE68 status={out['status']} wall={out['wall_seconds']:.2f}s\n")
    for c in CHECKS:
        f.write(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}\n")
print("STATUS", out["status"], "checks", len(CHECKS), "wall", round(out["wall_seconds"], 2), flush=True)
if out["status"] != "PASS":
    raise SystemExit(1)
