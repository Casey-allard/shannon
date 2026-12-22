#!/usr/bin/env python3
"""Phase68 w2: independently construct and verify
  n21 = n15_D563 (+) K6min   (rank 7, D=6193)
  n24 = n15_D563 (+) n9C1    (rank 8, D=23083)
against the old records D153(+)n9C1 (n21) and D153(+)D153 (n24).
Checks: RREF/rank/pivots, brute hitting over all nonzero codewords,
D by product AND by direct signed MITM (set + weight equality),
full product D-trie float stats, additive factor stats, 70-digit Decimal
full-trie and additive arithmetic, and brief/old-record comparisons."""
import decimal
import json
import math
import sys
import time
from decimal import Decimal
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lib_eval_w2 as ev
import lib_decimal_w2 as dec

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(exist_ok=True)
t0 = time.time()

fac = json.loads((OUT / "01_verify_factors.json").read_text())["factors"]
K = {name: [[int(x) for x in row] for row in fac[name]["K"]]
     for name in ("n15_D563", "K6min", "n9C1", "D153_old")}

# factor D lists and float/Decimal stats
D = {}
st = {}
dst = {}
for name, rows in K.items():
    D[name] = ev.signed_kernel_mitm(rows)
    n = len(rows[0])
    st[name] = ev.sequential_stats(D[name], n=n)
    dst[name] = dec.decimal_stats(D[name], n=n, prec=70, with_levels=False)
    assert st[name]["D_size"] == len(D[name])
    assert len(D[name]) == fac[name]["D_size"]
print("factor stats ready", {k: (len(v), st[k]["R_phi"]) for k, v in D.items()}, flush=True)

BRIEF_PRODUCTS = {
    "n21": {"rank": 7, "pivots": [0, 1, 2, 5, 9, 15, 16], "D": 6193, "bad": 0,
            "nonzero": 7 ** 7 - 1,
            "R_phi": 0.984332360392345, "R2": 0.596990238012978,
            "R_J": 0.453854861024855, "R_full": -0.226803863979203,
            "HminusL": 2.058242447593166},
    "n24": {"rank": 8, "pivots": [0, 1, 2, 5, 9, 15, 16, 21], "D": 23083, "bad": 0,
            "nonzero": 7 ** 8 - 1,
            "R_phi": 1.117167747200118, "R2": 0.686486935714896,
            "R_J": 0.510593414712461, "R_full": -0.322119417578307,
            "HminusL": 2.352277082963618},
}
SCALARS = ("D_size", "Z", "E_a", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL")

res = {"phase": 68, "worker": "c7-pod-e/p68-w2",
       "task": "independent construction/validation of n21=n15 K6min and n24=n15 n9C1; exact additive",
       "factor_float": {k: {kk: st[k][kk] for kk in SCALARS} for k in st},
       "factor_decimal70": {k: {kk: dst[k][kk] for kk in
                               ("R_phi_dec", "R2_dec", "R_J_dec", "R_full_dec", "HminusL_dec")}
                            for k in dst},
       "products": {}, "old_records": {}}


def build_product(parts):
    A = [list(r) for r in K[parts[0]]]
    for p in parts[1:]:
        A = ev.block_diag(A, K[p])
    return A


def full_trie_and_checks(entry, parts, rref, n, split, do_decimal=True):
    """Fill an entry dict with full-trie vs additive vs brief checks."""
    Dprod = D[parts[0]]
    for p in parts[1:]:
        Dprod = ev.product_D(Dprod, D[p])
    entry["D_size_product"] = len(Dprod)
    # signed-kernel residual of every product D leaf
    maxres = 0
    for d, w in Dprod:
        for row in rref:
            s = sum(int(di) * int(ri) for di, ri in zip(d, row)) % 7
            maxres = max(maxres, min(s, 7 - s))
    entry["max_abs_mod7_residual_over_product_D"] = maxres
    # weight check u^wt
    entry["max_abs_weight_minus_u_pow_wt"] = max(
        abs(w - ev.U ** sum(1 for x in d if x != 0)) for d, w in Dprod)

    # full product D-trie sequential statistics (float)
    tp = time.time()
    stprod = ev.sequential_stats(Dprod, n=n)
    entry["full_product_D_trie_wall_s"] = time.time() - tp
    entry["full_product_D_trie"] = {k: stprod[k] for k in SCALARS}
    entry["full_product_levels"] = {k: stprod[k] for k in ("EC", "Elog", "Ephi", "EH")}

    # additive concatenation of factor arrays
    addm = ev.additive_metrics([st[p] for p in parts])
    entry["additive_metrics"] = {k: addm[k] for k in SCALARS}
    entry["max_abs_diff_additive_vs_full_product_trie"] = {
        k: abs(addm[k] - stprod[k]) for k in SCALARS}
    entry["level_array_max_abs_diffs_additive_vs_full_product_trie"] = {
        key: max(abs(a - b) for a, b in zip(stprod[key], addm[key]))
        for key in ("EC", "Elog", "Ephi", "EH")}

    # direct signed MITM D on the block-diagonal rows, split for cross-check
    tm = time.time()
    Ddir = ev.signed_kernel_mitm(rref, split=split)
    entry["D_direct_mitm_split"] = [split, n - split]
    entry["D_size_direct_mitm"] = len(Ddir)
    entry["D_direct_mitm_wall_s"] = time.time() - tm
    entry["D_direct_equals_product_signed_set"] = (
        sorted(d for d, w in Ddir) == sorted(d for d, w in Dprod))
    wdir = {d: w for d, w in Ddir}
    entry["D_weight_max_abs_diff_direct_vs_product"] = max(
        abs(wdir[d] - w) for d, w in Dprod) if entry["D_direct_equals_product_signed_set"] else None
    ts = time.time()
    stdir = ev.sequential_stats(Ddir, n=n)
    entry["full_direct_D_trie_wall_s"] = time.time() - ts
    entry["full_direct_D_trie"] = {k: stdir[k] for k in SCALARS}
    entry["max_abs_diff_direct_vs_product_trie"] = {
        k: abs(stdir[k] - stprod[k]) for k in SCALARS}

    # Decimal70: additive exact sums of factor R-statistics
    decimal.getcontext().prec = 70
    add_dec = {}
    for key, dkey in (("R_phi", "R_phi_dec"), ("R2", "R2_dec"), ("R_J", "R_J_dec"),
                      ("R_full", "R_full_dec"), ("HminusL", "HminusL_dec")):
        add_dec[key] = str(sum((Decimal(dst[p][dkey]) for p in parts), Decimal(0)))[:80]
    entry["additive_decimal70"] = add_dec
    entry["additive_decimal70_float"] = {k: float(v) for k, v in add_dec.items()}

    # Decimal70 full product trie (independent of additive identity)
    if do_decimal:
        td = time.time()
        dprod = dec.decimal_stats(Dprod, n=n, prec=70, with_levels=False)
        entry["decimal70_full_trie_wall_s"] = time.time() - td
        entry["decimal70_full_trie"] = {k: dprod[k] for k in
                                        ("R_phi_dec", "R2_dec", "R_J_dec", "R_full_dec",
                                         "HminusL_dec", "R_phi_float", "R2_float",
                                         "R_J_float", "R_full_float", "HminusL_float")}
        # absolute differences between full Decimal trie and additive Decimal at ~1e-68
        decdiff = {}
        for key, dkey in (("R_phi", "R_phi_dec"), ("R2", "R2_dec"), ("R_J", "R_J_dec"),
                          ("R_full", "R_full_dec"), ("HminusL", "HminusL_dec")):
            decdiff[key] = str(abs(Decimal(dprod[dkey]) - Decimal(add_dec[key])))[:30]
        entry["decimal70_abs_diff_full_trie_vs_additive"] = decdiff
        entry["decimal70_full_trie_equals_additive_within_1e-60"] = all(
            abs(Decimal(dprod[dkey]) - Decimal(add_dec[key])) < Decimal("1e-60")
            for key, dkey in (("R_phi", "R_phi_dec"), ("R2", "R2_dec"), ("R_J", "R_J_dec"),
                              ("R_full", "R_full_dec"), ("HminusL", "HminusL_dec")))
    return stprod, addm


# ---------------- NEW n21 and n24 ----------------
for pname, parts, split in (("n21", ["n15_D563", "K6min"], 10),
                            ("n24", ["n15_D563", "n9C1"], 12)):
    tc = time.time()
    Kp = build_product(parts)
    n = len(Kp[0])
    rr = ev.rref_mod7(Kp)
    assert rr is not None
    R, piv = rr
    entry = {"name": pname, "factors": parts, "K": Kp, "n": n, "rank": len(R),
             "pivots": list(piv), "rref_is_input": ([list(r) for r in R] == [list(r) for r in Kp])}
    print(f"{pname}: built n={n} rank={len(R)} pivots={list(piv)} is_rref={entry['rref_is_input']}", flush=True)
    th = time.time()
    entry["hitting_bad_brute_all_nonzero"] = ev.hitting_bad_brute(R)
    entry["hitting_nonzero_total"] = 7 ** len(R) - 1
    entry["hitting_brute_wall_s"] = time.time() - th
    print(f"{pname}: brute hitting bad={entry['hitting_bad_brute_all_nonzero']}/{entry['hitting_nonzero_total']} in {entry['hitting_brute_wall_s']:.2f}s", flush=True)

    stprod, addm = full_trie_and_checks(entry, parts, R, n, split, do_decimal=True)
    print(f"{pname}: D product={entry['D_size_product']} direct={entry['D_size_direct_mitm']} "
          f"set_equal={entry['D_direct_equals_product_signed_set']} wall_direct={entry['D_direct_mitm_wall_s']:.2f}s", flush=True)
    print(f"{pname}: float full trie Rphi={stprod['R_phi']!r} R2={stprod['R2']!r} RJ={stprod['R_J']!r} Rfull={stprod['R_full']!r} H-L={stprod['HminusL']!r}", flush=True)
    print(f"{pname}: additive         Rphi={addm['R_phi']!r} R2={addm['R2']!r} RJ={addm['R_J']!r} Rfull={addm['R_full']!r} H-L={addm['HminusL']!r}", flush=True)
    print(f"{pname}: dec additive {entry['additive_decimal70']}", flush=True)
    if entry.get("decimal70_full_trie"):
        print(f"{pname}: dec fulltrie Rphi={entry['decimal70_full_trie']['R_phi_dec']} wall={entry['decimal70_full_trie_wall_s']:.2f}s", flush=True)

    # brief predictions
    br = BRIEF_PRODUCTS[pname]
    chk = {}
    chk["rank"] = {"ours": entry["rank"], "brief": br["rank"], "ok": entry["rank"] == br["rank"]}
    chk["pivots"] = {"ours": entry["pivots"], "brief": br["pivots"], "ok": entry["pivots"] == br["pivots"]}
    chk["D"] = {"ours": entry["D_size_product"], "brief": br["D"],
                "ok": entry["D_size_product"] == br["D"] and entry["D_size_direct_mitm"] == br["D"]}
    chk["hitting_bad"] = {"ours": entry["hitting_bad_brute_all_nonzero"], "brief": br["bad"],
                          "ok": entry["hitting_bad_brute_all_nonzero"] == br["bad"]}
    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL"):
        ours = stprod[k]
        chk[k] = {"ours_full_product_trie": ours, "ours_additive": addm[k],
                  "ours_decimal70_additive": entry["additive_decimal70"][k],
                  "brief": br[k], "diff_float_minus_brief": ours - br[k],
                  "ok": abs(ours - br[k]) < 5e-12}
    entry["checks_vs_brief"] = chk
    entry["all_checks_ok"] = (
        entry["rref_is_input"] and entry["rank"] == br["rank"] and entry["pivots"] == br["pivots"]
        and entry["D_size_product"] == br["D"] and entry["D_size_direct_mitm"] == br["D"]
        and entry["D_direct_equals_product_signed_set"]
        and entry["hitting_bad_brute_all_nonzero"] == 0
        and entry["D_size_product"] == len(D[parts[0]]) * len(D[parts[1]])
        and entry["max_abs_mod7_residual_over_product_D"] == 0
        and entry["max_abs_weight_minus_u_pow_wt"] < 1e-12
        and all(v < 1e-11 for v in entry["max_abs_diff_additive_vs_full_product_trie"].values())
        and all(v < 1e-11 for v in entry["level_array_max_abs_diffs_additive_vs_full_product_trie"].values())
        and all(v < 1e-11 for v in entry["max_abs_diff_direct_vs_product_trie"].values())
        and all(c["ok"] for c in chk.values())
        and entry.get("decimal70_full_trie_equals_additive_within_1e-60", True))
    entry["wall_s"] = time.time() - tc
    res["products"][pname] = entry
    print(f"{pname}: all_checks_ok={entry['all_checks_ok']} wall={entry['wall_s']:.2f}s", flush=True)

# ---------------- OLD RECORDS (same evaluator) ----------------
for oname, parts, split in (("old_n21_D153_C1", ["D153_old", "n9C1"], 10),
                            ("old_n24_D153_sq", ["D153_old", "D153_old"], 12)):
    tc = time.time()
    Kp = build_product(parts)
    n = len(Kp[0])
    rr = ev.rref_mod7(Kp)
    assert rr is not None
    R, piv = rr
    entry = {"name": oname, "factors": parts, "n": n, "rank": len(R), "pivots": list(piv),
             "rref_is_input": ([list(r) for r in R] == [list(r) for r in Kp])}
    stprod, addm = full_trie_and_checks(entry, parts, R, n, split, do_decimal=False)
    # Decimal additive only (full Decimal trie skipped for old records to save time)
    entry["all_checks_ok"] = (
        entry["rref_is_input"]
        and entry["D_direct_equals_product_signed_set"]
        and entry["max_abs_mod7_residual_over_product_D"] == 0
        and all(v < 1e-11 for v in entry["max_abs_diff_additive_vs_full_product_trie"].values()))
    entry["wall_s"] = time.time() - tc
    res["old_records"][oname] = entry
    print(f"{oname}: rank={len(R)} D={entry['D_size_product']} Rphi={stprod['R_phi']!r} "
          f"R2={stprod['R2']!r} RJ={stprod['R_J']!r} Rfull={stprod['R_full']!r} H-L={stprod['HminusL']!r}", flush=True)
    print(f"   decimal additive Rphi={entry['additive_decimal70']['R_phi']} ok={entry['all_checks_ok']}", flush=True)

# ---------------- comparisons with old n21 / n24 records ----------------
res["comparisons"] = {}
for pname, oldname, old_brief_Rphi, old_brief_label in (
        ("n21", "old_n21_D153_C1", 0.9887710714387481, "current n21 record .9887710714387481 (D153 x C1)"),
        ("n24", "old_n24_D153_sq", 1.1181765605792, "current n24 record D153^2 1.1181765605792")):
    new_p = res["products"][pname]
    old_p = res["old_records"][oldname]
    newR = Decimal(new_p["additive_decimal70"]["R_phi"])
    oldR = Decimal(old_p["additive_decimal70"]["R_phi"])
    res["comparisons"][pname] = {
        "new_name": pname, "old_name": oldname,
        "new_R_phi_float_full_trie": new_p["full_product_D_trie"]["R_phi"],
        "new_R_phi_decimal70_additive": str(newR)[:80],
        "old_R_phi_float_full_trie": old_p["full_product_D_trie"]["R_phi"],
        "old_R_phi_decimal70_additive": str(oldR)[:80],
        "old_R_phi_brief_float": old_brief_Rphi,
        "old_label": old_brief_label,
        "improvement_decimal70_new_minus_old": str(newR - oldR)[:80],
        "improvement_float_full_tries": new_p["full_product_D_trie"]["R_phi"] - old_p["full_product_D_trie"]["R_phi"],
        "improvement_vs_old_brief_float": new_p["full_product_D_trie"]["R_phi"] - old_brief_Rphi,
        "new_better_than_old": bool(newR < oldR),
        "new_D": new_p["D_size_product"], "old_D": old_p["D_size_product"],
    }

res["all_products_ok"] = all(v["all_checks_ok"] for v in res["products"].values())
res["wall_s"] = time.time() - t0
(OUT / "02_products.json").write_text(json.dumps(res, indent=2))
print("all_products_ok", res["all_products_ok"], "wall", round(res["wall_s"], 2))
print("comparisons", json.dumps(res["comparisons"], indent=2))
