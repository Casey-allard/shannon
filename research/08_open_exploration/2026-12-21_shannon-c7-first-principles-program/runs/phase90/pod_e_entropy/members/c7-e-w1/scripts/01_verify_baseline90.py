#!/usr/bin/env python3
"""Phase 90 w1: independent verification of the CURRENT n9 R_phi record K_ORDER.

Checks (pure exact mod-7 arithmetic; float only for the trie DP):
  1. K_ORDER is canonical RREF rank 3 with pivots [0,2,4].
  2. Hitting: exact 342-bit masks AND an independent brute scan over all 342
     nonzero words c in F7^3; every column satisfies the hit predicate.
  3. Signed kernel D: build_D_rref (3^6 free-column enumeration) vs direct
     scan of all 3^9 = 19,683 signed vectors satisfying K d^T = 0 mod 7;
     exact set equality, D = 47, weight histogram and SHA256 digest.
  4. Exact float trie-DP statistics (R_phi, R2, R_J, R_full, HminusL, Ea,
     target, C_full, Z, per-level terms).
  5. High-precision Decimal (prec 80/160/200) R_phi/R2/R_J/R_full/HminusL
     convergence and digit-by-digit agreement with the brief's Decimal180.
  6. Exact all-9! order DP over the Boolean lattice in float, checking the
     identity order is the global float optimum (02c_order_dp90.py does the
     full Decimal DP).
"""
from __future__ import annotations
import hashlib
import itertools
import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib90 as L
import fast9 as F
import order_util90 as OU

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
getcontext().prec = 240


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, Decimal):
        return L.dec_to_str(o)
    return o


def brute_hitting(K):
    """Independent scalar brute: all 342 nonzero words c in F7^3."""
    K = [[int(x) % 7 for x in r] for r in K]
    cols = list(zip(*K))
    bad = []
    for c in itertools.product(range(7), repeat=3):
        if c == (0, 0, 0):
            continue
        if not any((c[0] * v[0] + c[1] * v[1] + c[2] * v[2]) % 7 in (3, 4)
                   for v in cols):
            bad.append(list(c))
    return len(bad), bad


def main():
    t0 = time.time()
    K = L.K_ORDER
    res = {"phase": 90, "worker": "c7-pod-e/p90-w1", "kind": "baseline_verify_K_ORDER"}
    checks = {}

    # 1. RREF/rank/pivots
    key, piv = L.rref_key(K)
    checks["is_canonical_RREF"] = bool(key == tuple(tuple(r) for r in K))
    checks["pivots_eq_024"] = bool(list(piv) == [0, 2, 4])
    checks["rank3"] = bool(key is not None and len(key) == 3)
    res["K"] = [[int(x) for x in r] for r in K]
    res["pivots"] = list(piv)

    # 2. hitting
    hm = F.HittingMasks()
    bad_mask = hm.bad_count(K)
    bad_brute, bad_words = brute_hitting(K)
    checks["hitting_bad_mask_0_of_342"] = bool(bad_mask == 0)
    checks["hitting_bad_brute_0_of_342"] = bool(bad_brute == 0)
    res["bad_mask"] = int(bad_mask)
    res["bad_brute"] = int(bad_brute)
    res["bad_words"] = bad_words[:20]
    # per column: number of words hit (diagnostic)
    res["col_hit_counts"] = [hm.masks[c].bit_count() for c in
                             [K[0][j] + 7 * K[1][j] + 49 * K[2][j] for j in range(9)]]

    # 3. D exact
    D, wt = F.build_D_rref(key, 9)
    D_direct, wt_direct = L.direct_signed_kernel(K)
    set_b = set(map(tuple, D.tolist()))
    set_d = set(map(tuple, D_direct.tolist()))
    checks["D_set_equal_direct_3pow9"] = bool(set_b == set_d)
    checks["D_direct_also_satisfies_K"] = bool(
        (D_direct.astype(np.int16) @ np.asarray(K, dtype=np.int16).T % 7 == 0).all())
    res["D"] = int(len(D))
    res["D_direct"] = int(len(D_direct))
    hist = {}
    for w in wt.tolist():
        hist[str(int(w))] = hist.get(str(int(w)), 0) + 1
    res["D_weight_hist"] = hist
    checks["D47_hist_expected"] = bool(
        hist == {"0": 1, "3": 2, "4": 2, "5": 4, "6": 10, "7": 18, "8": 10})
    # SHA256 digest of sorted kernel rows (auxiliary provenance; method stated)
    rows = sorted(tuple(int(x) for x in r) for r in D.tolist())
    blob = b"".join(bytes([x + 1 for x in r]) for r in rows)
    res["D_sha256_sorted_plus1"] = hashlib.sha256(blob).hexdigest()
    blob2 = b"".join(bytes([x if x >= 0 else 255 for x in r]) for r in rows)
    res["D_sha256_sorted_raw"] = hashlib.sha256(blob2).hexdigest()
    res["D_sha256_sorted_text"] = hashlib.sha256(
        "\n".join(",".join(str(x) for x in r) for r in rows).encode()).hexdigest()

    # 4. float stats
    fe = F.FastEval()
    st = fe.eval_key(key, want_levels=True)
    res["float_stats"] = {k: (v if not isinstance(v, list) else v)
                          for k, v in st.items() if k not in (
                              "EC", "EL", "EP", "EH", "nodes")}
    res["float_levels"] = {k: st[k] for k in ("EC", "EL", "EP", "EH", "nodes")}
    checks["float_Rphi_matches_brief_prefix"] = bool(
        abs(st["R_phi"] - float(L.BASELINE_RPHI_DECIMAL_STR)) < 1e-14)

    # 5. Decimal
    decs = {}
    for prec in (80, 160, 200):
        ds = L.decimal_stats(K, prec=prec)
        decs[str(prec)] = {k: L.dec_to_str(ds[k]) if isinstance(ds[k], Decimal)
                           else clean(ds[k]) for k in
                           ("R_phi", "R2", "R_J", "R_full", "Ea", "target",
                            "Z", "C_full")}
        print("prec", prec, "R_phi", decs[str(prec)]["R_phi"][:70], flush=True)
    ref = {
        "R_phi": L.BASELINE_RPHI_DECIMAL_STR,
        "R2": L.BASELINE_R2_DECIMAL_STR,
        "R_J": L.BASELINE_RJ_DECIMAL_STR,
        "R_full": L.BASELINE_RFULL_DECIMAL_STR,
    }
    cmp = {}
    for prec in ("80", "160", "200"):
        for k, refs in ref.items():
            got = Decimal(decs[prec][k])
            exp = Decimal(refs)
            diff = got - exp
            cmp[f"{prec}_{k}"] = {
                "delta_vs_brief": L.dec_to_str(diff),
                "equal_to_brief_exact_printed": bool(diff == 0),
                "prefix_matches_to_1e-100": bool(abs(diff) < Decimal("1e-100")),
            }
    res["decimal"] = decs
    res["brief_compare"] = cmp
    res["RminusL_HminusL_decimal160"] = L.dec_to_str(
        L.decimal_stats(K, prec=160)["R_phi"] -
        L.decimal_stats(K, prec=160)["R2"])  # auxiliary
    # HminusL from float levels
    res["HminusL_float"] = st["HminusL"]

    # 6. float order DP
    od = OU.order_dp_float(K)
    res["order_dp_float"] = od
    checks["identity_is_float_order_optimum"] = bool(
        od["identity_float"] <= od["min_float"] + 1e-12)
    checks["float_order_dp_matches_direct_Rphi"] = bool(
        abs(od["identity_float"] - st["R_phi"]) < 1e-12)

    res["checks"] = checks
    res["all_checks_pass"] = bool(all(bool(v) for v in checks.values()))
    res["seconds"] = round(time.time() - t0, 2)
    (OUT / "01_baseline.json").write_text(json.dumps(clean(res), indent=1))
    print(json.dumps({k: res[k] for k in (
        "D", "D_direct", "D_weight_hist", "bad_mask", "bad_brute",
        "checks", "all_checks_pass", "float_stats")}, indent=1), flush=True)
    print("order_dp_float", od, flush=True)
    print("DONE baseline all_checks_pass", res["all_checks_pass"],
          "seconds", res["seconds"], flush=True)


if __name__ == "__main__":
    main()
