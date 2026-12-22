#!/usr/bin/env python3
"""Phase 90 w1: exact float order-DP scan over ALL 1068 distinct RREFs in the
Phase-89 w5 candidate inventory (plus K_ORDER), seeking a candidate whose
optimal coordinate order beats the baseline open-order record.  Any
order-DP minimum strictly below baseline-1e-12 is re-evaluated exactly
(fast9 on the ordered matrix) and audited in Decimal160.
"""
from __future__ import annotations
import json
import multiprocessing as mp
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib90 as L
import order_util90 as OU
import fast9 as F

OUT = HERE.parent / "outputs"
SEEDS = OUT / "02h_order_seeds.json"
BASE_STR = L.BASELINE_RPHI_DECIMAL_STR
BASE_F = float(BASE_STR)


def worker(item):
    K = item["K"]
    od = OU.order_dp_float(K)
    if od is None:
        return {"sha16": item["sha16"], "ok": False}
    return {"sha16": item["sha16"], "relation": item.get("relation"),
            "float_Rphi_identity": item.get("float_Rphi"),
            "D": od["D"], "min_float": od["min_float"],
            "identity_float": od["identity_float"],
            "optimal_order": od["optimal_order"], "K": K,
            "below": bool(od["min_float"] < BASE_F - 1e-12)}


def main():
    t0 = time.time()
    seeds = json.loads(SEEDS.read_text())
    print("n_seeds", len(seeds), flush=True)
    ctx = mp.get_context("spawn")
    res = []
    with ctx.Pool(processes=4) as pool:
        for i, r in enumerate(pool.imap_unordered(worker, seeds, chunksize=8)):
            res.append(r)
            if (i + 1) % 100 == 0:
                print("progress", i + 1, "sec", round(time.time() - t0, 1),
                      "below", sum(1 for z in res if z.get("below")), flush=True)
    res.sort(key=lambda r: r.get("min_float", 9e9))
    below = [r for r in res if r.get("below")]
    # Decimal audit: re-evaluate every candidate with order-DP minimum within
    # 1e-9 of baseline using its OPTIMAL coordinate order (RREF of K_ordered),
    # capturing exact ties as well as any strictly lower candidate.
    BASE_D = Decimal(BASE_STR)
    inv_set = {tuple(tuple(int(x) for x in row) for row in it["K"]) for it in seeds}
    near = [r for r in res if r.get("min_float") is not None and
            r["min_float"] < BASE_F + 1e-9]
    accepted = []
    seen_ord = set()
    for r in near:
        order = r["optimal_order"]
        Kopt = [[row[c] for c in order] for row in r["K"]]
        key_opt, piv_opt = L.rref_key(Kopt)
        Kc = [list(row) for row in key_opt]
        tk = tuple(map(tuple, Kc))
        if tk in seen_ord:
            continue
        seen_ord.add(tk)
        ds = L.decimal_stats(Kc, prec=160)
        delta = ds["R_phi"] - BASE_D
        accepted.append({
            "sha16": r["sha16"], "relation": r.get("relation"),
            "D": r["D"], "min_float": r["min_float"],
            "identity_float": r["identity_float"],
            "optimal_order": order, "K_source": r["K"],
            "K_ordered_rref": Kc, "pivots_ordered": list(piv_opt),
            "R_phi_decimal": L.dec_to_str(ds["R_phi"]),
            "delta_vs_baseline_decimal": L.dec_to_str(delta),
            "strictly_lower": bool(delta < Decimal("-1e-60")),
            "exact_tie_within_1e-100": bool(abs(delta) < Decimal("1e-100")),
            "new_rref_not_in_phase89_inventory": bool(tk not in inv_set),
        })
    any_strict = any(c["strictly_lower"] for c in accepted)
    n_exact_ties = sum(1 for c in accepted if c["exact_tie_within_1e-100"])
    new_ties = [c for c in accepted if c["exact_tie_within_1e-100"] and
                c["new_rref_not_in_phase89_inventory"]]
    out = {"phase": 90, "worker": "c7-pod-e/p90-w1",
           "kind": "order_dp_scan_all_phase89_rrefs",
           "n_seeds": len(seeds), "n_below_float": len(below),
           "baseline_float": BASE_F, "baseline_decimal_R_phi": BASE_STR,
           "lowest_order_dp": [(r["sha16"], r["D"], r["min_float"], r["optimal_order"])
                               for r in res[:25]],
           "below_list": [{"sha16": r["sha16"], "D": r["D"],
                           "min_float": r["min_float"],
                           "optimal_order": r["optimal_order"], "K": r["K"]}
                          for r in below],
           "decimal_audit": accepted,
           "n_near_baseline_after_order_dp": len(near),
           "n_exact_ties_after_order_dp": int(n_exact_ties),
           "n_new_exact_tie_rrefs": len(new_ties),
           "new_exact_tie_rrefs": new_ties,
           "any_strict_decimal_lower": bool(any_strict),
           "seconds": round(time.time() - t0, 2)}
    (OUT / "02h_order_dp_all.json").write_text(json.dumps(out, indent=1))
    print("DONE order_dp_all sec", out["seconds"], "below_float", len(below),
          "strict", any_strict, "exact_ties_after_order", int(n_exact_ties),
          "new_tie_rrefs", len(new_ties), flush=True)
    for nt in new_ties:
        print("NEW_ORDER_TIE", nt["sha16"], nt["D"], nt["optimal_order"],
              nt["K_ordered_rref"], "dec_delta", nt["delta_vs_baseline_decimal"][:60],
              flush=True)
    for r in res[:10]:
        print("LOW", r["sha16"], r["D"], r["min_float"], r["optimal_order"],
              "id", r["identity_float"], flush=True)


if __name__ == "__main__":
    main()
