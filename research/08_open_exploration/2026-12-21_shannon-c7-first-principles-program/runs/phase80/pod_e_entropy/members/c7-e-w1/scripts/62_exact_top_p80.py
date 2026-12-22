#!/usr/bin/env python3
"""62_exact_top_p80.py -- exact re-evaluation of the top archived candidates.

Reads outputs/archive_summary_final.json top rows, re-evaluates each K with
the fast exact evaluator (rank7, staged hitting, MITM D, stats), then checks
every noise-level row (float R_phi <= best + 1e-8) with the ZERO-SHARED
independent Decimal100 trie (audit/own_lib.py) and reports exact deltas vs
baseline D7721.  Zero-shared R2/size/weight checks included.

Writes outputs/final/exact_top_final.json and outputs/final/exact_top_rows.json.
"""
from __future__ import annotations
import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
FIN = OUT / "final"
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "audit"))
import n21_lib as L  # noqa: E402
import p76_lib as M  # noqa: E402
import own_lib as OL  # noqa: E402

BASELINE_RPHI_FLOAT = 0.9468978101681209
BASELINE_R2_FLOAT = 0.6035790071966929


def keyK(K):
    return tuple(tuple(int(x) for x in row) for row in K)


def dec_entry(K, prec=110):
    getcontext().prec = prec
    D, wt = OL.mitm_D(K, return_weights=True)
    td = OL.trie_decimal(D, order=list(range(21)), prec=prec)
    out = {}
    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"):
        v = td.get(k)
        out[k] = v if v is not None else None
    return out, int(len(D)), int(np.sum(wt))


def main():
    t0 = time.time()
    FIN.mkdir(exist_ok=True)
    arch = json.loads((OUT / "archive_summary_final.json").read_text())
    base_obj = json.loads((OUT / "00_baseline_candidate.json").read_text())
    Kbase = np.array(base_obj["K"] if isinstance(base_obj, dict) else base_obj, dtype=np.int64) % 7
    base_dec, base_Dsize, base_wsum = dec_entry(Kbase)
    base_R = base_dec["R_phi"]
    base_R2 = base_dec["R2"]
    # rows: top archived (collector stores top 80)
    top = arch.get("top") or []
    rows = []
    seen = set()
    for r in top:
        if "K" not in r:
            continue
        K = np.array(r["K"], dtype=np.int64) % 7
        k = keyK(K)
        if k in seen:
            continue
        seen.add(k)
        rec = M.eval_K(K, check_hitting=True)
        if rec is None:
            continue
        rows.append({"K": [list(map(int, x)) for x in K], "float": {"R_phi": rec["R_phi"], "R2": rec["R2"], "R_J": rec["R_J"], "R_full": rec["R_full"], "D": rec["D"], "pivots": rec["pivots"], "hit_bad": rec.get("hit_bad", 0)}, "reported_R_phi": r.get("R_phi"), "reported_D": r.get("D"), "src": r.get("src", r.get("source"))})
    rows.sort(key=lambda z: z["float"]["R_phi"])
    best_float = min([z["float"]["R_phi"] for z in rows] + [BASELINE_RPHI_FLOAT])
    noise_rows = [z for z in rows if z["float"]["R_phi"] <= best_float + 1e-8]
    exact_rows = []
    for z in noise_rows:
        K = np.array(z["K"], dtype=np.int64)
        rr = L.rref_mod7(K)
        assert rr is not None and np.array_equal(rr[0], K)
        dec, dsz, wsum = dec_entry(K)
        deltaR = dec["R_phi"] - base_R
        deltaR2 = dec["R2"] - base_R2
        exact_rows.append({"K": z["K"], "pivots": z["float"]["pivots"], "D": z["float"]["D"], "hit_bad": z["float"]["hit_bad"],
                           "float_R_phi": z["float"]["R_phi"], "float_R2": z["float"]["R2"],
                           "exact_R_phi": str(dec["R_phi"]), "exact_R2": str(dec["R2"]),
                           "exact_R_J": str(dec["R_J"]), "exact_R_full": str(dec["R_full"]),
                           "delta_R_phi_vs_baseline": str(deltaR), "delta_R2_vs_baseline": str(deltaR2),
                           "Dsize_own": dsz, "wsum_own": wsum, "src": z["src"],
                           "strictly_below_baseline": bool(deltaR < Decimal("-1e-30")),
                           "exact_equal_baseline_within_1e-80": bool(abs(deltaR) < Decimal("1e-80"))})
    exact_rows.sort(key=lambda z: Decimal(z["delta_R_phi_vs_baseline"]))
    lower = [z for z in exact_rows if z["strictly_below_baseline"]]
    non_noise = [z for z in rows if z["float"]["R_phi"] > best_float + 1e-8]
    next_rows = []
    for z in non_noise[:12]:
        next_rows.append({**z["float"], "K": z["K"], "src": z["src"]})
    out = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "member": "c7-pod-e/p80-w1",
        "n_archived_top_rows": len(rows),
        "n_noise_level_unique_K": len(exact_rows),
        "baseline": {"exact_R_phi": str(base_R), "exact_R2": str(base_R2), "Dsize_own": base_Dsize, "wsum_own": base_wsum},
        "all_exact_equal_within_1e-80": all(z["exact_equal_baseline_within_1e-80"] for z in exact_rows),
        "n_strictly_below_baseline": len(lower),
        "strictly_below_baseline_rows": lower,
        "min_delta_R_phi": str(min([Decimal(z["delta_R_phi_vs_baseline"]) for z in exact_rows] + [Decimal(0)])),
        "max_delta_R_phi": str(max([Decimal(z["delta_R_phi_vs_baseline"]) for z in exact_rows] + [Decimal(0)])),
        "min_delta_R2": str(min([Decimal(z["delta_R2_vs_baseline"]) for z in exact_rows] + [Decimal(0)])),
        "max_delta_R2": str(max([Decimal(z["delta_R2_vs_baseline"]) for z in exact_rows] + [Decimal(0)])),
        "exact_noise_rows": exact_rows,
        "next_best_rows_float": next_rows,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    (FIN / "exact_top_final.json").write_text(json.dumps(out, indent=1))
    (FIN / "exact_top_rows.json").write_text(json.dumps({"rows": exact_rows, "next": next_rows}, indent=1))
    print(json.dumps({k: out[k] for k in ("n_archived_top_rows", "n_noise_level_unique_K", "n_strictly_below_baseline", "all_exact_equal_within_1e-80", "min_delta_R_phi", "max_delta_R_phi", "min_delta_R2", "max_delta_R2", "elapsed_sec")}, indent=1))
    print("BASELINE exact Rphi", str(base_R))
    for z in exact_rows[:5]:
        print("row", z["float_R_phi"], "D", z["D"], "deltaR", z["delta_R_phi_vs_baseline"], "deltaR2", z["delta_R2_vs_baseline"], "src", z["src"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
