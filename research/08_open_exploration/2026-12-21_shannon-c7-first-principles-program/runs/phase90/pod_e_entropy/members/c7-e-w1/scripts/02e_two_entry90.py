#!/usr/bin/env python3
"""Phase 90 w1: exhaustive two-entry edit probe around K_ORDER.

All unordered pairs of distinct positions (i,j) in the 3x9 matrix (351 pairs)
with all nonzero additive changes d1,d2 in {1..6} (36 each): 12,636 candidates.
Every candidate is screened against ALL != union(column masks); hitting rank-3
rank candidates are canonicalized and evaluated by fast9.  Outputs histogram,
best float, float-below list and Decimal160 audit.
"""
from __future__ import annotations
import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib90 as L

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
getcontext().prec = 240


def main():
    t0 = time.time()
    ev = L.Eval88()
    K = L.K_ORDER
    base = ev.eval_K(K)[0]
    base_dec = Decimal(L.BASELINE_RPHI_DECIMAL_STR)
    base_f = base["R_phi"]
    hm = ev.hm
    ALL = hm.ALL
    masks = hm.masks
    positions = [(i, j) for i in range(3) for j in range(9)]
    stat = {"tested": 0, "hitting": 0, "feasible": 0, "rank_fail": 0,
            "D_histogram": {}, "below_count": 0, "best_float": None,
            "best_K": None, "best_D": None, "top": []}
    seen = set()
    for a in range(len(positions)):
        i1, j1 = positions[a]
        for b in range(a + 1, len(positions)):
            i2, j2 = positions[b]
            for d1 in range(1, 7):
                for d2 in range(1, 7):
                    K2 = [row[:] for row in K]
                    K2[i1][j1] = (K2[i1][j1] + d1) % 7
                    K2[i2][j2] = (K2[i2][j2] + d2) % 7
                    stat["tested"] += 1
                    union = 0
                    for c in range(9):
                        vv = K2[0][c] + 7 * K2[1][c] + 49 * K2[2][c]
                        union |= masks[vv]
                    if union != ALL:
                        continue
                    stat["hitting"] += 1
                    key, piv = L.rref_key(K2)
                    if key is None:
                        stat["rank_fail"] += 1
                        continue
                    if key in seen:
                        continue
                    seen.add(key)
                    rec, info = ev.eval_K(K2, check_hit=False)
                    if rec is None:
                        continue
                    stat["feasible"] += 1
                    Dk = str(rec["D"])
                    stat["D_histogram"][Dk] = stat["D_histogram"].get(Dk, 0) + 1
                    if rec["R_phi"] < base_f - 1e-12:
                        stat["below_count"] += 1
                    if stat["best_float"] is None or rec["R_phi"] < stat["best_float"]:
                        stat["best_float"] = rec["R_phi"]
                        stat["best_K"] = [[int(x) for x in row] for row in rec["K"]]
                        stat["best_D"] = rec["D"]
                    stat["top"].append((rec["R_phi"], rec["D"],
                                        [[int(x) for x in row] for row in rec["K"]],
                                        [i1, j1, d1, i2, j2, d2]))
    stat["top"].sort(key=lambda x: x[0])
    stat["top"] = stat["top"][:40]
    # Decimal audit of best distinct buckets
    checks = []
    seen_b = set()
    for rf, D, Kk, meta in stat["top"]:
        bk = (D, round(rf, 12))
        if bk in seen_b:
            continue
        seen_b.add(bk)
        if len(checks) >= 10:
            break
        ds = L.decimal_stats(Kk, prec=160)
        checks.append({"R_phi_float": rf, "D": D,
                       "R_phi_decimal": L.dec_to_str(ds["R_phi"]),
                       "delta_vs_baseline_decimal": L.dec_to_str(ds["R_phi"] - base_dec),
                       "strictly_lower": bool(ds["R_phi"] < base_dec - Decimal("1e-60")),
                       "K": Kk, "meta": meta})
    out = {"phase": 90, "worker": "c7-pod-e/p90-w1",
           "kind": "exhaustive_two_entry_edits", "K_baseline": K,
           "baseline_float": base_f, "baseline_D": base["D"],
           "summary": {k: v for k, v in stat.items() if k != "top"},
           "top40_float": [{"R_phi": rf, "D": D, "K": Kk, "meta": meta}
                           for rf, D, Kk, meta in stat["top"]],
           "decimal_checks": checks,
           "any_strict_lower": bool(any(c["strictly_lower"] for c in checks)),
           "seconds": round(time.time() - t0, 2)}
    (OUT / "02e_two_entry.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: out["summary"][k] for k in (
        "tested", "hitting", "rank_fail", "feasible", "below_count",
        "best_float", "best_D")}, indent=1), flush=True)
    print("DONE two-entry sec", out["seconds"], "strict_lower", out["any_strict_lower"],
          flush=True)


if __name__ == "__main__":
    main()
