#!/usr/bin/env python3
"""Phase 90 w1 fast float order-DP scan over all archived candidates.

Scans archive_top of every Phase-90 worker state/final file under outputs/
(03_w*.json), the top_archive of 02_local.json and 02f_constructive_deep's
per-k best, plus a broad sweep of all 03_*_state.json archives.  For every
distinct RREF key it computes the exact float order-DP minimum over all 9!
orders.  Every candidate whose order-DP minimum is within 1e-9 of baseline is
re-evaluated in Decimal160 using its OPTIMAL coordinate order (RREF of the
column-permuted matrix); exact ties are recorded, and any strictly lower
value is flagged.
"""
from __future__ import annotations
import glob
import json
import sys
import time
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib90 as L
import order_util90 as OU

OUT = HERE.parent / "outputs"
BASE_STR = L.BASELINE_RPHI_DECIMAL_STR
BASE_F = float(BASE_STR)
BASE_D = Decimal(BASE_STR)


def main():
    t0 = time.time()
    sources = {}
    recs = []
    # 1) final worker files first (prefer over state)
    for fp in sorted(glob.glob(str(OUT / "03_w*.json"))):
        name = Path(fp).name
        if name.endswith("_state.json"):
            continue
        d = json.loads(Path(fp).read_text())
        tag = "final:" + d.get("tag", name)
        sources[tag] = len(d.get("archive_top", []))
        recs.extend((tag, r) for r in d.get("archive_top", []))
        if d.get("best"):
            recs.append((tag, d["best"]))
    for fp in sorted(glob.glob(str(OUT / "03_w*_state.json"))):
        d = json.loads(Path(fp).read_text())
        tag = "state:" + d.get("tag", Path(fp).stem)
        sources[tag] = len(d.get("archive_top", []))
        recs.extend((tag, r) for r in d.get("archive_top", []))
    lp = OUT / "02_local.json"
    if lp.exists():
        d = json.loads(lp.read_text())
        a = d.get("top_archive", [])
        sources["02_local_top_archive"] = len(a)
        recs.extend(("02_local", r) for r in a)
    seen = set()
    vals = []
    for tag, rec in recs:
        if not rec or "K" not in rec:
            continue
        key, piv = L.rref_key(rec["K"])
        if key is None or key in seen:
            continue
        seen.add(key)
        od = OU.order_dp_float(key)
        if od is None:
            continue
        vals.append({"source": tag, "R_phi": rec.get("R_phi"),
                     "D": rec.get("D") or od["D"],
                     "order_min_float": od["min_float"],
                     "optimal_order": od["optimal_order"],
                     "identity_float": od["identity_float"],
                     "K": [[int(x) for x in r] for r in key]})
    vals.sort(key=lambda r: r["order_min_float"])
    near = [v for v in vals if v["order_min_float"] < BASE_F + 1e-9]
    # Decimal audit using optimal coordinate order
    inv = set()
    sf = OUT / "02h_order_seeds.json"
    if sf.exists():
        for it in json.loads(sf.read_text()):
            inv.add(tuple(tuple(int(x) for x in row) for row in it["K"]))
    audits = []
    seen_ord = set()
    for v in near:
        order = v["optimal_order"]
        Kopt = [[row[c] for c in order] for row in v["K"]]
        key_opt, piv_opt = L.rref_key(Kopt)
        Kc = [list(row) for row in key_opt]
        tk = tuple(map(tuple, Kc))
        if tk in seen_ord:
            continue
        seen_ord.add(tk)
        ds = L.decimal_stats(Kc, prec=160)
        delta = ds["R_phi"] - BASE_D
        audits.append({"source": v["source"], "D": v["D"],
                       "order_min_float": v["order_min_float"],
                       "optimal_order": order, "K_source": v["K"],
                       "K_ordered_rref": Kc,
                       "R_phi_decimal": L.dec_to_str(ds["R_phi"]),
                       "delta_vs_baseline_decimal": L.dec_to_str(delta),
                       "strictly_lower": bool(delta < Decimal("-1e-60")),
                       "exact_tie_within_1e-100": bool(abs(delta) < Decimal("1e-100")),
                       "new_rref_not_in_phase89_inventory": bool(tk not in inv)})
    strict = [a for a in audits if a["strictly_lower"]]
    newties = [a for a in audits if a["exact_tie_within_1e-100"] and
               a["new_rref_not_in_phase89_inventory"]]
    out = {"phase": 90, "worker": "c7-pod-e/p90-w1",
           "kind": "archive_order_dp_float_scan_phase90",
           "best_known_R_phi": BASE_STR,
           "sources_counts": sources,
           "total_new_keys_scanned": len(vals),
           "lowest_order_dp_25": [{k: v[k] for k in (
               "source", "D", "order_min_float", "optimal_order",
               "identity_float")} for v in vals[:25]],
           "n_near_baseline_after_order_dp": len(near),
           "decimal_audit_ordered": audits,
           "n_exact_ties_after_order": sum(1 for a in audits if a["exact_tie_within_1e-100"]),
           "new_exact_ties_not_in_phase89_inventory": newties,
           "strictly_lower_candidates": strict,
           "any_strict_decimal_lower": bool(strict),
           "any_lower": bool(strict),
           "seconds": round(time.time() - t0, 2)}
    (OUT / "08_archive_order_scan.json").write_text(json.dumps(out, indent=1))
    print("DONE scanned", len(vals), "near", len(near), "strict", len(strict),
          "ties_after_order", out["n_exact_ties_after_order"],
          "newties", len(newties), "sec", out["seconds"], flush=True)
    for nt in newties[:20]:
        print("NEW_ORDER_TIE", nt["source"], nt["D"], nt["optimal_order"],
              nt["K_ordered_rref"], nt["delta_vs_baseline_decimal"][:60], flush=True)


if __name__ == "__main__":
    main()
