#!/usr/bin/env python3
"""17_order_state_check_p80.py -- exact-evaluate the best coordinate orders
found by the pure order-search workers whose state stores only {'order',
'R_phi'}: 02_order_mix roles ils/evo.  Applies the best order to the D7721
baseline K and exact-evaluates with p77_lib.eval_K (RREF rank7, staged
hitting, MITM D, stats).  If the exact R_phi is strictly below the baseline
Decimal float value, writes a candidate JSON for validation.

Also cross-checks every state_*.json order worker whose best already embeds K
against its exact stats."""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent; MEMBER = HERE.parent; OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
import p77_lib as M, n21_lib as L

def main():
    base = M.BASE_RPHI
    out = {"generated": time.strftime("%Y-%m-%d %H:%M:%S"), "baseline_R_phi": base,
           "order_only_state_checks": [], "embedded_K_state_checks": []}
    best_c = None
    for tag, fn in [("w2_o_ils", "order_w2_o_ils.json"), ("w2_o_evo", "order_w2_o_evo.json")]:
        p = OUT / "states" / fn
        if not p.exists():
            continue
        with open(p) as _f:
            st = json.load(_f)
        b = st.get("best") or {}
        order = b.get("order")
        rec = None
        if order and len(order) == 21:
            Kord = M.ORDERED_BASELINE[:, [int(x) for x in order]]
            rec = M.eval_K(Kord, check_hitting=True)
        item = {"tag": tag, "file": fn, "fast_best_R_phi": b.get("R_phi"),
                "best_order": order, "counts": st.get("counts"),
                "exact_R_phi": rec["R_phi"] if rec else None,
                "exact_R2": rec["R2"] if rec else None,
                "exact_D": rec["D"] if rec else None,
                "exact_pivots": rec["pivots"] if rec else None,
                "strict_below_baseline": bool(rec and rec["R_phi"] < base - 1e-13)}
        out["order_only_state_checks"].append(item)
        if item["strict_below_baseline"] and (best_c is None or rec["R_phi"] < best_c["R_phi"]):
            best_c = rec
        # also top-5 archived orders
        tops = []
        for a in (st.get("archive") or [])[:5]:
            o = a.get("order")
            if not o or len(o) != 21: continue
            r = M.eval_K(M.ORDERED_BASELINE[:, [int(x) for x in o]], check_hitting=True)
            if r is not None:
                tops.append({"fast_R_phi": a.get("R_phi"), "exact_R_phi": r["R_phi"],
                             "exact_R2": r["R2"], "exact_D": r["D"], "order": o})
        if tops:
            tops.sort(key=lambda x: x["exact_R_phi"])
            item["archive_top_exact"] = tops[:5]
            if best_c is None or tops[0]["exact_R_phi"] < best_c["R_phi"]:
                if tops[0]["exact_R_phi"] < base - 1e-13:
                    r = M.eval_K(M.ORDERED_BASELINE[:, [int(x) for x in tops[0]["order"]]], check_hitting=True)
                    if r is not None and r["R_phi"] < best_c["R_phi"]:
                        best_c = r
    for p in sorted((OUT / "states").glob("state_*.json")):
        try:
            with open(p) as _f:
                st = json.load(_f)
        except Exception:
            continue
        b = st.get("best")
        if isinstance(b, dict) and "K" in b and "R_phi" in b:
            out["embedded_K_state_checks"].append({
                "file": p.name, "role": st.get("role"), "seed": st.get("seed"),
                "elapsed_sec": st.get("elapsed_sec"), "complete": st.get("complete"),
                "best_R_phi": b.get("R_phi"), "best_D": b.get("D"),
                "best_pivots": b.get("pivots"), "counts": st.get("counts"),
                "strict_below_baseline": bool(float(b["R_phi"]) < base - 1e-13)})
    out["n_order_only_checked"] = len(out["order_only_state_checks"])
    out["n_embedded_checked"] = len(out["embedded_K_state_checks"])
    out["strict_improvement_found"] = bool(best_c is not None and best_c["R_phi"] < base - 1e-13)
    if out["strict_improvement_found"]:
        cand = dict(best_c); cand["label"] = "p80_w2_order_state_best"
        with open(OUT / "00_newbest_from_order_state.json", "w") as f:
            json.dump(cand, f, indent=1)
    with open(OUT / "order_state_exact_check.json", "w") as f:
        json.dump(out, f, indent=1)
    print("order-only checked", out["n_order_only_checked"], "embedded", out["n_embedded_checked"],
          "strict_found", out["strict_improvement_found"])
    for it in out["order_only_state_checks"]:
        print(" ", it["tag"], "fast", it["fast_best_R_phi"], "exact", it["exact_R_phi"],
              "D", it["exact_D"], "strict", it["strict_below_baseline"])
    return 0

if __name__ == "__main__":
    sys.exit(main())
