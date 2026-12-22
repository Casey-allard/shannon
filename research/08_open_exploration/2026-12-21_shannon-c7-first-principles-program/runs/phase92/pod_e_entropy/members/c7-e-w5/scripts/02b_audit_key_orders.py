#!/usr/bin/env python3
"""Phase 92 c7-e-w5: direct Decimal audit of the key proposed optimal orders.

Selects the concrete orders explicitly reported by peers as their optimum /
best (w2 full 21! DP opt_order and first tight orders; w1 heuristic best and
any DP optimum order present in outputs), then evaluates each by the direct
exact Decimal sequential trie on the independently rebuilt D7721 kernel.
Writes outputs/ptc_phase92_key_orders_audit.json.
"""
from __future__ import annotations

import json
import re
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
MEMBERS = ROOT.parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import audit_lib as L  # noqa: E402
import p92_lib as P92  # noqa: E402
import independent_check as IC  # noqa: E402


def get_order_from_log(p):
    if not p.exists():
        return None
    txt = p.read_text(errors="replace")
    m = re.search(r"(?im)^ORDER\s*:?\s*((?:\d+\s+){20}\d+)", txt)
    if m:
        a = [int(x) for x in m.group(1).split()]
        if sorted(a) == list(range(21)):
            return a
    return None


def main():
    getcontext().prec = 260
    t0 = time.time()
    base = json.loads((OUT / "ptc_phase92_baseline_audit.json").read_text())
    base_dec = Decimal(base["decimal_identity"]["160"]["R_phi"])
    D = L.build_D_mitm(np.array(P92.K21_D7721_ROWS, dtype=np.int64), split_left=10)
    picked = []

    def add(name, order, source):
        if order is None or sorted(order) != list(range(21)):
            return
        if any(x["order"] == list(order) for x in picked):
            for x in picked:
                if x["order"] == list(order):
                    x["sources"].append(source)
            return
        picked.append({"name": name, "order": list(order), "sources": [source]})

    # w2 final full-DP optimum order and result log
    w2 = MEMBERS / "c7-e-w2"
    p = w2 / "outputs" / "dp_closed_result.json"
    if p.exists():
        try:
            d = json.loads(p.read_text())
            add("w2_dp_opt_order", d.get("opt_order"), "c7-e-w2/outputs/dp_closed_result.json:opt_order")
        except Exception:
            pass
    add("w2_dp_log_ORDER", get_order_from_log(w2 / "outputs" / "dp_closed.log"),
        "c7-e-w2/outputs/dp_closed.log:ORDER")
    p = w2 / "outputs" / "02_tight_highprec.json"
    if p.exists():
        try:
            d = json.loads(p.read_text())
            for i, o in enumerate(d.get("tight_path_orders_canonical", [])[:4]):
                add(f"w2_tight_canonical_{i}", o,
                    f"c7-e-w2/outputs/02_tight_highprec.json:tight_path_orders_canonical[{i}]")
        except Exception:
            pass
    # w1 heuristic best order, log ORDER, and 06 decimal eval orders
    w1 = MEMBERS / "c7-e-w1"
    add("w1_03_log_ORDER", get_order_from_log(w1 / "outputs" / "03_order_search.log"),
        "c7-e-w1/outputs/03_order_search.log:ORDER")
    p = w1 / "outputs" / "06_decimal_eval.json"
    if p.exists():
        try:
            d = json.loads(p.read_text())
            for k, v in (d.get("orders") or {}).items():
                if isinstance(v, dict) and isinstance(v.get("order"), list):
                    add(f"w1_06_{k}", v["order"], f"c7-e-w1/outputs/06_decimal_eval.json:orders.{k}")
        except Exception:
            pass
    # any w1 04/07 dp result JSON containing an order
    for p in sorted((w1 / "outputs").glob("*.json")):
        if p.name in ("06_decimal_eval.json", "03_order_search.json"):
            continue
        try:
            d = json.loads(p.read_text())
        except Exception:
            continue
        for k in ("opt_order", "best_order", "lex_optimal_order", "order"):
            if isinstance(d, dict) and isinstance(d.get(k), list) and len(d[k]) == 21:
                add(f"w1_{p.stem}_{k}", d[k], f"{p.relative_to(MEMBERS)}:{k}")
    # w3 any explicit order (only if 21-int permutation)
    w3 = MEMBERS / "c7-e-w3"
    for p in sorted((w3 / "outputs").glob("*.json")):
        try:
            d = json.loads(p.read_text())
        except Exception:
            continue
        def walk(x, path):
            if isinstance(x, dict):
                for k, v in x.items():
                    if isinstance(v, list) and len(v) == 21 and all(isinstance(z, int) for z in v) and sorted(v) == list(range(21)):
                        add(f"w3_{p.stem}_{path}_{k}", v, f"{p.relative_to(MEMBERS)}:{path}.{k}")
                    walk(v, path + "." + str(k))
            elif isinstance(x, list):
                for i, v in enumerate(x):
                    walk(v, path + f"[{i}]")
        walk(d, "")

    cache_path = OUT / "ptc_phase92_order_decimal_cache.json"
    cache = json.loads(cache_path.read_text()) if cache_path.exists() else {}
    results = []
    for it in picked:
        order = it["order"]
        tf = L.trie_float(D, order=np.array(order, dtype=np.int64))
        ck = ",".join(map(str, order)) + "@prec120"
        t = time.time()
        td = IC.trie_decimal_fast(D, order=order, prec=120)
        dec = {k: (L.dec_to_str(td[k]) if isinstance(td[k], Decimal) else td[k])
               for k in ("R_phi", "R2", "R_J", "R_full", "Ea", "target", "Z", "C_full")}
        dec["prec"] = 120
        cache[ck] = dec
        cache_path.write_text(json.dumps(cache, indent=1))
        dd = Decimal(dec["R_phi"])
        delta = dd - base_dec
        tol = Decimal(10) ** (-100)
        rel = "STRICTLY_LOWER" if delta < -tol else ("higher" if delta > tol else "exact_tie_baseline")
        rec = {"name": it["name"], "order": order, "sources": it["sources"],
               "float_Rphi": float(tf["R_phi"]),
               "float_delta_vs_baseline": float(tf["R_phi"] - float(base["float_R_phi"])),
               "decimal120_R_phi": dec["R_phi"], "decimal120_R2": dec["R2"],
               "decimal120_R_J": dec["R_J"],
               "decimal_delta_vs_baseline": L.dec_to_str(delta),
               "decimal_relation": rel, "is_identity": order == list(range(21)),
               "seconds": round(time.time() - t, 2)}
        results.append(rec)
        print(f"{it['name']}: float={tf['R_phi']!r} dec_rel={rel} "
              f"delta={L.dec_to_str(delta)[:40]} order={order} ({rec['seconds']}s)", flush=True)
    lower = [r for r in results if r["decimal_relation"] == "STRICTLY_LOWER"]
    out = {
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "baseline_Rphi_decimal160": str(base_dec),
        "n_key_orders": len(results),
        "n_strictly_lower": len(lower),
        "n_exact_ties": sum(1 for r in results if r["decimal_relation"] == "exact_tie_baseline"),
        "n_higher": sum(1 for r in results if r["decimal_relation"] == "higher"),
        "any_new_best": len(lower) > 0,
        "key_orders": results,
        "wall_seconds": round(time.time() - t0, 2),
    }
    (OUT / "ptc_phase92_key_orders_audit.json").write_text(json.dumps(L.strip_private(out), indent=1))
    print(f"\nkey orders={len(results)} ties={out['n_exact_ties']} higher={out['n_higher']} "
          f"lower={len(lower)} wall={out['wall_seconds']}s", flush=True)


if __name__ == "__main__":
    main()
