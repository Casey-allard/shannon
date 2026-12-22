#!/usr/bin/env python3
"""63_order_state_exact.py -- capture best coordinate orders from 02_order_mix
workers (states/order_*.json store only the order, not K) and check them
exactly against the D7721 baseline.

For each order_*.json state: reconstruct K' = K[:, order] (RREF), exact-eval,
and if the float value is at/below the best archived objective run the
zero-shared Decimal100 trie to decide strict improvement vs tie.  Also saves
all reconstructed K' to outputs/order_state_candidates.json and appends their
records to outputs/final/order_state_exact.json.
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


def keyK(K):
    return tuple(tuple(int(x) for x in row) for row in K)


def exact_dec(K, prec=110):
    getcontext().prec = prec
    D, wt = OL.mitm_D(K, return_weights=True)
    td = OL.trie_decimal(D, order=list(range(21)), prec=prec)
    return td, len(D)


def main():
    t0 = time.time()
    FIN.mkdir(exist_ok=True)
    base_obj = json.loads((OUT / "00_baseline_candidate.json").read_text())
    Kbase = np.array(base_obj["K"] if isinstance(base_obj, dict) else base_obj, dtype=np.int64) % 7
    base_D, base_wt = L.buildD(Kbase)
    base_st = L.stats_from_D(base_D, base_wt)
    base_R = base_st["R_phi"]
    base_R2 = base_st["R2"]
    # independent exact baseline Decimal check
    getcontext().prec = 110
    D0, w0 = OL.mitm_D(Kbase, return_weights=True)
    td0 = OL.trie_decimal(D0, order=list(range(21)), prec=110)
    base_exact_R = td0["R_phi"]
    base_exact_R2 = td0["R2"]

    rows = []
    for p in sorted((OUT / "states").glob("order_*.json")):
        try:
            st = json.loads(p.read_text())
        except Exception:
            continue
        b = st.get("best")
        if not isinstance(b, dict) or "order" not in b:
            continue
        # candidate orders: final best + top archived orders (02_order_mix stores
        # only orders, not K; archive may contain low-R_phi transient orders).
        cand = [(list(b["order"]), b.get("R_phi"), "best")]
        arch = st.get("archive") or []
        seen_o = {tuple(cand[0][0])}
        arch_sorted = sorted([x for x in arch if isinstance(x, dict) and "order" in x and "R_phi" in x], key=lambda x: x["R_phi"])
        for x in arch_sorted[:8]:
            oo = [int(v) for v in x["order"]]
            if tuple(oo) not in seen_o:
                seen_o.add(tuple(oo))
                cand.append((oo, x.get("R_phi"), "archive"))
        for order, rep, kind in cand:
            if sorted(order) != list(range(21)):
                continue
            K = Kbase[:, order]
            rr = L.rref_mod7(K)
            if rr is None:
                continue
            K = rr[0]
            rec = M.eval_K(K, check_hitting=True)
            if rec is None:
                rows.append({"state": p.name, "role": st.get("role"), "order": order, "reported_R_phi": rep, "kind": kind, "feasible": False})
                continue
            row = {"state": p.name, "role": st.get("role"), "order": order, "kind": kind,
                   "reported_R_phi": rep, "K": [[int(x) for x in r] for r in K],
                   "R_phi": rec["R_phi"], "R2": rec["R2"], "R_J": rec["R_J"], "R_full": rec["R_full"],
                   "D": rec["D"], "pivots": rec["pivots"], "feasible": True,
                   "counts": st.get("counts"), "elapsed_sec": st.get("elapsed_sec")}
            if rec["R_phi"] <= base_R + 1e-8:
                td, dsz = exact_dec(K)
                delta = td["R_phi"] - base_exact_R
                row.update({"exact_R_phi": str(td["R_phi"]), "exact_R2": str(td["R2"]),
                            "delta_R_phi_vs_baseline": str(delta),
                            "delta_R2_vs_baseline": str(td["R2"] - base_exact_R2),
                            "strictly_below_baseline": bool(delta < Decimal("-1e-30")),
                            "exact_equal_baseline_within_1e-80": bool(abs(delta) < Decimal("1e-80")),
                            "Dsize_own": int(dsz)})
            rows.append(row)
    rows.sort(key=lambda z: z.get("R_phi", 1e9))
    improves = [r for r in rows if r.get("strictly_below_baseline")]
    out = {"generated": time.strftime("%Y-%m-%d %H:%M:%S"), "member": "c7-pod-e/p80-w1",
           "baseline_float_R_phi": base_R, "baseline_exact_R_phi": str(base_exact_R),
           "n_order_states": len(rows), "n_feasible": sum(1 for r in rows if r.get("feasible")),
           "n_strictly_below_baseline": len(improves), "improving_rows": improves,
           "best_rows": rows[:15], "rows": rows, "elapsed_sec": round(time.time() - t0, 2)}
    (FIN / "order_state_exact.json").write_text(json.dumps(out, indent=1))
    (OUT / "order_state_candidates.json").write_text(json.dumps([{k: r[k] for k in ("K", "R_phi", "R2", "D", "pivots", "state", "role") if k in r} for r in rows if r.get("feasible")], indent=1))
    print(json.dumps({k: out[k] for k in ("n_order_states", "n_feasible", "n_strictly_below_baseline", "elapsed_sec")}, indent=1))
    for r in rows[:8]:
        print(r.get("state"), r.get("role"), "R_phi", r.get("R_phi"), "reported", r.get("reported_R_phi"), "D", r.get("D"), "deltaR", r.get("delta_R_phi_vs_baseline"), "eq1e-80", r.get("exact_equal_baseline_within_1e-80"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
