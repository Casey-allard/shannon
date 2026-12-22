#!/usr/bin/env python3
"""audit_n21_candidates.py -- Decimal100 exact audit of near-band n21 orders
from w1 exhaustive/search state archives (complementing w5's 16-order audit).
"""
from __future__ import annotations

import json
import multiprocessing as mp
import sys
import time
from decimal import Decimal, localcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))


def _dstr(x, digits=100):
    with localcontext() as ctx:
        ctx.prec = 400
        return format(x.quantize(Decimal(1).scaleb(-digits)), "f")


def _init():
    global D21, W21, DS, L
    import n27_lib as L
    import decimal_stats as DS
    D21, W21 = L.build_D21()


def _work(order):
    import decimal_stats as DS
    st = DS.decimal_stats(D21, W21, order, prec=100)
    return list(order), str(st["R_phi"]), st["R_phi"]


def main():
    t0 = time.time()
    near = json.loads((OUT / "state_near_n21_projections.json").read_text())
    need = near["need_decimal_audit"]
    _init()
    import decimal_stats as DS
    base = DS.decimal_stats(D21, W21, list(range(21)), prec=100)["R_phi"]
    print("baseline n21 Decimal100:", _dstr(base), flush=True)
    ctx = mp.get_context("spawn")
    with ctx.Pool(min(4, mp.cpu_count()), initializer=_init) as pool:
        results = pool.map(_work, need)
    cands = []
    n_lower = n_tie = n_higher = 0
    for order, s, val in results:
        with localcontext() as c:
            c.prec = 300
            d = val - base
        if d < 0:
            cls = "STRICTLY_LOWER"
            n_lower += 1
        elif d == 0:
            cls = "TIE"
            n_tie += 1
        else:
            cls = "STRICTLY_HIGHER"
            n_higher += 1
        cands.append({"order21": order, "R_phi_decimal100": s,
                      "delta_vs_identity": str(d), "classification": cls})
        print(cls, "delta", str(d)[:100], "order", order, flush=True)
    out = {"member": "c7-pod-e/p81-w1", "baseline_n21_decimal100": _dstr(base),
           "n_audited": len(cands), "n_strictly_lower": n_lower,
           "n_tie": n_tie, "n_strictly_higher": n_higher,
           "candidates": cands, "seconds": time.time() - t0}
    (OUT / "decimal_audit_state_candidates.json").write_text(json.dumps(out, indent=1))
    print("DONE", n_lower, n_tie, n_higher, "sec", round(time.time() - t0, 1), flush=True)


if __name__ == "__main__":
    main()
