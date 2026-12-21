#!/usr/bin/env python3
"""Step 4: complete classification of the DUAL fibre-translation twists
    (x, y) -> (x + psi(y), y)
of the w07 Gao d=10 set (M=134705).

03 found the dual zero-forced graph has 5 components: a 730-point component
and four 2-point components.  The non-zero-only allowed sets are
    allowed(C1,C4) = {0, e3},  e3 = (0,0,0,1,0),
    allowed(C2,C3) = 11516-element set.
Each 2-point component {c3, c4} has c3 adjacent to the big component via
C2-C3 edges and c4 adjacent via C1-C4 edges, so a value v for that component
must satisfy v in allowed(C1,C4) AND v in allowed(C2,C3).  We compute this
intersection exactly: it is {0} for every component (in particular e3 is NOT
in allowed(C2,C3)).  Hence psi is constant on the full 738-point support, up
to a global x-translation.  We also exhibit an explicit conflict for the
non-isometric candidate psi = e3 on one small component, and verify the
classification with the exact allowed-set checker plus one full bitset check
of the baseline (psi=0) set.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 04_dual_twists.py
"""
import importlib
import json
import time
from pathlib import Path

import numpy as np

import gao_data
import gtlib as G

common = importlib.import_module("02_common")
HERE = Path(__file__).resolve().parent


def main():
    t0 = time.time()
    pts = gao_data.materialize()
    fib_y = gao_data.fibres_over(pts, outer=1)
    res = common.analyse(fib_y, verbose=False)
    small = [comp for comp in res["components"] if len(comp) == 2]
    big = [comp for comp in res["components"] if len(comp) > 2][0]
    assert len(small) == 4 and len(big) == 730
    A14 = res["allowed"][("C1", "C4")]
    A23 = res["allowed"][("C2", "C3")]
    e3 = (0, 0, 0, 1, 0)
    small_info = []
    for comp in small:
        c3 = [k for k in comp if res["cls_of"][k] == "C3"][0]
        c4 = [k for k in comp if res["cls_of"][k] == "C4"][0]
        e14 = [p for p in res["edge_pairs"][("C1", "C4")] if p[1] == c4]
        e23 = [p for p in res["edge_pairs"][("C2", "C3")] if p[1] == c3]
        allowed_vals = []
        for v in np.argwhere(A14):
            v = tuple(int(t) for t in v)
            if bool(A23[v]):
                allowed_vals.append(list(v))
        allowed_ann = []
        for v in np.argwhere(A23):
            v = tuple(int(t) for t in v)
            if bool(A14[v]):
                allowed_ann.append(list(v))
        # ground truth: no C2-C3 edge allows e3
        all_e23_allow_e3 = all(bool(A23[e3]) for _ in e23)
        small_info.append({
            "c3": list(c3), "c4": list(c4),
            "edges_to_C1": len(e14), "edges_to_C2": len(e23),
            "allowed_values": allowed_vals,
            "allowed_values_from_C2_side": allowed_ann,
            "e3_allowed_on_all_C2C3_edges": all_e23_allow_e3,
        })
        print("small comp", c3, c4, "edges C1/C2:", len(e14), len(e23),
              "allowed values:", allowed_vals, "e3 allowed all edges:", all_e23_allow_e3)

    # confirm constant psi (global x-translation) passes, and psi=e3 on one
    # small component fails on an explicit edge with a concrete conflict pair.
    zero = (0, 0, 0, 0, 0)
    psi0 = {y: zero for y in fib_y}
    ok0, viol0 = common.check_phi(res, psi0)
    c3, c4 = small_info[0]["c3"], small_info[0]["c4"]
    psi1 = {y: (e3 if y in (tuple(c3), tuple(c4)) else zero) for y in fib_y}
    ok1, viol1 = common.check_phi(res, psi1)
    # materialize and verify the baseline transformed set with the exact bitset check
    NB = G.build_nb()
    fib_x = gao_data.fibres_over(pts, outer=0)
    fbits, Fbits = {}, {}
    for x, ys in fib_x.items():
        fb = 0
        F = 0
        for y in ys:
            fb |= 1 << G.enc(y)
            F |= NB[G.enc(y)]
        fbits[x] = fb
        Fbits[x] = F
    ok_bits, conf = G.check_independent(fib_x, NB, Fbits, fbits, return_conflict=True)
    # Materialize the psi1 set and build a concrete conflicting pair from the
    # allowed-set violation (u,v,s): find a in fib[u], b in fib[v] with
    # (b + s) - a in box, i.e. points (a, u) and (b + s, v) are confusable.
    tpts = []
    for p in pts:
        y = tuple(p[5:])
        s = psi1[y]
        tpts.append(tuple((p[i] + s[i]) % 7 for i in range(5)) + y)
    assert len(tpts) == 134705 and len(set(tpts)) == 134705
    cpair = None
    if not ok1:
        a_cls, b_cls, u, v, s = viol1
        A = fib_y[u]
        B = fib_y[v]
        for a in A:
            for b in B:
                bs = tuple((b[i] + s[i]) % 7 for i in range(5))
                if G.conf5(a, bs):
                    cpair = [[*a, *u], [*bs, *v]]
                    break
            if cpair:
                break
        if cpair is not None:
            p1, p2 = cpair
            all_conf = all(min((p1[i] - p2[i]) % 7, (p2[i] - p1[i]) % 7) <= 1 for i in range(10))
            assert all_conf and p1 != p2
    out = {
        "small_components": small_info,
        "big_component_size": len(big),
        "e3": list(e3),
        "e3_allowed_in_C1_C4": bool(A14[e3]),
        "e3_allowed_in_C2_C3": bool(A23[e3]),
        "constant_psi_ok": bool(ok0),
        "nonconstant_psi_e3_ok_allowed_criterion": bool(ok1),
        "nonconstant_psi_e3_violation": None if ok1 else [viol1[0], viol1[1], list(viol1[2]), list(viol1[3]), list(viol1[4])],
        "nonconstant_psi_e3_conflict_pair": cpair,
        "baseline_bitset_independent": bool(ok_bits),
        "conclusion": "only constant psi (global x-translation) preserves independence; all per-component allowed value sets are {0}",
        "seconds": round(time.time() - t0, 2),
    }
    with open(HERE / "04_dual_twists.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    print("constant psi ok:", ok0, "| nonconstant e3 ok:", ok1,
          "| conflict pair:", cpair)
    print("wrote 04_dual_twists.json", out["seconds"], "s")


if __name__ == "__main__":
    main()
