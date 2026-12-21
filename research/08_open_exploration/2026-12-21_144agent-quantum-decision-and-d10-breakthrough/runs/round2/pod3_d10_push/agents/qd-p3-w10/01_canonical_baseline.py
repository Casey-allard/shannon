#!/usr/bin/env python3
"""Round-2 step 1: canonical-PS d=10 witness (M=134753) rebuild, exact
independence, allowed-layer census (verifying the 32x allowed=16807 claim is
false), and fibre-content class decomposition.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 01_canonical_baseline.py
"""
import json
import time
from pathlib import Path

import r2data
import gtlib as G

HERE = Path(__file__).resolve().parent


def main():
    t0 = time.time()
    w, pts = r2data.load_witness()
    assert len(pts) == 134753 == len(set(pts))
    print("witness M", len(pts), "id", w.get("witness_id"), "sha256 input fixed")
    bd = r2data.load_base()
    print("base canonical I size", len(bd["I"]), "X size", len(bd["X"]),
          "B,R,PH,PV,X0,XH,XV sizes:",
          [len(bd[k]) for k in ("B", "R", "PH", "PV", "X0", "XH", "XV")])
    blocks = r2data.canonical_blocks(bd)
    mat = r2data.materialize_blocks(blocks)
    matset = set(mat)
    print("block materialised size", len(mat), "unique", len(matset),
          "equals witness set:", matset == set(pts))
    assert matset == set(pts)

    fib_x = r2data.fibres_over(pts, outer=0)
    fib_y = r2data.fibres_over(pts, outer=1)
    hist_x = {}
    for v in fib_x.values():
        hist_x[len(v)] = hist_x.get(len(v), 0) + 1
    hist_y = {}
    for v in fib_y.values():
        hist_y[len(v)] = hist_y.get(len(v), 0) + 1
    print("x-fibres layers", len(fib_x), "hist", dict(sorted(hist_x.items())))
    print("y-fibres layers", len(fib_y), "hist", dict(sorted(hist_y.items())))

    # distinct fibre-content classes
    def content_classes(fib):
        groups = {}
        for k, v in fib.items():
            fs = frozenset(v)
            groups.setdefault(fs, set()).add(k)
        return groups

    gx = content_classes(fib_x)
    gy = content_classes(fib_y)
    print("x-fibre content groups:", len(gx),
          sorted([(len(fs), len(ks)) for fs, ks in gx.items()], reverse=True))
    print("y-fibre content groups:", len(gy),
          sorted([(len(fs), len(ks)) for fs, ks in gy.items()], reverse=True))
    # identify size-367 fibres vs I and X
    I = set(bd["I"])
    X = set(bd["X"])
    big = {}
    for fs, ks in gx.items():
        if len(fs) == 367:
            tag = "equals_I" if fs == I else ("equals_X" if fs == X else "other367")
            big.setdefault(tag, 0)
            big[tag] += 1
    print("x-fibre size-367 content groups vs I/X:", big)
    bigy = {}
    for fs, ks in gy.items():
        if len(fs) == 367:
            tag = "equals_I" if fs == I else ("equals_X" if fs == X else "other367")
            bigy[tag] = bigy.get(tag, 0) + 1
    print("y-fibre size-367 content groups vs I/X:", bigy)

    # exact bitset independence + allowed census over all 16807 layers
    NB = G.build_nb()
    fbits, Fbits = {}, {}
    for x, ys in fib_x.items():
        fb = 0
        F = 0
        for y in ys:
            fb |= 1 << G.enc(y)
            F |= NB[G.enc(y)]
        fbits[x] = fb
        Fbits[x] = F
    t1 = time.time()
    ok, conf = G.check_independent(fib_x, NB, Fbits, fbits, return_conflict=True)
    print("bitset independence (x-fibres):", ok, "conflicts", conf[:2], "sec", round(time.time() - t1, 1))
    assert ok
    forb = G.forbidden_by_x(fib_x, NB, Fbits)
    allowed_counts = [int((G.FULL ^ forb[q]).bit_count()) for q in range(G.P5)]
    total_addable = sum(allowed_counts)
    nz = [(q, c) for q, c in enumerate(allowed_counts) if c]
    print("layers with allowed>0:", len(nz), "total addable:", total_addable)
    print("max allowed:", max(allowed_counts), "min:", min(allowed_counts))
    # also verify using independent materialization direction (y-fibres)
    fbits_y, Fbits_y = {}, {}
    for y, xs in fib_y.items():
        fb = 0
        F = 0
        for x in xs:
            fb |= 1 << G.enc(x)
            F |= NB[G.enc(x)]
        fbits_y[y] = fb
        Fbits_y[y] = F
    ok_y, conf_y = G.check_independent(fib_y, NB, Fbits_y, fbits_y, return_conflict=True)
    forb_y = G.forbidden_by_x(fib_y, NB, Fbits_y)
    add_y = sum(int((G.FULL ^ forb_y[q]).bit_count()) for q in range(G.P5))
    print("dual orientation independence:", ok_y, "dual total addable:", add_y)

    out = {
        "M": len(pts),
        "equals_canonical_blocks_materialisation": True,
        "fibre_layers_x": len(fib_x), "hist_x": {str(k): v for k, v in sorted(hist_x.items())},
        "fibre_layers_y": len(fib_y), "hist_y": {str(k): v for k, v in sorted(hist_y.items())},
        "distinct_content_groups_x": [(len(fs), len(ks)) for fs, ks in gx.items()],
        "distinct_content_groups_y": [(len(fs), len(ks)) for fs, ks in gy.items()],
        "size367_content_groups_x_vs_I_X": big,
        "size367_content_groups_y_vs_I_X": bigy,
        "independent_x_bitset": bool(ok),
        "independent_y_bitset": bool(ok_y),
        "total_addable_x_orientation": int(total_addable),
        "total_addable_y_orientation": int(add_y),
        "layers_with_allowed_gt0": len(nz),
        "max_allowed_count": int(max(allowed_counts)),
        "claim_32_layers_allowed_16807_verified": bool(any(c == 16807 for c in allowed_counts)),
        "seconds": round(time.time() - t0, 1),
    }
    with open(HERE / "01_canonical_baseline.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    print("wrote 01_canonical_baseline.json", out["seconds"], "s")


if __name__ == "__main__":
    main()
