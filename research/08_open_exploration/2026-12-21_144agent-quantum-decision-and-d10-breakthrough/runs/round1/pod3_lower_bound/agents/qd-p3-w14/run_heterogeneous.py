#!/usr/bin/env python3
"""Seat qd-p3-w14: twisted heterogeneous d=7 constructions.

(A) d4 M108 gadget stacked with d3 M33 twisted block, translation phases phi(a)
    in Z7^3 per d4-word (phase walls), exact independence + greedy hole fill.
(B) d5 M367 stacked with d2 M10 twisted block, translation phases in Z7^2.
(C) piecewise-lattice domain walls on the prior d7 M3686 code: shift a
    coordinate slab by a translation vector, greedily repair/refill.
All results are exact-checked with the incremental engine.
"""
from pathlib import Path
import json
import time
import numpy as np

import z7engine as E

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
OUT.mkdir(exist_ok=True)
CAMPAIGN = HERE.parents[4]
PRIOR = CAMPAIGN.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough"
SIB = HERE.parent


def load_txt(p, d):
    pts = []
    with open(p) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            v = [int(x) for x in s.split()]
            assert len(v) == d and all(0 <= x < 7 for x in v)
            pts.append(v)
    return np.array(pts, dtype=np.int64)


def boxsum3(occ_flat, d):
    a = occ_flat.reshape((7,) * d).astype(np.int32)
    for ax in range(d):
        a = np.roll(a, 1, axis=ax) + a + np.roll(a, -1, axis=ax)
    return a.ravel()


def packing_from_points(pts, d=7, pk_template=None):
    """Fast Packing construction using separable box sums for c."""
    pk = pk_template if pk_template is not None else E.Packing(d)
    pts = np.asarray(pts, dtype=np.int64) % 7
    flat = (pts * pk.base).sum(axis=1)
    occ = np.zeros(pk.N, dtype=np.int32)
    occ[flat] = 1
    c = boxsum3(occ, d)
    pk.c = c.astype(np.int16)
    pk.occ = (occ > 0)
    pk.pts = pts.astype(np.int8)
    pk.count = int(len(pts))
    return pk


def greedy_fill(pk, rng, cand=None):
    """Greedy add free vertices (optionally restricted to cand)."""
    if cand is None:
        free = np.flatnonzero((pk.c == 0) & (~pk.occ))
    else:
        cand = np.asarray(cand, dtype=np.int64)
        free = cand[(pk.c[cand] == 0) & (~pk.occ[cand])]
    rng.shuffle(free)
    added = 0
    for i in free:
        i = int(i)
        if pk.c[i] == 0 and not pk.occ[i]:
            pk.add_idx(i)
            added += 1
    return added


def exact_ok(pk):
    ok, pairs = pk.conflicts()
    return bool(ok), len(pairs)


def main():
    rng = np.random.default_rng(12345)
    t_start = time.time()
    A4 = load_txt(PRIOR / "seeds" / "d4_M108.txt", 4)
    A5 = load_txt(PRIOR / "seeds" / "d5_M367.txt", 5)
    with (SIB / "qd-p3-w19" / "input_d3_M33.json").open() as f:
        B3 = np.array(json.load(f)["points"], dtype=np.int64)
    with (SIB / "qd-p3-w22" / "witness_d2_M10.json").open() as f:
        B2 = np.array(json.load(f)["points"], dtype=np.int64)
    seed7 = load_txt(PRIOR / "seeds" / "d7_M3686.txt", 7)
    results = {}

    # ---------------- (A) d4 x d3 twisted fiber gluing -------------------
    A = A4
    B = B3
    n = len(A)
    def build_glue(A, B, phi):
        blocks = []
        for i, a in enumerate(A):
            bb = (B + phi[i][None, :]) % 7
            blocks.append(np.concatenate([np.repeat(a[None, :], len(B), axis=0), bb], axis=1))
        return np.concatenate(blocks, axis=0)

    recs_A = []
    for tag, phi in [
        ("const0", np.zeros((n, 3), dtype=np.int64)),
        ("const123", np.tile([1, 2, 3], (n, 1))),
        ("linear_phase_wall", np.zeros((n, 3), dtype=np.int64)),
        ("random1", rng.integers(0, 7, size=(n, 3))),
        ("random2", rng.integers(0, 7, size=(n, 3))),
    ]:
        if tag == "linear_phase_wall":
            phi = (A[:, :1] + 2 * A[:, 1:2] + 3 * A[:, 2:3]) % 7 * np.ones((1, 3), dtype=np.int64) % 7
        pts = build_glue(A, B, phi)
        pk = packing_from_points(pts, 7)
        ok0, pr0 = exact_ok(pk)
        free = int(np.sum((pk.c == 0) & (~pk.occ)))
        added = greedy_fill(pk, rng)
        ok, pr = exact_ok(pk)
        rec = {"tag": tag, "base_M": int(len(pts)), "free_before_fill": free,
               "added": int(added), "M": int(pk.count), "independent": ok,
               "conflict_pairs": pr}
        recs_A.append(rec)
        print(f"[d4xd3] {tag}: base={len(pts)} free={free} added={added} M={pk.count} ok={ok} pairs={pr}", flush=True)
    results["d4xd3_twisted_gluing"] = {"base_a": int(len(A)), "base_b": int(len(B)),
                                      "product": int(len(A) * len(B)),
                                      "records": recs_A,
                                      "best_M": int(max(r["M"] for r in recs_A))}

    # ---------------- (B) d5 x d2 twisted fiber gluing -------------------
    A = A5
    B = B2
    n = len(A)
    recs_B = []
    configs = [("const0", np.zeros((n, 2), dtype=np.int64)),
               ("const12", np.tile([1, 2], (n, 1))),
               ("linear_wall", ((A[:, :1] + 3 * A[:, 2:3] + 2 * A[:, 4:5]) % 7) * np.ones((1, 2), dtype=np.int64) % 7)]
    for s in range(12):
        configs.append((f"random{s}", rng.integers(0, 7, size=(n, 2))))
    for tag, phi in configs:
        pts = build_glue(A, B, phi)
        pk = packing_from_points(pts, 7)
        ok0, pr0 = exact_ok(pk)
        free = int(np.sum((pk.c == 0) & (~pk.occ)))
        added = greedy_fill(pk, rng)
        ok, pr = exact_ok(pk)
        rec = {"tag": tag, "base_M": int(len(pts)), "free_before_fill": free,
               "added": int(added), "M": int(pk.count), "independent": ok,
               "conflict_pairs": pr}
        recs_B.append(rec)
        if tag in ("const0", "linear_wall") or s < 2:
            print(f"[d5xd2] {tag}: base={len(pts)} free={free} added={added} M={pk.count} ok={ok}", flush=True)
    results["d5xd2_twisted_gluing"] = {"base_a": int(len(A)), "base_b": int(len(B)),
                                      "product": int(len(A) * len(B)),
                                      "trials": len(recs_B),
                                      "records": recs_B,
                                      "best_M": int(max(r["M"] for r in recs_B))}

    # ---------------- (C) domain walls on the d7 M3686 seed --------------
    recs_C = []
    best = None
    base_pk = packing_from_points(seed7, 7)
    okseed, prseed = exact_ok(base_pk)
    assert okseed and base_pk.count == 3686
    bestM = 3686
    # domains: half-space slabs x_j in {a, a+1}; shifts sampled from {-1,0,1}^7 and random Z7^7
    shifts_pool = E.delta_box(7).astype(np.int64) % 7
    for j in range(7):
        for a in range(7):
            for s_try in range(3):
                if s_try < 4:
                    shift = shifts_pool[int(rng.integers(0, len(shifts_pool)))]
                else:
                    shift = rng.integers(0, 7, size=7)
                in_dom = np.isin(seed7[:, j], [a, (a + 1) % 7])
                keep = seed7[~in_dom]
                moved = (seed7[in_dom] + shift[None, :]) % 7
                pk = packing_from_points(keep, 7)
                for p in moved:
                    ii = pk.encode(p)
                    if pk.c[ii] == 0 and not pk.occ[ii]:
                        pk.add_idx(ii)
                added = greedy_fill(pk, rng)
                ok = None
                pr = None
                if pk.count > bestM:
                    ok, pr = exact_ok(pk)
                    if ok:
                        bestM = int(pk.count)
                        best = pk.copy()
                        np.save(OUT / "domwall_best_points.npy", best.pts.astype(np.int64))
                        print(f"[domwall] coord={j} a={a} M={bestM} NEW BEST", flush=True)
                rec = {"coord": j, "slab_start": a, "shift": [int(x) for x in shift],
                       "removed": int(in_dom.sum()), "M": int(pk.count),
                       "independent": ok, "conflict_pairs": pr}
                recs_C.append(rec)
    if best is not None:
        okb, prb = exact_ok(best)
        print(f"[domwall] best candidate exact check ok={okb} pairs={prb} M={best.count}", flush=True)
    else:
        okb, prb = True, 0
    results["domain_walls_on_seed"] = {"trials": len(recs_C),
                                       "max_M": int(max(r["M"] for r in recs_C)),
                                       "best_M": int(bestM),
                                       "best_independent": bool(okb),
                                       "records_sample": recs_C[:10]}

    results["overall"] = {"best_M": int(max(results["d4xd3_twisted_gluing"]["best_M"],
                                            results["d5xd2_twisted_gluing"]["best_M"],
                                            results["domain_walls_on_seed"]["best_M"],
                                            3686)),
                          "seconds": round(time.time() - t_start, 1)}
    with (OUT / "heterogeneous_results.json").open("w") as f:
        json.dump(results, f, indent=1)
    print("HETEROGENEOUS done; best M =", results["overall"]["best_M"],
          "seconds", results["overall"]["seconds"])


if __name__ == "__main__":
    main()
