#!/usr/bin/env python3
"""Parallel structured-family scans (circulant / reverse-circulant / negacyclic).

Usage:
  python3 -B -W error search_circ.py circ d5
"""
from __future__ import annotations

import itertools
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
from multiprocessing import Pool

HERE = Path(__file__).resolve().parent
from bragg_core import (bareiss_det, adjugate, rmin_exact, rmin_exact_fast,
                        circulant, reverse_circulant, negacyclic)
from families import dft_matrices, batch_det_circ, batch_det_neg, THRESH, MAXM


def _eval_chunk(args):
    rows, kind, d, keep = args
    out = []
    for a in rows:
        a = [int(x) for x in a]
        if kind == "circulant":
            B = circulant(a)
        elif kind == "reverse_circulant":
            B = reverse_circulant(a)
        elif kind == "negacyclic":
            B = negacyclic(a)
        else:
            raise ValueError(kind)
        r = rmin_exact_fast(B)
        if r is None:
            continue
        out.append({"r_min": float(r["r_min"]), "r_min_exact": str(r["r_min"]),
                    "rho": r["rho"], "M": r["M"], "det": r["det"],
                    "valid": r["valid"], "a": a})
    out.sort(key=lambda x: (-(0 if x["valid"] else 1), -x["r_min"], -x["M"]))
    return out[:keep]


def eval_parallel(rows, kind, d, nproc=8, keep=40, pool=None):
    rows = [list(map(int, r)) for r in rows]
    if not rows:
        return []
    nchunk = max(1, nproc * 4)
    size = (len(rows) + nchunk - 1) // nchunk
    chunks = [(rows[i:i + size], kind, d, keep) for i in range(0, len(rows), size)]
    own = pool is None
    if own:
        pool = Pool(nproc)
    try:
        res = pool.map(_eval_chunk, chunks)
    finally:
        if own:
            pool.close()
            pool.join()
    allr = []
    for r in res:
        allr.extend(r)
    allr.sort(key=lambda x: (-(0 if x["valid"] else 1), -x["r_min"], -x["M"]))
    # deduplicate by (a, kind) trivial
    return allr[:keep]


def enumerate_rows(d, kind, a0_range, other_range, sum_allowed=None, cap=None, seed=0):
    """Generate first rows (exhaustive product or random cap)."""
    total = (a0_range[1] - a0_range[0] + 1) * (other_range[1] - other_range[0] + 1) ** (d - 1)
    out = []
    if cap is not None and total > cap:
        rng = np.random.default_rng(seed)
        chunks = []
        acc = np.empty((0, d), dtype=np.int64)
        while len(acc) < cap:
            n = max(20000, 2 * (cap - len(acc)))
            R = np.empty((n, d), dtype=np.int64)
            R[:, 0] = rng.integers(a0_range[0], a0_range[1] + 1, size=n)
            R[:, 1:] = rng.integers(other_range[0], other_range[1] + 1, size=(n, d - 1))
            if sum_allowed is not None:
                s = np.abs(R.sum(axis=1))
                m = np.isin(s, np.array(list(sum_allowed), dtype=np.int64))
                R = R[m]
            acc = np.vstack([acc, R[:cap - len(acc)]])
        return [tuple(int(x) for x in r) for r in acc[:cap]]
    for a0 in range(a0_range[0], a0_range[1] + 1):
        for rest in itertools.product(range(other_range[0], other_range[1] + 1), repeat=d - 1):
            s = a0 + sum(rest)
            if sum_allowed is not None and abs(s) not in sum_allowed:
                continue
            out.append((a0,) + rest)
            if cap is not None and len(out) >= cap:
                return out
    return out


def run_scan(name, kind, d, a0_range, other_range, sum_allowed, cap,
             out_json, top_n=60, nproc=8, seed=0):
    lo_m, hi_m = THRESH[d], MAXM[d]
    t0 = time.time()
    rows = enumerate_rows(d, kind, a0_range, other_range, sum_allowed, cap=cap, seed=seed)
    gen_t = time.time() - t0
    Fc, Fn = dft_matrices(d)
    if kind in ("circulant", "reverse_circulant"):
        detf = batch_det_circ
        F = Fc
    else:
        detf = batch_det_neg
        F = Fn
    cands = []
    n_screened = 0
    t1 = time.time()
    B = 200000
    for i in range(0, len(rows), B):
        A = np.asarray(rows[i:i + B], dtype=np.int64)
        dets = detf(A, F)
        n_screened += len(A)
        mask = (np.abs(dets) >= lo_m) & (np.abs(dets) <= hi_m)
        cands.extend(A[mask].tolist())
    screen_t = time.time() - t1
    t2 = time.time()
    best = eval_parallel(cands, kind, d, nproc=nproc, keep=top_n)
    eval_t = time.time() - t2
    n_valid = sum(1 for x in best if x["valid"])
    # re-evaluate exact det for top entries to make sure (Bareiss)
    for x in best:
        a = x["a"]
        if kind == "circulant":
            Bm = circulant(a)
        elif kind == "reverse_circulant":
            Bm = reverse_circulant(a)
        else:
            Bm = negacyclic(a)
        det = bareiss_det(Bm)
        if abs(det) != x["M"]:
            raise RuntimeError(f"det mismatch {det} vs {x['M']} for {a}")
        x["bareiss_det"] = det
        x["B"] = Bm
        rr = rmin_exact(Bm)
        assert rr is not None and rr["rho"] == x["rho"] and rr["M"] == x["M"], (rr, x)
    out = {"name": name, "family": kind, "d": d, "a0_range": a0_range,
           "other_range": other_range, "sum_allowed": sum_allowed,
           "space": (a0_range[1] - a0_range[0] + 1) * (other_range[1] - other_range[0] + 1) ** (d - 1),
           "rows_generated": len(rows), "screened": n_screened,
           "n_window": len(cands), "n_valid_top": n_valid,
           "gen_s": round(gen_t, 2), "screen_s": round(screen_t, 2),
           "eval_s": round(eval_t, 2), "total_s": round(time.time() - t0, 2),
           "top": best}
    Path(out_json).write_text(json.dumps(out, indent=1) + "\n")
    print(f"{name}: d={d} kind={kind} rows={len(rows)} window={len(cands)} "
          f"valid_top={n_valid} best={best[0]['r_min'] if best else None} "
          f"M={best[0]['M'] if best else None} total={out['total_s']}s", flush=True)
    return out


if __name__ == "__main__":
    nproc = int(os.environ.get("NPROC", "8"))
    stage = sys.argv[1] if len(sys.argv) > 1 else "circ5"
    if stage == "circ5":
        run_scan("circ5_r6", "circulant", 5, (-6, 10), (-6, 6), (1, 2, 3), None,
                 HERE / "scan_circ5_circ.json", nproc=nproc)
        run_scan("rev5_r6", "reverse_circulant", 5, (-6, 10), (-6, 6), (1, 2, 3), None,
                 HERE / "scan_circ5_rev.json", nproc=nproc)
        run_scan("neg5_r6", "negacyclic", 5, (-6, 10), (-6, 6), None, None,
                 HERE / "scan_circ5_neg.json", nproc=nproc)
    elif stage == "circ6":
        run_scan("circ6_r5", "circulant", 6, (-5, 9), (-5, 5), (1, 2, 3), None,
                 HERE / "scan_circ6_circ.json", nproc=nproc)
        run_scan("rev6_r5", "reverse_circulant", 6, (-5, 9), (-5, 5), (1, 2, 3), None,
                 HERE / "scan_circ6_rev.json", nproc=nproc)
        run_scan("neg6_r5", "negacyclic", 6, (-5, 9), (-5, 5), None, 800000,
                 HERE / "scan_circ6_neg.json", nproc=nproc, seed=6)
    elif stage == "circ7":
        run_scan("circ7_r3", "circulant", 7, (-4, 8), (-3, 3), (1, 2, 3), None,
                 HERE / "scan_circ7_circ.json", nproc=nproc)
        run_scan("rev7_r3", "reverse_circulant", 7, (-4, 8), (-3, 3), (1, 2, 3), None,
                 HERE / "scan_circ7_rev.json", nproc=nproc)
        run_scan("neg7_r3", "negacyclic", 7, (-4, 8), (-3, 3), None, 800000,
                 HERE / "scan_circ7_neg.json", nproc=nproc, seed=7)
    elif stage == "circ567_rand":
        # wider random sampling of first rows
        run_scan("circ5_r10_rand", "circulant", 5, (-10, 14), (-10, 10), (1, 2, 3), 300000,
                 HERE / "scan_circ5_circ_rand.json", nproc=nproc, seed=51)
        run_scan("rev5_r10_rand", "reverse_circulant", 5, (-10, 14), (-10, 10), (1, 2, 3), 300000,
                 HERE / "scan_circ5_rev_rand.json", nproc=nproc, seed=52)
        run_scan("neg5_r10_rand", "negacyclic", 5, (-10, 14), (-10, 10), None, 300000,
                 HERE / "scan_circ5_neg_rand.json", nproc=nproc, seed=53)
        run_scan("circ6_r7_rand", "circulant", 6, (-8, 12), (-7, 7), (1, 2, 3), 400000,
                 HERE / "scan_circ6_circ_rand.json", nproc=nproc, seed=61)
        run_scan("rev6_r7_rand", "reverse_circulant", 6, (-8, 12), (-7, 7), (1, 2, 3), 400000,
                 HERE / "scan_circ6_rev_rand.json", nproc=nproc, seed=62)
        run_scan("neg6_r7_rand", "negacyclic", 6, (-8, 12), (-7, 7), None, 400000,
                 HERE / "scan_circ6_neg_rand.json", nproc=nproc, seed=63)
        run_scan("circ7_r4_rand", "circulant", 7, (-6, 10), (-4, 4), (1, 2, 3), 500000,
                 HERE / "scan_circ7_circ_rand.json", nproc=nproc, seed=71)
        run_scan("rev7_r4_rand", "reverse_circulant", 7, (-6, 10), (-4, 4), (1, 2, 3), 500000,
                 HERE / "scan_circ7_rev_rand.json", nproc=nproc, seed=72)
        run_scan("neg7_r4_rand", "negacyclic", 7, (-6, 10), (-4, 4), None, 500000,
                 HERE / "scan_circ7_neg_rand.json", nproc=nproc, seed=73)
    else:
        raise SystemExit(f"unknown stage {stage}")
