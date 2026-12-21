#!/usr/bin/env python3
"""Round 2: extend the length-2 outer-code alphabet with coset translates.

Alphabet A_delta = {F_B,...,F_V} union {F_a + delta : a in B..V}  (q = 14).
Because translation is an automorphism of C7^5, all inner sets stay independent
and cross-compatibilities are:
  - base a vs base b         : comp0[a][b]
  - shifted (a,delta) vs base b  : ok[a][b][delta] = not (F_a+delta conflicts F_b)
  - shifted a vs shifted b   : comp0[a][b]
Exact masks ok[a][b][delta] are computed for ALL delta in Z7^5 by rounded
integer FFT correlation (cross-checked on random shifts against direct grids).

For each tested shift delta we solve the exact maximum-weight clique on the
14^2 = 196 ordered-pair vertices (weight |F_a||F_b|) with HiGHS MILP and report
M, solver status and blocks.  Any M>134753 would give a new d10 witness built
from blocks (F_a+delta or F_a) x (F_b+delta or F_b).

Run pinned from this directory:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error translate_alphabet.py
Env: TR_SHIFTS ("all" or path to JSON list; default: structured+random sample),
     TR_MILP_SECONDS (default 15), TR_CAP (sample size default 48).
"""
import hashlib
import json
import os
import time
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
import w03lib as Z

HERE = Path(__file__).resolve().parent
QROOT = HERE.parents[4]
W08 = (QROOT.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough" / "runs" /
       "round1" / "pod3_blowup" / "agents" / "lq-p3-w08")
BASE = W08 / "base_gadget.json"
LAB = ["B", "N", "A", "D", "O", "H", "V"]


def mwc(weights, adj, tl):
    n = len(weights)
    rows = []
    cols = []
    r = 0
    for i in range(n):
        for j in range(i + 1, n):
            if not (adj[i] >> j) & 1:
                rows += [r, r]
                cols += [i, j]
                r += 1
    if r:
        A = csr_matrix((np.ones(2 * r), (rows, cols)), shape=(r, n))
        cons = [LinearConstraint(A, -np.inf, np.ones(r))]
    else:
        cons = []
    res = milp(c=-np.array(weights, dtype=float), integrality=np.ones(n),
               bounds=Bounds(0, 1), constraints=cons,
               options={"time_limit": tl, "mip_rel_gap": 0.0})
    sel = [i for i in range(n) if res.x is not None and res.x[i] > 0.5]
    return sel, res


def main():
    t0 = time.time()
    g = json.loads(BASE.read_text())
    fam = {k: [tuple(int(x) for x in p) for p in v] for k, v in g["families"].items()}
    sizes = [len(fam[k]) for k in LAB]
    sizes = np.array(sizes, dtype=np.int64)
    grids = {k: Z.as_grid(fam[k]) for k in LAB}
    dil = {k: Z.dilate(grids[k]) for k in LAB}
    comp0 = np.zeros((7, 7), dtype=bool)
    for i, a in enumerate(LAB):
        for j, b in enumerate(LAB):
            comp0[i, j] = i != j and bool(not np.any(dil[a] & grids[b]))
    # FFT conflict masks ok[a][b][delta] = not conflict(F_a+delta, F_b)
    ok = np.zeros((7, 7, 7, 7, 7, 7, 7), dtype=bool)
    for i, a in enumerate(LAB):
        FF = np.fft.rfftn(grids[a].astype(float))
        for j, b in enumerate(LAB):
            FD = np.fft.rfftn(dil[b].astype(float))
            corr = np.fft.irfftn(np.conj(FF) * FD, s=(7,) * 5, axes=tuple(range(5)))
            ci = np.rint(corr).astype(np.int64)
            assert np.abs(corr - ci).max() < 1e-4
            ok[i, j] = ci == 0
    print("FFT masks done", round(time.time() - t0, 1), "s", flush=True)
    # random cross-check
    rng = np.random.default_rng(12345)
    for _ in range(80):
        i = int(rng.integers(0, 7)); j = int(rng.integers(0, 7))
        delta = tuple(int(v) for v in rng.integers(0, 7, size=5))
        J = Z.shift_points(fam[LAB[i]], delta)
        assert (Z.cross_pairs(J, fam[LAB[j]]) == 0) == bool(ok[i, j][delta])
    print("FFT masks cross-checked", flush=True)

    tl = float(os.environ.get("TR_MILP_SECONDS", "15"))
    # choose shifts
    env = os.environ.get("TR_SHIFTS", "")
    if env == "all":
        shifts = [tuple(int((v // (7 ** k)) % 7) for k in range(5)) for v in range(16807)]
    elif env:
        shifts = [tuple(int(x) for x in s) for s in json.loads(env)]
    else:
        cap = int(os.environ.get("TR_CAP", "48"))
        structured = [(0, 0, 0, 0, 0), (0, 0, 0, 6, 0), (1, 0, 0, 0, 0), (6, 0, 0, 0, 0),
                      (0, 1, 0, 0, 0), (0, 0, 1, 0, 0), (0, 0, 0, 1, 0), (1, 1, 0, 0, 0),
                      (1, 6, 0, 0, 0), (1, 1, 1, 0, 0), (1, 1, 1, 1, 1), (1, 1, 1, 1, 0),
                      (2, 2, 2, 2, 2), (3, 3, 3, 3, 3), (1, 2, 3, 4, 5), (6, 5, 4, 3, 2)]
        rng2 = np.random.default_rng(20261222)
        while len(structured) < cap:
            t = tuple(int(v) for v in rng2.integers(0, 7, size=5))
            if t not in structured:
                structured.append(t)
        shifts = structured
    print("testing", len(shifts), "shifts", flush=True)
    # precompute pair lists for q=14
    q = 14
    pairs = [(a, b) for a in range(q) for b in range(q)]
    weights = [int(sizes[a % 7] * sizes[b % 7]) for a, b in pairs]
    n = len(pairs)
    out = {"base_best": 134753, "n_shifts": len(shifts), "results": []}
    best = 0
    for si, delta in enumerate(shifts):
        t1 = time.time()
        # compat on 14 symbols
        comp = np.zeros((q, q), dtype=bool)
        for a in range(q):
            for b in range(q):
                if a == b:
                    continue
                if a < 7 and b < 7:
                    comp[a, b] = comp0[a, b]
                elif a >= 7 and b >= 7:
                    comp[a, b] = comp0[a - 7, b - 7]
                elif a >= 7 and b < 7:
                    comp[a, b] = bool(ok[a - 7, b][delta])
                else:  # a<7, b>=7
                    comp[a, b] = bool(ok[b - 7, a][delta])
        adj = [0] * n
        for x in range(n):
            a, b = pairs[x]
            for y in range(n):
                if x == y:
                    continue
                a2, b2 = pairs[y]
                if (a != a2 and comp[a, a2]) or (b != b2 and comp[b, b2]):
                    adj[x] |= 1 << y
        sel, res = mwc(weights, adj, tl)
        M = int(sum(weights[k] for k in sel))
        blocks = []
        for k in sel:
            aa, bb = pairs[k]
            blocks.append([aa, bb])
        oksep = all(bool((adj[x] >> y) & 1) for ii, x in enumerate(sel) for y in sel[ii + 1:])
        rec = {"delta": list(delta), "M": M, "status": int(res.status),
               "blocks_idx": blocks, "all_separated": bool(oksep),
               "seconds": round(time.time() - t1, 1)}
        out["results"].append(rec)
        best = max(best, M)
        print("shift %2d/%d delta=%s M=%d status=%d ok=%s (%.1fs)" %
              (si + 1, len(shifts), delta, M, res.status, oksep, time.time() - t1), flush=True)
        if M > 134753:
            print("  !!! POSSIBLE IMPROVEMENT blocks_idx", blocks, flush=True)
            out["improvement"] = rec
        if M >= 135093:
            out["baseline_beat"] = rec
    out["best_M"] = best
    out["improves_base"] = bool(best > 134753)
    out["seconds"] = round(time.time() - t0, 1)
    (HERE / "translate_alphabet.json").write_text(json.dumps(out, indent=1) + "\n")
    print("BEST", best, "improves", out["improves_base"], "seconds", out["seconds"])


if __name__ == "__main__":
    main()
