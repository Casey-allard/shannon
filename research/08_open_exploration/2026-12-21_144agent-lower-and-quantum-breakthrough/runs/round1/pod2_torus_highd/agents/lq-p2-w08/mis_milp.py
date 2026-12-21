#!/usr/bin/env python3
"""Exact maximum independent set (SciPy/HiGHS MILP) of a quotient Cayley graph.

Usage: python3 mis_milp.py d r nH seed time_limit
Only feasible for moderate quotient sizes (n=7^{d-r} <= ~2401).
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

from coset_common import (all_box, decode_rows, encode_rows, valid_subspace)


def mis_milp(D_enc, m, time_limit=60.0, verbose=False, fix0=True):
    n = 7 ** m
    V = decode_rows(np.arange(n, dtype=np.int64), m)
    offs_all = np.asarray(D_enc, dtype=np.int64)
    offs = offs_all[offs_all != 0]
    if fix0:
        # vertex-transitivity: a max independent set can be translated to contain 0
        forbidden = set(int(x) for x in offs_all)  # conflicts with 0 (includes 0)
        allowed = np.array([v for v in range(n) if v not in forbidden], dtype=np.int64)
    else:
        allowed = np.arange(n, dtype=np.int64)
    nA = len(allowed)
    idx = {int(v): i for i, v in enumerate(allowed.tolist())}
    rows = []
    cols = []
    data = []
    row = 0
    allowed_set = set(int(v) for v in allowed.tolist())
    for d_enc in offs:
        dvec = decode_rows(np.array([d_enc]), m)[0]
        W = (V + dvec[None, :]) % 7
        tgt = encode_rows(W, m)
        mask = tgt > np.arange(n)
        src = np.nonzero(mask)[0]
        t = tgt[mask]
        for s, tt in zip(src.tolist(), t.tolist()):
            if s in idx and tt in idx:
                rows.append(row); cols.append(idx[s]); data.append(1.0)
                rows.append(row); cols.append(idx[tt]); data.append(1.0)
                row += 1
    A = coo_matrix((data, (rows, cols)), shape=(row, nA)).tocsr()
    c = -np.ones(nA)
    res = milp(c=c, integrality=np.ones(nA),
               bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, -np.inf, np.ones(row)),
               options={"time_limit": time_limit, "disp": verbose, "mip_rel_gap": 1e-9})
    base = 1 if fix0 else 0
    k = None
    if res.x is not None:
        k = base + int(round(-res.fun))
    sel = None
    if res.x is not None:
        sel = [int(allowed[i]) for i in np.flatnonzero(np.asarray(res.x) > 0.5)]
        if fix0:
            sel = [0] + sel
    return {"status": int(res.status), "message": str(res.message),
            "k": k, "obj": None if res.fun is None else float(-res.fun) + base,
            "mip_gap": getattr(res, "mip_gap", None),
            "selected": sel}


def main():
    d = int(sys.argv[1]); r = int(sys.argv[2])
    nH = int(sys.argv[3]); seed = int(sys.argv[4])
    tl = float(sys.argv[5]) if len(sys.argv) > 5 else 60.0
    B = all_box(d); m = d - r
    rng = np.random.default_rng(seed)
    seen = set(); out = []
    t0 = time.time()
    cnt = 0
    while cnt < nH and time.time() - t0 < 300:
        H = [[int(rng.integers(0, 7)) for _ in range(d)] for _ in range(r)]
        ok, data = valid_subspace(np.array(H), d, B)
        if not ok:
            continue
        R, pivs, free, D = data
        key = tuple(map(tuple, R.tolist()))
        if key in seen:
            continue
        seen.add(key); cnt += 1
        D_enc = np.unique(encode_rows(D, m))
        # quick greedy lower bound first
        res = mis_milp(D_enc, m, time_limit=tl)
        res.update({"d": d, "r": r, "H_index": cnt - 1,
                    "R": R.tolist(), "pivots": list(map(int, pivs)),
                    "free": list(map(int, free)), "D_size": int(len(D_enc))})
        out.append(res)
        print(f"H{cnt-1}: status={res['status']} k={res['k']} D={len(D_enc)} msg={res['message'][:60]}", flush=True)
        if res["selected"] is not None:
            np.save(f"candidates/milp_d{d}_r{r}_H{cnt-1}_sel.npy", np.array(res["selected"]))
    Path("candidates").mkdir(exist_ok=True)
    Path(f"candidates/milp_d{d}_r{r}_seed{seed}.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
