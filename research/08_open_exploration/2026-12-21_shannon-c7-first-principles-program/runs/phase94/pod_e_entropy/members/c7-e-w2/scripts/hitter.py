#!/usr/bin/env python3
"""p94-w2: parallel exact hitting scan over F7^r \\ {0}."""
from __future__ import annotations
import numpy as np


def scan_range(K, start, end, chunk=262144):
    """Exact bad count for c indices in [start, end) (base-7 indices of c).
    Also returns hit-count histogram (length n+1) and bad examples (<=5)."""
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    Kf = K.astype(np.float32)
    bad = 0
    hist = np.zeros(n + 1, dtype=np.int64)
    bad_ex = []
    for s in range(start, end, chunk):
        e = min(end, s + chunk)
        idx = np.arange(s, e, dtype=np.int64)
        Cf = np.empty((e - s, r), dtype=np.float32)
        for i in range(r):
            Cf[:, i] = ((idx // (7 ** i)) % 7).astype(np.float32)
        prod = Cf @ Kf
        pi = np.rint(prod).astype(np.int16) % 7
        hit = (pi == 3) | (pi == 4)
        nh = hit.sum(axis=1)
        hist += np.bincount(nh, minlength=n + 1)
        nb = int((nh == 0).sum())
        if nb:
            bad += nb
            if len(bad_ex) < 5:
                rows = idx[nh == 0][:5 - len(bad_ex)]
                for t in rows.tolist():
                    bad_ex.append([(t // 7 ** i) % 7 for i in range(r)])
    return bad, hist, bad_ex


def _worker(args):
    K, s, e = args
    return scan_range(K, s, e)


def parallel_hitting(K, nproc=8, total=None, chunk=262144):
    """Full exact scan of all nonzero c in F7^r. Returns dict."""
    import multiprocessing as mp
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    tot = 7 ** r
    # include index 0 (c=0) as non-hit; subtract it from bad afterwards
    bounds = np.linspace(0, tot, nproc + 1).astype(np.int64)
    tasks = [(K, int(bounds[i]), int(bounds[i + 1])) for i in range(nproc)]
    ctx = mp.get_context("spawn")
    with ctx.Pool(nproc) as pool:
        out = pool.map(_worker, tasks)
    bad = sum(o[0] for o in out)
    hist = sum(o[1] for o in out)
    ex = []
    for o in out:
        ex.extend(o[2])
    # c=0 is always counted bad; remove it
    bad -= 1
    hist[0] -= 1
    return {"bad": int(bad), "total": int(tot - 1),
            "hist": {int(i): int(hist[i]) for i in range(n + 1) if hist[i]},
            "bad_examples": ex[:10]}


if __name__ == "__main__":
    import sys, time
    sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
    import lib94 as M
    for name, K in (("n9", M.K9), ("n21", M.K21), ("n30", M.K30)):
        t0 = time.time()
        res = parallel_hitting(K, 8)
        print(name, "bad", res["bad"], "total", res["total"],
              "sec", round(time.time() - t0, 2), flush=True)
