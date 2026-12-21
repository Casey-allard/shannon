#!/usr/bin/env python3
"""Exhaustive search over superlattices L >= Z^d of index M via row-HNF
representatives B (upper triangular, positive diag, 0 <= h_ij < h_jj for i<j),
i.e. over all sublattices B^T Z^d <= Z^d of index M.  The packing condition
depends only on the row lattice of B.
"""
from __future__ import annotations
import sys, time, json
from pathlib import Path
from itertools import product

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from lattice_torus import eval_B, det_int  # noqa: E402


def factorizations(n, k):
    """All tuples of k positive integers with product n, ordered."""
    if k == 1:
        yield (n,)
        return
    for a in range(1, n + 1):
        if n % a == 0:
            for rest in factorizations(n // a, k - 1):
                yield (a,) + rest


def hnf_count(n, k):
    """Number of upper-triangular HNF matrices in dimension k, index n."""
    tot = 0
    for diag in factorizations(n, k):
        c = 1
        for j in range(k):  # column j, entries above diag h_ij in [0, d_j)
            c *= diag[j] ** j
        tot += c
    return tot


def iter_hnf(n, k):
    """Yield upper triangular k x k integer matrices, index n."""
    for diag in factorizations(n, k):
        # columns j=0..k-1: upper entries h[i][j], i<j, values 0..diag[j]-1
        positions = [(i, j) for j in range(k) for i in range(j)]
        ranges = [range(diag[j]) for (i, j) in positions]
        for vals in product(*ranges):
            H = [[0] * k for _ in range(k)]
            for j in range(k):
                H[j][j] = diag[j]
            for (i, j), v in zip(positions, vals):
                H[i][j] = v
            yield H


def search_dim(d, M_list, stop_on_ok=False, verbose=False):
    out = {}
    t0 = time.time()
    for M in M_list:
        cnt = hnf_count(M, d)
        best = None
        ok_B = None
        nok = 0
        for H in iter_hnf(M, d):
            r = eval_B(H)
            if r is None:
                continue
            t = r["t"] if r["t"] is not None else 0
            key = (t, H)
            if best is None or t > best[0]:
                best = (t, H)
            if M == 1 or 7 * t >= 2 * M:
                ok_B = H
                nok += 1
                if stop_on_ok:
                    break
        out[M] = {"hnf_count": cnt, "ok": ok_B is not None, "n_ok": nok,
                  "best_t": best[0] if best else None,
                  "best_rmin": (7.0 * best[0] / M) if best else None,
                  "best_B": best[1] if best else None,
                  "ok_B": ok_B}
        if verbose:
            print(f"d={d} M={M} count={cnt} ok={ok_B is not None} nok={nok} "
                  f"best_rmin={out[M]['best_rmin']}", flush=True)
    return out, time.time() - t0


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "d2":
        out, dt = search_dim(2, list(range(1, 19)), verbose=True)
    elif mode == "d3":
        out, dt = search_dim(3, list(range(1, 44)), verbose=True)
    elif mode == "d4":
        lo, hi = int(sys.argv[2]), int(sys.argv[3])
        out, dt = search_dim(4, list(range(lo, hi + 1)), verbose=True)
    else:
        raise SystemExit("mode?")
    print("seconds", dt)
    p = HERE / f"hnf_{mode}_result.json"
    p.write_text(json.dumps({str(k): v for k, v in out.items()}, indent=1) + "\n")
    print("wrote", p)
