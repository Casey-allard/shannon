#!/usr/bin/env python3
"""Structured d=5 lattice scans: banded Toeplitz 3I+S, circulant and
negacyclic (Bragg) bases with small integer coefficients, and dense random
3I+S matrices."""
from __future__ import annotations
import sys, time, json, random, itertools
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from fast_lattice2 import eval5  # noqa: E402


def run_and_record(cands, name, topn=25):
    """cands: iterable of (B, tag)."""
    best = []
    n = 0
    n_ok = 0
    t0 = time.time()
    for B, tag in cands:
        r = eval5(B)
        if r is None or r["t"] is None:
            continue
        n += 1
        if r["ok"] and 368 <= r["M"] <= 525:
            n_ok += 1
            print("FEASIBLE", name, r["M"], r["t"], B, flush=True)
        if r["M"] >= 360:
            best.append((r["rmin7"], r["M"], r["t"], r["ok"], tag, B))
            if len(best) > 400:
                best.sort(key=lambda x: -x[0])
                best = best[:200]
    best.sort(key=lambda x: -x[0])
    out = {"name": name, "n_eval": n, "n_ok_in_range": n_ok,
           "seconds": time.time() - t0,
           "top": [{"rmin7": a, "M": b, "t": c, "ok": d, "tag": e, "B": f}
                   for a, b, c, d, e, f in best[:topn]]}
    for x in out["top"][:10]:
        print(name, round(x["rmin7"], 4), x["M"], x["t"], x["tag"], flush=True)
    (HERE / f"scan_{name}.json").write_text(json.dumps(out, indent=1) + "\n")
    return out


def toeplitz_cands(diag=3, vals=(-1, 0, 1)):
    d = 5
    slots = [(k, 0) for k in range(1, d)] + [(0, k) for k in range(1, d)]
    for coeffs in itertools.product(vals, repeat=len(slots)):
        B = [[diag if i == j else 0 for j in range(d)] for i in range(d)]
        for (dk, off), v in zip(slots, coeffs):
            # sub-diagonal offset dk: entries B[i+dk][i]; sup: B[i][i+dk]
            if dk > 0:
                for i in range(d - dk):
                    B[i + dk][i] = v
            else:
                for i in range(d - off):
                    B[i][i + off] = v
        yield B, (diag, vals)


def circulant_cands(vals=(-2, -1, 0, 1, 2), diag=3):
    d = 5
    for coeffs in itertools.product(vals, repeat=d - 1):
        row = [diag] + list(coeffs)
        B = [[row[(j - i) % d] for j in range(d)] for i in range(d)]
        yield B, ("circ", diag, vals)


def negacyclic_cands(vals=(-2, -1, 0, 1, 2), diag=3):
    d = 5
    # S e_i = e_{i+1} for i<d-1, S e_{d-1} = -e_0  (S^5 = -I)
    S = [[0] * d for _ in range(d)]
    for i in range(d - 1):
        S[i + 1][i] = 1
    S[0][d - 1] = -1
    I = [[1 if i == j else 0 for j in range(d)] for i in range(d)]
    Spow = [I]
    for k in range(1, d):
        P = Spow[-1]
        Spow.append([[sum(P[i][t] * S[t][j] for t in range(d)) for j in range(d)] for i in range(d)])
    for coeffs in itertools.product(vals, repeat=d - 1):
        a = [diag] + list(coeffs)
        B = [[sum(a[k] * Spow[k][i][j] for k in range(d)) for j in range(d)] for i in range(d)]
        yield B, ("nega", diag, vals)


def random_3IS(n, seed, entries=(-1, 0, 1), diag=3):
    rng = random.Random(seed)
    for _ in range(n):
        B = [[diag if i == j else rng.choice(entries) for j in range(5)] for i in range(5)]
        yield B, ("3IS", diag, entries)


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "toeplitz":
        run_and_record(toeplitz_cands(3, (-1, 0, 1)), "toeplitz3_111")
    elif what == "circ":
        run_and_record(circulant_cands((-2, -1, 0, 1, 2), 3), "circ3_222")
        run_and_record(negacyclic_cands((-2, -1, 0, 1, 2), 3), "nega3_222")
    elif what == "rand3IS":
        n = int(sys.argv[2])
        run_and_record(random_3IS(n, 2026122101, (-1, 0, 1), 3), "rand3IS_50k")
    elif what == "randgen":
        n = int(sys.argv[2]); rng = random.Random(2026122102)
        def gen():
            for _ in range(n):
                B = [[rng.choice([-2, -1, 0, 1, 2]) for _ in range(5)] for _ in range(5)]
                yield B, ("gen22",)
        run_and_record(gen(), "randgen22")
