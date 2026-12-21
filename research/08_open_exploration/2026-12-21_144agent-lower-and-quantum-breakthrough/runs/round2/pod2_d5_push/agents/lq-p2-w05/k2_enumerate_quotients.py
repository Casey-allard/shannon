#!/usr/bin/env python3
"""Enumerate all 2-dimensional subspaces H <= F7^5 with H cap B = {0},
and compute quotient support F = pi(B\\{0}) subset F7^3 for each.

B = {-1,0,1}^5 = {0,1,6}^5.  All 2-dim subspaces are enumerated once via
2x5 RREF (140,050 matrices).  Exact integer arithmetic.
"""
from __future__ import annotations

import itertools
import json
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent


def dot(a, b):
    return sum(x * y for x, y in zip(a, b)) % 7


def make_box():
    return [x for x in itertools.product((0, 1, 6), repeat=5) if any(x)]


BOX = make_box()
BAD = set(BOX)


def nullspace_basis_of_2x5(u, v, pivots):
    """Return 3 basis vectors of {y in F7^5 : u.y = v.y = 0}, where u,v RREF."""
    p1, p2 = pivots
    free = [c for c in range(5) if c != p1 and c != p2]
    out = []
    for fc in free:
        y = [0, 0, 0, 0, 0]
        y[fc] = 1
        y[p1] = (-u[fc]) % 7
        y[p2] = (-v[fc]) % 7
        out.append(tuple(y))
    return out


def main():
    t0 = time.time()
    total = 0
    valid = []
    fsize_hist = {}
    for p1 in range(5):
        for p2 in range(p1 + 1, 5):
            free1 = [c for c in range(p1 + 1, 5) if c != p2]
            free2 = [c for c in range(p2 + 1, 5)]
            nfree = len(free1) + len(free2)
            for vals in itertools.product(range(7), repeat=nfree):
                total += 1
                u = [0, 0, 0, 0, 0]
                u[p1] = 1
                for c, x in zip(free1, vals[:len(free1)]):
                    u[c] = x
                v = [0, 0, 0, 0, 0]
                v[p2] = 1
                for c, x in zip(free2, vals[len(free1):]):
                    v[c] = x
                ut = tuple(u)
                vt = tuple(v)
                # validity: no nonzero a*u + b*v in B
                ok = True
                for a in range(7):
                    for b in range(7):
                        if a == 0 and b == 0:
                            continue
                        w = tuple((a * ut[k] + b * vt[k]) % 7 for k in range(5))
                        if w in BAD:
                            ok = False
                            break
                    if not ok:
                        break
                if not ok:
                    continue
                A = nullspace_basis_of_2x5(ut, vt, (p1, p2))
                F = set()
                for bx in BOX:
                    q = (dot(A[0], bx), dot(A[1], bx), dot(A[2], bx))
                    F.add(q)
                F.discard((0, 0, 0))
                fs = len(F)
                fsize_hist[str(fs)] = fsize_hist.get(str(fs), 0) + 1
                valid.append({"pivots": [p1, p2], "u": ut, "v": vt,
                              "A": A, "F_size": fs})
                if len(valid) % 5000 == 0:
                    print("valid", len(valid), "total", total, "elapsed", round(time.time() - t0, 1), flush=True)
    assert total == 140050, total
    out = {
        "d": 5,
        "k": 2,
        "total_subspaces": total,
        "num_valid_H": len(valid),
        "F_size_histogram": dict(sorted(fsize_hist.items(), key=lambda kv: int(kv[0]))),
        "min_F_size": min(int(k) for k in fsize_hist),
        "max_F_size": max(int(k) for k in fsize_hist),
        "valid_H": [{"pivots": x["pivots"], "u": list(x["u"]), "v": list(x["v"]),
                     "A": [list(r) for r in x["A"]], "F_size": x["F_size"]} for x in valid],
        "elapsed_s": round(time.time() - t0, 2),
    }
    (HERE / "k2_quotients.json").write_text(json.dumps(out))
    print("done valid", len(valid), "F sizes", out["min_F_size"], out["max_F_size"],
          "hist", out["F_size_histogram"], "elapsed", out["elapsed_s"])


if __name__ == "__main__":
    main()
