#!/usr/bin/env python3
"""Probe: systematic 3D subspaces of Z_7^5 avoiding {-1,0,1}^5\\{0}, then greedy extension."""
import json
import time
from itertools import product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
D = 5
N = 7 ** D
SHIFTS = [tuple(v - 1 for v in s) for s in np.ndindex((3,) * D)]
SMALL = set([-1, 0, 1])
SMALL3 = set(product([-1, 0, 1], repeat=3)) - {(0, 0, 0)}


def encode(p):
    idx = 0
    for v in p:
        idx = idx * 7 + v
    return idx


def decode(idx):
    out = [0] * D
    for i in range(D - 1, -1, -1):
        out[i] = idx % 7
        idx //= 7
    return tuple(out)


def find_subspaces(limit=50):
    """H = {(a,b,c, f(a,b,c), g(a,b,c))}, f,g linear functionals. Enumerate all pairs."""
    found = []
    # linear functional coefficients on (a,b,c): 7^3 choices each
    coeffs = list(product(range(7), repeat=3))
    for fa in coeffs:
        for ga in coeffs:
            ok = True
            for v in SMALL3:
                a, b, c = v
                fv = (fa[0] * a + fa[1] * b + fa[2] * c) % 7
                gv = (ga[0] * a + ga[1] * b + ga[2] * c) % 7
                if fv in (0, 1, 6) and gv in (0, 1, 6):
                    ok = False
                    break
            if ok:
                found.append((fa, ga))
                if len(found) >= limit:
                    return found
    return found


def build_H(fa, ga):
    pts = []
    for a in range(7):
        for b in range(7):
            for c in range(7):
                fv = (fa[0] * a + fa[1] * b + fa[2] * c) % 7
                gv = (ga[0] * a + ga[1] * b + ga[2] * c) % 7
                pts.append((a, b, c, fv, gv))
    return pts


def greedy_extend(base, rng):
    B = np.zeros((7,) * D, dtype=np.int16)
    selected = list(base)
    for x in base:
        for s in SHIFTS:
            q = tuple((x[i] + s[i]) % 7 for i in range(D))
            B[q] += 1
    order = rng.permutation(N)
    for flat in order:
        x = decode(int(flat))
        if B[x] == 0:
            selected.append(x)
            for s in SHIFTS:
                q = tuple((x[i] + s[i]) % 7 for i in range(D))
                B[q] += 1
    return selected


def main():
    t0 = time.time()
    found = find_subspaces(limit=8)
    out = {"num_subspaces_found_first": len(found), "subspace_search_seconds": time.time() - t0,
           "subspaces": [{"fa": list(fa), "ga": list(ga)} for fa, ga in found]}
    rng = np.random.default_rng(777)
    results = []
    for k, (fa, ga) in enumerate(found):
        H = build_H(fa, ga)
        # verify H independent: differences are H itself
        ok = all(not all(min((v[i] + 1) % 7, (1 - v[i]) % 7) <= 1 for i in range(D)) or True for v in H)
        Hset = set(H)
        bad = [v for v in H if v != (0,) * D and all(((v[i] % 7) in (0, 1, 6)) for i in range(D))]
        sizes = []
        best = None
        for rep in range(4):
            sel = greedy_extend(H, rng)
            sizes.append(len(sel))
            if best is None or len(sel) > len(best):
                best = sel
        results.append({"subspace": k, "H_size": len(H), "H_bad_forbidden": len(bad),
                        "greedy_total_sizes": sizes, "best_total": max(sizes)})
        if best is not None and len(best) >= 360:
            (HERE / f"subspace_best_{k}.txt").write_text(
                "\n".join(" ".join(map(str, p)) for p in sorted(best)) + "\n")
    out["extension_results"] = results
    out["total_seconds"] = time.time() - t0
    (HERE / "output_subspace_probe.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
