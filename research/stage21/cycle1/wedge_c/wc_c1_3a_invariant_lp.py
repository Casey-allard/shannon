#!/usr/bin/env python3
"""Stage 21 C1 Wedge C, Strike 3A: exact minimum dimension of TRANSLATION-INVARIANT strict vector
colourings of Cayley graphs Cay(Z_7^d, E) for small d, by exhaustive support enumeration + LP.

Invariant colouring <-> f(z) = sum_{s in S} c_s cos(2 pi s.z / 7), c_s > 0, S = -S,
with f(z) < 0 for z in E (connection set).  Real dimension = |S| (characters; 0 counts 1).
Feasibility for a fixed support S is an LP: f(z) <= -1 on E, c >= 0 (scale-free).
Infeasibility is certified by a Farkas vector lambda >= 0 on E with sum_z lambda_z cos(2pi s.z/7) >= 0
for all s in S (we record the LP status; Farkas vectors are re-derived exactly in audit if needed).

Supports enumerated up to the action of GL-type symmetries is NOT used (brute force over all
symmetric supports of the given dimension), so the result is exact for invariant colourings.
Usage: wc_c1_3a_invariant_lp.py GRAPH maxdim     GRAPH in {C7c2, C7c1, C5_2, C7_2}
"""
import itertools, sys, json, os
import numpy as np
from scipy.optimize import linprog


def setup(g):
    if g == "C7c1":
        N, D, base = 7, 1, [0, 2, 3, 4, 5]
    elif g == "C7c2":
        N, D, base = 7, 2, [0, 2, 3, 4, 5]
    elif g == "C7_2":
        N, D, base = 7, 2, [0, 1, 6]
    elif g == "C5_2":
        N, D, base = 5, 2, [0, 1, 4]
    elif g == "C7_3":
        N, D, base = 7, 3, [0, 1, 6]
    else:
        raise SystemExit("unknown")
    E = [z for z in itertools.product(base, repeat=D) if any(z)]
    return N, D, E


def main():
    g = sys.argv[1]
    maxdim = int(sys.argv[2])
    N, D, E = setup(g)
    chars = list(itertools.product(range(N), repeat=D))
    zero = tuple([0] * D)
    pairs = []
    seen = set()
    for s in chars:
        if s == zero or s in seen:
            continue
        ms = tuple((-x) % N for x in s)
        seen.add(s); seen.add(ms)
        pairs.append(s)
    Ez = np.array(E)
    # column for pair s: 2cos(2pi s.z/N) (covers s and -s with equal weight, WLOG by symmetrising z->-z)
    col = {s: 2 * np.cos(2 * np.pi * (Ez @ np.array(s)) / N) for s in pairs}
    col0 = np.ones(len(E))
    found = None
    tested = 0
    for dim in range(1, maxdim + 1):
        for use0 in (0, 1):
            npair = (dim - use0)
            if npair % 2:
                continue
            npair //= 2
            for S in itertools.combinations(pairs, npair):
                cols = [col[s] for s in S] + ([col0] if use0 else [])
                if not cols:
                    continue
                A = np.array(cols).T  # |E| x m ; need A c <= -1, c >= 0
                tested += 1
                res = linprog(np.zeros(A.shape[1]), A_ub=A, b_ub=-np.ones(len(E)), bounds=[(0, None)] * A.shape[1], method="highs")
                if res.status == 0:
                    found = (dim, S, use0, res.x.tolist())
                    break
            if found:
                break
        print(f"{g}: dim {dim}: tested {tested} supports, feasible={'YES' if found else 'no'}", flush=True)
        if found:
            break
    out = {"graph": g, "maxdim": maxdim, "min_invariant_dim": found[0] if found else None,
           "support_pairs": [list(s) for s in found[1]] if found else None, "uses_zero": found[2] if found else None,
           "weights": found[3] if found else None, "supports_tested": tested}
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), f"wc_c1_3a_invariant_{g}.json"), "w"), indent=1)
    print(out["min_invariant_dim"])


if __name__ == "__main__":
    main()
