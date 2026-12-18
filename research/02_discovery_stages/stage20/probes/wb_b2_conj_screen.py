#!/usr/bin/env python3
"""Conjecture B2.3 random-graph screen: compare numerical minrk_R(G) and min SR of indep_zero 3-tensors.
Usage: wb_b2_conj_screen.py <n> <p> <seed0> <count>"""
import sys, json
import numpy as np
sys.path.insert(0, '/home/callard/shannon/research/02_discovery_stages/stage20/probes')
import wb_b2_minsr as S
import wb_b2_minrk as R

TH = 1e-5


def alpha(A):
    n = len(A); best = 0
    for mask in range(1 << n):
        vs = [i for i in range(n) if mask >> i & 1]
        if len(vs) <= best:
            continue
        if all(not A[a, b] for i, a in enumerate(vs) for b in vs[i + 1:]):
            best = len(vs)
    return best


def main():
    n, p, s0, cnt = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    for sd in range(s0, s0 + cnt):
        name = f"rand{n}_{p}_{sd}"
        A = S.graph(name)
        a = alpha(A)
        mr = None
        for r in range(a, n + 1):
            if R.run(name, r, restarts=8) < TH:
                mr = r; break
        sr = None
        for r in range(a, (mr or n) + 1):
            _, _, best = S.run(name, r, restarts=3, maxiter=3000)
            if min(v[0] for v in best.values()) < TH:
                sr = r; break
        flag = "COUNTEREXAMPLE?" if (sr is not None and mr is not None and sr < mr) else ""
        print(json.dumps({"graph": name, "alpha": a, "minrk_R": mr, "minSR_indep": sr, "flag": flag}), flush=True)


if __name__ == '__main__':
    main()
