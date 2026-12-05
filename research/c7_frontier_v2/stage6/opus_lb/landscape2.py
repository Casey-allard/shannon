#!/usr/bin/env python3
"""Refined landscape with imbalance (c = N+A+D < 367) and adaptive MILP towers (opus-lb-architect)."""
import math, sys, json, itertools
from weight_sensitivity import tower_rate
from bpz_tables import TableMILP, apply_table, verify_table, normalize, LET, TARGET5
from bpz_greedy import greedy_fn_factory
from letter_codes import solve_q

M2 = TableMILP(2)
G2 = greedy_fn_factory(M2, rounds=3)

def greedy_tower(w0, levels=5):
    w = dict(w0); d5 = 1; best = (0, 0)
    for k in range(levels + 1):
        m = max(w.values()); u = {l: w[l] / m for l in LET}
        for q in (1, 2):
            val, code, ub, st, secs = solve_q(q, u, time_limit=60)
            ex = sum(math.prod(w[c] for c in s) for s in code)
            r = math.exp(math.log(ex) / (d5 * q))
            if r > best[0]:
                best = (r, d5 * q)
        if k == levels: break
        T = G2(k, w)
        w = apply_table(T, w); d5 *= 2
    return best

if __name__ == '__main__':
    out = []
    for b in [9, 10, 11, 12, 14, 16, 18, 21]:
        line = []
        for c in [367, 366, 365, 364, 362, 360, 358]:
            bestAD = None
            for AD in [10, 20, 30, 40, 50, 60]:
                N = c - AD
                A = AD // 2; D = AD - A
                w = dict(B=367 - b, N=N, A=A, D=D, O=0, H=b, V=b)
                r1, _ = tower_rate(w, levels=5)
                r2, _ = greedy_tower(w, levels=5)
                r = max(r1, r2)
                if r > TARGET5 and (bestAD is None or AD > bestAD[0]):
                    bestAD = (AD, round(r1, 4), round(r2, 4))
            line.append((c, bestAD))
        print(f"b={b}: (c, max A+D that still beats, T2A rate, greedy rate) = {line}", flush=True)
        out.append(dict(b=b, line=line))
    json.dump(out, open('landscape2.json', 'w'), indent=1)
