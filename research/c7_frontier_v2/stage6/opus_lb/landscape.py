#!/usr/bin/env python3
"""Landscape: which (b, N, A, D, O) 5D realisations would beat Wave25 under the T2A tower?
(opus-lb-architect)  Realisation constraints: B+H,B+V,B+O<=367; N+A+D,N+A+H,N+D+V,N+O<=367."""
import math, sys, json
from weight_sensitivity import tower_rate
from theta_letters import theta_w
from bpz_tables import TARGET5

def feasible(w):
    S = [('B', 'O'), ('B', 'H'), ('B', 'V'), ('N', 'A', 'D'), ('N', 'A', 'H'), ('N', 'D', 'V'), ('N', 'O')]
    return all(sum(w[l] for l in s) <= 367 for s in S)

rows = []
for b in [8, 9, 10, 11, 12, 14, 16, 18, 21]:
    for O in (0, b):
        res_b = []
        for AD in (30, 40, 45, 50, 60, 70):
            # find minimal N (step 2) that beats target
            lo_ok = None
            for N in range(367 - AD, 250, -3):
                A = AD // 2 - 3; D = AD - A
                w = dict(B=367 - b, N=N, A=A, D=D, O=O, H=b, V=b)
                if not feasible(w):
                    continue
                r, dd = tower_rate(w, levels=5)
                if r > TARGET5:
                    lo_ok = (N, round(r, 4), N + AD)
                else:
                    break
            res_b.append((AD, lo_ok))
        print(f"b={b} O={O}: minimal N (and clean c=N+A+D) beating Wave25 per A+D: {res_b}", flush=True)
        rows.append(dict(b=b, O=O, res=res_b))
json.dump(rows, open('landscape.json', 'w'), indent=1)
