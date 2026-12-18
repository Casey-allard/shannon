#!/usr/bin/env python3
"""Continuation in s of strict local KKT minimisers at n = 3 (active-set re-solve from the previous support).

Input: a JSON list of seeds {"label", "s0", "support"}; the line T(s) from line.json (same grid, step 0.0025).
Each seed is followed up and down in s with step 0.0025 while it stays a strict local minimiser (lambda_min(K_T) > 1e-9).
At every grid point the row records support size, m, T(s), m - T, C1, lambda_min, and whether the point is below the line.
Usage: track.py seeds.json line.json out.json [lo hi]
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hlib  # noqa: E402

seeds = json.loads(Path(sys.argv[1]).read_text())
line = json.loads(Path(sys.argv[2]).read_text())
OUT = Path(sys.argv[3])
LO = float(sys.argv[4]) if len(sys.argv) > 4 else 0.555
HI = float(sys.argv[5]) if len(sys.argv) > 5 else 0.75
ADJ = hlib.adjn(3)
grid = sorted(float(k) for k in line)
WC = {}


def W_at(s):
    k = round(s, 6)
    if k not in WC:
        WC[k] = hlib.wn(k, 3)
    return WC[k]


def T_at(s):
    return float(np.interp(s, grid, [line[str(g)]['T'] if str(g) in line else line['%s' % g]['T'] for g in grid]))


def snap(s0):
    """nearest grid point to s0"""
    return min(grid, key=lambda g: abs(g - s0))


def follow(S0, s0, direction):
    rows = []
    i = grid.index(snap(s0))
    S = tuple(S0)
    while 0 <= i < len(grid) and LO - 1e-12 <= grid[i] <= HI + 1e-12:
        s = grid[i]
        W = W_at(s)
        r = hlib.kkt(W, S)
        if r is None:
            break
        p, m, S, _ = r
        lm = hlib.lam_min(W, p)
        T = T_at(s)
        rows.append({'s': s, 'support': len(S), 'm': m, 'T': T, 'm_minus_T': m - T, 'C1': hlib.c1(W, ADJ, p),
                     'lambda_min': lm, 'below': bool(m <= T), 'S': list(S)})
        if lm <= 1e-9:
            break
        i += direction
    return rows


t0 = time.time()
out = []
for sd in seeds:
    down = follow(sd['support'], sd['s0'], -1)
    up = follow(sd['support'], sd['s0'], +1)
    rows = down[::-1] + up[1:]
    bel = [r for r in rows if r['below'] and r['lambda_min'] > 1e-9]
    neg_bel = [r for r in bel if r['C1'] <= 0]
    rec = {'label': sd['label'], 's0': sd['s0'], 'rows': rows,
           's_range': [rows[0]['s'], rows[-1]['s']] if rows else None,
           'min_C1_below': min((r['C1'] for r in bel), default=None),
           'first_below_C1_le_0': neg_bel[0]['s'] if neg_bel else None}
    out.append(rec)
    if rows:
        print('%-28s s in [%.4f,%.4f] |S| %d..%d  C1 %+.5f..%+.5f  m-T %+.2e..%+.2e  below-line min C1 %s  first below C1<=0 at %s  (%.0fs)' % (
            sd['label'], rows[0]['s'], rows[-1]['s'], min(r['support'] for r in rows), max(r['support'] for r in rows),
            min(r['C1'] for r in rows), max(r['C1'] for r in rows), min(r['m_minus_T'] for r in rows),
            max(r['m_minus_T'] for r in rows), ('%+.5f' % rec['min_C1_below']) if rec['min_C1_below'] is not None else '-',
            rec['first_below_C1_le_0'], time.time() - t0), flush=True)
OUT.write_text(json.dumps(out, indent=1) + '\n')
