#!/usr/bin/env python3
"""Fine continuation in s (arbitrary grid) of n = 3 strict local minimisers, with the line recomputed at every s:
m_1(s) by exact enumeration (float), m_2(s) by active-set KKT continuation of the n = 2 global support recorded in line.json
at the nearest grid point (that support is the multistart global optimum on line.json's grid).
Usage: fine_track.py seeds.json line.json out.json s_lo s_hi step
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
lo, hi, step = float(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6])
grid = np.round(np.arange(lo, hi + step / 2, step), 8)
ADJ = hlib.adjn(3)
gk = sorted(float(k) for k in line)


def T_at(s):
    m1, _ = hlib.m1_exact_float(s)
    k = min(gk, key=lambda g: abs(g - s))
    r = hlib.kkt(hlib.wn(s, 2), line[str(k)]['m2_support'])
    return m1 * r[1], m1, r[1]


TL = {float(s): T_at(s) for s in grid}
t0 = time.time()
out = []
for sd in seeds:
    s0 = sd['s0']
    i0 = int(np.argmin(np.abs(grid - s0)))
    res = {}
    for direction in (-1, +1):
        S = tuple(sd['support'])
        i = i0
        while 0 <= i < len(grid):
            s = float(grid[i])
            W = hlib.wn(s, 3)
            r = hlib.kkt(W, S)
            if r is None:
                break
            p, m, S, _ = r
            lm = hlib.lam_min(W, p)
            T = TL[s][0]
            res[s] = {'s': s, 'support': len(S), 'm': m, 'T': T, 'm_minus_T': m - T, 'C1': hlib.c1(W, ADJ, p), 'lambda_min': lm,
                      'below': bool(m <= T)}
            if lm <= 1e-9:
                break
            i += direction
    rows = [res[k] for k in sorted(res)]
    bel = [r for r in rows if r['below'] and r['lambda_min'] > 1e-9]
    out.append({'label': sd['label'], 'rows': rows, 'min_C1_below': min((r['C1'] for r in bel), default=None)})
    if rows:
        b = min(bel, key=lambda r: r['C1']) if bel else None
        print('%-14s s in [%.5f, %.5f]  below-line min C1 %s at s=%s (lam %.1e, m-T %.1e); last row s=%.5f C1=%+.5f lam=%.1e' % (
            sd['label'], rows[0]['s'], rows[-1]['s'], ('%+.5f' % b['C1']) if b else '-', b['s'] if b else '-',
            b['lambda_min'] if b else np.nan, b['m_minus_T'] if b else np.nan, rows[-1]['s'], rows[-1]['C1'], rows[-1]['lambda_min']),
            flush=True)
OUT.write_text(json.dumps(out, indent=1) + '\n')
print('done %.0fs' % (time.time() - t0))
