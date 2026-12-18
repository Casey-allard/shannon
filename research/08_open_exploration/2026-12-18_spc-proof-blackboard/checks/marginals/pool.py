#!/usr/bin/env python3
"""Pool of strict local KKT minimisers at n = 3 (supports saved), for the marginal-statistics study.

Usage: pool.py out.json[.gz] s [seed]
Sources: (1) FISTA multistart from Dirichlet / random-support / kicked-p* starts (same protocol as
../../../2026-12-18_subproduct-c1-conjecture/checks/spc_test_s.py), active-set KKT refinement, keep lambda_min(K_T) > 1e-9;
(2) named points S62 (Wave 6 witness), S65, p* (S87), B (S85), BLK = p1 (x) p2 and its coordinate permutations;
(3) end supports of the constrained / free descents recorded in spc2_out.json (s = 0.6) or spc615_out.json (s = 0.615).
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mlib import S62, S65, S85B, S87, W3_of, kkt, lam_min, c1_only, m1_of, m2_branch, save_json  # noqa: E402

OUT = Path(sys.argv[1])
s = float(sys.argv[2])
seed = int(sys.argv[3]) if len(sys.argv) > 3 else 353
rng = np.random.default_rng(seed)
W = W3_of(s)
M1, p1 = m1_of(s)
M2, p2 = m2_branch(s)
T = M1 * M2


def proj(V):
    U = -np.sort(-V, axis=1)
    css = np.cumsum(U, axis=1) - 1
    k = np.arange(1, V.shape[1] + 1)
    rho = V.shape[1] - 1 - np.argmax((U - css / k > 0)[:, ::-1], axis=1)
    th = css[np.arange(V.shape[0]), rho] / (rho + 1)
    return np.maximum(V - th[:, None], 0)


def fista(P, iters):
    L = 2 * (1 + 2 * s) ** 3
    x, y, t = P.copy(), P.copy(), np.ones(len(P))
    fx = ((x @ W) * x).sum(axis=1)
    for _ in range(iters):
        xn = proj(y - (2 / L) * (y @ W))
        fn = ((xn @ W) * xn).sum(axis=1)
        tn = (1 + np.sqrt(1 + 4 * t * t)) / 2
        bad = fn > fx
        y = np.where(bad[:, None], xn, xn + ((t - 1) / tn)[:, None] * (xn - x))
        t = np.where(bad, 1.0, tn)
        x, fx = xn, fn
    return x


t0 = time.time()
pool = {}


def add(S, tag):
    r = kkt(W, S)
    if r is None:
        return None
    full, m, sup, _ = r
    if sup in pool:
        pool[sup]['tags'].append(tag)
        return sup
    lm = lam_min(full, W)
    if lm <= 1e-9:
        return None
    pool[sup] = {'m': float(m), 'C1': float(c1_only(full, W)), 'lam_min': lm, 'tags': [tag]}
    return sup


for name, S in (('S62', S62), ('S65', S65), ('pstar', S87), ('B', S85B)):
    add(S, name)
blk = np.kron(p1, p2).reshape(7, 7, 7)
for perm, nm in (((0, 1, 2), 'BLK_1|23'), ((1, 0, 2), 'BLK_2|13'), ((1, 2, 0), 'BLK_3|12')):
    add(np.flatnonzero(np.transpose(blk, perm).ravel() > 0), nm)
prev = {0.6: 'spc2_out.json', 0.615: 'spc615_out.json'}.get(round(s, 4))
if prev:
    d = json.loads((Path(__file__).resolve().parents[3] / '2026-12-18_subproduct-c1-conjecture/checks' / prev).read_text())
    for mode in ('free', 'sub'):
        for j, e in enumerate(d[mode]):
            add(e['end_support'], '%s_end_%d' % (mode, j))
starts = [rng.dirichlet(np.ones(343), 1024), rng.dirichlet(np.full(343, 0.3), 1024)]
R = np.zeros((1024, 343))
for b in range(1024):
    R[b, rng.choice(343, rng.integers(40, 141), replace=False)] = 1
starts.append(R / R.sum(axis=1, keepdims=True))
pstar = kkt(W, S87)[0]
K = pstar[None, :] * np.exp(rng.uniform(0.3, 2.5, (2048, 1)) * rng.standard_normal((2048, 343))) \
    + rng.uniform(0, 3e-3, (2048, 1)) * (rng.random((2048, 343)) < 0.06)
starts.append(K / K.sum(axis=1, keepdims=True))
P = fista(np.vstack(starts), 4000)
for p in P:
    add(np.flatnonzero(p > 1e-9), 'fista')
log = {'s': s, 'seed': seed, 'm1': M1, 'm2_branch': M2, 'T': T, 'n_points': len(pool),
       'n_below_T': int(sum(v['m'] <= T for v in pool.values())), 'seconds': round(time.time() - t0),
       'points': [{'support': list(k), **v} for k, v in sorted(pool.items(), key=lambda kv: kv[1]['m'])]}
save_json(OUT, log)
print('s=%.4f pool %d strict local minimisers, %d with m <= T=%.10f, min C1 %.5f, %ds'
      % (s, len(pool), log['n_below_T'], T, min(v['C1'] for v in pool.values()), log['seconds']), flush=True)
