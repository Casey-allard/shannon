#!/usr/bin/env python3
"""Step 05: C5 analogue gate for the Q-Psi type LP (Gate G1 instance).

q=5: 3 distance/frequency classes;  lam_0=1, lam_i(0)=2, lam_i(j)=2cos(2pi i j/5).
Check: validation, T=0 value = sqrt(5)^d, and whether OA-strength constraints over-kill C5.
"""
import numpy as np, math, json, os
from scipy.optimize import linprog
from qpsi_lib import build_K, edge_mask, types

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'results')
SQRT5 = math.sqrt(5.0)

def validate_q5(d):
    kd = build_K(d, q=5, exact=False)
    ty = kd['types']; K = kd['K']; N = kd['N']
    n = len(ty); i0 = ty.index((d, 0, 0)); em = edge_mask(ty, 5)
    sm = K.sum(axis=0); tgt = np.zeros(n); tgt[i0] = 5.0 ** d
    sym = np.max(np.abs(K * N[None, :] - (K * N[None, :]).T))
    return dict(v1=float(np.max(np.abs(sm - tgt))), sym=float(sym),
                v3=float(np.max(np.abs(K[i0] - 1))), v4=float(np.max(np.abs(K[:, i0] - N))))

def brute_q5(d):
    import itertools
    ty = types(d, 3)
    groups = {t: [] for t in ty}
    for w in itertools.product(range(5), repeat=d):
        cnt = [0, 0, 0]
        for v in w: cnt[min(v, 5 - v)] += 1
        groups[tuple(cnt)].append(w)
    Kb = np.zeros((len(ty), len(ty)))
    for mi, m in enumerate(ty):
        for ti, t in enumerate(ty):
            x = [1] * t[1] + [2] * t[2] + [0] * t[0]
            Kb[mi, ti] = sum(math.cos(2 * math.pi * sum(a * b for a, b in zip(w, x)) / 5) for w in groups[m])
    return Kb

def solve(d, T):
    kd = build_K(d, q=5, exact=False)
    ty = kd['types']; K = kd['K']; N = kd['N']
    n = len(ty); i0 = ty.index((d, 0, 0)); em = edge_mask(ty, 5)
    phi = K / N[:, None]
    wt = np.array([sum(t[1:]) for t in ty])
    Drows = np.array([m for m in range(n) if m != i0], dtype=int)
    Orows = np.array([m for m in range(n) if m != i0 and wt[m] <= T], dtype=int)
    A_ub = -phi[Drows]; b_ub = np.zeros(len(Drows))
    E = np.vstack([np.eye(n)[i0][None, :], phi[Orows]]) if len(Orows) else np.eye(n)[i0][None, :]
    b_eq = np.zeros(len(E)); b_eq[0] = 1.0
    bounds = [(0, 0) if em[i] else (0, None) for i in range(n)]
    res = linprog(-np.ones(n), A_ub=A_ub, b_ub=b_ub, A_eq=E, b_eq=b_eq, bounds=bounds, method='highs')
    return res, phi, em, i0, ty

def main():
    out = {'meta': {'q': 5, 'theta': SQRT5}, 'validation': {}, 'grid': [], 'tmax': {}}
    for d in range(1, 13):
        v = validate_q5(d)
        if d <= 2:
            Kb = brute_q5(d); kd = build_K(d, q=5, exact=False)
            v['brute'] = float(np.max(np.abs(Kb - kd['K'])))
        out['validation'][str(d)] = v
        print('d', d, v, flush=True)
        best = None
        for T in range(0, d + 1):
            res, phi, em, i0, ty = solve(d, T)
            rec = {'d': d, 'T': T, 'status': int(res.status)}
            if res.status == 0:
                val = float(-res.fun); rec['val'] = val; rec['ratio'] = val / SQRT5 ** d
                rec['drop'] = -(math.log(val) - 0.5 * d * math.log(5.0)) / d
                best = T
            out['grid'].append(rec)
            print('  T', T, 'status', res.status, 'ratio', rec.get('ratio'), flush=True)
            if res.status == 2:
                break
            if res.status == 4:
                break
        out['tmax'][str(d)] = best
        json.dump(out, open(os.path.join(OUT, '05_c5_gate.json'), 'w'))
    print('tmax', out['tmax'])
    opt = [r for r in out['grid'] if r['status'] == 0]
    print('optimal', len(opt), 'min ratio', min(r['ratio'] for r in opt), 'max |ratio-1|', max(abs(r['ratio'] - 1) for r in opt))

if __name__ == '__main__':
    main()
