#!/usr/bin/env python3
"""Phase 94 w1: exact Decimal validation of the NEW lower n30 candidate.

Uses the exact B-first factorization:
  Rphi = Rphi9 + p0 Rphi21(0) + p+ Rphi21(+t*) + p- Rphi21(-t*)
       = Rphi9 + p0 Rphi21(0) + (p+ + p-) Rphi21(+t*)   (negation symmetry)
with p_c = sum_{y in D9, y5=c} u^{wt(y)}/Z9.
Decimal stats of the three n21 cosets (0,+t*,-t*) and of D9 are combined
with working precision `prec`; the negation coset is computed independently
to confirm exact equality with +t*.
"""
from __future__ import annotations
import json, sys, time
from decimal import Decimal, getcontext
from pathlib import Path
import multiprocessing as mp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n30_lib as L

OUT = HERE.parent / 'outputs'
WORK = HERE.parent / 'work'
PREC = 215
TSTAR_CODE = 100989
TNEG_CODE = 17003


def coset_worker(args):
    name, code, prec = args
    t0 = time.time()
    getcontext().prec = prec + 20
    E = L.N21CosetEngine()
    if code == 0:
        X, w = L.build_D21_direct()
    else:
        tv = np.array(L.decode_mod7(code, 7), dtype=np.int64)
        X, w = E.coset(tv)
    r = L.decimal_stats_D(X, w, n=21, prec=prec)
    out = dict(name=name, code=int(code), size=int(len(X)),
               prec=prec, seconds=round(time.time() - t0, 2),
               R_phi=str(r['R_phi']), R2=str(r['R2']),
               R_J=str(r['R_J']), R_full=str(r['R_full']),
               Ea=str(r['Ea']), target=str(r['target']), Z=str(r['Z']),
               C_full=str(r['C_full']),
               EC_levels=[str(x) for x in r['EC_levels']])
    import json
    with open(OUT / ('05_comp_%s.json' % name), 'w') as f:
        json.dump(out, f, indent=1)
    return out


def main():
    t0 = time.time()
    tasks = [("zero", 0, PREC), ("plus", TSTAR_CODE, PREC), ("minus", TNEG_CODE, PREC)]
    with mp.get_context('fork').Pool(3) as pool:
        res = pool.map(coset_worker, tasks)
    comp = {r['name']: r for r in res}
    print("component seconds", {k: v['seconds'] for k, v in comp.items()}, flush=True)

    getcontext().prec = PREC + 20
    D9, wt9 = L.build_D9_direct()
    r9 = L.decimal_stats_D(D9, wt9, n=9, prec=PREC)
    u1, ln1u, pi = L.dec_consts(PREC)
    W9 = [u1 ** int(w) for w in wt9.tolist()]
    Z9 = sum(W9, Decimal(0))
    ys5 = D9[:, 5].astype(int)
    p = {'0': Decimal(0), 'plus': Decimal(0), 'minus': Decimal(0)}
    q = {'0': Decimal(0), 'plus': Decimal(0), 'minus': Decimal(0)}
    for w, c in zip(W9, ys5.tolist()):
        key = '0' if c == 0 else ('plus' if c == 1 else 'minus')
        p[key] += w / Z9
        q[key] += (w / Z9) ** 2
    print("group weights p", {k: str(v)[:30] for k, v in p.items()}, flush=True)

    def D(x):
        return Decimal(x)
    comps = {k: {f: D(v[f]) for f in ('R_phi', 'R2', 'R_J', 'R_full', 'Ea', 'target', 'Z', 'C_full')} |
                 {'EC_levels': [D(x) for x in v['EC_levels']], 'size': v['size']}
             for k, v in comp.items()}
    comps['n9'] = {f: r9[f] for f in ('R_phi', 'R2', 'R_J', 'R_full', 'Ea', 'target', 'Z', 'C_full')}
    comps['n9']['EC_levels'] = r9['EC_levels']
    comps['n9']['size'] = len(D9)

    # compare plus/minus exact equality (negation symmetry; tiny working-precision tails allowed)
    pm_diff = {f: abs(comps['plus'][f] - comps['minus'][f]) for f in ('R_phi', 'R2', 'R_J', 'R_full', 'Ea')}
    eq_pm = all(v < Decimal(10) ** (-(PREC - 20)) for v in pm_diff.values())
    print("plus==minus within working-precision tolerance:", eq_pm,
          {k: str(v) for k, v in pm_diff.items()}, flush=True)

    w = {'0': p['0'], 'plus': p['plus'], 'minus': p['minus']}
    cmap = {'0': 'zero', 'plus': 'plus', 'minus': 'minus'}
    wc = {cmap[k]: w[k] for k in w}
    Ea = comps['n9']['Ea'] + sum(wc[k] * comps[k]['Ea'] for k in wc)
    target = Ea * ln1u
    Rphi = comps['n9']['R_phi'] + sum(wc[k] * comps[k]['R_phi'] for k in wc)
    R2 = comps['n9']['R2'] + sum(wc[k] * comps[k]['R2'] for k in wc)
    # R_J: prefix 9 levels from n9, suffix averages of EC levels
    RJ = -sum(x.ln() for x in comps['n9']['EC_levels'])
    for lev in range(21):
        ec = sum(wc[k] * comps[k]['EC_levels'][lev] for k in wc)
        RJ -= ec.ln()
    RJ -= target
    Cfull = sum(q[{'zero': '0', 'plus': 'plus', 'minus': 'minus'}[k]] * comps[k]['C_full'] for k in wc)
    Rfull = -Cfull.ln() - target

    out = dict(prec=PREC,
               component_seconds={k: v['seconds'] for k, v in comp.items()},
               component_sizes={k: v['size'] for k, v in comp.items()},
               group_p={k: str(v) for k, v in p.items()},
               group_q={k: str(v) for k, v in q.items()},
               plus_equals_minus_exact=bool(eq_pm),
               n9={f: str(comps['n9'][f]) for f in ('R_phi', 'R2', 'R_J', 'R_full', 'Ea', 'target', 'Z', 'C_full')},
               components={k: {f: v[f] for f in ('R_phi', 'R2', 'R_J', 'R_full', 'Ea', 'target', 'Z', 'C_full')}
                           for k, v in comp.items() if k != 'n9'},
               new_best=dict(R_phi=str(Rphi), R2=str(R2), R_J=str(RJ), R_full=str(Rfull),
                             Ea=str(Ea), target=str(target), C_full=str(Cfull)),
               elapsed=round(time.time() - t0, 2))
    with open(OUT / '05_decimal_new_best.json', 'w') as f:
        json.dump(out, f, indent=1)
    # also compact text for easy reading
    with open(OUT / '05_decimal_new_best.txt', 'w') as f:
        f.write('R_phi = ' + str(Rphi) + '\n')
        f.write('R2 = ' + str(R2) + '\n')
        f.write('R_J = ' + str(RJ) + '\n')
        f.write('R_full = ' + str(Rfull) + '\n')
        f.write('Ea = ' + str(Ea) + '\n')
        f.write('target = ' + str(target) + '\n')
    print('NEW BEST R_phi =', str(Rphi), flush=True)
    print('NEW BEST R2    =', str(R2), flush=True)
    print('NEW BEST R_J   =', str(RJ), flush=True)
    print('NEW BEST R_full=', str(Rfull), flush=True)
    print('elapsed', out['elapsed'], flush=True)


if __name__ == '__main__':
    main()
