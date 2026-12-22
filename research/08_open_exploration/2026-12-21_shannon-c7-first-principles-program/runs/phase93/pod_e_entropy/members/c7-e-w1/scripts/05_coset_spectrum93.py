#!/usr/bin/env python3
"""Phase 93 w1: full coset R_phi spectra of the hitting factors.
- n9  (K9,  rank3): all 343 syndromes          (fast, exact float)
- n18 (K18, rank6): all 117649 targets t in F7^6, coset A(t)={d in ternary^18:
  K18 d=t}; computes R_phi of the normalized coset distribution = EP - Ea*ln(1/u).
Used to prove/verify the F1/F2 mixing lower-bound theorems:
  R_phi(F1 W) = R_phi18 + E_{s~P_W}[R_phi9(s)] >= R_phi18 + min_s R_phi9(s)
  R_phi(F2 U) = R_phi9  + E_{dB~p9}[R_phi18(-U dB)] >= R_phi9 + min_t R_phi18(t)
The weighted coset masses are constant by the hitting/Fourier identity.
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import multiprocessing as mp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fast93 as F
import n27_lib91 as N

OUT = HERE.parent / 'outputs'
O = None


def init_worker():
    global O
    O = F.get_order()


def worker(args):
    wid, tlist = args
    t0 = time.time()
    minR = 1e9; maxR = -1e9
    below = 0; ties = 0
    low = []  # heap-ish keep 30 lowest
    Zs = []; Ea_min = 1e9; Ea_max = -1e9
    for tc in tlist:
        rows, wt = O.coset_A(int(tc))
        r = N.stats_D(rows, wt, n=18)
        R = float(r['R_phi']); Z = float(r['Z']); Ea = float(r['Ea'])
        if R < minR:
            minR = R
        if R > maxR:
            maxR = R
        if R < F.BASE_RPHI18 - 1e-11:
            below += 1
        elif abs(R - F.BASE_RPHI18) <= 1e-11:
            ties += 1
        if len(low) < 40:
            low.append((R, int(tc), int(len(rows)), Ea, Z, float(r['R2'])))
            low.sort(key=lambda x: x[0])
        elif R < low[-1][0]:
            low[-1] = (R, int(tc), int(len(rows)), Ea, Z, float(r['R2']))
            low.sort(key=lambda x: x[0])
        Zs.append(Z); Ea_min = min(Ea_min, Ea); Ea_max = max(Ea_max, Ea)
    return dict(worker=wid, n=len(tlist), minR=float(minR), maxR=float(maxR),
                below=int(below), ties=int(ties), low=low,
                Z_min=float(min(Zs)), Z_max=float(max(Zs)),
                Ea_min=float(Ea_min), Ea_max=float(Ea_max),
                elapsed=round(time.time() - t0, 2))


def main():
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    t0 = time.time()
    # n9 spectrum all 343
    Oo = F.get_order()
    R9 = Oo.EP9 - Oo.Ea9 * F.LN1U
    n9 = dict(min=float(R9.min()), min_idx=int(R9.argmin()),
              max=float(R9.max()), max_idx=int(R9.argmax()),
              baseline=float(F.BASE_RPHI9),
              below_base=int(np.sum(R9 < F.BASE_RPHI9 - 1e-11)),
              ties_base=int(np.sum(np.abs(R9 - F.BASE_RPHI9) <= 1e-11)),
              Z_min=float(Oo.Z9.min()), Z_max=float(Oo.Z9.max()),
              L=[dict(s=int(s), Rphi=float(R9[s]), Z=float(Oo.Z9[s]),
                      Ea=float(Oo.Ea9[s]), size=int(F.CNT9[s])) for s in range(343)])
    print('n9 spectrum done: min', n9['min'], 'idx', n9['min_idx'], 'max', n9['max'],
          'below', n9['below_base'], 'ties', n9['ties_base'], flush=True)
    # n18 spectrum all 117649 target codes
    order = list(range(7 ** 6))
    chunks = [order[i::nproc] for i in range(nproc)]
    tasks = [(w, chunks[w]) for w in range(nproc)]
    with mp.get_context('fork').Pool(nproc, initializer=init_worker) as pool:
        res = pool.map(worker, tasks)
    low = sorted([x for rr in res for x in rr['low']], key=lambda x: x[0])[:40]
    out = dict(n9=n9,
               n18=dict(n=sum(r['n'] for r in res),
                        minR=min(r['minR'] for r in res),
                        maxR=max(r['maxR'] for r in res),
                        below_base=sum(r['below'] for r in res),
                        ties_base=sum(r['ties'] for r in res),
                        Z_min=min(r['Z_min'] for r in res),
                        Z_max=max(r['Z_max'] for r in res),
                        Ea_min=min(r['Ea_min'] for r in res),
                        Ea_max=max(r['Ea_max'] for r in res),
                        baseline=float(F.BASE_RPHI18),
                        low=[dict(Rphi=x[0], tcode=x[1], t=[(x[1] // 7 ** i) % 7 for i in range(6)],
                                  size=x[2], Ea=x[3], Z=x[4], R2=x[5]) for x in low]),
               nproc=nproc, elapsed=round(time.time() - t0, 2),
               workers=[{k: v for k, v in r.items() if k != 'low'} for r in res])
    with open(OUT / '05_coset_spectrum93.json', 'w') as f:
        json.dump(out, f, indent=1)
    print('DONE n18 universe', out['n18']['n'], 'minR', out['n18']['minR'],
          'maxR', out['n18']['maxR'], 'below', out['n18']['below_base'],
          'ties', out['n18']['ties_base'], 'Z range',
          [out['n18']['Z_min'], out['n18']['Z_max']], 'elapsed', out['elapsed'], flush=True)


if __name__ == '__main__':
    main()
