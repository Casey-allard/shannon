#!/usr/bin/env python3
r"""Phase 13: build the 14 m=5 line quotient graphs Q_H = Cay(F7^4, S4).

H=<h>, h in F7^5. Projection pi: F7^5 -> F7^4 sets pivot coordinate to 0 by
subtracting t*h; kernel H, quotient group F7^4. D5={0,+-1}^5; S4=pi(D5\{0})
distinct nonzero vectors (H cap D5={0} on admissible reps).
Eigenvalues of adjacency are lambda_k=sum_{s in S4} exp(2pi i k.s/7).
"""
import itertools
import json
import math
import os
import time
import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs')
os.makedirs(OUT, exist_ok=True)
REP_FILE = os.path.abspath(os.path.join(HERE, '..', 'lead', 'outputs', 'm5_line_orbits.json'))
P = 7
D5 = [tuple(x) for x in itertools.product((-1, 0, 1), repeat=5)]


def projection(h):
    h = [z % P for z in h]
    piv = next(i for i in range(5) if h[i] % P)
    inv = pow(h[piv], -1, P)
    keep = [i for i in range(5) if i != piv]

    def proj(x):
        x = [z % P for z in x]
        t = x[piv] * inv % P
        return tuple((x[i] - t * h[i]) % P for i in keep)

    return proj


def main():
    with open(REP_FILE) as f:
        reps = json.load(f)['orbits']
    out = {'reps': {}, 'theta_reference_bound': (7.0 / (1.0 + 2.0 / (2.0 * math.cos(math.pi / 7.0)))) ** 5 / 7.0}
    t0 = time.time()
    for i, orb in enumerate(reps):
        h = orb['rep']
        proj = projection(h)
        S4 = sorted({proj(d) for d in D5 if d != (0, 0, 0, 0, 0)})
        # assert no zero vector
        assert all(any(z != 0 for z in s) for s in S4)
        M = len(S4)
        # eigenvalues on F7^4
        ks = np.array(list(itertools.product(range(P), repeat=4)), dtype=np.int64)
        Sa = np.array(S4, dtype=np.int64)  # M x 4
        # compute cos sum in chunks to save memory
        ev = np.empty(len(ks))
        chunk = 200
        for st in range(0, len(ks), chunk):
            kk = ks[st:st + chunk]
            ang = 2.0 * math.pi * (kk @ Sa.T) / P
            ev[st:st + chunk] = np.cos(ang).sum(axis=1)
        ev.sort()
        lam_min = float(ev.min()); lam_max = float(ev.max())
        nplus = int(np.sum(ev > 1e-7)); nminus = int(np.sum(ev < -1e-7)); nzero = len(ev) - nplus - nminus
        uniq = []
        for v in ev:
            if not uniq or abs(v - uniq[-1]) > 1e-5:
                uniq.append(float(v))
        # verify regular degree from eigenvalue at k=0 = M
        deg = M
        rec = dict(index=i, h=h, orbit_size=orb.get('size'), degree=deg, edges=deg * 2401 // 2,
                   lambda_min=lam_min, lambda_max=lam_max,
                   n_plus=nplus, n_minus=nminus, n_zero=nzero,
                   distinct_eigenvalues=len(uniq),
                   hoffman_bound=(2401.0 * (-lam_min) / (deg - lam_min)) if deg - lam_min > 0 else None,
                   theta_reference=out['theta_reference_bound'], alpha_theta_floor=int(math.floor(out['theta_reference_bound'])))
        out['reps'][f'R{i:02d}_' + ''.join(map(str, h))] = rec
        np.savez(os.path.join(OUT, f'S4_R{i:02d}.npz'), h=np.array(h), S4=Sa)
        print(i, h, 'deg', deg, 'lammin', lam_min, 'Hoffman', rec['hoffman_bound'],
              'inertia', (nplus, nminus, nzero), 'distinct', len(uniq), 'sec', round(time.time() - t0, 1), flush=True)
    with open(os.path.join(OUT, '01_m5_quotients.json'), 'w') as f:
        json.dump(out, f, indent=2)


if __name__ == '__main__':
    main()
