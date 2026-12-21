#!/usr/bin/env python3
"""Diagnostic scan of local (not necessarily global) KKT minima at s=3/5.

Purpose: test whether TRMI(1/8) and the secondary inequality Delta_n >= Var_q(a)/n are
consequences of stationarity/second-order conditions alone (they are not: see results).
Saves outputs/local_kkt_scan.json.
"""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, features, OUT
from opt_lib import projected_gradient, polish_kkt, tangent_hessian_min

def scan(n, s, nrand, nsparse, seed, iters=5000):
    rng = np.random.default_rng(seed)
    W = tensor_W(s, n); N = 7 ** n
    starts = [rng.dirichlet(np.ones(N)) for _ in range(nrand)]
    for _ in range(nsparse):
        k = int(rng.integers(5, min(N, 200)))
        idx = rng.choice(N, size=k, replace=False)
        v = np.zeros(N); v[idx] = rng.dirichlet(np.ones(k)); starts.append(v)
    res = {}
    for p0 in starts:
        p, _ = projected_gradient(W, p0, iters=iters)
        S, pf, m, on, sl, ok, log = polish_kkt(W, p)
        if not ok or on > 1e-8 or sl < -1e-8:
            continue
        lam = tangent_hessian_min(W, pf, S)
        if lam[0] < -1e-7 or lam[1] < -1e-7:
            continue
        key = tuple(S)
        if key not in res or m < res[key]['m']:
            res[key] = dict(m=float(m), p=pf, S=S)
    rows = []
    for d in res.values():
        f = features(d['p'], s, n)
        rows.append(dict(m=d['m'], support_size=len(d['S']),
                         Delta=f['Delta'], Iq=f['Iq'], Iq_over_n=f['Iq'] / n,
                         ratio_TRMI=f['Delta'] / (f['Iq'] / n),
                         ratio_Vara_over_n=f['Delta'] / (f['Vara'] / n),
                         Vara=f['Vara'], TRMI_1_8_holds=bool(f['Delta'] >= (1.0 / 8.0) * f['Iq'] / n),
                         Delta_ge_Vara_over_n_holds=bool(f['Delta'] >= f['Vara'] / n)))
    rows.sort(key=lambda r: r['ratio_TRMI'])
    return dict(n=n, s=s, n_starts=len(starts), n_distinct_local_KKT=len(rows),
                min_ratio_TRMI=rows[0]['ratio_TRMI'], at_min_ratio_m=rows[0]['m'],
                max_ratio_TRMI=rows[-1]['ratio_TRMI'],
                n_TRMI_1_8_violations=sum(1 for r in rows if not r['TRMI_1_8_holds']),
                min_ratio_Delta_over_Vara_per_n=min(r['ratio_Vara_over_n'] for r in rows),
                n_Delta_ge_Vara_over_n_violations=sum(1 for r in rows if not r['Delta_ge_Vara_over_n_holds']),
                rows_sorted_by_ratio_TRMI=rows)

def main():
    out = []
    for n, s, nr, ns, seed in [(2, 0.6, 60, 40, 11), (3, 0.6, 35, 25, 22)]:
        t = time.time()
        rec = scan(n, s, nr, ns, seed)
        rec['wall_seconds'] = round(time.time() - t, 2)
        out.append(rec)
        print('n=%d s=%s local KKT=%d min TRMI ratio=%.6f (m=%.8f); TRMI(1/8) viol=%d; '
              'min Delta/(Vara/n)=%.6f; Delta>=Vara/n viol=%d/%d' % (
              n, s, rec['n_distinct_local_KKT'], rec['min_ratio_TRMI'], rec['at_min_ratio_m'],
              rec['n_TRMI_1_8_violations'], rec['min_ratio_Delta_over_Vara_per_n'],
              rec['n_Delta_ge_Vara_over_n_violations'], rec['n_distinct_local_KKT']), flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / 'local_kkt_scan.json').write_text(json.dumps(out, indent=1) + '\n')
    print('wrote', OUT / 'local_kkt_scan.json')

if __name__ == '__main__':
    main()
