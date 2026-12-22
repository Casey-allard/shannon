#!/usr/bin/env python3
"""Phase-4: random local-KKT scans at n=2,3, s=.56,.58,.60, testing RENYI(3/2) 8nDelta>=D_{3/2}.
Local KKT only (not global); a violation would refute the all-KKT RENYI(3/2)."""
import sys, os, json, time, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, adj_count_matrix, features, OUT
from opt_lib import projected_gradient, polish_kkt, tangent_hessian_min

def scan(n, s, nrand, nsparse, seed, iters=5000):
    rng = np.random.default_rng(seed)
    W = tensor_W(s, n); Wt = tensor_W(s ** 1.5, n); N = 7 ** n
    A = adj_count_matrix(n).astype(float); AW = A * W
    starts = [rng.dirichlet(np.ones(N)) for _ in range(nrand)]
    for _ in range(nsparse):
        k = int(rng.integers(5, min(N, 200))); idx = rng.choice(N, size=k, replace=False)
        v = np.zeros(N); v[idx] = rng.dirichlet(np.ones(k)); starts.append(v)
    res = {}
    for p0 in starts:
        p, _ = projected_gradient(W, p0, iters=iters)
        S, pf, m, on, sl, ok, log = polish_kkt(W, p)
        if not ok or on > 1e-8 or sl < -1e-8: continue
        lam = tangent_hessian_min(W, pf, S)
        if lam[0] < -1e-7 or lam[1] < -1e-7: continue
        key = tuple(S)
        if key not in res or m < res[key]['m']: res[key] = dict(m=float(m), p=pf, S=S)
    rows = []
    for d in res.values():
        p = d['p']; S = d['S']; m = d['m']
        H = float(-(p[p>0]*np.log(p[p>0])).sum())
        f = features(p, s, n); Et = float(p @ Wt @ p)
        D = (math.log(Et) - 1.5 * math.log(m)) / 0.5
        nD = n * f['Delta']
        rows.append(dict(m=m, support_size=len(S), Delta=f['Delta'], Et=Et, D32=D,
                         ratio_8nD_over_D=(8 * nD / D if D > 1e-12 else None),
                         holds=bool(8 * nD >= D - 1e-9), TRMI_ratio=f['Delta'] / (f['Iq'] / n)))
    rows.sort(key=lambda r: r['ratio_8nD_over_D'])
    return dict(n=n, s=s, n_starts=len(starts), n_distinct_local_KKT=len(rows),
                min_RENYI32_ratio=rows[0]['ratio_8nD_over_D'] if rows else None,
                info_min_RENYI32=rows[0] if rows else None,
                n_RENYI32_violations=sum(1 for r in rows if not r['holds']),
                min_TRMI_ratio=min(r['TRMI_ratio'] for r in rows) if rows else None)

def main():
    t=time.time(); out=[]
    for n in (2, 3):
        for s in (0.56, 0.58, 0.60):
            if n == 2: rec = scan(n, s, 60, 40, 5000 + int(s * 1000), iters=5000)
            else: rec = scan(n, s, 30, 20, 6000 + int(s * 1000), iters=5000)
            out.append(rec)
            print('n=%d s=%.2f local=%d min RENYI32 ratio=%.6f viol=%d minTRMI=%.6f time=%.1fs' % (
                n, s, rec['n_distinct_local_KKT'], rec['min_RENYI32_ratio'], rec['n_RENYI32_violations'],
                rec['min_TRMI_ratio'], time.time() - t), flush=True)
    (OUT / 'local_kkt_renyi_scan.json').write_text(json.dumps(out, indent=1) + '\n')
    print('wrote', OUT / 'local_kkt_renyi_scan.json')

if __name__ == '__main__':
    main()
