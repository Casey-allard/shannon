#!/usr/bin/env python3
"""Phase-1 diagnostic: scan distinct strict local KKT minima at s=0.56,0.58,0.60
for n=2,3 and record min TRMI ratio and min G=H+ln m-(1/8)Iq.  Local KKT only,
NOT global minimizers."""
import sys, os, json, time, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, adj_count_matrix, OUT, features
from opt_lib import projected_gradient, polish_kkt, tangent_hessian_min

def scan(n, s, nrand, nsparse, seed, iters=5000):
    rng = np.random.default_rng(seed)
    W = tensor_W(s, n); N = 7 ** n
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
        if key not in res or m < res[key]['m']: res[key] = dict(m=m, p=pf, S=S)
    rows = []
    for d in res.values():
        p = d['p']; S = d['S']; m = d['m']
        H = float(-(p[p>0]*np.log(p[p>0])).sum())
        E = float(p @ AW @ p / m)
        Iq = E*math.log(s) - math.log(m)
        G = H + math.log(m) - 0.125*Iq
        rows.append(dict(m=m, support_size=len(S), G=G, ratio=(H+math.log(m))/Iq,
                         Delta=(H+math.log(m))/n, Iq=Iq))
    rows.sort(key=lambda r: r['G'])
    return dict(n=n, s=s, n_starts=len(starts), n_distinct_local_KKT=len(rows),
                min_G=rows[0]['G'] if rows else None, min_ratio=min(r['ratio'] for r in rows) if rows else None,
                info_at_min_G=rows[0] if rows else None,
                info_at_min_ratio=min(rows, key=lambda r: r['ratio']) if rows else None)

def main():
    t=time.time(); out=[]
    for n in (2,3):
        for s in (0.56,0.58,0.60):
            if n==2: rec=scan(n,s,60,40,1000+int(s*1000),iters=5000)
            else: rec=scan(n,s,30,20,2000+int(s*1000),iters=5000)
            out.append(rec)
            print('n=%d s=%.2f local_KKT=%d minG=%.8f min_ratio=%.8f (m=%.8f supp=%d) time=%.1fs' % (
                n,s,rec['n_distinct_local_KKT'],rec['min_G'],rec['min_ratio'],
                rec['info_at_min_G']['m'],rec['info_at_min_G']['support_size'],time.time()-t), flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT/'local_kkt_trmi_scan.json').write_text(json.dumps(out,indent=1)+'\n')
    print('wrote',OUT/'local_kkt_trmi_scan.json')

if __name__=='__main__':
    main()
