#!/usr/bin/env python3
"""Phase-5: random-support KKT search (no second-order filter) at n=2,3, s=3/5.
Solves W_SS p_S=m1 exactly in float, requires p_S>0, off-support slacks >=0.
Any feasible KKT point is evaluated for TRMI(1/8) (including saddles)."""
import sys, os, json, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, features, OUT

def search(n,s,ntrials,seed,kmin,kmax):
    rng=np.random.default_rng(seed); N=7**n; W=tensor_W(s,n)
    feas={}; best=None; t0=time.time(); nfeas=0
    for t in range(ntrials):
        k=int(rng.integers(kmin,kmax+1)); S=np.sort(rng.choice(N,size=k,replace=False))
        M=np.zeros((k+1,k+1)); b=np.zeros(k+1); M[:k,:k]=W[np.ix_(S,S)]; M[:k,k]=-1; M[k,:k]=1; b[k]=1
        try: sol=np.linalg.solve(M,b)
        except np.linalg.LinAlgError: continue
        pS=sol[:k]; m=float(sol[k])
        if pS.min()<=1e-10: continue
        p=np.zeros(N); p[S]=pS; Wp=W@p
        if np.max(np.abs(Wp[S]-m))>1e-8: continue
        Sset=set(int(x) for x in S)
        if min(Wp[i]-m for i in range(N) if i not in Sset)<-1e-8: continue
        nfeas+=1
        H=float(-(pS*np.log(pS)).sum()); f=features(p,s,n); ratio=f['Delta']/(f['Iq']/n) if f['Iq']>1e-15 else None
        rec=dict(m=float(m),support_size=k,Delta=f['Delta'],Iq=f['Iq'],TRMI_ratio=ratio,holds=bool(f['Delta']>=0.125*f['Iq']/n-1e-12))
        key=(k,round(float(m),10))
        if key not in feas or ratio<feas[key]['TRMI_ratio']: feas[key]=rec
        if ratio is not None and (best is None or ratio<best['TRMI_ratio']): best=rec
    rows=sorted(feas.values(),key=lambda r:r['TRMI_ratio'])
    return dict(n=n,s=s,ntrials=ntrials,feasible_KKT_hits=nfeas,distinct_keys=len(rows),
                min_ratio=rows[0]['TRMI_ratio'] if rows else None,best=rows[0] if rows else None,
                n_violations=sum(not r['holds'] for r in rows),wall_seconds=round(time.time()-t0,1))

def main():
    out=[]
    for spec in [(2,.6,8000,11,4,40),(3,.6,4000,22,20,120),(3,.58,2500,33,20,120)]:
        rec=search(*spec)
        out.append(rec)
        print('n=%d s=%.2f trials=%d feasible_hits=%d distinct=%d min TRMI ratio=%s viol=%d time=%.1fs' % (
            rec['n'],rec['s'],rec['ntrials'],rec['feasible_KKT_hits'],rec['distinct_keys'],
            rec['min_ratio'],rec['n_violations'],rec['wall_seconds']), flush=True)
        (OUT/'kkt_random_support_search.json').write_text(json.dumps(out,indent=1)+'\n')
    print('wrote',OUT/'kkt_random_support_search.json')

if __name__=='__main__':
    main()
