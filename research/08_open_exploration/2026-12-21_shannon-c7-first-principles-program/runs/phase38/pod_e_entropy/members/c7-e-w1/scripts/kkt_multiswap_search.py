#!/usr/bin/env python3
"""Phase-6: support-swap KKT search WITHOUT second-order filter around S62/S65/p* at n=3,s=3/5.
Includes KKT saddles; records feasible KKT points and TRMI ratios."""
import sys, os, json, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, features, OUT, pstar_numpy
S62=[3,18,20,29,30,34,38,39,43,48,54,57,59,64,67,73,74,98,108,117,118,127,131,132,137,139,140,142,143,152,162,171,176,178,193,194,196,205,207,214,216,218,229,231,240,258,266,268,275,276,278,280,290,292,295,300,302,305,307,310,319,337]
S65=[10,20,22,23,29,30,34,39,43,45,48,54,57,59,61,64,73,74,79,98,108,117,118,127,131,132,137,139,140,142,152,162,171,172,176,178,193,194,196,205,207,214,216,227,229,231,240,258,266,268,275,276,278,280,281,283,290,292,300,301,302,304,306,319,337]
s=.6; n=3; N=343; W=tensor_W(s,n)

def solve_kkt(S):
    Sl=sorted(S); k=len(S); M=np.zeros((k+1,k+1)); b=np.zeros(k+1)
    M[:k,:k]=W[np.ix_(Sl,Sl)]; M[:k,k]=-1; M[k,:k]=1; b[k]=1
    try: sol=np.linalg.solve(M,b)
    except np.linalg.LinAlgError: return None
    pS=sol[:k]; m=float(sol[k])
    if pS.min()<=1e-9: return None
    p=np.zeros(N); p[Sl]=pS; Wp=W@p
    if np.max(np.abs(Wp[Sl]-m))>1e-7: return None
    Sset=set(Sl); sl=min(Wp[i]-m for i in range(N) if i not in Sset)
    if sl < -1e-7: return None
    return Sl,p,pS,m,float(sl)

def scan(name,start,seed,ntrials=5000):
    rng=np.random.default_rng(seed); base=set(start); best=None; found=0; best_ratio=None
    for t in range(ntrials):
        ksw=int(rng.integers(1,6)); inn=rng.choice(sorted(base),size=ksw,replace=False)
        out=[i for i in range(N) if i not in base]; add=rng.choice(out,size=ksw,replace=False)
        S=(base-set(int(x) for x in inn))|set(int(x) for x in add)
        r=solve_kkt(S)
        if r is None: continue
        Sl,p,pS,m,sl=r; found+=1
        f=features(p,s,n); ratio=f['Delta']/(f['Iq']/n)
        rec=dict(support_size=len(Sl),m=m,min_off_slack=sl,TRMI_ratio=ratio,Delta=f['Delta'],Iq=f['Iq'],support=Sl)
        if best_ratio is None or ratio<best_ratio['TRMI_ratio']: best_ratio=rec
        if best is None or ratio<best['TRMI_ratio']: best=rec
    return dict(name=name,trials=ntrials,feasible_KKT=found,best_by_ratio=best_ratio)
out=[]
for nm,start,seed in [('around_S62',S62,701),('around_S65',S65,702),('around_pstar',list(np.where(pstar_numpy()>1e-12)[0]),703)]:
    t0=time.time(); rec=scan(nm,start,seed,ntrials=5000); rec['wall_seconds']=round(time.time()-t0,1); out.append(rec)
    print(nm,'feasible KKT hits',rec['feasible_KKT'],'best ratio',rec['best_by_ratio']['TRMI_ratio'] if rec['best_by_ratio'] else None,'time',rec['wall_seconds'])
(OUT/'kkt_multiswap_search.json').write_text(json.dumps(out,indent=1)+'\n')
print('wrote',OUT/'kkt_multiswap_search.json')
