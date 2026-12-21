#!/usr/bin/env python3
"""Phase-6 boundary-KKT diagnostics:
(a) S62/S65 support stationarity vs s: off-support slack, TRMI ratio, positivity.
(b) random supports at s=3/5: positive support-stationary points (no coverage)
    vs full KKT (coverage >=0); record min TRMI ratio and how coverage fails."""
import sys, os, json, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, features, OUT

S62=[3,18,20,29,30,34,38,39,43,48,54,57,59,64,67,73,74,98,108,117,118,127,131,132,137,139,140,142,143,152,162,171,176,178,193,194,196,205,207,214,216,218,229,231,240,258,266,268,275,276,278,280,290,292,295,300,302,305,307,310,319,337]
S65=[10,20,22,23,29,30,34,39,43,45,48,54,57,59,61,64,73,74,79,98,108,117,118,127,131,132,137,139,140,142,152,162,171,172,176,178,193,194,196,205,207,214,216,227,229,231,240,258,266,268,275,276,278,280,281,283,290,292,300,301,302,304,306,319,337]
def solve_support(W,S):
    S=sorted(S); k=len(S); M=np.zeros((k+1,k+1)); b=np.zeros(k+1)
    M[:k,:k]=W[np.ix_(S,S)]; M[:k,k]=-1; M[k,:k]=1; b[k]=1
    try: sol=np.linalg.solve(M,b)
    except np.linalg.LinAlgError: return None
    pS=sol[:k]; m=float(sol[k])
    p=np.zeros(W.shape[0]); p[S]=pS; Wp=W@p
    Sset=set(S); sl=min((Wp[i]-m for i in range(W.shape[0]) if i not in Sset), default=float('inf'))
    return p,pS,m,Wp[S],sl

def stationarity_metrics(p,S,m,W,s,n):
    Ssorted=sorted(S); k=len(S)
    H=float(-(np.maximum(p[Ssorted],0)*np.log(np.maximum(p[Ssorted],1e-300))).sum()) if np.all(p[Ssorted]>0) else None
    # use p with support
    Wt=tensor_W(s,n); Wss=W[np.ix_(Ssorted,Ssorted)]; ps=p[Ssorted]
    # q support on S; need Adjugate count matrix maybe features expects full p
    f=features(p,s,n)
    return f

out={}
# (a) S62/S65 vs s
rows=[]
for nm,S in [('S62',S62),('S65',S65)]:
    for s in [0.59,0.595,0.598,0.6,0.602,0.605,0.61]:
        W=tensor_W(s,3); res=solve_support(W,S)
        if res is None: continue
        p,pS,m,on,sl=res
        pos=bool(pS.min()>-1e-12); res_on=float(np.max(np.abs(on-m)))
        if pos:
            f=features(p,s,3); row=dict(name=nm,s=s,m=m,pos=True,on_res=res_on,min_off_slack=float(sl),TRMI_ratio=f['Delta']/(f['Iq']/3))
        else:
            row=dict(name=nm,s=s,m=m,pos=False,on_res=res_on,min_off_slack=float(sl),min_p=float(pS.min()))
        rows.append(row)
        print(nm,'s=%.3f'%s,'pos',pos,'m=%.8f'%m,'minp=%.3e'%float(pS.min()),'minslack=%.3e'%sl, ('ratio %.6f'%row['TRMI_ratio']) if pos else '')
out['S62_S65_vs_s']=rows
# (b) random supports
rng=np.random.default_rng(606)
for n,ntrials,kmin,kmax,seed_offset in [(2,20000,4,40,0),(3,4000,20,110,1)]:
    rng=np.random.default_rng(606+seed_offset); N=7**n; s=.6; W=tensor_W(s,n)
    npos=0; nkkt=0; best_pos=None; best_kkt=None; t0=time.time()
    for t in range(ntrials):
        k=int(rng.integers(kmin,kmax+1)); S=np.sort(rng.choice(N,size=k,replace=False))
        res=solve_support(W,S)
        if res is None: continue
        p,pS,m,on,sl=res
        if pS.min()<=1e-10: continue
        npos+=1
        f=features(p,s,n); ratio=f['Delta']/(f['Iq']/n)
        rec=dict(m=float(m),k=k,min_off_slack=float(sl),TRMI_ratio=ratio)
        if best_pos is None or ratio<best_pos['TRMI_ratio']: best_pos=rec
        if sl>=-1e-8:
            nkkt+=1; rec2=rec
            if best_kkt is None or ratio<best_kkt['TRMI_ratio']: best_kkt=rec2
    out['random_support_n%d'%n]=dict(ntrials=ntrials,n_positive_stationary=npos,n_KKT=nkkt,best_positive=best_pos,best_KKT=best_kkt,wall=round(time.time()-t0,1))
    print('n=%d trials=%d positive_stationary=%d KKT=%d best_pos=%s best_KKT=%s time=%.1fs'%(n,ntrials,npos,nkkt,best_pos,best_kkt,time.time()-t0),flush=True)
(OUT/'kkt_structure_search.json').write_text(json.dumps(out,indent=1)+'\n')
print('wrote',OUT/'kkt_structure_search.json')
